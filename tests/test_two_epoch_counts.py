"""Independent enumeration and posterior checks for an unallocated pooled exceedance count."""

import json
from dataclasses import replace
from hashlib import sha256
from itertools import product
from math import exp, fsum, log, pi, prod, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import cast

import pytest
from scipy.special import log_ndtr, roots_hermitenorm

from ffa_methods.bayesian_workflow import (
    _exposure_rating_model,  # pyright: ignore[reportPrivateUsage]  # inspect the actual file binding
)
from ffa_methods.cli import main
from ffa_methods.contracts import CensorGroup, ExposureKind
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.exposure_inputs import parse_exposure_source
from ffa_methods.likelihood import PreparedPooledCount
from ffa_methods.rating_errors import JointRatingScenario
from ffa_methods.rating_posterior import POOLED_EXPOSURE_METHOD_VERSION, SharedRatingExposureLognormalPosterior
from tests.numeric_assertions import near

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "classified-exposure-shared-rating.json"
SETTINGS = EXAMPLES / "classified-exposure-shared-rating-pooled.json"
SCENARIOS = ((0.35, -0.35, 0.1), (0.65, 0.45, -0.3))


def _model(raw: bytes, reference: float = 1.0) -> SharedRatingExposureLognormalPosterior:
    digest = sha256(raw).hexdigest()
    settings = json.loads(SETTINGS.read_bytes())
    settings.update(source_sha256=digest, reference_discharge=reference)
    model = _exposure_rating_model(parse_exposure_source(raw, digest), settings)
    assert isinstance(model, SharedRatingExposureLognormalPosterior)
    return model


@pytest.mark.parametrize("k", range(6))
def test_total_count_enumerates_every_labelled_pattern_once(k: int) -> None:
    group = CensorGroup(threshold=1, exposure=ExposureKind.HISTORICAL, count_above=k, count_at_or_below=5 - k)
    count = PreparedPooledCount.prepare(group, 3, 2)
    exposure = replace(_model(SOURCE.read_bytes()).exposure_model, fixed_log_sd=0.0)
    first = exposure.kernel((0.8,))
    second = exposure.kernel((-1.1,))
    probabilities = (NormalDist().cdf(0.8),) * 3 + (NormalDist().cdf(-1.1),) * 2
    expected = fsum(
        prod(p if above else 1 - p for p, above in zip(probabilities, pattern, strict=True))
        for pattern in product((0, 1), repeat=5)
        if sum(pattern) == k
    )
    assert near(exp(count.log_value(first, second)), expected, rel_tol=2e-13, abs_tol=0)


def test_tail_and_zero_counts_keep_log_scale() -> None:
    group = CensorGroup(threshold=1, exposure=ExposureKind.HISTORICAL, count_above=2, count_at_or_below=0)
    count = PreparedPooledCount.prepare(group, 1, 1)
    exposure = replace(_model(SOURCE.read_bytes()).exposure_model, fixed_log_sd=0.0)
    first = exposure.kernel((-40.0,))
    second = exposure.kernel((-41.0,))
    assert near(count.log_value(first, second), float(log_ndtr(-40.0) + log_ndtr(-41.0)), rel_tol=1e-13)
    with pytest.raises(ValueError, match="complete pooled count"):
        PreparedPooledCount.prepare(group, 1, 2)


def _conditional(mu: float, a: float, b: float) -> float:
    """Sum the two labelled possibilities in each of the two unlabelled pairs."""
    left = NormalDist(mu + a, 0.6)
    right = NormalDist(mu + b, 0.6)
    annual = left.pdf(0.2) / exp(0.2) * (1 - left.cdf(0.7))
    h = left.cdf(0.25)
    history = left.pdf(0.8) / exp(0.8) * (h * (1 - h) + (1 - h) * h)
    fa, fb = left.cdf(0.1), right.cdf(0.1)
    return annual * history * (fa * (1 - fb) + (1 - fa) * fb)


def _likelihood(mu: float) -> float:
    return fsum(w * _conditional(mu, a, b) for w, a, b in SCENARIOS)


def test_joint_measurement_law_and_identity() -> None:
    model = _model(SOURCE.read_bytes())
    mu = 0.3
    expected = _likelihood(mu)
    assert near(exp(model.log_likelihood((mu,))), expected, rel_tol=1e-13, abs_tol=0)
    independent = fsum(w * v * _conditional(mu, a, b) for w, a, _ in SCENARIOS for v, _, b in SCENARIOS)
    assert abs(expected - independent) > 1e-5
    zero = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    identity = replace(model, scenarios=(zero,), scenario_ids=("zero",))
    assert near(identity.log_likelihood((mu,)), model.exposure_model.log_likelihood((mu,)), rel_tol=1e-13)
    # B has no other source rows. Its transformed threshold must still be checked.
    underflow = replace(zero, log_error_by_epoch=(("A", 0.0), ("B", 1000.0)))
    with pytest.raises(ValueError, match="floating point range"):
        replace(model, scenarios=(underflow,), scenario_ids=("underflow",))


def test_unit_change_only_two_exact_density_factors() -> None:
    raw = SOURCE.read_bytes()
    model = _model(raw)
    converted = raw.replace(b'"m3/s"', b'"L/s"')
    for value in (
        b"1.2214027581601699",
        b"2.0137527074704766",
        b"1.1051709180756477",
        b"1.2840254166877414",
        b"2.225540928492468",
    ):
        assert converted.count(value) == 1
        converted = converted.replace(value, value + b"e3")
    litres = _model(converted, 1000)
    assert near(litres.log_likelihood((0.3,)), model.log_likelihood((0.3,)) - 2 * log(1000), rel_tol=1e-13)
    assert near(litres.kernel((0.3,)).isf(0.1), model.kernel((0.3,)).isf(0.1) * 1000, rel_tol=1e-13)


def _reference() -> tuple[float, float, float, float]:
    nodes, weights = roots_hermitenorm(320)
    mu = [0.1 + 0.8 * float(node) for node in nodes]
    exposures = [_likelihood(m) for m in mu]
    evidence = fsum(float(w) * p for w, p in zip(weights, exposures, strict=True))
    normalized = [p * sqrt(2 * pi) / evidence for p in exposures]

    def summary(values: list[float]) -> tuple[float, float]:
        mean = fsum(float(w) * x * p for w, x, p in zip(weights, values, exposures, strict=True)) / evidence
        variance = fsum(
            float(w) * p**2 * (x - mean) ** 2 for w, p, x in zip(weights, normalized, values, strict=True)
        ) / sqrt(2 * pi)
        return mean, variance

    return (*summary(mu), *summary([NormalDist().cdf((m - log(2)) / 0.6) for m in mu]))


def test_file_result_and_byte_replay(tmp_path: Path) -> None:
    out = tmp_path / "fit"
    repeat = tmp_path / "replay"
    args = ["fit", "--ams", str(SOURCE), "--settings", str(SETTINGS), "--output"]
    assert main([*args, str(out)]) == 0
    source, config = out / "source-exposure.json", out / "source-settings.json"
    assert source.read_bytes() == SOURCE.read_bytes()
    assert config.read_bytes() == SETTINGS.read_bytes()
    result = json.loads((out / "results.json").read_bytes())
    assert result["provenance"]["method_version"] == POOLED_EXPOSURE_METHOD_VERSION
    settings = result["settings"]
    assert settings["pooled_group_year_count"] == 2
    assert (settings["declared_year_count"], settings["informative_year_count"]) == (8, 7)
    assert (settings["counted_years_above"], settings["counted_years_at_or_below"]) == (2, 2)
    assert json.loads(settings["rating"]) == json.loads(config.read_bytes())["rating"]
    mean = result["parameters"][0]["mean"]
    assert near(settings["joint_marginal_log_likelihood_at_posterior_mean"], log(_likelihood(mean)), rel_tol=2e-13)
    mu, v_mu, p, v_p = _reference()
    assert abs(mean - mu) <= 6 * sqrt(v_mu / 4000)
    aep = next(x["value"] for x in result["results"] if x["meaning"] == "expected_annual_exceedance_probability")
    assert abs(aep - p) <= 6 * sqrt(v_p / 4000)
    assert main(["fit", "--ams", str(source), "--settings", str(config), "--output", str(repeat)]) == 0
    for file in out.iterdir():
        assert (repeat / file.name).read_bytes() == file.read_bytes()
    refused = tmp_path / "refused"
    with pytest.raises(SystemExit) as e:
        main([*args, str(refused), "--frequency-report"])
    assert e.value.code == 2
    assert not refused.exists()


@pytest.mark.parametrize(
    ("case", "reason"),
    [
        ("duplicate", "exactly once"),
        ("missing", "incomplete pooled"),
        ("extra", "overlap"),
        ("whole", "overlap"),
        ("wrong_estimator", "keys must match"),
        ("no_history", "complete period"),
        ("frame", "threshold frame"),
        ("estimated", "fixed-log-SD"),
        ("no_pooled", "explicit pooled"),
        ("boolean", "integer"),
    ],
)
def test_bad_membership_or_law(case: str, reason: str) -> None:
    settings = cast(dict[str, object], json.loads(SETTINGS.read_bytes()))
    rating = cast(dict[str, object], settings["rating"])
    a, b = cast(list[dict[str, object]], rating["epochs"])
    if case == "wrong_estimator":
        settings["estimator"] = "classified_exposure_shared_rating_lognormal_bayesian"
    elif case == "frame":
        rating["threshold_frame"] = "true_discharge"
    elif case == "estimated":
        settings["fixed_log_sd"] = None
    elif case == "no_history":
        a["period_source_records"] = []
    elif case == "whole":
        b["period_source_records"] = ["synthetic:count"]
    elif case == "no_pooled":
        a["pooled_group_years"] = []
        b.update(pooled_group_years=[], period_source_records=["synthetic:count"])
    else:
        a["pooled_group_years"] = {"duplicate": [1999], "missing": [], "extra": [1998, 2002], "boolean": [True]}[case]
    with pytest.raises(ValueError, match=reason):
        calculate_from_bytes(SOURCE.read_bytes(), json.dumps(settings).encode())


def test_pooled_group_must_span_exactly_two_epochs() -> None:
    raw = (
        SOURCE.read_bytes()
        .replace(b'"end_year":1999', b'"end_year":2000')
        .replace(b'"count_at_or_below":1', b'"count_at_or_below":2', 1)
    )
    # The source period can be pooled with two years in A and one in B.
    settings = json.loads(SETTINGS.read_bytes())
    settings["source_sha256"] = sha256(raw).hexdigest()
    a = settings["rating"]["epochs"][0]
    a["pooled_group_years"] = [1998, 2000]
    source = parse_exposure_source(raw, settings["source_sha256"])
    model = _exposure_rating_model(source, settings)
    assert isinstance(model, SharedRatingExposureLognormalPosterior)
    assert "pooled_group_years" in model.target().source
    # Direct three-term enumeration distinguishes 2+1 from 1+2 across epochs.
    mu = 0.3

    def conditional(a: float, b: float) -> float:
        fa, fb = NormalDist(mu + a, 0.6).cdf(0.1), NormalDist(mu + b, 0.6).cdf(0.1)
        pair = fa * (1 - fb) + (1 - fa) * fb
        triple = 2 * (1 - fa) * fa * fb + fa**2 * (1 - fb)
        return _conditional(mu, a, b) / pair * triple

    assert near(exp(model.log_likelihood((mu,))), fsum(w * conditional(a, b) for w, a, b in SCENARIOS), rel_tol=1e-13)
    epoch_a, epoch_b = model.membership
    # Reassign the known year 2000 to C, leaving the count allocation unknown.
    epoch_c = replace(epoch_b, identifier="C", source_record="survey-C", pooled_group_years=(2000,))
    with pytest.raises(ValueError, match="exactly two"):
        replace(model, membership=(replace(epoch_a, pooled_group_years=(1998,)), epoch_b, epoch_c))
    with pytest.raises(ValueError, match="exactly two"):
        replace(
            model,
            membership=(
                replace(epoch_a, pooled_group_years=()),
                replace(epoch_b, pooled_group_years=(1998, 1999, 2000)),
            ),
        )


def test_non_lognormal_model_cannot_inherit_pooled_membership() -> None:
    family = json.loads((EXAMPLES / "classified-exposure-shared-rating-gev.json").read_bytes())
    family["rating"] = json.loads(SETTINGS.read_bytes())["rating"]
    with pytest.raises(ValueError, match="keys must match"):
        calculate_from_bytes(SOURCE.read_bytes(), json.dumps(family).encode())
