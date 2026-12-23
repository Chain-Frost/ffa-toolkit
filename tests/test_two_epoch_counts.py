"""Independent enumeration and posterior checks for an unallocated pooled exceedance count."""

import json
from dataclasses import replace
from hashlib import sha256
from itertools import product
from math import exp, fsum, log, pi, prod, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import cast

import numpy as np
import pytest
from numpy.typing import NDArray
from scipy.special import log_ndtr, roots_hermitenorm, roots_legendre
from scipy.stats import norm

from ffa_methods.bayesian_rating_workflow import (
    _exposure_rating_model,  # pyright: ignore[reportPrivateUsage]  # inspect the actual file binding
)
from ffa_methods.cli import main
from ffa_methods.contracts import CensorGroup, ExposureKind
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.exposure_inputs import parse_exposure_source
from ffa_methods.likelihood import PreparedPooledCount
from ffa_methods.rating_errors import JointRatingScenario
from ffa_methods.rating_posterior import (
    ESTIMATED_POOLED_EXPOSURE_METHOD_VERSION,
    POOLED_EXPOSURE_METHOD_VERSION,
    SharedRatingExposureLognormalPosterior,
)
from tests.numeric_assertions import near

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "classified-exposure-shared-rating.json"
SETTINGS = EXAMPLES / "classified-exposure-shared-rating-pooled.json"
ESTIMATED = EXAMPLES / "classified-exposure-shared-rating-pooled-estimated.json"
SCENARIOS = ((0.35, -0.35, 0.1), (0.65, 0.45, -0.3))


def _model(raw: bytes, reference: float = 1.0, *, config: Path = SETTINGS) -> SharedRatingExposureLognormalPosterior:
    digest = sha256(raw).hexdigest()
    settings = json.loads(config.read_bytes())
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


def _conditional(mu: float, a: float, b: float, sd: float) -> float:
    """Sum the two labelled possibilities in each of the two unlabelled pairs."""
    left = NormalDist(mu + a, sd)
    right = NormalDist(mu + b, sd)
    annual = left.pdf(0.2) / exp(0.2) * (1 - left.cdf(0.7))
    h = left.cdf(0.25)
    history = left.pdf(0.8) / exp(0.8) * (h * (1 - h) + (1 - h) * h)
    fa, fb = left.cdf(0.1), right.cdf(0.1)
    return annual * history * (fa * (1 - fb) + (1 - fa) * fb)


def _likelihood(mu: float, sd: float = 0.6) -> float:
    return fsum(w * _conditional(mu, a, b, sd) for w, a, b in SCENARIOS)


@pytest.mark.parametrize("config", [SETTINGS, ESTIMATED])
def test_joint_measurement_law_and_identity(config: Path) -> None:
    model = _model(SOURCE.read_bytes(), config=config)
    mu = 0.3
    sd = 0.6 if config == SETTINGS else 0.85
    point = (mu,) if config == SETTINGS else (mu, log(sd))
    expected = _likelihood(mu, sd)
    assert near(exp(model.log_likelihood(point)), expected, rel_tol=1e-13, abs_tol=0)
    independent = fsum(w * v * _conditional(mu, a, b, sd) for w, a, _ in SCENARIOS for v, _, b in SCENARIOS)
    assert abs(expected - independent) > 1e-5
    zero = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    identity = replace(model, scenarios=(zero,), scenario_ids=("zero",))
    assert near(identity.log_likelihood(point), model.exposure_model.log_likelihood(point), rel_tol=1e-13)
    # B has no other source rows. Its transformed threshold must still be checked.
    underflow = replace(zero, log_error_by_epoch=(("A", 0.0), ("B", 1000.0)))
    with pytest.raises(ValueError, match="floating point range"):
        replace(model, scenarios=(underflow,), scenario_ids=("underflow",))


def test_unresolved_conditional_scale_refused() -> None:
    model = _model(SOURCE.read_bytes(), config=ESTIMATED)
    with pytest.raises(ValueError, match="rating transformation is unresolved"):
        model.log_likelihood((0.3, -30.0))


@pytest.mark.parametrize("config", [SETTINGS, ESTIMATED])
def test_unit_change_only_two_exact_density_factors(config: Path) -> None:
    raw = SOURCE.read_bytes()
    model = _model(raw, config=config)
    point = (0.3,) if config == SETTINGS else (0.3, -0.4)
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
    litres = _model(converted, 1000, config=config)
    assert near(litres.log_likelihood(point), model.log_likelihood(point) - 2 * log(1000), rel_tol=1e-13)
    assert near(litres.kernel(point).isf(0.1), model.kernel(point).isf(0.1) * 1000, rel_tol=1e-13)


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


def _estimated_reference(order: int, *, third_epoch: bool = False) -> tuple[tuple[float, float], ...]:
    """Independent bivariate Gaussian integration of the labelled outcomes."""
    nodes, weights = roots_legendre(order)
    u, v = np.meshgrid(10 * nodes, 10 * nodes)
    mass = 10 * weights * norm.pdf(10 * nodes)
    prior = np.outer(mass, mass)
    mu = 0.1 + 0.8 * u
    eta = log(0.6) + 0.05 * u + sqrt(0.12) * v
    sd = np.exp(eta)
    likelihood = np.zeros_like(mu)
    for (w, a, b), c in zip(SCENARIOS, (-0.2, 0.25), strict=True):
        first = norm(loc=mu + a, scale=sd)
        second = norm(loc=mu + b, scale=sd)
        annual = first.pdf(0.2) / exp(0.2) * first.sf(0.7)
        history = first.pdf(0.8) / exp(0.8) * 2 * first.cdf(0.25) * first.sf(0.25)
        pooled = first.sf(0.1) * second.cdf(0.1) + first.cdf(0.1) * second.sf(0.1)
        if third_epoch:
            third = norm(loc=mu + c, scale=sd)
            pooled = pooled * third.cdf(0.1) + first.cdf(0.1) * second.cdf(0.1) * third.sf(0.1)
        likelihood += w * annual * history * pooled
    normalizer = float((prior * likelihood).sum())
    ratio = likelihood / normalizer

    def summary(column: NDArray[np.float64]) -> tuple[float, float]:
        mean = float((prior * ratio * column).sum())
        variance = float((prior * (ratio * (column - mean)) ** 2).sum())
        return mean, sqrt(variance / 4000)

    mean_mu, mean_eta = summary(mu), summary(eta)
    x, y = mu - mean_mu[0], eta - mean_eta[0]
    return (
        mean_mu,
        mean_eta,
        summary(x * x),
        summary(x * y),
        summary(y * y),
        summary(np.asarray(norm.sf(log(2), loc=mu, scale=sd))),
    )


@pytest.mark.parametrize("example", [SETTINGS, ESTIMATED])
def test_file_result_and_byte_replay(tmp_path: Path, example: Path) -> None:
    out = tmp_path / "fit"
    repeat = tmp_path / "replay"
    args = ["fit", "--ams", str(SOURCE), "--settings", str(example), "--output"]
    assert main([*args, str(out)]) == 0
    source, config = out / "source-exposure.json", out / "source-settings.json"
    assert source.read_bytes() == SOURCE.read_bytes()
    assert config.read_bytes() == example.read_bytes()
    result = json.loads((out / "results.json").read_bytes())
    version = POOLED_EXPOSURE_METHOD_VERSION if example == SETTINGS else ESTIMATED_POOLED_EXPOSURE_METHOD_VERSION
    assert result["provenance"]["method_version"] == version
    assert result["provenance"]["settings_sha256"] == sha256(config.read_bytes()).hexdigest()
    settings = result["settings"]
    assert settings["pooled_group_year_count"] == 2
    assert (settings["declared_year_count"], settings["informative_year_count"]) == (8, 7)
    assert (settings["counted_years_above"], settings["counted_years_at_or_below"]) == (2, 2)
    assert json.loads(settings["rating"]) == json.loads(config.read_bytes())["rating"]
    mean = result["parameters"][0]["mean"]
    aep = next(x["value"] for x in result["results"] if x["meaning"] == "expected_annual_exceedance_probability")
    assert settings["precision_status"] == "not_assessed"
    assert settings["prediction_quantity"] == "true_discharge"
    if example == SETTINGS:
        assert near(settings["joint_marginal_log_likelihood_at_posterior_mean"], log(_likelihood(mean)), rel_tol=2e-13)
        mu, v_mu, p, v_p = _reference()
        assert abs(mean - mu) <= 6 * sqrt(v_mu / 4000)
        assert abs(aep - p) <= 6 * sqrt(v_p / 4000)
    else:
        eta = result["parameters"][1]["mean"]
        assert settings["fixed_log_sd"] is None
        assert json.loads(settings["joint_marginal_likelihood_coordinate"]) == [mean, eta]
        assert near(
            settings["joint_marginal_log_likelihood_at_posterior_mean"], log(_likelihood(mean, exp(eta))), rel_tol=2e-13
        )
        cov = json.loads(settings["posterior_coordinate_covariance"])
        actual = mean, eta, cov[0][0], cov[0][1], cov[1][1], aep
        for value, (ref, se), (coarse, _) in zip(
            actual, _estimated_reference(240), _estimated_reference(160), strict=True
        ):
            assert abs(ref - coarse) < 1e-5
            assert abs(value - ref) <= 6 * se
        defined = [x["input_probability"] for x in result["results"] if x["meaning"] == "posterior_mean_quantile"]
        assert defined == [0.2, 0.5]
        assert any("upper design-flood mean diverges" in w for w in result["warnings"])
        assert any("raw predictive discharge moments diverge" in w for w in result["warnings"])
    assert main(["fit", "--ams", str(source), "--settings", str(config), "--output", str(repeat)]) == 0
    for file in out.iterdir():
        assert (repeat / file.name).read_bytes() == file.read_bytes()
    refused = tmp_path / "refused"
    with pytest.raises(SystemExit) as e:
        main([*args, str(refused), "--frequency-report"])
    assert e.value.code == 2
    assert not refused.exists()


@pytest.mark.parametrize(("case", "reason"), [("frame", "threshold frame"), ("proposal", "ordered free")])
def test_estimated_invalid_config_refuses_before_output(
    tmp_path: Path, case: str, reason: str, capsys: pytest.CaptureFixture[str]
) -> None:
    config = json.loads(ESTIMATED.read_bytes())
    if case == "frame":
        config["rating"]["threshold_frame"] = "true_discharge"
    else:
        config["proposal"] = json.loads(SETTINGS.read_bytes())["proposal"]
    settings, output = tmp_path / "invalid.json", tmp_path / "output"
    settings.write_text(json.dumps(config), encoding="utf-8")
    with pytest.raises(SystemExit) as error:
        main(["fit", "--ams", str(SOURCE), "--settings", str(settings), "--output", str(output)])
    assert error.value.code == 2
    assert reason in capsys.readouterr().err
    assert not output.exists()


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
        ("incomplete_prior", "ordered free"),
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
    elif case == "incomplete_prior":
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


@pytest.mark.parametrize("config", [SETTINGS, ESTIMATED])
def test_pooled_group_requires_multiple_epochs_and_complete_scenarios(config: Path) -> None:
    raw = (
        SOURCE.read_bytes()
        .replace(b'"end_year":1999', b'"end_year":2000')
        .replace(b'"count_at_or_below":1', b'"count_at_or_below":2', 1)
    )
    # The source period can be pooled with two years in A and one in B.
    settings = json.loads(config.read_bytes())
    settings["source_sha256"] = sha256(raw).hexdigest()
    a = settings["rating"]["epochs"][0]
    a["pooled_group_years"] = [1998, 2000]
    source = parse_exposure_source(raw, settings["source_sha256"])
    model = _exposure_rating_model(source, settings)
    assert isinstance(model, SharedRatingExposureLognormalPosterior)
    assert "pooled_group_years" in model.target().source
    # Direct three-term enumeration distinguishes 2+1 from 1+2 across epochs.
    mu = 0.3
    sd = 0.6 if config == SETTINGS else 0.85
    point = (mu,) if config == SETTINGS else (mu, log(sd))

    def conditional(a: float, b: float) -> float:
        fa, fb = NormalDist(mu + a, sd).cdf(0.1), NormalDist(mu + b, sd).cdf(0.1)
        pair = fa * (1 - fb) + (1 - fa) * fb
        triple = 2 * (1 - fa) * fa * fb + fa**2 * (1 - fb)
        return _conditional(mu, a, b, sd) / pair * triple

    assert near(exp(model.log_likelihood(point)), fsum(w * conditional(a, b) for w, a, b in SCENARIOS), rel_tol=1e-13)
    epoch_a, epoch_b = model.membership
    # Reassign the known year 2000 to C, leaving the count allocation unknown.
    epoch_c = replace(epoch_b, identifier="C", source_record="survey-C", pooled_group_years=(2000,))
    with pytest.raises(ValueError, match="name every epoch"):
        replace(model, membership=(replace(epoch_a, pooled_group_years=(1998,)), epoch_b, epoch_c))
    with pytest.raises(ValueError, match="at least two"):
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


@pytest.mark.parametrize("k", range(8))
def test_count_across_four_epochs_against_labelled_outcomes(k: int) -> None:
    group = CensorGroup(threshold=1, exposure=ExposureKind.HISTORICAL, count_above=k, count_at_or_below=7 - k)
    sizes = (1, 2, 1, 3)
    count = PreparedPooledCount.prepare(group, *sizes)
    exposure = replace(_model(SOURCE.read_bytes()).exposure_model, fixed_log_sd=0.0)
    means = (0.8, -1.1, -0.2, 0.7)
    probabilities = [NormalDist().cdf(mu) for n, mu in zip(sizes, means, strict=True) for _ in range(n)]
    expected = fsum(
        prod(p if above else 1 - p for p, above in zip(probabilities, pattern, strict=True))
        for pattern in product((0, 1), repeat=7)
        if sum(pattern) == k
    )
    assert near(exp(count.log_value(*(exposure.kernel((m,)) for m in means))), expected, rel_tol=2e-13, abs_tol=0)


def test_multiple_epochs_preserve_rare_count_log_likelihood() -> None:
    group = CensorGroup(threshold=1, exposure=ExposureKind.HISTORICAL, count_above=3, count_at_or_below=0)
    exposure = replace(_model(SOURCE.read_bytes()).exposure_model, fixed_log_sd=0.0)
    means = (-25.0, -26.0, -27.0)
    count = PreparedPooledCount.prepare(group, 1, 1, 1)
    actual = count.log_value(*(exposure.kernel((m,)) for m in means))
    assert near(actual, fsum(float(log_ndtr(m)) for m in means), rel_tol=1e-13)


THREE_SOURCE = EXAMPLES / "classified-exposure-three-epochs.json"
THREE_SETTINGS = EXAMPLES / "classified-exposure-three-epochs-regional.json"


def test_three_epoch_regional_reference(tmp_path: Path) -> None:
    out = tmp_path / "fit"
    assert main(["fit", "--ams", str(THREE_SOURCE), "--settings", str(THREE_SETTINGS), "--output", str(out)]) == 0
    result = json.loads((out / "results.json").read_bytes())
    saved = result["settings"]
    original = json.loads(THREE_SETTINGS.read_bytes())
    assert saved["pooled_count_law"] == "multi_epoch_conditional_binomial_convolution"
    assert saved["pooled_group_year_count"] == saved["epoch_count"] == 3
    assert (saved["declared_year_count"], saved["informative_year_count"]) == (9, 8)
    assert saved["independent_regional_training"] is True
    assert json.loads(saved["regional_prior_source"]) == original["prior"]
    np.testing.assert_allclose(json.loads(saved["prior_means"]), [0.1, log(0.6)], rtol=1e-14)
    assert json.loads(saved["prior_covariance"]) == original["prior"]["covariance"]
    assert (out / "source-settings.json").read_bytes() == THREE_SETTINGS.read_bytes()
    assert (out / "source-exposure.json").read_bytes() == THREE_SOURCE.read_bytes()
    mu, eta = (p["mean"] for p in result["parameters"])
    cov = json.loads(saved["posterior_coordinate_covariance"])
    aep = next(x["value"] for x in result["results"] if x["meaning"] == "expected_annual_exceedance_probability")
    actual = mu, eta, cov[0][0], cov[0][1], cov[1][1], aep
    for value, (ref, se), (coarse, _) in zip(
        actual, _estimated_reference(240, third_epoch=True), _estimated_reference(160, third_epoch=True), strict=True
    ):
        assert abs(ref - coarse) < 1e-5
        assert abs(value - ref) <= 6 * se


@pytest.mark.parametrize("pooled", [False, True])
def test_fixed_scale_regional_identity_and_units(pooled: bool) -> None:
    config = SETTINGS if pooled else EXAMPLES / "classified-exposure-shared-rating-settings.json"
    v = json.loads(config.read_bytes())
    source = parse_exposure_source(SOURCE.read_bytes(), v["source_sha256"])
    supplied = _exposure_rating_model(source, v)
    prior = json.loads(THREE_SETTINGS.read_bytes())["prior"]
    prior.update(
        coordinates=v["prior"]["coordinates"],
        means=[v["prior"]["means"][0] - log(2)],
        covariance=v["prior"]["covariance"],
    )
    v.update(prior=prior, independent_regional_training=True)
    regional = _exposure_rating_model(source, v)
    for point in ((-0.5,), (0.0,), (0.6,)):
        assert near(supplied.target().log_prior(point), regional.target().log_prior(point), abs_tol=1e-14)
        assert supplied.log_likelihood(point) == regional.log_likelihood(point)
    prior["discharge_unit"] = "L/s"
    with pytest.raises(ValueError, match="identical discharge units"):
        _exposure_rating_model(source, v)


@pytest.mark.parametrize("case", ["missing", "unknown", "overlap", "boolean"])
def test_regional_rating_needs_independent_training(case: str) -> None:
    v = json.loads(THREE_SETTINGS.read_bytes())
    if case == "missing":
        v.pop("independent_regional_training")
    elif case == "overlap":
        v["prior"]["training_gauges"].append(v["prior"]["analysed_gauge"])
    else:
        v["independent_regional_training"] = 1 if case == "boolean" else False
    with pytest.raises(ValueError, match=r"prior|overlapping"):
        calculate_from_bytes(THREE_SOURCE.read_bytes(), json.dumps(v).encode())
