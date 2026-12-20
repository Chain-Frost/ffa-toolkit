"""Independent checks of complete historical and grouped periods with shared offsets."""

import json
from dataclasses import replace
from hashlib import sha256
from math import exp, log, sqrt
from pathlib import Path
from typing import cast

import numpy as np
import pytest
from numpy.typing import NDArray
from scipy.special import roots_hermitenorm
from scipy.stats import genextreme, pearson3

from ffa_methods.bayesian_workflow import (
    _exposure_rating_model,  # pyright: ignore[reportPrivateUsage]  # inspect the same target that the CLI samples
)
from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.exposure_inputs import parse_exposure_source
from ffa_methods.rating_errors import JointRatingScenario
from ffa_methods.rating_posterior import SharedRatingExposureFamilyPosterior
from ffa_methods.reporting import write_report_bundle
from tests.numeric_assertions import near

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = (EXAMPLES / "classified-exposure-shared-rating.json").read_bytes()
SCENARIOS = ((0.35, -0.35, 0.1), (0.65, 0.45, -0.3))
Array = NDArray[np.float64]


def _settings(name: str) -> bytes:
    return (EXAMPLES / f"classified-exposure-shared-rating-{name}.json").read_bytes()


def _model(name: str, raw: bytes = SOURCE) -> SharedRatingExposureFamilyPosterior:
    source = parse_exposure_source(raw, sha256(raw).hexdigest())
    model = _exposure_rating_model(source, json.loads(_settings(name)))
    assert isinstance(model, SharedRatingExposureFamilyPosterior)
    return model


def _components(name: str, mu: Array, scale: Array, a: float, b: float) -> tuple[Array, Array]:
    """Epoch A has the exact annual peak, right censor and known-year history. B has the group."""

    def cdf(log_y: float, offset: float) -> Array:
        if name == "gev":
            return np.asarray(genextreme.cdf(exp(log_y - offset), 0.2, loc=mu, scale=scale))
        return np.asarray(pearson3.cdf(log_y - offset, 1.0, loc=mu, scale=scale))

    def density(log_y: float) -> Array:
        if name == "gev":
            return np.asarray(genextreme.pdf(exp(log_y - a), 0.2, loc=mu, scale=scale)) * exp(-a)
        return np.asarray(pearson3.pdf(log_y - a, 1.0, loc=mu, scale=scale)) / exp(log_y)

    annual = density(0.2) * (1 - cdf(0.7, a))
    history = cdf(0.25, a)
    group = cdf(0.1, b)
    # Two remaining years in each period have one undifferentiated exceedance each.
    return annual * density(0.8) * 2 * history * (1 - history), 2 * group * (1 - group)


def _reference(name: str, order: int) -> tuple[tuple[float, float], ...]:
    """Normal quadrature over the prior, also the proposal, with ratio-estimator variances."""
    nodes, weights = roots_hermitenorm(order)
    x, z = np.meshgrid(nodes, nodes)
    mu = (1.1 if name == "gev" else 0.25) + 0.25 * x
    eta = -0.45 + 0.072 * x + sqrt(0.0256 - 0.072**2) * z
    scale = np.exp(eta)
    prior = np.outer(weights, weights)
    prior /= prior.sum()
    likelihood = np.zeros_like(mu)
    for weight, a, b in SCENARIOS:
        left, right = _components(name, mu, scale, a, b)
        likelihood += weight * left * right
    ratio = likelihood / (prior * likelihood).sum()
    true_sf = (
        genextreme.sf(2.0, 0.2, loc=mu, scale=scale)
        if name == "gev"
        else pearson3.sf(log(2.0), 1.0, loc=mu, scale=scale)
    )
    pairs: list[tuple[float, float]] = []
    for column in (mu, eta, true_sf):
        mean = float((prior * ratio * column).sum())
        variance = float((prior * (ratio * (column - mean)) ** 2).sum())
        pairs.append((mean, sqrt(variance / 1600)))
    return tuple(pairs)


@pytest.mark.parametrize("name", ["gev", "lp3"])
def test_integrated_classified_rating_reference(name: str, tmp_path: Path) -> None:
    result, settings = calculate_from_bytes(SOURCE, _settings(name))
    points = {point.meaning: point.value for point in result.values}
    actual = (
        result.parameters[0].mean,
        result.parameters[1].mean,
        points[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY],
    )
    for value, (mean, se), (coarse, _) in zip(actual, _reference(name, 72), _reference(name, 48), strict=True):
        assert abs(mean - coarse) < 1e-5
        assert abs(value - mean) < 6 * se
    assert (ResultMeaning.POSTERIOR_MEAN_QUANTILE in points) == (name == "gev")
    assert settings["declared_year_count"] == 8
    assert settings["informative_year_count"] == 7
    assert settings["counted_years_above"] == settings["counted_years_at_or_below"] == 2
    assert settings["threshold_frame"] == settings["observation_frame"] == "measured_discharge"
    assert settings["prediction_quantity"] == "true_discharge"
    assert settings["precision_status"] == "not_assessed"
    assert result.provenance.method_version == f"explicit-classified-exposure-shared-rating-{name}-posterior/1"
    assert settings["source_sha256"] == sha256(SOURCE).hexdigest()
    assert result.provenance.settings_sha256 == sha256(_settings(name)).hexdigest()
    log_likelihood = settings["joint_marginal_log_likelihood_at_posterior_mean"]
    assert isinstance(log_likelihood, float)
    assert near(log_likelihood, _model(name).log_likelihood(actual[:2]), rel_tol=1e-12)
    snapshots = (SOURCE, _settings(name))
    dest = tmp_path / "report"
    write_report_bundle(result, dest, settings=settings, source_inputs=snapshots)
    assert (dest / "source-exposure.json").read_bytes() == SOURCE
    assert (dest / "source-settings.json").read_bytes() == _settings(name)
    refused = tmp_path / "plot"
    with pytest.raises(ValueError, match="shared-rating"):
        write_report_bundle(result, refused, settings=settings, source_inputs=snapshots, frequency_report=True)
    assert not refused.exists()


@pytest.mark.parametrize("name", ["gev", "lp3"])
def test_conditional_counts_correlation_and_no_error(name: str) -> None:
    model = _model(name)
    point = model.exposure_model.prior.means
    joint = left = right = 0.0
    for w, a, b in SCENARIOS:
        first, second = _components(name, np.array([point[0]]), np.array([exp(point[1])]), a, b)
        left += w * float(first[0])
        right += w * float(second[0])
        joint += w * float(first[0] * second[0])
        vector = JointRatingScenario(weight=1, log_error_by_epoch=(("A", a), ("B", b)))
        single = replace(model, scenarios=(vector,), scenario_ids=("one",))
        assert near(exp(single.log_likelihood(point)), float(first[0] * second[0]), rel_tol=1e-12)
    assert near(exp(model.log_likelihood(point)), joint, rel_tol=1e-12)
    assert abs(joint - left * right) > 1e-6
    zero = JointRatingScenario(weight=1, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    plain = replace(model, scenarios=(zero,), scenario_ids=("unshifted",))
    assert near(plain.log_likelihood(point), model.exposure_model.log_likelihood(point), rel_tol=1e-12)
    assert model.log_likelihood((-10 if name == "gev" else 10, -0.5)) == -float("inf")
    with pytest.raises(ValueError, match="unresolved"):
        model.log_likelihood((point[0], -30))


@pytest.mark.parametrize("name", ["gev", "lp3"])
def test_exposure_units_two_exact_jacobians(name: str) -> None:
    model = _model(name)
    point = model.exposure_model.prior.means
    # Convert the five measured quantities in this source, including both thresholds.
    raw = SOURCE.replace(b'"m3/s"', b'"L/s"')
    for token in (
        b"1.2214027581601699",
        b"2.0137527074704766",
        b"2.225540928492468",
        b"1.1051709180756477",
        b"1.2840254166877414",
    ):
        assert raw.count(token) == 1
        raw = raw.replace(token, token + b"e3")
    converted = _model(name, raw)
    if name == "lp3":
        converted = replace(converted, exposure_model=replace(converted.exposure_model, reference_discharge=1000))
        coords = point
    else:
        coords = (point[0] * 1000, point[1] + log(1000))
    assert near(converted.log_likelihood(coords), model.log_likelihood(point) - 2 * log(1000), rel_tol=1e-12)


@pytest.mark.parametrize(
    ("field", "value", "match"),
    [
        ("source_sha256", "0" * 64, "SHA-256"),
        ("fixed_log_sd", None, "keys"),
        ("estimator", "classified_exposure_shared_rating_lognormal_bayesian", "explicit fixed-shape"),
        ("fixed_shape", -1, "EVT xi"),
        ("precision", {"mode": "audit"}, "precision"),
    ],
)
def test_rating_exposure_refusals(field: str, value: object, match: str) -> None:
    cfg = cast(dict[str, object], json.loads(_settings("gev")))
    cfg[field] = value
    with pytest.raises(ValueError, match=match):
        calculate_from_bytes(SOURCE, json.dumps(cfg).encode())


@pytest.mark.parametrize(
    ("old", "new"),
    [
        (b"measured_discharge", b"true_discharge"),
        (b"synthetic:count", b"synthetic:history"),
        (b"synthetic:history", b"historical-1995"),
        (b"2003", b"1995"),
    ],
)
def test_no_ambiguous_membership_or_frames(tmp_path: Path, old: bytes, new: bytes) -> None:
    settings = tmp_path / "settings.json"
    source = tmp_path / "source.json"
    source.write_bytes(SOURCE)
    settings.write_bytes(_settings("lp3").replace(old, new))
    dest = tmp_path / "report"
    with pytest.raises(SystemExit) as exc:
        main(["fit", "--ams", str(source), "--settings", str(settings), "--output", str(dest)])
    assert exc.value.code == 2
    assert not dest.exists()
