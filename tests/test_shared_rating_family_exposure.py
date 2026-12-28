"""Independent checks of complete historical and grouped periods with shared offsets."""

import json
from dataclasses import replace
from hashlib import sha256
from math import exp, log, sqrt
from pathlib import Path
from random import Random
from typing import cast

import numpy as np
import pytest
from numpy.typing import NDArray
from scipy.special import roots_hermitenorm
from scipy.stats import genextreme, genpareto, gumbel_r, pearson3

from ffa_methods.bayesian_rating_workflow import (
    _exposure_rating_model,  # pyright: ignore[reportPrivateUsage]  # inspect the same target that the CLI samples
)
from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.exposure_inputs import parse_exposure_source
from ffa_methods.rating_errors import JointRatingScenario
from ffa_methods.rating_posterior import MeasuredAdditionalExposureSource, SharedRatingExposureFamilyPosterior
from ffa_methods.reporting import write_report_bundle
from tests.numeric_assertions import near

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = (EXAMPLES / "classified-exposure-shared-rating.json").read_bytes()
THREE_EPOCHS = (EXAMPLES / "classified-exposure-three-epochs.json").read_bytes()
SCENARIOS = ((0.35, -0.35, 0.1), (0.65, 0.45, -0.3))
Array = NDArray[np.float64]


def _settings(name: str) -> bytes:
    return (EXAMPLES / f"classified-exposure-shared-rating-{name}.json").read_bytes()


def _model(name: str, raw: bytes = SOURCE) -> SharedRatingExposureFamilyPosterior:
    source = parse_exposure_source(raw, sha256(raw).hexdigest())
    model = _exposure_rating_model(source, json.loads(_settings(name)))
    assert isinstance(model, SharedRatingExposureFamilyPosterior)
    return model


def _components(
    name: str, mu: Array, scale: Array, a: float, b: float, *, pooled: bool = False, c: float | None = None
) -> tuple[Array, Array]:
    """Epoch A contains both exacts and the censor. Enumerate each possible single exceedance."""

    def cdf(log_y: float, offset: float) -> Array:
        if name == "gev":
            return np.asarray(genextreme.cdf(exp(log_y - offset), 0.2, loc=mu, scale=scale))
        if name == "gumbel":
            return np.asarray(gumbel_r.cdf(exp(log_y), loc=mu * exp(offset), scale=scale * exp(offset)))
        if name == "gp":
            return np.asarray(genpareto.cdf(exp(log_y), 0.2, loc=mu * exp(offset), scale=scale * exp(offset)))
        return np.asarray(pearson3.cdf(log_y - offset, 1.0, loc=mu, scale=scale))

    def density(log_y: float) -> Array:
        if name == "gev":
            return np.asarray(genextreme.pdf(exp(log_y - a), 0.2, loc=mu, scale=scale)) * exp(-a)
        if name == "gumbel":
            return np.asarray(gumbel_r.pdf(exp(log_y), loc=mu * exp(a), scale=scale * exp(a)))
        if name == "gp":
            return np.asarray(genpareto.pdf(exp(log_y), 0.2, loc=mu * exp(a), scale=scale * exp(a)))
        return np.asarray(pearson3.pdf(log_y - a, 1.0, loc=mu, scale=scale)) / exp(log_y)

    annual = density(0.2) * (1 - cdf(0.7, a))
    history = cdf(0.25, a)
    group = cdf(0.1, b)
    left = annual * density(0.8) * 2 * history * (1 - history)
    if not pooled:
        return left, 2 * group * (1 - group)
    fa, fb = cdf(0.1, a), group
    # Omitting C gives no opportunity for a third exceedance.
    fc = np.ones_like(fa) if c is None else cdf(0.1, c)
    return left, (1 - fa) * fb * fc + fa * (1 - fb) * fc + fa * fb * (1 - fc)


def _reference(name: str, order: int, predictive: float, *, pooled: bool = False) -> tuple[tuple[float, float], ...]:
    """Normal quadrature over the prior, also the proposal, with ratio-estimator variances."""
    nodes, weights = roots_hermitenorm(order)
    if name == "gp":
        mu = np.full_like(nodes, 0.5)
        eta = 0.25 * nodes
        prior = weights
        columns = [eta]
    else:
        x, z = np.meshgrid(nodes, nodes)
        mu = (0.25 if name == "lp3" else 1.1) + 0.25 * x
        eta = -0.45 + 0.072 * x + sqrt(0.0256 - 0.072**2) * z
        prior = np.outer(weights, weights)
        columns = [mu, eta]
    scale = np.exp(eta)
    prior /= prior.sum()
    likelihood = np.zeros_like(mu)
    for (weight, a, b), c in zip(SCENARIOS, (-0.2, 0.25), strict=True):
        left, right = _components(name, mu, scale, a, b, pooled=pooled, c=c)
        likelihood += weight * left * right
    ratio = likelihood / (prior * likelihood).sum()
    if name == "gp":
        columns.extend(
            [
                np.asarray(genpareto.sf(2, 0.2, loc=mu, scale=scale)),
                np.asarray(genpareto.ppf(0.9, 0.2, loc=mu, scale=scale)),
                np.asarray(genpareto.cdf(predictive, 0.2, loc=mu, scale=scale)),
            ]
        )
    elif name == "gumbel":
        columns.extend(
            [
                np.asarray(gumbel_r.sf(2, loc=mu, scale=scale)),
                np.asarray(gumbel_r.ppf(0.9, loc=mu, scale=scale)),
                np.asarray(gumbel_r.cdf(predictive, loc=mu, scale=scale)),
            ]
        )
    elif name == "gev":
        columns.append(np.asarray(genextreme.sf(2.0, 0.2, loc=mu, scale=scale)))
    else:
        columns.append(np.asarray(pearson3.sf(log(2.0), 1.0, loc=mu, scale=scale)))
    pairs: list[tuple[float, float]] = []
    for column in columns:
        mean = float((prior * ratio * column).sum())
        variance = float((prior * (ratio * (column - mean)) ** 2).sum())
        pairs.append((mean, sqrt(variance / 1600)))
    return tuple(pairs)


@pytest.mark.parametrize("name", ["gev", "lp3", "gp", "gumbel"])
def test_integrated_classified_rating_reference(name: str, tmp_path: Path) -> None:
    result, settings = calculate_from_bytes(SOURCE, _settings(name))
    points = {point.meaning: point.value for point in result.values if point.input_discharge != 0.5}
    actual = [p.mean for p in result.parameters]
    actual.append(points[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY])
    predictive = points[ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE]
    if name in ("gp", "gumbel"):
        actual.extend([points[ResultMeaning.POSTERIOR_MEAN_QUANTILE], 0.9])
        assert json.loads(str(settings["joint_marginal_likelihood_coordinate_names"])) == [
            p.name for p in result.parameters
        ]
    if name == "gp":
        structural = {point.meaning: point.value for point in result.values if point.input_discharge == 0.5}
        assert structural[ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY] == 0
        assert structural[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY] == 1
    for value, (mean, se), (coarse, _) in zip(
        actual, _reference(name, 72, predictive), _reference(name, 48, predictive), strict=True
    ):
        assert abs(mean - coarse) < 1e-5
        assert abs(value - mean) < 6 * se
    assert (ResultMeaning.POSTERIOR_MEAN_QUANTILE in points) == (name != "lp3")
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
    assert near(log_likelihood, _model(name).log_likelihood(tuple(p.mean for p in result.parameters)), rel_tol=1e-12)
    snapshots = (SOURCE, _settings(name))
    dest = tmp_path / "report"
    write_report_bundle(result, dest, settings=settings, source_inputs=snapshots)
    assert (dest / "source-exposure.json").read_bytes() == SOURCE
    assert (dest / "source-settings.json").read_bytes() == _settings(name)
    refused = tmp_path / "plot"
    with pytest.raises(ValueError, match="shared-rating"):
        write_report_bundle(result, refused, settings=settings, source_inputs=snapshots, frequency_report=True)
    assert not refused.exists()


@pytest.mark.parametrize("name", ["gev", "lp3", "gp", "gumbel"])
def test_conditional_counts_correlation_and_no_error(name: str) -> None:
    model = _model(name)
    point = model.exposure_model.prior.means
    joint = left = right = 0.0
    loc = 0.5 if name == "gp" else point[0]
    for w, a, b in SCENARIOS:
        first, second = _components(name, np.array([loc]), np.array([exp(point[-1])]), a, b)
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
    source = model.exposure_model
    if isinstance(source, MeasuredAdditionalExposureSource):
        with pytest.raises(ValueError, match="require shared rating"):
            source.log_likelihood(point)
        assert near(
            plain.log_likelihood(point),
            source.evidence.prepared_likelihood.log_value(model.kernel(point)),
            rel_tol=1e-12,
        )
    else:
        assert near(plain.log_likelihood(point), source.log_likelihood(point), rel_tol=1e-12)
        assert model.log_likelihood((-10 if name == "gev" else 10, -0.5)) == -float("inf")
    with pytest.raises(ValueError, match="unresolved"):
        model.log_likelihood((*point[:-1], -30))


@pytest.mark.parametrize("name", ["gev", "lp3", "gp", "gumbel"])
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
    coords: tuple[float, ...]
    if name == "gp":
        assert isinstance(converted.exposure_model, MeasuredAdditionalExposureSource)
        converted = replace(converted, exposure_model=replace(converted.exposure_model, fixed_location=500))
        coords = (point[0] + log(1000),)
    elif name == "lp3":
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


def test_gp_support_is_joint_across_periods() -> None:
    # Only the first scenario supports a non-exceedance in the historical period.
    history = SOURCE.replace(b"1.2840254166877414", b"0.4")
    model = _model("gp", history)
    first = replace(model, scenarios=(replace(model.scenarios[0], weight=1.0),), scenario_ids=("first",))
    assert near(model.log_likelihood((0.0,)), log(0.35) + first.log_likelihood((0.0,)), rel_tol=1e-12)
    # Group B now needs scenario two. Both epochs are feasible alone, never together.
    conflict = history.replace(b"1.1051709180756477", b"0.4")
    with pytest.raises(ValueError, match="no joint rating scenario"):
        _model("gp", conflict)
    # If neither count requires non-exceedances, both thresholds can lie below L.
    all_above = conflict.replace(b'"count_at_or_below":1,"count_above":1', b'"count_at_or_below":0,"count_above":2')
    assert _model("gp", all_above).log_likelihood((0.0,)) > -float("inf")
    source = model.exposure_model
    assert isinstance(source, MeasuredAdditionalExposureSource)
    moving = replace(model, exposure_model=replace(source, fixed_shape=-0.25))
    assert moving.log_likelihood((-5.0,)) == -float("inf")
    assert moving.log_likelihood((0.0,)) > -float("inf")


def test_known_peak_and_count_threshold_support_checked_separately() -> None:
    raw = SOURCE.replace(b"1.2840254166877414", b"0.2").replace(
        b'"count_at_or_below":1,"count_above":1', b'"count_at_or_below":0,"count_above":2'
    )
    # Peak exceeds the historical threshold in both scenarios but misses L in both.
    with pytest.raises(ValueError, match="no joint rating scenario"):
        _model("gp", raw.replace(b"2.225540928492468", b"0.3"))
    boundary = str(0.5 * exp(-0.35)).encode()
    with pytest.raises(ValueError, match="fixed lower endpoint"):
        _model("gp", raw.replace(b"2.225540928492468", boundary))
    with pytest.raises(ValueError, match="fixed lower endpoint"):
        _model("gp", SOURCE.replace(b"1.2840254166877414", boundary))


@pytest.mark.parametrize(
    ("field", "value", "match"),
    [
        ("fixed_location", None, "fixed finite nonnegative"),
        ("fixed_shape", -1, "EVT xi"),
        ("fixed_log_scale", None, "keys"),
        ("estimator", "classified_exposure_shared_rating_gev_bayesian", "explicit Gumbel"),
        ("estimator", "classified_exposure_shared_rating_gp_free_location_bayesian", "explicit Gumbel"),
        ("reference_discharge", 1.0, "raw discharge"),
        ("source_sha256", "0" * 64, "SHA-256"),
        ("precision", {"mode": "audit"}, "precision"),
    ],
)
def test_combined_gp_refuses_unsupported_settings(field: str, value: object, match: str) -> None:
    cfg = cast(dict[str, object], json.loads(_settings("gp")))
    cfg[field] = value
    with pytest.raises(ValueError, match=match):
        calculate_from_bytes(SOURCE, json.dumps(cfg).encode())


def _pool_settings(name: str) -> bytes:
    return (EXAMPLES / f"classified-exposure-three-epochs-{name}.json").read_bytes()


@pytest.mark.parametrize("name", ["gev", "lp3", "gp", "gumbel"])
def test_three_epoch_family_posterior(name: str, tmp_path: Path) -> None:
    request = _pool_settings(name)
    result, settings = calculate_from_bytes(THREE_EPOCHS, request)
    points = {point.meaning: point.value for point in result.values if point.input_discharge != 0.5}
    actual = [p.mean for p in result.parameters]
    actual.append(points[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY])
    predictive = points[ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE]
    if name in ("gp", "gumbel"):
        actual.extend([points[ResultMeaning.POSTERIOR_MEAN_QUANTILE], 0.9])
    for value, (mean, se), (coarse, _) in zip(
        actual,
        _reference(name, 72, predictive, pooled=True),
        _reference(name, 48, predictive, pooled=True),
        strict=True,
    ):
        assert abs(mean - coarse) < 1e-5
        assert abs(value - mean) < 6 * se
    assert (ResultMeaning.POSTERIOR_MEAN_QUANTILE in points) == (name != "lp3")
    assert settings["pooled_count_law"] == "multi_epoch_conditional_binomial_convolution"
    assert settings["pooled_group_year_count"] == settings["epoch_count"] == 3
    assert settings["declared_year_count"] == 9
    assert settings["informative_year_count"] == 8
    assert settings["counted_years_at_or_below"] == 3
    assert settings["counted_years_above"] == 2
    assert result.provenance.method_version == f"explicit-pooled-group-shared-rating-{name}-posterior/1"
    dest = tmp_path / "report"
    write_report_bundle(result, dest, settings=settings, source_inputs=(THREE_EPOCHS, request))
    assert (dest / "source-exposure.json").read_bytes() == THREE_EPOCHS
    assert (dest / "source-settings.json").read_bytes() == request


@pytest.mark.parametrize("name", ["gev", "lp3", "gp", "gumbel"])
def test_two_epoch_family_joint_law_and_support(name: str) -> None:
    config = json.loads(_settings(name))
    config["estimator"] = json.loads(_pool_settings(name))["estimator"]
    config["rating"] = json.loads(_settings("pooled"))["rating"]
    source = parse_exposure_source(SOURCE, sha256(SOURCE).hexdigest())
    model = _exposure_rating_model(source, config)
    assert isinstance(model, SharedRatingExposureFamilyPosterior)
    point = model.exposure_model.prior.means
    joint = left = right = 0.0
    for weight, a, b in SCENARIOS:
        loc = 0.5 if name == "gp" else point[0]
        first, second = _components(name, np.array([loc]), np.array([exp(point[-1])]), a, b, pooled=True)
        joint += weight * float(first[0] * second[0])
        left += weight * float(first[0])
        right += weight * float(second[0])
    assert near(exp(model.log_likelihood(point)), joint, rel_tol=1e-12)
    assert abs(joint - left * right) > 1e-6
    zero = JointRatingScenario(weight=1, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    plain = replace(model, scenarios=(zero,), scenario_ids=("plain",))
    direct = model.exposure_model.evidence.prepared_likelihood.log_value(model.kernel(point))
    assert near(plain.log_likelihood(point), direct, rel_tol=1e-12)
    if name in ("gev", "lp3"):
        assert near(plain.log_likelihood(point), model.exposure_model.log_likelihood(point), rel_tol=1e-12)
        assert model.log_likelihood((-10 if name == "gev" else 10, -0.5)) == -float("inf")
    with pytest.raises(ValueError, match="exactly once"):
        calculate_from_bytes(THREE_EPOCHS, _pool_settings(name).replace(b"1999", b"1998"))


def test_pooled_threshold_resolution_guard_in_empty_epoch() -> None:
    raw = THREE_EPOCHS.replace(b"1.1051709180756477", b"1e15")
    model = _exposure_rating_model(
        parse_exposure_source(raw, sha256(raw).hexdigest()), json.loads(_pool_settings("gev"))
    )
    with pytest.raises(ValueError, match="unresolved"):
        model.log_likelihood((1.1, -0.45))


def test_gp_pooled_support_counts_only_eligible_years() -> None:
    def pooled(threshold: float) -> SharedRatingExposureFamilyPosterior:
        raw = THREE_EPOCHS.replace(b"1.1051709180756477", str(threshold).encode())
        config = json.loads(_pool_settings("gp"))
        config["source_sha256"] = sha256(raw).hexdigest()
        model = _exposure_rating_model(parse_exposure_source(raw, config["source_sha256"]), config)
        assert isinstance(model, SharedRatingExposureFamilyPosterior)
        return model

    # For 0.5 only A and C in the first scenario can supply non-exceedances.
    # B alone in the second cannot supply both. Keep the original scenario mass.
    model = pooled(0.5)
    supported = replace(model, scenarios=(replace(model.scenarios[0], weight=1.0),), scenario_ids=("first",))
    assert near(model.log_likelihood((0.0,)), log(0.35) + supported.log_likelihood((0.0,)), rel_tol=1e-12)
    with pytest.raises(ValueError, match="no joint rating scenario"):
        pooled(0.4)
    with pytest.raises(ValueError, match="fixed lower endpoint"):
        pooled(0.5 * exp(-0.2))


@pytest.mark.parametrize("name", ["gev", "lp3"])
@pytest.mark.parametrize("pooled", [True, False])
def test_rating_mcse_uses_joint_weights_and_true_flow(name: str, pooled: bool) -> None:
    raw = THREE_EPOCHS if pooled else SOURCE
    config = json.loads(_pool_settings(name) if pooled else _settings(name))
    config["precision"] = {"mode": "approximate_mcse"}
    result, settings = calculate_from_bytes(raw, json.dumps(config).encode())
    assert settings["precision_status"] == "approximate_mcse"
    rng = Random(87)  # noqa: S311
    x, z = np.array([(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(1600)]).T
    mu = (0.25 if name == "lp3" else 1.1) + 0.25 * x
    scale = np.exp(-0.45 + 0.072 * x + sqrt(0.0256 - 0.072**2) * z)
    weights = np.zeros_like(mu)
    for (weight, a, b), c in zip(SCENARIOS, (-0.2, 0.25), strict=True):
        left, right = _components(name, mu, scale, a, b, pooled=pooled, c=c)
        weights += weight * left * right
    weights /= weights.sum()
    checked = 0
    for row in result.values:
        predictive = row.meaning == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE
        if not predictive and row.meaning != ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY:
            assert row.approximate_mcse is None
            continue
        q = row.value if predictive else 2.0
        if name == "gev":
            survival = np.asarray(genextreme.sf(q, 0.2, loc=mu, scale=scale))
            density = np.asarray(genextreme.pdf(q, 0.2, loc=mu, scale=scale))
        else:
            survival = np.asarray(pearson3.sf(log(q), 1.0, loc=mu, scale=scale))
            density = np.asarray(pearson3.pdf(log(q), 1.0, loc=mu, scale=scale)) / q
        mean = float(weights @ survival)
        assert near(mean, 0.1 if predictive else row.value, rel_tol=2e-10)
        error = float(np.linalg.norm(weights * (survival - mean)))
        if predictive:
            error /= float(weights @ density)
        assert row.approximate_mcse is not None
        assert near(row.approximate_mcse, error, rel_tol=2e-10)
        checked += 1
    assert checked == 2
    config["proposal"]["covariance"] = [[0.001, 0], [0, 0.001]]
    with pytest.raises(ValueError, match="second moment"):
        calculate_from_bytes(raw, json.dumps(config).encode())
