"""Gumbel and GP shared-epoch posterior checks using independent SciPy laws."""

import json
from dataclasses import replace
from hashlib import sha256
from math import exp, log, prod, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.special import roots_hermitenorm
from scipy.stats import genpareto, gumbel_r

from ffa_methods.bayesian_rating_workflow import (
    _rating_model,  # pyright: ignore[reportPrivateUsage]  # exercise the actual measured-source binding
)
from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.rating_errors import JointRatingScenario
from ffa_methods.rating_posterior import SharedRatingAdditionalPosterior
from tests.numeric_assertions import near

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "bayesian-shared-rating-ams.csv"
Y = (exp(0.2), exp(0.8), exp(-0.1))
SCENARIOS = ((0.35, -0.35, 0.1), (0.65, 0.45, -0.3))


def _settings(name: str) -> Path:
    return EXAMPLES / f"bayesian-shared-rating-{name}.json"


def _model(name: str, source: bytes | None = None) -> SharedRatingAdditionalPosterior:
    settings = json.loads(_settings(name).read_bytes())
    if source is not None:
        settings.update(source_sha256=sha256(source).hexdigest(), source_format="classified_systematic_csv")
    model = _rating_model(source or SOURCE.read_bytes(), settings)
    assert isinstance(model, SharedRatingAdditionalPosterior)
    return model


def _reference(name: str, order: int, predictive: float) -> list[tuple[float, float]]:
    """Integrate the full measurement likelihood against the prior, also the proposal."""
    u, weights = roots_hermitenorm(order)
    if name == "gumbel":
        u, v = np.meshgrid(u, u)
        weights = np.outer(weights, weights)
        mu = 1.1 + 0.25 * u
        eta = -0.45 + 0.072 * u + sqrt(0.0256 - 0.072**2) * v
        columns = [mu, eta]
    else:
        eta = 0.25 * u
        mu = np.full_like(u, 0.5)
        columns = [eta]
    sigma = np.exp(eta)
    likelihood = np.zeros_like(eta)
    for weight, a, b in SCENARIOS:
        component = np.ones_like(eta)
        for y, offset in zip(Y, (a, a, b), strict=True):
            # Equivalent measured law by shifting the location and scaling the spread.
            loc = mu * exp(offset)
            scale = sigma * exp(offset)
            if name == "gp":
                component *= genpareto.pdf(y, 0.2, loc=loc, scale=scale)
            else:
                component *= gumbel_r.pdf(y, loc=loc, scale=scale)
        likelihood += weight * component
    if name == "gp":
        columns.extend(
            [
                np.asarray(genpareto.sf(2, 0.2, loc=mu, scale=sigma)),
                np.asarray(genpareto.ppf(0.9, 0.2, loc=mu, scale=sigma)),
                np.asarray(genpareto.cdf(predictive, 0.2, loc=mu, scale=sigma)),
            ]
        )
    else:
        columns.extend(
            [
                np.asarray(gumbel_r.sf(2, loc=mu, scale=sigma)),
                np.asarray(gumbel_r.ppf(0.9, loc=mu, scale=sigma)),
                np.asarray(gumbel_r.cdf(predictive, loc=mu, scale=sigma)),
            ]
        )
    prior = weights / weights.sum()
    ratio = likelihood / (prior * likelihood).sum()
    pairs: list[tuple[float, float]] = []
    for g in columns:
        mean = float((prior * ratio * g).sum())
        variance = float((prior * (ratio * (g - mean)) ** 2).sum())
        pairs.append((mean, sqrt(variance / 1600)))
    return pairs


@pytest.mark.parametrize("name", ["gumbel", "gp"])
def test_posterior_true_flow_quantiles_and_snapshots(name: str, tmp_path: Path) -> None:
    dest = tmp_path / "fit"
    assert main(["fit", "--ams", str(SOURCE), "--settings", str(_settings(name)), "--output", str(dest)]) == 0
    raw, settings = dest / "source-ams.csv", dest / "source-settings.json"
    assert raw.read_bytes() == SOURCE.read_bytes()
    assert settings.read_bytes() == _settings(name).read_bytes()
    report = json.loads((dest / "results.json").read_bytes())
    saved = report["settings"]
    assert saved["prediction_quantity"] == "true_discharge"
    assert saved["source_sha256"] == sha256(raw.read_bytes()).hexdigest()
    assert report["provenance"]["settings_sha256"] == sha256(settings.read_bytes()).hexdigest()
    assert report["provenance"]["method_version"] == f"explicit-shared-rating-{name}-posterior/1"
    assert json.loads(saved["rating"]) == json.loads(settings.read_bytes())["rating"]
    assert saved["precision_status"] == "not_assessed"
    rows = report["results"]
    points = {row["meaning"]: row["value"] for row in rows if row["input_discharge"] != 0.5}
    if name == "gp":
        structural = {row["meaning"]: row["value"] for row in rows if row["input_discharge"] == 0.5}
        assert structural["expected_annual_exceedance_probability"] == 1
        assert structural["expected_non_exceedance_probability"] == 0
    else:
        assert "log10_quantile_posterior_moment" not in points
    q = points["posterior_predictive_quantile"]
    values = [item["mean"] for item in report["parameters"]]
    values.extend([points["expected_annual_exceedance_probability"], points["posterior_mean_quantile"], 0.9])
    for value, (mu, se), (coarse, _) in zip(values, _reference(name, 80, q), _reference(name, 48, q), strict=True):
        assert abs(mu - coarse) < 1e-7
        assert abs(mu - value) < 6 * se
    if name == "gp":
        replay = tmp_path / "replay"
        assert main(["fit", "--ams", str(raw), "--settings", str(settings), "--output", str(replay)]) == 0
        for path in dest.iterdir():
            assert (replay / path.name).read_bytes() == path.read_bytes()


@pytest.mark.parametrize("name", ["gumbel", "gp"])
def test_jacobians_whole_joint_record_and_units(name: str) -> None:
    model = _model(name)
    source = model.annual_model
    values = source.prior.means

    def density(y: float, b: float) -> float:
        q = y * exp(-b)
        if name == "gp":
            return float(genpareto.pdf(q, 0.2, loc=0.5)) * exp(-b)
        return float(gumbel_r.pdf(q, loc=1.1, scale=exp(-0.45))) * exp(-b)

    joint = sum(w * prod(density(y, d) for y, d in zip(Y, (a, a, b), strict=True)) for w, a, b in SCENARIOS)
    independent = prod(sum(w * density(y, a if i < 2 else b) for w, a, b in SCENARIOS) for i, y in enumerate(Y))
    assert near(model.log_likelihood(values), log(joint), rel_tol=1e-12)
    assert abs(joint - independent) > 1e-5
    zero = JointRatingScenario(weight=1, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    unshifted = replace(model, scenarios=(zero,), scenario_ids=("no error",))
    assert near(unshifted.log_likelihood(values), sum(log(density(y, 0)) for y in Y), rel_tol=1e-12)
    converted = replace(
        source.series,
        discharge_unit="L/s",
        annual=tuple(replace(row, value=y * 1000) for row, y in zip(source.series.annual, Y, strict=True)),
    )
    litres = replace(
        model, annual_model=replace(source, series=converted, fixed_location=500 if name == "gp" else None)
    )
    coords = (log(1000),) if name == "gp" else (1100.0, -0.45 + log(1000))
    assert near(litres.log_likelihood(coords), log(joint) - 3 * log(1000), rel_tol=1e-12)
    with pytest.raises(ValueError, match="unresolved"):
        model.log_likelihood((*values[:-1], -30.0))
    with pytest.raises(ValueError, match="require shared rating"):
        source.log_likelihood(values)


@pytest.mark.parametrize("name", ["gumbel", "gp"])
def test_measured_censor_probabilities(name: str) -> None:
    raw = b"Year,Kind,Value,Lower,Upper\n2001,left_censored,,,1.4\n2002,interval_censored,,0.2,2\n2003,right_censored,,1,\n"
    model = _model(name, raw)

    def cdf(y: float, offset: float) -> float:
        if name == "gp":
            return float(genpareto.cdf(y * exp(-offset), 0.2, loc=0.5))
        return float(gumbel_r.cdf(y * exp(-offset), loc=1.1, scale=exp(-0.45)))

    joint = sum(w * cdf(1.4, a) * (cdf(2, a) - cdf(0.2, a)) * (1 - cdf(1, b)) for w, a, b in SCENARIOS)
    assert near(exp(model.log_likelihood(model.annual_model.prior.means)), joint, rel_tol=1e-12)


def test_gp_support_requires_one_complete_joint_scenario() -> None:
    # The first measured peak lies below the true endpoint. Only scenario one admits it.
    raw = b"Year,Kind,Value,Lower,Upper\n2001,exact,0.4,,\n2002,exact,1,,\n2003,exact,1,,\n"
    model = _model("gp", raw)
    joint = 0.35 * prod(
        float(genpareto.pdf(y * exp(-d), 0.2, loc=0.5)) * exp(-d) for y, d in [(0.4, -0.35), (1, -0.35), (1, 0.1)]
    )
    assert near(exp(model.log_likelihood((0.0,))), joint, rel_tol=1e-12)
    # Now B needs scenario two. Each row is plausible alone, never together.
    with pytest.raises(ValueError, match="no joint rating scenario"):
        _model("gp", raw.replace(b"2003,exact,1", b"2003,exact,0.4"))
    moving = replace(model, annual_model=replace(model.annual_model, fixed_shape=-0.25))
    assert moving.log_likelihood((-10.0,)) == -float("inf")
    assert moving.log_likelihood((1.0,)) > -float("inf")


@pytest.mark.parametrize(
    ("key", "value", "message"),
    [
        ("fixed_location", None, "fixed finite nonnegative"),
        ("fixed_shape", -1, "EVT xi"),
        ("source_sha256", "0" * 64, "source SHA-256"),
        ("estimator", "shared_rating_gp_free_location_annual_maxima_bayesian", "expected shared_rating"),
        ("source_format", "classified_exposure_json", "source format"),
        ("proposal", {"law": "supplied_prior", "gamma": 1}, "shared rating proposal"),
        ("precision", {"mode": "mcse"}, "not_assessed"),
    ],
)
def test_unsupported_rating_laws(key: str, value: object, message: str) -> None:
    cfg = json.loads(_settings("gp").read_bytes())
    cfg[key] = value
    with pytest.raises(ValueError, match=message):
        calculate_from_bytes(SOURCE.read_bytes(), json.dumps(cfg).encode())


@pytest.mark.parametrize("name", ["gumbel", "gp"])
def test_mixed_frame_refused_before_writing(name: str, tmp_path: Path) -> None:
    dest = tmp_path / "plot"
    with pytest.raises(SystemExit) as exc:
        main(
            [
                "fit",
                "--ams",
                str(SOURCE),
                "--settings",
                str(_settings(name)),
                "--output",
                str(dest),
                "--frequency-report",
            ]
        )
    assert exc.value.code == 2
    assert not dest.exists()


def test_gp_boundary_resolution_and_unassigned_year() -> None:
    model = _model("gp")
    no_error = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    with pytest.raises(ValueError, match="fixed lower endpoint"):
        replace(
            model,
            annual_model=replace(model.annual_model, fixed_location=Y[2]),
            scenarios=(no_error,),
            scenario_ids=("identity",),
        )
    with pytest.raises(ValueError, match="fixed lower endpoint"):
        replace(model, annual_model=replace(model.annual_model, fixed_location=Y[0] * exp(-0.45)))
    with pytest.raises(ValueError, match="partition"):
        replace(model, membership=model.membership[:1])


@pytest.mark.parametrize(("shape", "message"), [(0.5, "variance diverges"), (1.0, "mean and variance diverge")])
def test_predictive_moment_warnings_do_not_remove_design_quantiles(shape: float, message: str) -> None:
    cfg = json.loads(_settings("gp").read_bytes())
    cfg["fixed_shape"] = shape
    result, _ = calculate_from_bytes(SOURCE.read_bytes(), json.dumps(cfg).encode())
    assert any(message in warning for warning in result.warnings)
    assert any(row.meaning.value == "posterior_mean_quantile" for row in result.values)
