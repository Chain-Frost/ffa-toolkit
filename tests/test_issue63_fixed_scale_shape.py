"""Independent posterior and support checks for fixed-scale H and LH fits."""

import json
from dataclasses import replace
from math import exp, inf, log, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.special import expit, roots_hermitenorm
from scipy.stats import genextreme, pearson3

from ffa_methods.bayesian_systematic_workflow import (
    _shape_model,  # pyright: ignore[reportPrivateUsage]  # real schema binding
)
from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.shape_posterior import ClassifiedFixedScaleShapePosterior

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "ordinary-ams.csv"
MIXED = (
    b"Year,Kind,Value,Lower,Upper\n2000,exact,2,,\n2001,exact,2,,\n2002,left_censored,,,2.5\n"
    b"2003,right_censored,,1.9,\n2004,interval_censored,,1.6,2.4\n2005,missing,,,\n2006,excluded,0,,\n"
)


def _settings(family: str, joint: bool) -> Path:
    mode = "location-shape" if joint else "shape-only"
    return EXAMPLES / f"bayesian-{mode}-{family}.json"


def _reference(family: str, joint: bool, order: int, predictive: float) -> list[tuple[float, float]]:
    """Integrate the supplied law over independent Gaussian innovations, outside the product."""
    nodes, weights = roots_hermitenorm(order)
    if joint:
        u, v = np.meshgrid(nodes, nodes)
        prior = np.outer(weights, weights) / (2 * pi)
    else:
        u, v = np.zeros_like(nodes), nodes
        prior = weights / sqrt(2 * pi)
    fraction = expit(-0.15 * u + 0.60 * v)
    likelihood = np.ones_like(u)
    if family == "gev":
        shape = -0.25 + 0.6 * fraction
        mu = 2 + 0.10 * u
        for q in (1, 2, 4):
            likelihood *= genextreme.pdf(q, -shape, loc=mu)
        aep = genextreme.sf(3, -shape, loc=mu)
        design = genextreme.ppf(0.9, -shape, loc=mu)
        cdf = genextreme.cdf(predictive, -shape, loc=mu)
    else:
        shape = 0.55 + 0.70 * fraction
        mu = 0.1 * u
        for q in (1, 2, 4):
            likelihood *= pearson3.pdf(log(q / 2), shape, loc=mu) / q
        aep = pearson3.sf(log(3 / 2), shape, loc=mu)
        design = 2 * np.exp(pearson3.ppf(0.9, shape, loc=mu))
        cdf = pearson3.cdf(log(predictive / 2), shape, loc=mu)
    evidence = float((prior * likelihood).sum())
    ratio = likelihood / evidence
    checks = [(evidence, sqrt(float((prior * (likelihood - evidence) ** 2).sum()) / 1024))]
    values = [shape, aep, design, cdf]
    if joint:
        values.insert(0, mu)
        values.append((mu - (prior * ratio * mu).sum()) * (shape - (prior * ratio * shape).sum()))
    for value in values:
        mean = float((prior * ratio * value).sum())
        variance = float((prior * (ratio * (value - mean)) ** 2).sum())
        checks.append((mean, sqrt(variance / 1024)))
    return checks


@pytest.mark.parametrize("family", ["gev", "lp3"])
@pytest.mark.parametrize("joint", [False, True])
def test_fit_and_independent_posterior(family: str, joint: bool, tmp_path: Path) -> None:
    settings, dest = _settings(family, joint), tmp_path / "fit"
    assert main(["fit", "--ams", str(SOURCE), "--settings", str(settings), "--output", str(dest)]) == 0
    assert (dest / "source-ams.csv").read_bytes() == SOURCE.read_bytes()
    assert (dest / "source-settings.json").read_bytes() == settings.read_bytes()
    report = json.loads((dest / "results.json").read_bytes())
    assert report["provenance"]["method_version"] == "fixed-scale-bounded-shape-posterior/1"
    assert report["settings"]["fixed_log_scale"] == 0
    assert report["settings"]["fixed_location"] == (None if joint else (2 if family == "gev" else 0))
    coordinates = ["gev.location", "gev.shape_xi"] if family == "gev" else ["lp3.mean_loge_flow", "lp3.skew_loge_flow"]
    assert [p["coordinate"] for p in report["parameters"]] == (coordinates if joint else coordinates[-1:])
    rows = report["results"]
    assert all(r["precision_state"] == "not_assessed" for r in rows)
    assert any(r["meaning"] == "log10_quantile_posterior_moment" for r in rows) == (family == "lp3")
    assert not any("diverge" in warning for warning in report["warnings"])
    diag = {d["name"]: d["value"] for d in report["diagnostics"]}
    aep = next(r["value"] for r in rows if r["meaning"] == "expected_annual_exceedance_probability")
    values = {r["meaning"]: r["value"] for r in rows if r["input_non_exceedance_probability"] == 0.9}
    predictive = values["posterior_predictive_quantile"]
    actual = [exp(diag["log_evidence_estimate"]), *(p["mean"] for p in report["parameters"])]
    actual.extend((aep, values["posterior_mean_quantile"], 0.9))
    if joint:
        actual.append(diag[f"covariance_{coordinates[0]}_{coordinates[1]}"])
    for result, (target, se), (coarse, _) in zip(
        actual, _reference(family, joint, 80, predictive), _reference(family, joint, 48, predictive), strict=True
    ):
        assert abs(coarse - target) < 0.01 * se
        assert abs(result - target) < 6 * se


@pytest.mark.parametrize(("family", "shape"), [("gev", -0.2), ("gev", 0.2), ("lp3", -0.8), ("lp3", 0.8)])
@pytest.mark.parametrize("joint", [False, True])
def test_mixed_support_units_and_data_jacobian(family: str, shape: float, joint: bool) -> None:
    settings = json.loads(_settings(family, joint).read_bytes())
    settings.update(source_format="classified_systematic_csv", fixed_log_scale=log(0.5))
    if family == "lp3" and shape < 0:
        settings["prior"]["shape_bounds"] = [-1.25, -0.55]
    model = _shape_model(MIXED, settings)
    assert isinstance(model, ClassifiedFixedScaleShapePosterior)
    mu = 2.0 if family == "gev" else 0.0
    values = (mu, shape) if joint else (shape,)
    if family == "gev":
        law = genextreme(-shape, loc=2, scale=0.5)
        density = float(law.pdf(2))
        left, right = float(law.cdf(2.5)), float(law.sf(1.9))
        interval = float(law.cdf(2.4) - law.cdf(1.6))
    else:
        law = pearson3(shape, scale=0.5)
        density = float(law.pdf(0)) / 2
        left, right = float(law.cdf(log(2.5 / 2))), float(law.sf(log(1.9 / 2)))
        interval = float(law.cdf(log(2.4 / 2)) - law.cdf(log(1.6 / 2)))
        translated = replace(model, fixed_location=None if joint else log(0.5), reference_discharge=4)
        shifted = (log(0.5), shape) if joint else values
        assert abs(translated.log_likelihood(shifted) - model.log_likelihood(values)) < 1e-12
    assert abs(model.log_likelihood(values) - log(density**2 * left * right * interval)) < 1e-12
    exterior = 1e-4 if shape > 0 else 1e4
    if family == "gev" and shape > 0:
        exterior = -1.0
    assert model.kernel(values).logpdf(exterior) == -inf
    with pytest.raises(ValueError, match="interior"):
        model.kernel((*values[:-1], model.prior.bounds[1]))
    with pytest.raises(ValueError, match="free location and shape"):
        model.kernel((mu, *values))


@pytest.mark.parametrize("family", ["gev", "lp3"])
@pytest.mark.parametrize("joint", [False, True])
def test_prior_jacobian_and_flow_units(family: str, joint: bool) -> None:
    settings = json.loads(_settings(family, joint).read_bytes())
    model = _shape_model(SOURCE.read_bytes(), settings)
    a, b = model.prior.bounds
    mu = 2.1 if family == "gev" else 0.1
    values = (mu, (a + b) / 2) if joint else ((a + b) / 2,)
    log_j = log(0.60 * (b - a) / 4) + (log(0.1) if joint else 0.0)
    radius_sq = 1 + 0.25**2 if joint else 0.0
    for gamma in (1.0, 1.3):
        target = -len(values) / 2 * log(2 * pi * gamma**2) - radius_sq / (2 * gamma**2) - log_j
        assert abs(model.prior.logpdf(values, gamma=gamma) - target) < 1e-12
    settings["discharge_unit"] = "L/s"
    translated, prior_shift = values, 0.0
    if family == "gev":
        settings["fixed_log_scale"] += log(1000)
        if joint:
            settings["prior"]["means"][0] *= 1000
            settings["prior"]["lower_factor"][0][0] *= 1000
            translated, prior_shift = (mu * 1000, values[-1]), log(1000)
        else:
            settings["fixed_location"] *= 1000
    else:
        settings["reference_discharge"] *= 1000
    converted = _shape_model(b"Year,AMS\n2000,1000\n2001,2000\n2002,4000\n", settings)
    assert abs(converted.prior.logpdf(translated) - model.prior.logpdf(values) + prior_shift) < 1e-12
    assert abs(converted.log_likelihood(translated) - model.log_likelihood(values) + 3 * log(1000)) < 1e-12


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_empty_shape_support_and_truncated_support(family: str) -> None:
    settings = json.loads(_settings(family, False).read_bytes())
    if family == "gev":
        settings["prior"]["shape_bounds"] = [0.55, 1.25]
    settings["fixed_log_scale"] = log(0.1)
    with pytest.raises(ValueError, match="no shape"):
        _shape_model(SOURCE.read_bytes(), settings)
    settings["fixed_log_scale"] = log(0.9 if family == "gev" else 0.3)
    model = _shape_model(SOURCE.read_bytes(), settings)
    assert model.log_likelihood((0.6,)) > -inf
    assert model.log_likelihood((1.2,)) == -inf


@pytest.mark.parametrize("family", ["gev", "lp3"])
@pytest.mark.parametrize("lower_endpoint", [False, True])
def test_shape_only_support_checks_censored_observations(family: str, lower_endpoint: bool) -> None:
    settings = json.loads(_settings(family, False).read_bytes())
    settings.update(source_format="classified_systematic_csv", fixed_log_scale=log(0.1))
    settings["prior"]["shape_bounds"] = [0.55, 0.85] if lower_endpoint else [-0.85, -0.55]
    row = b"2000,left_censored,,,1" if lower_endpoint else b"2000,right_censored,,4,"
    with pytest.raises(ValueError, match="no shape"):
        _shape_model(b"Year,Kind,Value,Lower,Upper\n" + row + b"\n", settings)


def test_shape_only_refuses_unresolved_sampled_tails() -> None:
    settings = json.loads(_settings("lp3", False).read_bytes())
    settings["outputs"]["discharges"] = [0.001]
    with pytest.raises(ValueError, match="both sampled tails"):
        calculate_from_bytes(SOURCE.read_bytes(), json.dumps(settings).encode())


@pytest.mark.parametrize("family", ["gev", "lp3"])
@pytest.mark.parametrize("joint", [False, True])
def test_refuse_implicit_inputs_and_check_plot(family: str, joint: bool, tmp_path: Path) -> None:
    settings = json.loads(_settings(family, joint).read_bytes())
    other = json.loads(_settings(family, not joint).read_bytes())
    source = SOURCE.read_bytes()
    for fields, reason in (
        ({"fixed_log_scale": None}, "finite number"),
        ({"fixed_log_scale": True}, "finite number"),
        ({"fixed_location": False}, "finite number"),
        ({"reference_discharge": 1 if family == "gev" else None}, "reference"),
        ({"prior": other["prior"]}, "coordinates"),
        ({"schema_version": "ffa-bounded-shape-bayesian/1"}, "keys must match"),
        ({"fixed_shape": 0.1}, "keys must match"),
        ({"prior": settings["prior"] | {"shape_bounds": [-1, 0.3]}}, "bounds|nonsingular"),
        ({"precision": {"mode": "audit"}}, "not_assessed"),
        ({"proposal": {"law": "scaled_prior_innovations", "gamma": 0.7}}, "second-weight-moment"),
    ):
        with pytest.raises(ValueError, match=reason):
            calculate_from_bytes(source, json.dumps(settings | fields).encode())
    args = ["fit", "--ams", str(SOURCE), "--settings", str(_settings(family, joint)), "--output"]
    plain, plot = tmp_path / "plain", tmp_path / "plot"
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plot), "--frequency-report"]) == 0
    for file in plain.iterdir():
        assert file.read_bytes() == (plot / file.name).read_bytes()
    svg = (plot / "frequency.svg").read_text(encoding="utf-8")
    assert ("bounded shape" if family == "gev" else "bounded skew") in svg
    assert "fixed " in svg
    if family == "lp3":
        assert "r=2.0 m3/s" in svg
