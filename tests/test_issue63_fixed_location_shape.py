"""Independent shape-and-scale posterior checks with a declared fixed location."""

import json
from dataclasses import replace
from hashlib import sha256
from math import exp, inf, log, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.special import expit, roots_hermitenorm
from scipy.stats import genextreme, pearson3

from ffa_methods.bayesian_systematic_workflow import (
    _shape_model,  # pyright: ignore[reportPrivateUsage]  # exercise actual binder
)
from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.shape_posterior import ClassifiedFixedLocationShapePosterior

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "ordinary-ams.csv"
MIXED = (
    b"Year,Kind,Value,Lower,Upper\n2000,exact,2,,\n2001,exact,2,,\n2002,left_censored,,,2.5\n"
    b"2003,right_censored,,1.9,\n2004,interval_censored,,1.6,2.4\n2005,missing,,,\n2006,excluded,0,,\n"
)


def _settings(family: str) -> Path:
    return EXAMPLES / f"bayesian-fixed-location-shape-{family}.json"


def _reference(family: str, order: int, design: float) -> list[tuple[float, float]]:
    """Integrate over bivariate innovations independently of the fitted model objects."""
    nodes, weights = roots_hermitenorm(order)
    u, v = np.meshgrid(nodes, nodes)
    eta = 0.10 * u
    scale = np.exp(eta)
    fraction = expit(-0.15 * u + 0.60 * v)
    likelihood = np.ones_like(eta)
    if family == "gev":
        shape = -0.25 + 0.60 * fraction
        for q in (1, 2, 4):
            likelihood *= genextreme.pdf(q, -shape, loc=2, scale=scale)
        aep = genextreme.sf(3, -shape, loc=2, scale=scale)
        cdf = genextreme.cdf(design, -shape, loc=2, scale=scale)
    else:
        shape = 0.55 + 0.70 * fraction
        for q in (1, 2, 4):
            likelihood *= pearson3.pdf(log(q / 2), shape, scale=scale) / q
        aep = pearson3.sf(log(3 / 2), shape, scale=scale)
        cdf = pearson3.cdf(log(design / 2), shape, scale=scale)
    prior = np.outer(weights, weights) / (2 * pi)
    ratio = likelihood / (prior * likelihood).sum()
    checks: list[tuple[float, float]] = []
    for value in (eta, shape, aep, cdf):
        mean = float((prior * ratio * value).sum())
        variance = float((prior * (ratio * (value - mean)) ** 2).sum())
        checks.append((mean, sqrt(variance / 1024)))
    return checks


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_classified_shape_fit_and_replay(family: str, tmp_path: Path) -> None:
    dest, replay = tmp_path / "first", tmp_path / "replay"
    assert main(["fit", "--ams", str(SOURCE), "--settings", str(_settings(family)), "--output", str(dest)]) == 0
    raw, settings = dest / "source-ams.csv", dest / "source-settings.json"
    assert raw.read_bytes() == SOURCE.read_bytes()
    assert settings.read_bytes() == _settings(family).read_bytes()
    assert main(["fit", "--ams", str(raw), "--settings", str(settings), "--output", str(replay)]) == 0
    for path in dest.iterdir():
        assert path.read_bytes() == (replay / path.name).read_bytes()
    report = json.loads((dest / "results.json").read_bytes())
    assert report["provenance"]["input_sha256"] == sha256(raw.read_bytes()).hexdigest()
    assert report["provenance"]["settings_sha256"] == sha256(settings.read_bytes()).hexdigest()
    assert report["provenance"]["method_version"] == "fixed-location-bounded-shape-posterior/1"
    assert report["settings"]["fixed_location"] == (2 if family == "gev" else 0)
    coordinates = [p["coordinate"] for p in report["parameters"]]
    assert coordinates == (
        ["gev.log_scale", "gev.shape_xi"] if family == "gev" else ["lp3.loge_sd_loge_flow", "lp3.skew_loge_flow"]
    )
    rows = report["results"]
    assert all(r["precision_state"] == "not_assessed" for r in rows)
    means = [r["input_non_exceedance_probability"] for r in rows if r["meaning"] == "posterior_mean_quantile"]
    assert means == ([0.2, 0.9] if family == "gev" else [0.2])
    assert any(r["meaning"] == "log10_quantile_posterior_moment" for r in rows) == (family == "lp3")
    aep = next(r["value"] for r in rows if r["meaning"] == "expected_annual_exceedance_probability")
    predictive = next(
        r["value"]
        for r in rows
        if r["meaning"] == "posterior_predictive_quantile" and r["input_non_exceedance_probability"] == 0.9
    )
    observed = [p["mean"] for p in report["parameters"]] + [aep, 0.9]
    for actual, (mean, se), (coarse, _) in zip(
        observed, _reference(family, 80, predictive), _reference(family, 48, predictive), strict=True
    ):
        assert abs(coarse - mean) < 0.01 * se
        assert abs(actual - mean) < 6 * se


@pytest.mark.parametrize(("family", "shape"), [("gev", -0.2), ("gev", 0.2), ("lp3", -0.8), ("lp3", 0.8)])
def test_mixed_likelihood_support_and_coordinates(family: str, shape: float) -> None:
    settings = json.loads(_settings(family).read_bytes())
    settings["source_format"] = "classified_systematic_csv"
    if family == "lp3" and shape < 0:
        settings["prior"]["shape_bounds"] = [-1.25, -0.55]
    model = _shape_model(MIXED, settings)
    assert isinstance(model, ClassifiedFixedLocationShapePosterior)
    eta = log(0.5)
    values = (eta, shape)
    if family == "gev":
        law = genextreme(-shape, loc=2, scale=exp(eta))
        density = float(law.pdf(2))
        left, right = float(law.cdf(2.5)), float(law.sf(1.9))
        interval = float(law.cdf(2.4) - law.cdf(1.6))
    else:
        log_law = pearson3(shape, scale=exp(eta))
        density = float(log_law.pdf(0)) / 2
        left, right = float(log_law.cdf(log(2.5 / 2))), float(log_law.sf(log(1.9 / 2)))
        interval = float(log_law.cdf(log(2.4 / 2)) - log_law.cdf(log(1.6 / 2)))
        translated = replace(model, fixed_location=log(0.5), reference_discharge=4)
        assert abs(translated.log_likelihood(values) - model.log_likelihood(values)) < 1e-12
    assert abs(model.log_likelihood(values) - log(density**2 * left * right * interval)) < 1e-12
    exterior = 1e-4 if shape > 0 else 1e4
    assert model.kernel((log(0.1), shape)).logpdf(exterior) == -inf
    assert model.prior.logpdf((eta, model.prior.bounds[0])) == -inf
    with pytest.raises(ValueError, match="exactly log-scale and shape"):
        model.kernel((model.fixed_location, *values))
    with pytest.raises(ValueError, match="interior"):
        model.kernel((eta, model.prior.bounds[1]))
    with pytest.raises(ValueError, match="finite"):
        replace(model, fixed_location=inf)


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_refuse_assumed_other_prior_and_check_plot(family: str, tmp_path: Path) -> None:
    settings = json.loads(_settings(family).read_bytes())
    source = SOURCE.read_bytes()
    full = json.loads((EXAMPLES / f"bayesian-{family}-plot.json").read_bytes())
    for fields, reason in (
        ({"fixed_location": None}, "finite number"),
        ({"fixed_location": True}, "finite number"),
        ({"fixed_location": "0"}, "finite number"),
        ({"reference_discharge": 1 if family == "gev" else None}, "reference"),
        ({"prior": full["prior"]}, "coordinates"),
        ({"schema_version": full["schema_version"]}, "keys must match"),
        ({"fixed_shape": 0.1}, "keys must match"),
        ({"precision": {"mode": "audit"}}, "not_assessed"),
        ({"proposal": {"law": "scaled_prior_innovations", "gamma": 0.7}}, "second-weight-moment"),
    ):
        with pytest.raises(ValueError, match=reason):
            calculate_from_bytes(source, json.dumps(settings | fields).encode())
    with pytest.raises(ValueError, match="coordinates"):
        calculate_from_bytes(source, json.dumps(full | {"prior": settings["prior"]}).encode())
    args = ["fit", "--ams", str(SOURCE), "--settings", str(_settings(family)), "--output"]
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


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_flow_units_and_physical_shape_jacobian(family: str) -> None:
    settings = json.loads(_settings(family).read_bytes())
    original = _shape_model(SOURCE.read_bytes(), settings)
    # Independent bivariate density at innovations (1, 0.25) maps z to zero.
    a, b = original.prior.bounds
    values = (0.10, (a + b) / 2)
    log_j = log(0.10 * 0.60 * (b - a) / 4)
    for gamma in (1.0, 1.3):
        target = -log(2 * pi * gamma**2) - (1 + 0.25**2) / (2 * gamma**2) - log_j
        assert abs(original.prior.logpdf(values, gamma=gamma) - target) < 1e-12
    settings["discharge_unit"] = "L/s"
    if family == "gev":
        settings["fixed_location"] *= 1000
        settings["prior"]["means"][0] += log(1000)
    else:
        settings["reference_discharge"] *= 1000
    converted = _shape_model(b"Year,AMS\n2000,1000\n2001,2000\n2002,4000\n", settings)
    translated = (values[0] + log(1000), values[1]) if family == "gev" else values
    assert abs(converted.prior.logpdf(translated) - original.prior.logpdf(values)) < 1e-12
    assert abs(converted.log_likelihood(translated) - original.log_likelihood(values) + 3 * log(1000)) < 1e-12
