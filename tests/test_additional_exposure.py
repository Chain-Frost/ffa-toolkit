"""Independent Gumbel and fixed-GP references with classified annual exposure."""

import json
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.special import roots_hermitenorm
from scipy.stats import genpareto, gumbel_r

from ffa_methods.bayesian_systematic_workflow import (
    _additional_inputs,  # pyright: ignore[reportPrivateUsage]  # exercise the CLI's prepared model
)
from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import calculate_from_bytes

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "classified-exposure.json"


def _settings(family: str) -> Path:
    return EXAMPLES / f"classified-exposure-{family}-settings.json"


def _reference(family: str, order: int, predictive: float) -> list[tuple[float, float]]:
    """Integrate the declared prior on independent Normal coordinates."""
    u, weights = roots_hermitenorm(order)
    if family == "gumbel":
        u, v = np.meshgrid(u, u)
        weights = np.outer(weights, weights)
        mu = 5 + u
        eta = log(3) + 0.04 * u + sqrt(0.04 - 0.04**2) * v
        scale = np.exp(eta)
        likelihood = np.exp(-5 * np.exp((mu - 10) / scale))
        for q in (13, 8, 6, 3, 15):
            t = np.exp((mu - q) / scale)
            likelihood *= t * np.exp(-t) / scale
        aep = -np.expm1(-np.exp((mu - 10) / scale))
        design = mu - scale * log(-log(0.99))
        predictive_tail = -np.expm1(-np.exp((mu - predictive) / scale))
        columns = [mu, eta, aep, design, predictive_tail]
    else:
        eta = log(7) + 0.2 * u
        scale = np.exp(eta)
        aep = (1 + 0.2 * (10 - 1) / scale) ** -5
        likelihood = (1 - aep) ** 5
        for q in (13, 8, 6, 3, 15):
            likelihood *= (1 + 0.2 * (q - 1) / scale) ** -6 / scale
        design = 1 + scale * (0.01**-0.2 - 1) / 0.2
        predictive_tail = (1 + 0.2 * (predictive - 1) / scale) ** -5
        columns = [eta, aep, design, predictive_tail]
    prior = weights / weights.sum()
    ratio = likelihood / (prior * likelihood).sum()
    expected: list[tuple[float, float]] = []
    for column in columns:
        mean = float((prior * ratio * column).sum())
        variance = float((prior * (ratio * (column - mean)) ** 2).sum())
        expected.append((mean, sqrt(variance / 1600)))
    return expected


@pytest.mark.parametrize("family", ["gumbel", "gp"])
def test_exposure_prior_quadrature_and_replay(family: str, tmp_path: Path) -> None:
    target, replay = tmp_path / "fit", tmp_path / "replay"
    settings = _settings(family)
    assert main(["fit", "--ams", str(SOURCE), "--settings", str(settings), "--output", str(target)]) == 0
    original, config = target / "source-exposure.json", target / "source-settings.json"
    assert original.read_bytes() == SOURCE.read_bytes()
    assert config.read_bytes() == settings.read_bytes()
    assert main(["fit", "--ams", str(original), "--settings", str(config), "--output", str(replay)]) == 0
    assert {p.name: p.read_bytes() for p in replay.iterdir()} == {p.name: p.read_bytes() for p in target.iterdir()}
    report = json.loads((target / "results.json").read_bytes())
    saved = report["settings"]
    assert saved["source_sha256"] == report["provenance"]["input_sha256"] == sha256(SOURCE.read_bytes()).hexdigest()
    assert report["provenance"]["settings_sha256"] == sha256(settings.read_bytes()).hexdigest()
    assert saved["declared_year_count"] == saved["informative_year_count"] == 10
    rows = report["results"]
    assert all(row["precision_state"] == "not_assessed" for row in rows)
    aeps = {r["input_discharge"]: r["value"] for r in rows if r["meaning"] == "expected_annual_exceedance_probability"}
    if family == "gp":
        assert aeps[1] == 1.0
    quantiles = {r["meaning"]: r["value"] for r in rows if r["input_non_exceedance_probability"] == 0.99}
    predictive = quantiles["posterior_predictive_quantile"]
    means = [p["mean"] for p in report["parameters"]]
    assert json.loads(saved["likelihood_ledger_coordinate"]) == means
    entries = json.loads(saved["likelihood_ledger_at_posterior_mean_coordinate"])
    assert [entry["source_id"] for entry in entries] == [
        "gauged-2000",
        "gauged-2001",
        "gauged-2002",
        "gauged-2003",
        "historical-count",
        "historical-period",
    ]
    observed = [*means, aeps[10], quantiles["posterior_mean_quantile"], 0.01]
    for actual, (mean, se), (coarse, _) in zip(
        observed, _reference(family, 80, predictive), _reference(family, 48, predictive), strict=True
    ):
        assert abs(mean - coarse) < 1e-6
        assert abs(actual - mean) < 6 * se


@pytest.mark.parametrize("shape", [None, 0.2, 0.0, -0.2])
def test_mixed_terms_and_count_multiplicities(shape: float | None) -> None:
    # One exact, left, right, interval, missing, excluded, 2+1 counted, 1 dated and 2+1 remaining.
    data = (EXAMPLES / "classified-exposure-gev.json").read_bytes()
    cfg = json.loads(_settings("gumbel" if shape is None else "gp").read_bytes())
    cfg.update(source_sha256=sha256(data).hexdigest(), fixed_shape=shape)
    model, source = _additional_inputs(data, cfg)
    assert source is not None
    assert source.declared_year_count == 13
    assert source.informative_year_count == 11
    values = (5.0, log(7)) if shape is None else (log(7),)
    law = gumbel_r(loc=5, scale=7) if shape is None else genpareto(c=shape, loc=1, scale=7)
    expected = [
        law.logpdf(9),
        law.logcdf(8),
        law.logsf(11),
        log(law.cdf(12) - law.cdf(7)),
        0,
        0,
        log(3) + 2 * law.logcdf(9) + law.logsf(9),
        law.logpdf(14) + log(3) + 2 * law.logcdf(10) + law.logsf(10),
    ]
    actual = source.evidence.evaluate(model.kernel(values))
    for term, reference in zip(actual.terms, expected, strict=True):
        assert abs(term.log_value - reference) < 1e-12
    assert abs(model.log_likelihood(values) - sum(expected)) < 1e-12
    if shape is not None and shape < 0:
        assert model.log_likelihood((0.0,)) == -float("inf")


@pytest.mark.parametrize("failure", ["group", "history", "peak", "all_above"])
def test_gp_fixed_endpoint_across_periods(failure: str) -> None:
    raw = json.loads(SOURCE.read_bytes())
    raw["plotting"] = None
    group = raw["groups"][0]
    history = raw["historical_periods"][0]
    cfg = json.loads(_settings("gp").read_bytes())
    if failure in ("group", "all_above"):
        group.update(threshold="1.00")
    if failure in ("history", "peak", "all_above"):
        history.update(threshold="0.50")
    if failure == "peak":
        history["known_exceedances"][0]["value"] = "1.00"
    if failure == "all_above":
        group.update(count_at_or_below=0, count_above=2)
        history.update(count_at_or_below=0, count_above=3)
    source = json.dumps(raw).encode()
    cfg["source_sha256"] = sha256(source).hexdigest()
    if failure == "all_above":
        model, _ = _additional_inputs(source, cfg)
        # At t <= location all exceedances have probability one. Dated peak density remains.
        law = genpareto(c=0.2, loc=1, scale=7)
        reference = sum(law.logpdf(q) for q in (13, 8, 6, 3, 15))
        assert abs(model.log_likelihood((log(7),)) - reference) < 1e-12
    else:
        with pytest.raises(ValueError, match=r"GP .*fixed location"):
            _additional_inputs(source, cfg)


@pytest.mark.parametrize("family", ["gp", "gumbel"])
def test_refuse_incompatible_inputs(family: str, tmp_path: Path) -> None:
    path = _settings(family)
    raw = SOURCE.read_bytes()
    with pytest.raises(ValueError, match="SHA-256"):
        calculate_from_bytes(raw + b" ", path.read_bytes())
    base = json.loads(path.read_bytes())
    changes: list[tuple[dict[str, object], str]] = [
        ({"rating": {}}, "unknown=.*rating"),
        ({"proposal": {"law": "supplied_prior", "gamma": 2}}, "gamma"),
        ({"estimator": "gp_free_location_annual_maxima_bayesian"}, "estimator"),
        ({"precision": {"mode": "assessed"}}, "not_assessed"),
        ({"reference_discharge": 10}, "raw discharge"),
        ({"fixed_shape": -1}, "xi|Gumbel"),
        ({"fixed_location": None if family == "gp" else 0}, "location"),
    ]
    for change, reason in changes:
        with pytest.raises(ValueError, match=reason):
            calculate_from_bytes(raw, json.dumps({**base, **change}).encode())
    # The numerical model remains valid without a plotting declaration.
    source, config = tmp_path / "exposure.json", tmp_path / "settings.json"
    source.write_bytes(json.dumps({**json.loads(raw), "plotting": None}).encode())
    config.write_bytes(json.dumps({**base, "source_sha256": sha256(source.read_bytes()).hexdigest()}).encode())
    refused = tmp_path / "plot"
    with pytest.raises(SystemExit) as error:
        main(["fit", "--ams", str(source), "--settings", str(config), "--output", str(refused), "--frequency-report"])
    assert error.value.code == 2
    assert not refused.exists()


@pytest.mark.parametrize(
    ("shape", "warning"), [(0.5, "predictive variance diverges"), (1.0, "predictive mean and variance diverge")]
)
def test_gp_predictive_divergence_and_endpoint(shape: float, warning: str) -> None:
    cfg = json.loads(_settings("gp").read_bytes())
    cfg["fixed_shape"] = shape
    cfg["outputs"].update(non_exceedance_probabilities=[], discharges=[1.0])
    result, _ = calculate_from_bytes(SOURCE.read_bytes(), json.dumps(cfg).encode())
    assert any(warning in item for item in result.warnings)
