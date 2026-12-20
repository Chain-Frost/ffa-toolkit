"""Independent finite-difference and ratio checks of installed numerical MCSE fields."""

import csv
import json
from math import exp, isclose, log
from pathlib import Path
from random import Random
from typing import cast

import numpy as np
import pytest
from numpy.typing import NDArray
from scipy.special import ndtr, softmax
from scipy.stats import multivariate_normal

from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.reporting import render_report_files

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
Data = dict[str, object]
Vector = NDArray[np.float64]


def _inputs(case: str) -> tuple[Path, Data]:
    if case == "censored":
        example = EXAMPLES / "bayesian-censored-mcse-settings.json"
        return EXAMPLES / "bayesian-censored-ams.csv", cast(Data, json.loads(example.read_bytes()))
    config = cast(Data, json.loads((EXAMPLES / "bayesian-fixed-settings.json").read_bytes()))
    config["precision"] = {"mode": "approximate_mcse"}
    config["outputs"] = {
        "non_exceedance_probabilities": [0.1, 0.999],
        "discharges": [141.88044288239794],
        "interval_mass": 0.9,
    }
    return EXAMPLES / f"bayesian-{case}-ams.csv", config


def _independent_particles(case: str, settings: Data) -> tuple[Vector, Vector, Vector]:
    """Reconstruct from reported Normal proposal and analytic example likelihoods."""
    center = np.array(json.loads(str(settings["proposal_means"])), dtype=float)
    covariance = np.array(json.loads(str(settings["proposal_covariance"])), dtype=float)
    n, seed = (1800, 51) if case == "fixed" else (4000, 51)
    rng = Random(seed)  # noqa: S311 - exact replay of statistical inputs
    normal = np.array([[rng.gauss(0, 1) for _ in center] for _ in range(n)])
    draws = center + normal @ np.linalg.cholesky(covariance).T
    mu = draws[:, 0]
    if case == "fixed":
        sigma = np.ones(n)
        # Completing the square gives posterior N(1.5, 1/4).
        target = -2 * (mu - 1.5) ** 2
    else:
        eta = draws[:, 1]
        sigma = np.exp(eta)
        target = -0.5 * ((mu / 0.4) ** 2 + (eta / 0.12) ** 2)
        target += -2 * eta - 0.5 * (((mu + 0.4) / sigma) ** 2 + ((mu - 0.5) / sigma) ** 2)
        target += np.log(ndtr((-0.2 - mu) / sigma) * ndtr((mu - 0.1) / sigma))
    proposal = multivariate_normal.logpdf(draws, mean=center, cov=covariance)
    return mu, sigma, softmax(target - proposal)


def _verify_errors(case: str, doc: Data) -> None:
    mu, sigma, w = _independent_particles(case, cast(Data, doc["settings"]))

    def sf(q: float) -> Vector:
        return ndtr((mu - log(q)) / sigma)

    rows = cast(list[Data], doc["results"])
    selected = [row for row in rows if row["precision_state"] == "approximate_mcse"]
    assert len(selected) == (3 if case == "fixed" else 8)
    for row in selected:
        inverse = row["meaning"] == "posterior_predictive_quantile"
        assert inverse or row["meaning"] == "expected_annual_exceedance_probability"
        q = float(str(row["value"] if inverse else row["input_discharge"]))
        h = sf(q)
        mean = float(w @ h)
        expected = 1 - float(str(row["input_probability"])) if inverse else float(str(row["value"]))
        assert isclose(mean, expected, rel_tol=1e-10)
        # Delta method via the empirical covariance of the raw numerator and denominator.
        n = len(h)
        cov = np.cov(np.stack([n * w * h, n * w]), ddof=0)
        grad = np.array([1.0, -mean])
        se = float(np.sqrt(grad @ cov @ grad / n))
        if inverse:
            step = q * 1e-5
            slope = float(w @ (sf(q - step) - sf(q + step))) / (2 * step)
            se /= slope
        assert isclose(float(str(row["approximate_mcse"])), se, rel_tol=2e-8)
    assert all(row["precision_state"] == "not_assessed" for row in rows if "approximate_mcse" not in row)


@pytest.mark.parametrize("case", ["fixed", "censored"])
def test_mcse_cli_independent_replay(case: str, tmp_path: Path) -> None:
    ams, config = _inputs(case)
    settings = tmp_path / "fit.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    out = tmp_path / "fit"
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output", str(out)]
    if case == "fixed":
        args.append("--frequency-report")
    assert main(args) == 0
    doc = cast(Data, json.loads((out / "results.json").read_bytes()))
    _verify_errors(case, doc)
    rows = cast(list[Data], doc["results"])
    assert "precision_audit" not in doc
    assert (out / "source-settings.json").read_bytes() == settings.read_bytes()
    text = (out / "report.txt").read_text(encoding="utf-8")
    with (out / "results.csv").open(encoding="utf-8", newline="") as stream:
        for row, line in zip(rows, csv.DictReader(stream), strict=True):
            assert line["approximate_mcse"] == str(row.get("approximate_mcse", ""))
            if "approximate_mcse" in row:
                assert f"approximate numerical MCSE={row['approximate_mcse']} {row['unit']}" in text

    config["precision"] = {"mode": "not_assessed"}
    plain, metadata = calculate_from_bytes(ams.read_bytes(), json.dumps(config).encode())
    files = render_report_files(plain, settings=metadata)
    assert "approximate_mcse" not in files["results.csv"]
    plain_doc = cast(Data, json.loads(files["results.json"]))
    assert doc["parameters"] == plain_doc["parameters"]
    assert doc["diagnostics"] == plain_doc["diagnostics"]
    for row in rows:
        row.pop("approximate_mcse", None)
        row["precision_state"] = "not_assessed"
    assert rows == plain_doc["results"]


@pytest.mark.parametrize("failure", ["narrow", "saturated", "extra"])
def test_mcse_refusal_has_no_partial_report(tmp_path: Path, failure: str, capsys: pytest.CaptureFixture[str]) -> None:
    ams, config = _inputs("fixed")
    if failure == "narrow":
        cast(Data, config["proposal"])["gamma"] = 0.6
        message = "second moment"
    elif failure == "saturated":
        cast(Data, config["outputs"])["discharges"] = [exp(-20)]
        message = "saturated mixture probability"
    else:
        cast(Data, config["precision"])["audit_seeds"] = [52]
        message = "precision"
    settings = tmp_path / "fit.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    out = tmp_path / "fit"
    with pytest.raises(SystemExit) as error:
        main(["fit", "--ams", str(ams), "--settings", str(settings), "--output", str(out)])
    assert error.value.code == 2
    assert message in capsys.readouterr().err
    assert not out.exists()


def test_saturated_individual_survival_preserves_resolved_complement() -> None:
    ams, config = _inputs("fixed")
    q = exp(-5)
    config["outputs"] = {"non_exceedance_probabilities": [], "discharges": [q], "interval_mass": 0.9}
    result, settings = calculate_from_bytes(ams.read_bytes(), json.dumps(config).encode())
    mu, _, w = _independent_particles("fixed", settings)
    assert np.any(ndtr(mu + 5) == 1)
    lower = ndtr(-5 - mu)
    error = float(np.sqrt(np.sum((w * (lower - w @ lower)) ** 2)))
    (point,) = [point for point in result.values if point.approximate_mcse is not None]
    assert 0.99 < point.value < 1
    assert point.approximate_mcse is not None
    assert isclose(point.approximate_mcse, error, rel_tol=1e-9)
