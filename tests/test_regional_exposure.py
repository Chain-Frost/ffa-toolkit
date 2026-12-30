"""Independent prior quadrature and source/likelihood custody for regional exposure."""

import json
from dataclasses import replace
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.special import ndtr, roots_hermitenorm

from ffa_methods.bayesian_rating_workflow import (
    _exposure_rating_model,  # pyright: ignore[reportPrivateUsage]  # test the actual CLI binding
)
from ffa_methods.bayesian_settings import parse_regional_prior
from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.exposure_inputs import parse_exposure_source
from ffa_methods.exposure_posterior import ClassifiedExposureLognormalPosterior
from ffa_methods.lognormal_posterior import LOG_SD_COORDINATE, MEAN_COORDINATE
from ffa_methods.marked_history import parse_marked_source
from ffa_methods.rating_posterior import SharedRatingExposureLognormalPosterior

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "classified-exposure.json"


def _settings(scale: str) -> Path:
    return EXAMPLES / f"classified-exposure-regional-{scale}-settings.json"


def _reference(scale: str, order: int) -> list[tuple[float, float]]:
    """Integrate over independent innovations for the prior, also the proposal."""
    u, weights = roots_hermitenorm(order)
    if scale == "estimated":
        u, v = np.meshgrid(u, u)
        weights = np.outer(weights, weights)
        eta = 0.12 * (0.5 * u + sqrt(0.75) * v)
    else:
        eta = np.zeros_like(u)
    mu = 0.4 * u
    sigma = np.exp(eta)
    # Four annual peaks, one dated historical peak, three historical and two grouped non-events.
    likelihood = ndtr(-mu / sigma) ** 5
    for q in (13, 8, 6, 3, 15):
        likelihood *= np.exp(-0.5 * ((log(q / 10) - mu) / sigma) ** 2) / (q * sigma)
    prior = weights / weights.sum()
    ratio = likelihood / (prior * likelihood).sum()
    columns = [mu, eta] if scale == "estimated" else [mu]
    pairs: list[tuple[float, float]] = []
    for column in (*columns, ndtr(mu / sigma), 10 * np.exp(mu)):
        mean = float((prior * ratio * column).sum())
        variance = float((prior * (ratio * (column - mean)) ** 2).sum())
        pairs.append((mean, sqrt(variance / (2400 if scale == "estimated" else 1600))))
    return pairs


@pytest.mark.parametrize("scale", ["fixed", "estimated"])
def test_regional_exposure_reference_and_replay(scale: str, tmp_path: Path) -> None:
    dest, replay = tmp_path / "first", tmp_path / "replay"
    assert main(["fit", "--ams", str(SOURCE), "--settings", str(_settings(scale)), "--output", str(dest)]) == 0
    raw, settings = dest / "source-exposure.json", dest / "source-settings.json"
    assert raw.read_bytes() == SOURCE.read_bytes()
    assert settings.read_bytes() == _settings(scale).read_bytes()
    assert (
        main(["fit", "--ams", str(raw), "--settings", str(settings), "--output", str(replay), "--frequency-report"])
        == 0
    )
    assert "supplied regional prior" in (replay / "frequency.svg").read_text(encoding="utf-8")
    for path in dest.iterdir():
        assert path.read_bytes() == (replay / path.name).read_bytes()

    report = json.loads((dest / "results.json").read_bytes())
    saved = report["settings"]
    prior = json.loads(settings.read_bytes())["prior"]
    assert saved["prior_mode"] == "regional"
    assert json.loads(saved["regional_prior_source"]) == prior
    assert json.loads(saved["prior_means"]) == [0.0] * len(prior["means"])
    assert json.loads(saved["prior_covariance"]) == prior["covariance"]
    assert saved["source_sha256"] == sha256(raw.read_bytes()).hexdigest()
    assert report["provenance"]["settings_sha256"] == sha256(settings.read_bytes()).hexdigest()
    assert saved["single_threshold_plot_admitted"] is True
    assert saved["declared_year_count"] == saved["informative_year_count"] == 10
    ledger = json.loads(saved["likelihood_ledger_at_posterior_mean_coordinate"])
    assert [entry["source_id"] for entry in ledger] == [
        "gauged-2000",
        "gauged-2001",
        "gauged-2002",
        "gauged-2003",
        "historical-count",
        "historical-period",
    ]
    rows = report["results"]
    assert all(row["precision_state"] == "not_assessed" for row in rows)
    aep = next(row["value"] for row in rows if row["meaning"] == "expected_annual_exceedance_probability")
    means = {
        row["input_non_exceedance_probability"]: row["value"]
        for row in rows
        if row["meaning"] == "posterior_mean_quantile"
    }
    assert set(means) == ({0.5} if scale == "estimated" else {0.5, 0.9})
    observed = [p["mean"] for p in report["parameters"]] + [aep, means[0.5]]
    for actual, (mean, se), (coarse, _) in zip(observed, _reference(scale, 80), _reference(scale, 48), strict=True):
        assert abs(mean - coarse) < 1e-6
        assert abs(actual - mean) < 6 * se


def test_regional_mixed_censor_counts_units_and_rating_refusal() -> None:
    raw = (EXAMPLES / "classified-exposure-shared-rating.json").read_bytes()
    source = parse_exposure_source(raw, sha256(raw).hexdigest())
    original = json.loads((EXAMPLES / "classified-exposure-shared-rating-estimated-settings.json").read_bytes())
    rated = _exposure_rating_model(source, original)
    assert isinstance(rated, SharedRatingExposureLognormalPosterior)
    prior = json.loads(_settings("estimated").read_bytes())["prior"]
    with pytest.raises(ValueError, match="prior"):
        _exposure_rating_model(source, {**original, "prior": prior})

    def bind(data: bytes, factor: int, unit: str) -> ClassifiedExposureLognormalPosterior:
        evidence = parse_exposure_source(data, sha256(data).hexdigest()).evidence
        regional = parse_regional_prior({**prior, "reference_discharge": 2 * factor, "discharge_unit": unit})
        return ClassifiedExposureLognormalPosterior(
            evidence=evidence,
            reference_discharge=factor,
            fixed_log_sd=None,
            regional_evidence=regional,
            prior=regional.lognormal_prior(
                reference_discharge=factor, discharge_unit=unit, coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE)
            ),
        )

    model = bind(raw, 1, "m3/s")
    with pytest.raises(ValueError, match="regional exposure priors"):
        replace(rated, exposure_model=model)
    with pytest.raises(ValueError, match="effective joint prior"):
        replace(model, prior=replace(model.prior, means=(0.3, 0.2)))

    marked = json.loads((EXAMPLES / "marked-history-estimated-settings.json").read_bytes())
    undated = parse_marked_source(
        (EXAMPLES / "marked-history.json").read_bytes(), marked["source_sha256"], marked["reporting"]
    )
    with pytest.raises(ValueError, match="undated historical peaks"):
        replace(model, evidence=undated.evidence)

    scaled = json.loads(raw)
    scaled["discharge_unit"] = "L/s"
    history = scaled["historical_periods"][0]
    for row, key in (
        (scaled["annual"][0], "value"),
        (scaled["annual"][1], "lower"),
        (scaled["groups"][0], "threshold"),
        (history, "threshold"),
        (history["known_exceedances"][0], "value"),
    ):
        row[key] += "e3"
    converted = bind(json.dumps(scaled).encode(), 1000, "L/s")
    point = (-0.08, 0.12)
    assert converted.prior.logpdf(point) == model.prior.logpdf(point)
    # Only two exact densities change under a unit change. Censor and counted factors are invariant.
    assert abs(converted.log_likelihood(point) - model.log_likelihood(point) + 2 * log(1000)) < 1e-11


@pytest.mark.parametrize(
    ("field", "value", "error"),
    [
        ("training_gauges", ["local-001"], "overlapping"),
        ("training_gauges", ["site", "site"], "unique"),
        ("site_in_regional_estimate", True, "absence"),
        ("overlap_policy", "unknown", "disjoint"),
        ("training_source", "", "nonempty"),
        ("discharge_unit", "L/s", "identical discharge units"),
        ("coordinates", [LOG_SD_COORDINATE, MEAN_COORDINATE], "ordered"),
        ("mode", "supplied", "regional mode"),
    ],
)
def test_reject_incompatible_regional_evidence(field: str, value: object, error: str) -> None:
    config = json.loads(_settings("estimated").read_bytes())
    config["prior"][field] = value
    with pytest.raises(ValueError, match=error):
        calculate_from_bytes(SOURCE.read_bytes(), json.dumps(config).encode())


def test_refuse_unspecified_combinations_and_stale_sources(tmp_path: Path) -> None:
    settings = _settings("estimated")
    raw = SOURCE.read_bytes()
    with pytest.raises(ValueError, match="SHA-256"):
        calculate_from_bytes(raw + b" ", settings.read_bytes())
    base = json.loads(settings.read_bytes())
    changes: list[tuple[dict[str, object], str]] = [
        ({"fixed_log_sd": 0}, "location-only"),
        ({"precision": {"mode": "fixed_budget"}}, "precision"),
        ({"rating": {}}, "unknown=.*rating"),
        ({"schema_version": "ffa-classified-exposure-lognormal/1"}, "prior keys"),
    ]
    for change, message in changes:
        with pytest.raises(ValueError, match=message):
            calculate_from_bytes(raw, json.dumps({**base, **change}).encode())
    unmarked = tmp_path / "no-plot-source.json"
    unmarked.write_text(json.dumps(json.loads(raw) | {"plotting": None}), encoding="utf-8")
    base["source_sha256"] = sha256(unmarked.read_bytes()).hexdigest()
    settings = tmp_path / "no-plot-settings.json"
    settings.write_text(json.dumps(base), encoding="utf-8")
    refused = tmp_path / "plot"
    with pytest.raises(SystemExit) as exc:
        main(
            ["fit", "--ams", str(unmarked), "--settings", str(settings), "--output", str(refused), "--frequency-report"]
        )
    assert exc.value.code == 2
    assert not refused.exists()


@pytest.mark.parametrize("scale", ["fixed", "estimated"])
def test_marked_regional_translation_and_independence(scale: str, tmp_path: Path) -> None:
    """A prior at twice the local reference must recover the independently checked marked fit."""
    source = EXAMPLES / "marked-history.json"
    name = "marked-history-settings.json" if scale == "fixed" else "marked-history-estimated-settings.json"
    original = json.loads((EXAMPLES / name).read_bytes())
    prior = json.loads(_settings(scale).read_bytes())["prior"]
    prior["covariance"] = original["prior"]["covariance"]
    assert prior["means"][0] == -log(2)
    config = {**original, "prior": prior, "independent_regional_training": True}
    settings = tmp_path / "regional.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    fits: list[dict[str, object]] = []
    for path, output in ((EXAMPLES / name, "supplied"), (settings, "regional")):
        dest = tmp_path / output
        assert main(["fit", "--ams", str(source), "--settings", str(path), "--output", str(dest)]) == 0
        fit = json.loads((dest / "results.json").read_bytes())
        fits.append(fit)
        assert (dest / "source-settings.json").read_bytes() == path.read_bytes()
        if output == "regional":
            assert "marked-history-regional" in fit["provenance"]["method_version"]
            saved = fit["settings"]
            assert saved["independent_regional_training"] is True
            assert json.loads(saved["regional_prior_source"]) == prior
            assert json.loads(saved["prior_means"]) == original["prior"]["means"]
    for field in ("parameters", "results"):
        assert fits[0][field] == fits[1][field]

    for invalid in (
        {**original, "prior": prior},
        {**config, "independent_regional_training": 1},
        {**config, "prior": {**prior, "training_gauges": [prior["analysed_gauge"]]}},
        {**config, "prior": original["prior"]},
    ):
        with pytest.raises(ValueError, match=r"prior|independent_regional_training|overlapping"):
            calculate_from_bytes(source.read_bytes(), json.dumps(invalid).encode())
