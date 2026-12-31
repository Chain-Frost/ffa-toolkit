"""Independent marked-period and posterior references for fixed-shape GEV/LP3 and Gumbel."""

import json
from hashlib import sha256
from itertools import permutations
from math import exp, isclose, log, prod, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.special import roots_hermitenorm
from scipy.stats import genextreme, gumbel_r, pearson3

from ffa_toolkit.bayesian_exposure_workflow import family_exposure_model
from ffa_toolkit.bayesian_systematic_workflow import additional_exposure_model
from ffa_toolkit.cli import main
from ffa_toolkit.deterministic_workflow import validate_from_bytes
from ffa_toolkit.exposure_posterior import ClassifiedMarkedGumbelPosterior
from ffa_toolkit.family_posterior import PosteriorFamily
from ffa_toolkit.marked_history import parse_marked_source

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
SOURCE = EXAMPLES / "marked-history.json"
VERSIONS = {
    "gev": "explicit-marked-history-estimated-scale-family-posterior/1",
    "gumbel": "explicit-marked-history-gumbel-posterior/1",
    "lp3": "explicit-marked-history-estimated-scale-family-posterior/1",
}


def _settings(family: str) -> Path:
    return EXAMPLES / f"marked-history-{family}-settings.json"


def _reference(
    family: str, order: int, predictive: float, *, settings: Path
) -> tuple[float, list[tuple[float, float]]]:
    # Integrate the actual prior in independent standard Normal coordinates.
    config = json.loads(settings.read_bytes())
    u, weights = roots_hermitenorm(order)
    u, v = np.meshgrid(u, u)
    prior = np.outer(weights, weights) / (2 * np.pi)
    first, second = config["prior"]["means"]
    variance, covariance = config["prior"]["covariance"][0]
    sigma = sqrt(variance)
    alternate = covariance / sigma
    location = first + sigma * u
    log_scale = second + alternate * u + sqrt(config["prior"]["covariance"][1][1] - alternate**2) * v
    scale = np.exp(log_scale)
    flows = (8, 12, 15, 20, 30)
    shape = config["fixed_shape"]
    reference = config["reference_discharge"]
    if family == "lp3":
        law = pearson3(shape, loc=location, scale=scale)
        densities = [law.pdf(log(q / reference)) / q for q in flows]
        cdf, aep = law.cdf(log(10 / reference)), law.sf(log(10 / reference))
        design = reference * np.exp(law.ppf(0.2))
        predictive_cdf = law.cdf(log(predictive / reference))
    else:
        law = (
            gumbel_r(loc=location, scale=scale) if family == "gumbel" else genextreme(-shape, loc=location, scale=scale)
        )
        densities = [law.pdf(q) for q in flows]
        cdf, aep = law.cdf(10), law.sf(10)
        design = law.ppf(0.2)
        predictive_cdf = law.cdf(predictive)
    # Independently enumerate placements of the two distinct undated values,
    # the count-only mark and the non-event in the four undated years.
    assignments = len(tuple(permutations(range(4))))
    likelihood = (
        assignments * (0.25 * 0.50**2 * 0.25) * np.prod(np.asarray(densities, dtype=np.float64), axis=0) * cdf * aep
    )
    mass = float((prior * likelihood).sum())
    relative = likelihood / mass
    draws = config["sampling"]["draw_count"]
    summaries: list[tuple[float, float]] = []
    for output in (location, log_scale, aep, design, predictive_cdf):
        expected = float((prior * relative * output).sum())
        variance = float((prior * (relative * (output - expected)) ** 2).sum())
        summaries.append((expected, sqrt(variance / draws)))
    return mass, summaries


@pytest.mark.parametrize("family", VERSIONS)
def test_marked_family_posterior_reference_and_report(family: str, tmp_path: Path) -> None:
    settings = _settings(family)
    cli_args = ["fit", "--ams", str(SOURCE), "--settings", str(settings), "--output"]
    fit = tmp_path / "fit"
    assert main([*cli_args, str(fit)]) == 0
    report = json.loads((fit / "results.json").read_bytes())
    config = json.loads(settings.read_bytes())
    saved = report["settings"]
    assert saved["schema_version"] == config["schema_version"]
    assert report["provenance"]["method_version"] == VERSIONS[family]
    assert report["provenance"]["input_sha256"] == sha256(SOURCE.read_bytes()).hexdigest()
    assert report["provenance"]["settings_sha256"] == sha256(settings.read_bytes()).hexdigest()
    assert saved["declared_year_count"] == saved["informative_year_count"] == 7
    assert json.loads(saved["reporting"]) == config["reporting"]
    assert json.loads(saved["marked_periods"]) == json.loads(SOURCE.read_bytes())["periods"]
    assert json.loads(saved["likelihood_ledger_coordinate_names"]) == config["prior"]["coordinates"]
    mu, log_scale = (row["mean"] for row in report["parameters"])
    assert json.loads(saved["likelihood_ledger_coordinate"]) == [mu, log_scale]
    ledger = json.loads(saved["likelihood_ledger_at_posterior_mean_coordinate"])
    assert [row["source_id"] for row in ledger] == ["gage-A", "gage-B", "ledger-1"]
    shape = config["fixed_shape"]
    if family == "lp3":
        law = pearson3(shape, loc=mu, scale=exp(log_scale))
        measured = prod(law.pdf(log(q / 10)) / q for q in (15, 20, 30))
        period = (24 / 64) * measured * law.cdf(0) * law.sf(0)
    else:
        law = (
            gumbel_r(loc=mu, scale=exp(log_scale))
            if family == "gumbel"
            else genextreme(-shape, loc=mu, scale=exp(log_scale))
        )
        measured = prod(law.pdf(q) for q in (15, 20, 30))
        period = (24 / 64) * measured * law.cdf(10) * law.sf(10)
    assert isclose(ledger[-1]["log_value"], log(period), rel_tol=0, abs_tol=2e-12)
    rows = report["results"]
    assert all(row["precision_state"] == "not_assessed" for row in rows)
    (aep,) = (row["value"] for row in rows if row["meaning"] == "expected_annual_exceedance_probability")
    means = {row["input_probability"]: row["value"] for row in rows if row["meaning"] == "posterior_mean_quantile"}
    assert set(means) == ({0.2} if family == "lp3" else {0.2, 0.9})
    (predictive,) = (
        row["value"]
        for row in rows
        if row["meaning"] == "posterior_predictive_quantile" and row["input_probability"] == 0.9
    )
    mass, detailed = _reference(family, 80, predictive, settings=settings)
    coarse_mass, coarse = _reference(family, 48, predictive, settings=settings)
    assert isclose(mass, coarse_mass, rel_tol=1e-7)
    for actual, (mean, se), (check, _) in zip((mu, log_scale, aep, means[0.2], 0.9), detailed, coarse, strict=True):
        assert abs(mean - check) < 1e-6
        assert abs(actual - mean) < 6 * se

    source, config_file = fit / "source-exposure.json", fit / "source-settings.json"
    assert source.read_bytes() == SOURCE.read_bytes()
    assert config_file.read_bytes() == settings.read_bytes()
    replay = tmp_path / "replay"
    assert main(["fit", "--ams", str(source), "--settings", str(config_file), "--output", str(replay)]) == 0
    assert {p.name: p.read_bytes() for p in replay.iterdir()} == {p.name: p.read_bytes() for p in fit.iterdir()}
    refused = tmp_path / "refused"
    with pytest.raises(SystemExit) as error:
        main([*cli_args, str(refused), "--frequency-report"])
    assert error.value.code == 2
    assert not refused.exists()


@pytest.mark.parametrize(("family", "point", "shape"), [("gev", (15, 0), -0.1), ("lp3", (0.4, log(0.15)), -0.6)])
def test_impossible_undated_value_has_zero_likelihood(family: str, point: tuple[float, float], shape: float) -> None:
    settings = json.loads(_settings(family).read_bytes())
    settings["fixed_shape"] = shape
    source = parse_marked_source(SOURCE.read_bytes(), settings["source_sha256"], settings["reporting"])
    model = family_exposure_model(source, settings, PosteriorFamily(family))
    result = model.evaluate(point)
    assert all(term.log_value > -float("inf") for term in result.terms[:-1])
    assert result.terms[-1].log_value == result.log_value == -float("inf")


def test_marked_gumbel_matches_gev_at_zero_shape() -> None:
    gumbel = json.loads(_settings("gumbel").read_bytes())
    gev = json.loads(_settings("gev").read_bytes())
    gev["fixed_shape"] = 0
    source = parse_marked_source(SOURCE.read_bytes(), gev["source_sha256"], gev["reporting"])
    first = additional_exposure_model(source, gumbel, PosteriorFamily.GUMBEL, ClassifiedMarkedGumbelPosterior)
    second = family_exposure_model(source, gev, PosteriorFamily.GEV)
    for coordinates in ((7, log(4)), (12, log(6)), (20, log(9))):
        assert isclose(first.log_likelihood(coordinates), second.log_likelihood(coordinates), rel_tol=0, abs_tol=1e-12)


@pytest.mark.parametrize("family", VERSIONS)
@pytest.mark.parametrize("failure", ["family", "source", "reporting", "coordinates", "rating"])
def test_unadmitted_marked_combinations_fail_preflight(family: str, failure: str) -> None:
    config = json.loads(_settings(family).read_bytes())
    if failure == "family":
        config["estimator"] = "classified_exposure_gp_annual_maxima_bayesian"
    elif failure == "source":
        config["source_format"] = "classified_exposure_json"
    elif failure == "reporting":
        config["reporting"]["law"] = "largest_only"
    elif failure == "coordinates":
        config["prior"]["coordinates"].reverse()
    else:
        config["rating"] = {}
    with pytest.raises(
        ValueError, match=r"estimator|source format|history JSON|reporting|coordinates|unknown=.*rating"
    ):
        validate_from_bytes(SOURCE.read_bytes(), json.dumps(config).encode())
