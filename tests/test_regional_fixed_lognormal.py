"""Independent location-only regional posterior, provenance and report checks."""

import json
from hashlib import sha256
from math import exp, hypot, inf, isclose, log, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import cast

import pytest
from scipy.integrate import quad

from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.lognormal_posterior import MEAN_COORDINATE
from ffa_methods.reporting import write_report_bundle
from tests.report_fixtures import ExampleFit, fit_report_example

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "bayesian-regional-exact-ams.csv"
SETTINGS = EXAMPLES / "bayesian-regional-fixed-settings.json"


def _object(data: bytes) -> dict[str, object]:
    return cast(dict[str, object], json.loads(data))


@pytest.fixture(scope="module")
def regional_fixed_fit() -> ExampleFit:
    return fit_report_example(SOURCE.name, SETTINGS.name)


def test_location_prior_matches_conjugate_posterior_and_shifted_units(regional_fixed_fit: ExampleFit) -> None:
    result, settings, (raw, config) = regional_fixed_fit
    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    assert result.provenance.settings_sha256 == sha256(config).hexdigest()
    assert json.loads(cast(str, settings["regional_prior_source"])) == _object(config)["prior"]
    assert json.loads(cast(str, settings["prior_coordinates"])) == [MEAN_COORDINATE]
    (mean,) = cast(list[float], json.loads(cast(str, settings["prior_means"])))
    assert isclose(mean, log(1.5), rel_tol=0, abs_tol=1e-14)
    assert json.loads(cast(str, settings["prior_covariance"])) == [[0.25]]
    assert settings["precision_status"] == "not_assessed"
    assert len(result.parameters) == 1
    assert result.parameters[0].coordinate == MEAN_COORDINATE

    # The prior and each observed log peak have SD 0.5, giving four equal weights.
    centre, sd = log(1.5 * 0.8 * 1.2 * 2) / 4, 0.25
    z = NormalDist().inv_cdf(0.9)
    predictive = NormalDist(centre, hypot(0.5, sd))
    assert abs(result.parameters[0].mean - centre) < 5 * sd / sqrt(1600)
    assert result.parameters[0].standard_deviation is not None
    assert abs(result.parameters[0].standard_deviation - sd) < 5 * sd / sqrt(2 * 1599)
    rows = {p.meaning: p.value for p in result.values if p.input_probability in (None, 0.9)}
    assert isclose(rows[ResultMeaning.POSTERIOR_MEAN_QUANTILE], exp(centre + z / 2 + sd**2 / 2), rel_tol=0.04)
    assert isclose(rows[ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE], exp(predictive.inv_cdf(0.9)), rel_tol=0.04)
    assert abs(rows[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY] - (1 - predictive.cdf(0.35))) < 0.03

    # Change both physical units and the target reference, holding the regional law fixed.
    converted = b"Year,AMS\n2000,800\n2001,1200\n2002,2000\n"
    values = _object(config)
    values.update(reference_discharge=4000, discharge_unit="L/s", source_sha256=sha256(converted).hexdigest())
    cast(dict[str, object], values["prior"]).update(reference_discharge=2000, discharge_unit="L/s")
    cast(dict[str, object], values["outputs"])["discharges"] = [1000 * exp(0.35)]
    scaled, recorded = calculate_from_bytes(converted, json.dumps(values).encode())
    (translated,) = cast(list[float], json.loads(cast(str, recorded["prior_means"])))
    assert isclose(translated, log(1.5 / 4), rel_tol=0, abs_tol=1e-14)
    assert isclose(scaled.parameters[0].mean + log(4), result.parameters[0].mean, abs_tol=1e-7)
    for p, q in zip(result.values, scaled.values, strict=True):
        if p.meaning == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE:
            assert isclose(1000 * p.value, q.value, rel_tol=1e-7)
        if p.meaning == ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY:
            assert isclose(p.value, q.value, abs_tol=1e-7)


def test_censored_fixed_prior_against_independent_quadrature(tmp_path: Path) -> None:
    data = (EXAMPLES / "bayesian-censored-ams.csv").read_bytes()
    values = _object(SETTINGS.read_bytes())
    values.update(
        source_format="classified_systematic_csv",
        source_sha256=sha256(data).hexdigest(),
        source="synthetic censor test",
    )
    config = json.dumps(values).encode()
    result, settings = calculate_from_bytes(data, config)
    # Unnormalised Gaussian factors for the regional location and two exact peaks.
    standard = NormalDist()

    def weight(mu: float) -> float:
        density = exp(-2 * ((mu - log(1.5)) ** 2 + (mu + 0.4) ** 2 + (mu - 0.5) ** 2))
        return density * standard.cdf(2 * (-0.2 - mu)) * standard.cdf(2 * (mu - 0.1))

    evidence = quad(weight, -inf, inf)[0]
    mean = quad(lambda x: x * weight(x), -inf, inf)[0] / evidence
    aep = quad(lambda x: standard.cdf(2 * (x - 0.35)) * weight(x), -inf, inf)[0] / evidence
    assert abs(result.parameters[0].mean - mean) < 0.04
    probability = next(
        r.value for r in result.values if r.meaning == ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY
    )
    assert abs(probability - aep) < 0.03
    with pytest.raises(ValueError, match="plot"):
        write_report_bundle(
            result, tmp_path / "bad", settings=settings, source_inputs=(data, config), frequency_report=True
        )
    assert not (tmp_path / "bad").exists()


def test_plot_and_replay_preserve_the_fixed_regional_prior(tmp_path: Path) -> None:
    plain, plotted = tmp_path / "plain", tmp_path / "plot"
    assert main(["fit", "--ams", str(SOURCE), "--settings", str(SETTINGS), "--output", str(plain)]) == 0
    assert (plain / "source-ams.csv").read_bytes() == SOURCE.read_bytes()
    assert (plain / "source-settings.json").read_bytes() == SETTINGS.read_bytes()
    assert (
        main(
            [
                "fit",
                "--ams",
                str(plain / "source-ams.csv"),
                "--settings",
                str(plain / "source-settings.json"),
                "--output",
                str(plotted),
                "--frequency-report",
            ]
        )
        == 0
    )
    for file in plain.iterdir():
        assert (plotted / file.name).read_bytes() == file.read_bytes()
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    assert "supplied regional prior, fixed log SD=-0.693" in svg
    assert svg.count('data-interval="posterior_quantile"') == 2


def test_stale_regional_plot_identity_rejected(tmp_path: Path, regional_fixed_fit: ExampleFit) -> None:
    result, settings, (raw, config) = regional_fixed_fit
    for changes in (
        {"fixed_log_sd": None},
        {"fixed_log_sd": 0.0},
        {"regional_prior_source": "{}"},
        {"prior_coordinates": "[]"},
    ):
        with pytest.raises(ValueError, match="plot"):
            write_report_bundle(
                result,
                tmp_path / "bad",
                settings={**settings, **changes},
                source_inputs=(raw, config),
                frequency_report=True,
            )
    assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ({"training_gauges": ["local-001"]}, "overlapping"),
        ({"coordinates": ["lognormal.loge_sd_loge_flow"]}, "location-only"),
        ({"covariance": [[0.0]]}, "positive definite"),
        ({"discharge_unit": "L/s"}, "identical discharge units"),
        ({"site_in_regional_estimate": True}, "analysed-gauge contribution"),
        ({"training_source": ""}, "nonempty"),
    ],
)
def test_invalid_fixed_regional_evidence(change: dict[str, object], reason: str) -> None:
    values = _object(SETTINGS.read_bytes())
    cast(dict[str, object], values["prior"]).update(change)
    with pytest.raises(ValueError, match=reason):
        calculate_from_bytes(SOURCE.read_bytes(), json.dumps(values).encode())


def test_location_only_law_cannot_estimate_scale() -> None:
    values = _object(SETTINGS.read_bytes())
    values["fixed_log_sd"] = None
    with pytest.raises(ValueError, match="ordered estimated-scale"):
        calculate_from_bytes(SOURCE.read_bytes(), json.dumps(values).encode())
