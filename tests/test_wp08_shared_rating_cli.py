"""Installed shared-rating orchestration, exact source identity and true-flow estimands."""

import json
from hashlib import sha256
from math import log, sqrt
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.reporting import report_document
from tests.numeric_assertions import near

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _example() -> tuple[bytes, bytes]:
    return (
        (EXAMPLES / "bayesian-shared-rating-ams.csv").read_bytes(),
        (EXAMPLES / "bayesian-shared-rating-settings.json").read_bytes(),
    )


def _settings(raw: bytes) -> dict[str, object]:
    return cast(dict[str, object], json.loads(raw))


def _encode(values: dict[str, object]) -> bytes:
    return json.dumps(values, allow_nan=False).encode()


def test_rating_true_flow_population_reference_and_source_identity() -> None:
    raw, settings = _example()
    result, report_settings = calculate_from_bytes(raw, settings)
    points = {point.meaning: point.value for point in result.values}
    # Fixed draw count and six independently calculated reference SEs.
    assert abs(result.parameters[0].mean - 0.1509702135081402) <= 6 * sqrt(0.1105474922280614 / 4000)
    q = points[ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS]
    assert abs(log(q / 2.509042365953277)) <= 6 * sqrt(0.1105474922280614 / 4000)
    mean_q = points[ResultMeaning.POSTERIOR_MEAN_QUANTILE]
    assert abs(mean_q - 2.659923131724986) <= 6 * sqrt(0.7885432176056574 / 4000)
    assert 2.726356950510948 <= points[ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE] <= 2.915868538192662
    aep = points[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY]
    assert abs(aep - 0.21565466861111127) <= 6 * sqrt(0.02254063937341085 / 4000)
    assert near(points[ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP], 1 / aep, rel_tol=1e-14)
    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    assert result.provenance.settings_sha256 == sha256(settings).hexdigest()
    assert result.provenance.method_id == "correlated-rating-error"
    assert report_settings["prediction_quantity"] == "true_discharge"
    assert report_settings["measurement_law"] == "shared-log-multiplicative-epoch/1"
    rating = cast(dict[str, object], _settings(settings)["rating"])
    canonical = json.dumps(rating, allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
    assert report_settings["rating_settings_sha256"] == sha256(canonical.encode()).hexdigest()
    assert result.precision_audit is None
    doc = report_document(result, settings=report_settings)
    rows = cast(list[dict[str, object]], doc["results"])
    params = cast(list[dict[str, object]], doc["parameters"])
    assert all(row["precision_state"] == "not_assessed" for row in rows)
    assert params[0]["mean_precision_state"] == "not_assessed"
    assert doc["legacy_comparison_status"] == "not_established_by_formatter"


def test_shared_rating_cli_replay_and_plot_refusal(tmp_path: Path) -> None:
    raw, settings = _example()
    ams, config = tmp_path / "ams.csv", tmp_path / "settings.json"
    ams.write_bytes(raw)
    config.write_bytes(settings)
    args = ["fit", "--ams", str(ams), "--settings", str(config)]
    first, replay = tmp_path / "first", tmp_path / "replay"
    assert main([*args, "--output", str(first)]) == 0
    assert main([*args, "--output", str(replay)]) == 0
    assert (first / "source-ams.csv").read_bytes() == raw
    assert (first / "source-settings.json").read_bytes() == settings
    assert {path.name for path in first.iterdir()} == {
        "results.json",
        "results.csv",
        "report.txt",
        "source-ams.csv",
        "source-settings.json",
    }
    for path in first.iterdir():
        assert path.read_bytes() == (replay / path.name).read_bytes()
    assert "precision_state" in (first / "results.csv").read_text(encoding="utf-8").splitlines()[0]
    assert "true discharge" in (first / "report.txt").read_text(encoding="utf-8")
    refused = tmp_path / "plot"
    with pytest.raises(SystemExit) as exc:
        main([*args, "--output", str(refused), "--frequency-report"])
    assert exc.value.code == 2
    assert not refused.exists()


@pytest.mark.parametrize(
    ("key", "value", "message"),
    [
        ("source_sha256", "0" * 64, "source SHA-256"),
        ("fixed_log_sd", None, "exact ordered free lognormal coordinates"),
        ("precision", {"mode": "fixed_budget"}, "precision must be not_assessed"),
        ("source_format", "historical_exposure_json", "unsupported Bayesian source format"),
    ],
)
def test_rating_unsupported_settings_refused(key: str, value: object, message: str) -> None:
    raw, config = _example()
    values = _settings(config)
    values[key] = value
    with pytest.raises(ValueError, match=message):
        calculate_from_bytes(raw, _encode(values))


def test_rating_invalid_membership_weights_law_and_coordinates_refused() -> None:
    raw, config = _example()
    values = _settings(config)
    rating = cast(dict[str, object], values["rating"])
    epochs = cast(list[dict[str, object]], rating["epochs"])
    epochs[0]["years"] = [2001, 2003]
    with pytest.raises(ValueError, match="partition"):
        calculate_from_bytes(raw, _encode(values))
    epochs[0]["years"] = [2001, 2002]
    scenarios = cast(list[dict[str, object]], rating["scenarios"])
    scenarios[0]["weight"] = 0.1
    with pytest.raises(ValueError, match="sum to one"):
        calculate_from_bytes(raw, _encode(values))
    scenarios[0]["weight"] = 0.35
    rating["measurement_law"] = "anchored-discharge-zone"
    with pytest.raises(ValueError, match="unsupported rating measurement law"):
        calculate_from_bytes(raw, _encode(values))
    rating["measurement_law"] = "shared-log-multiplicative-epoch/1"
    proposal = cast(dict[str, object], values["proposal"])
    proposal["coordinates"] = ["lognormal.loge_sd_loge_flow"]
    with pytest.raises(ValueError, match="ordered free coordinates"):
        calculate_from_bytes(raw, _encode(values))


def test_rating_source_byte_change_refuses_cli_without_output(tmp_path: Path) -> None:
    raw, settings = _example()
    ams, config, output = tmp_path / "ams.csv", tmp_path / "settings.json", tmp_path / "report"
    ams.write_bytes(raw.replace(b"\n", b"\r\n"))
    config.write_bytes(settings)
    with pytest.raises(SystemExit) as exc:
        main(["fit", "--ams", str(ams), "--settings", str(config), "--output", str(output)])
    assert exc.value.code == 2
    assert not output.exists()


def test_estimated_scale_rating_true_flow_report() -> None:
    raw, config = _example()
    values = _settings(config)
    values["fixed_log_sd"] = None
    for key in ("prior", "proposal"):
        density = cast(dict[str, object], values[key])
        density["coordinates"] = ["lognormal.mean_loge_flow", "lognormal.loge_sd_loge_flow"]
        density["means"] = [0.1, log(0.6)]
        density["covariance"] = [[0.64, 0.04], [0.04, 0.1225]]
    sampling = cast(dict[str, object], values["sampling"])
    sampling["maximum_single_weight"] = 0.004
    settings = _encode(values)
    result, report_settings = calculate_from_bytes(raw, settings)
    points = {point.meaning: point.value for point in result.values}
    assert len(result.parameters) == 2
    assert abs(result.parameters[0].mean - 0.14076754259213914) <= 6 * sqrt(0.10536886046384272 / 4000)
    assert abs(result.parameters[1].mean + 0.6347486447335592) <= 6 * sqrt(0.2741856402285541 / 4000)
    assert ResultMeaning.POSTERIOR_MEAN_QUANTILE not in points
    assert 2.471304938019021 <= points[ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE] <= 2.7600209866982035
    log_moments = {
        point.log10_moment_kind: point.value
        for point in result.values
        if point.meaning == ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT
    }
    assert abs(log_moments["mean"] - 0.3713396625712507) <= 6 * sqrt(0.04779651413451532 / 4000)
    assert abs(log_moments["standard_deviation"] - 0.18189177950712973) <= 6 * sqrt(0.017286190164711467 / 4000)
    aep = points[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY]
    assert abs(aep - 0.1808009809220438) <= 6 * sqrt(0.038332535661485506 / 4000)
    assert any("upper design-flood mean diverges" in warning for warning in result.warnings)
    assert report_settings["prediction_quantity"] == "true_discharge"
    assert report_settings["fixed_log_sd"] is None
    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    assert result.provenance.settings_sha256 == sha256(settings).hexdigest()
    assert result.precision_audit is None
    assert sum(d.name.startswith("approximate_parameter_mean_mcse_") for d in result.diagnostics) == 2


def test_unresolved_rating_transform_refuses_cli_without_report(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    raw, config = _example()
    values = _settings(config)
    values["fixed_log_sd"] = log(1e-16)
    ams, settings, output = tmp_path / "ams.csv", tmp_path / "settings.json", tmp_path / "report"
    ams.write_bytes(raw)
    settings.write_bytes(_encode(values))
    with pytest.raises(SystemExit) as exc:
        main(["fit", "--ams", str(ams), "--settings", str(settings), "--output", str(output)])
    assert exc.value.code == 2
    assert "rating transformation is unresolved" in capsys.readouterr().err
    assert not output.exists()
