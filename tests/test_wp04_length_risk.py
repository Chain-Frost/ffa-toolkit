"""Selected-H audit denominators, attempt classifications and publication gates."""

import json
from dataclasses import asdict, replace
from pathlib import Path
from typing import cast
from unittest.mock import patch

import pytest
from scipy.stats import genextreme

from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.estimators.gev_lh_calibration import (
    LHCalibrationStreams,
    LHCandidate,
    LHCutoffError,
    LHDomainError,
    LHNumericalError,
    LHPrecisionError,
    evaluate_candidate_h,
)
from scripts.wp04_length_risk import Screen, selection, summarize
from scripts.wp04_operational_audit import Json, diagnostics, points, read_json, report_settings
from scripts.wp04_operational_reference import wilson

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "selected-h-ams.csv"


def test_record_block_and_eligible_counts_are_separate() -> None:
    ok = Screen((), ())
    mixed = Screen((1,), (3, 4))
    bad = Screen((), (), "fit failed")
    results = summarize([[mixed, mixed], [ok, bad], [ok, ok]], ["domain", "cutoff"])
    assert results["record_domain"] == asdict(wilson(2, 6))
    assert results["block_domain"] == asdict(wilson(1, 3))
    assert results["eligible"] == 3
    assert results["fit_errors"] == 1
    assert results["cutoff_given_eligible"] == asdict(wilson(1, 1))
    assert results["above_by_h"] == [0, 0, 0, 2, 2]
    assert results["below_by_h"] == [0, 2, 0, 0, 0]
    assert summarize([[mixed]], ["domain"])["cutoff_given_eligible"] == asdict(wilson(0, 0))


def test_screen_divergence_stops_study() -> None:
    with (
        patch("scripts.wp04_length_risk.evaluate_candidate_h", side_effect=LHDomainError("domain refusal")),
        pytest.raises(LHDomainError, match="domain refusal"),
    ):
        selection((1.0,) * 20, Screen((), ()), LHCalibrationStreams(20, 7))


@pytest.fixture(scope="module")
def outer_fit() -> tuple[tuple[LHCandidate, ...], int | None]:
    values = tuple(float(row.split(",")[1]) for row in SOURCE.read_text(encoding="utf-8").splitlines()[1:])
    return evaluate_candidate_h(values, critical_z=1.96, seed=7)


def test_uncertain_decision_is_distinct_from_variance_failure(
    outer_fit: tuple[tuple[LHCandidate, ...], int | None],
) -> None:
    # Using the observed absolute z as cutoff forces its variance bracket to straddle the decision.
    first = outer_fit[0][0]
    values = tuple(float(row.split(",")[1]) for row in SOURCE.read_text(encoding="utf-8").splitlines()[1:])
    with (
        patch("ffa_methods.estimators.gev_lh_calibration.calibrate_fitted_lh", return_value=first.calibration),
        pytest.raises(LHCutoffError, match="straddles") as exc,
    ):
        evaluate_candidate_h(values, critical_z=abs(first.z), seed=7)
    assert isinstance(exc.value, LHPrecisionError)
    assert exc.value.category == "cutoff"


def _cli(tmp_path: Path, bootstrap: Json, code: int) -> Json:
    settings = read_json(EXAMPLES / "selected-h-settings.json")
    cast(Json, settings["bootstrap"]).update(bootstrap)
    config = tmp_path / "settings.json"
    config.write_text(json.dumps(settings), encoding="utf-8")
    output = tmp_path / "output"
    assert main(["fit", "--ams", str(SOURCE), "--settings", str(config), "--output", str(output)]) == code
    return read_json(output / "results.json")


def test_actual_refit_outside_domain_keeps_point_and_ledger(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    # Seed chosen for one out-of-domain H=4 candidate. This is a regression case, not a study draw.
    result = _cli(tmp_path, {"replications": 1, "seed": 156, "maximum_failure_fraction": 0}, 2)
    settings = report_settings(result)
    assert settings["bootstrap_refusal_code"] == "failure_fraction"
    assert settings["bootstrap_failed"] == diagnostics(result)["bootstrap_failed_domain"] == 1
    assert settings["lh_shift"] == 0
    assert len(points(result)) == 1
    ledger = json.loads(str(settings["bootstrap_attempts"]))
    assert len(ledger) == 1
    assert ledger[0]["failure_stage"] == "refit"
    assert "H=4 (k=" in ledger[0]["failure_reason"]
    error = capsys.readouterr().err
    assert "domain=1" in error
    assert "failure criterion exceeded" in error
    assert str(tmp_path / "output") in error
    assert ledger[0]["failure_reason"] not in error
    assert ledger[0]["failure_reason"] in str(settings["bootstrap_refusal_detail"])
    assert "bootstrap_failed_domain" in (tmp_path / "output/report.txt").read_text(encoding="utf-8")


@pytest.mark.parametrize(("limit", "status"), [(0.0, 2), (0.25, 0)])
def test_category_counts_follow_ledger_with_or_without_refusal(
    tmp_path: Path, outer_fit: tuple[tuple[LHCandidate, ...], int | None], limit: float, status: int
) -> None:
    failures = [
        LHDomainError("one"),
        LHCutoffError("two"),
        LHPrecisionError("three"),
        LHNumericalError("four"),
        ((), None),
        ValueError("five"),
    ]
    calls = [outer_fit, *failures, *([outer_fit] * 18)]
    with patch("ffa_methods.deterministic_workflow.evaluate_candidate_h", side_effect=calls):
        result = _cli(tmp_path, {"maximum_failure_fraction": limit}, status)
    settings = report_settings(result)
    ledger = json.loads(str(settings["bootstrap_attempts"]))
    assert settings["bootstrap_attempted"] == len(ledger) == 24
    assert settings["bootstrap_successful"] == 18
    assert [diagnostics(result)[f"bootstrap_successful_h{h}"] for h in range(5)] == [18, 0, 0, 0, 0]
    summary = next(w for w in cast(list[str], result["warnings"]) if "18 of 24 bootstrap refits succeeded" in w)
    assert ("intervals refused" in summary) == (status == 2)
    assert ("conditional on successful refits" in summary) == (status == 0)
    assert settings["bootstrap_failed"] == 6
    assert [row["failure_reason"] for row in ledger[:4]] == ["one", "two", "three", "four"]
    assert all(row["selected_h"] == 0 for row in ledger[6:])
    counts = {
        key.removeprefix("bootstrap_failed_"): value
        for key, value in diagnostics(result).items()
        if key.startswith("bootstrap_failed_")
    }
    assert counts == dict.fromkeys(("domain", "cutoff", "variance", "numerical", "no_pass", "other"), 1)
    assert len(points(result)) == (3 if status == 0 else 1)


@pytest.mark.parametrize("passing", [(1, 3, 4), (2,), ()])
def test_sensitivity_only_compares_passing_shifts_at_rarest_requested_flow(
    outer_fit: tuple[tuple[LHCandidate, ...], int | None], passing: tuple[int, ...]
) -> None:
    settings = read_json(EXAMPLES / "selected-h-settings.json")
    del settings["bootstrap"]
    settings["non_exceedance_probabilities"] = [0.9, 0.99]
    candidates = tuple(replace(c, z=0.0 if c.fit.shift in passing else 3.0) for c in outer_fit[0])
    selected = next(iter(passing), None)
    with patch("ffa_methods.deterministic_workflow.evaluate_candidate_h", return_value=(candidates, selected)):
        report, metadata = calculate_from_bytes(SOURCE.read_bytes(), json.dumps(settings).encode())
    assert metadata["lh_shift"] == selected
    assert len(report.values) == (2 if passing else 0)
    comparison = {d.name: d.value for d in report.diagnostics if "_passing_quantile_" in d.name}
    if len(passing) < 2:
        assert not comparison
        return
    expected: dict[str, float] = {}
    for h in passing:
        fit = candidates[h].fit
        expected[f"h{h}_passing_quantile_f=0.99"] = float(
            genextreme.isf(0.01, fit.shape, loc=fit.location, scale=fit.scale)
        )
    assert comparison.keys() == expected.keys()
    for name, value in expected.items():
        assert abs(comparison[name] - value) <= 1e-10
    assert report.values[1].value == comparison[f"h{selected}_passing_quantile_f=0.99"]


def test_quantile_failure_after_reselection_does_not_count_as_a_success(
    tmp_path: Path, outer_fit: tuple[tuple[LHCandidate, ...], int | None]
) -> None:
    candidates = outer_fit[0]
    overflow = replace(candidates[2], fit=replace(candidates[2].fit, scale=1.79e308))
    bad = (*candidates[:2], overflow, *candidates[3:])
    calls = [outer_fit, (candidates, 3), (bad, 2), (candidates, 4)]
    with patch("ffa_methods.deterministic_workflow.evaluate_candidate_h", side_effect=calls):
        result = _cli(tmp_path, {"replications": 3, "maximum_failure_fraction": 0}, 2)
    ledger = json.loads(str(report_settings(result)["bootstrap_attempts"]))
    assert ledger[1]["failure_stage"] == "quantiles"
    assert ledger[1]["selected_h"] == 2
    assert [diagnostics(result)[f"bootstrap_successful_h{h}"] for h in range(5)] == [0, 0, 0, 1, 1]


def test_nonfinite_alternative_withholds_comparison_and_keeps_original_fit(
    outer_fit: tuple[tuple[LHCandidate, ...], int | None],
) -> None:
    settings = read_json(EXAMPLES / "selected-h-settings.json")
    del settings["bootstrap"]
    candidates = tuple(replace(c, z=0.0) for c in outer_fit[0])
    overflow = replace(candidates[2], fit=replace(candidates[2].fit, scale=1.79e308))
    bad = (*candidates[:2], overflow, *candidates[3:])
    with patch("ffa_methods.deterministic_workflow.evaluate_candidate_h", return_value=(bad, 0)):
        report, metadata = calculate_from_bytes(SOURCE.read_bytes(), json.dumps(settings).encode())
    assert metadata["lh_shift"] == 0
    assert report.values[0].value == candidates[0].fit.quantile(0.9)
    assert not any("_passing_quantile_" in d.name for d in report.diagnostics)
    assert any("nonfinite alternative" in message for message in report.warnings)
