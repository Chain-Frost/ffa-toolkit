"""Cheap denominator and integrity checks for the opt-in short-record study."""

import json
from dataclasses import asdict
from pathlib import Path

import pytest

from scripts.wp04_operational_audit import Json, Run, read_json, write_json
from scripts.wp04_operational_checks import Score
from scripts.wp04_operational_reference import wilson
from scripts.wp04_short_records import (
    Pilot,
    audit_pilot,
    paired_summary,
    pilot_summary,
    read_case,
    settings_for,
    verify_controls,
)


def test_distinct_publication_and_coverage_denominators() -> None:
    records = [
        Pilot("outer:domain", None, None),
        Pilot("no_pass", None, None),
        Pilot("failure_fraction", None, ("refit:domain",), 1, (45, 2, 0, 0, 0)),
        Pilot("published", True, (), 4, (48, 0, 0, 0, 0)),
        Pilot("published", False, (), 0, (47, 1, 0, 0, 0)),
    ]
    summary = pilot_summary(records)
    assert summary["publication"] == asdict(wilson(2, 5))
    assert summary["publication_given_selection"] == asdict(wilson(2, 3))
    assert summary["coverage_given_publication"] == asdict(wilson(1, 2))
    assert summary["covering_publication"] == asdict(wilson(1, 5))
    refused = pilot_summary(records[:3])
    assert refused["coverage_given_publication"] == asdict(wilson(0, 0))
    assert refused["covering_publication"] == asdict(wilson(0, 3))


def test_selection_disagreement_only_on_joint_admissions() -> None:
    refused = Score("domain", None)
    passed = Score("admitted", 0)
    no_pass = Score("admitted", None)
    summary = paired_summary([refused, passed, no_pass, passed], [refused, refused, passed, passed])
    assert summary["admission_disagreement"] == asdict(wilson(1, 4))
    assert summary["selection_disagreement"] == asdict(wilson(1, 2))
    assert paired_summary([refused], [passed])["selection_disagreement"] == asdict(wilson(0, 0))
    with pytest.raises(ValueError, match="shorter"):
        paired_summary([refused], [])


def test_failed_attempts_preserve_all_successful_selections_and_no_coverage() -> None:
    success = {"selected_h": 0, "failure_stage": None, "failure_reason": None}
    failure = {"selected_h": None, "failure_stage": "refit", "failure_reason": "no bootstrap candidate passed"}
    settings: Json = {
        "lh_shift": 2,
        "bootstrap_attempted": 48,
        "bootstrap_successful": 47,
        "bootstrap_failed": 1,
        "bootstrap_attempts": json.dumps([success] * 47 + [failure]),
        "bootstrap_interval_target": "conditional_on_successful_refits",
        "bootstrap_maximum_failure_fraction": 0.0,
        "bootstrap_status": "refused",
        "bootstrap_refusal_code": "failure_fraction",
    }
    report: Json = {"settings": settings, "results": [{"probability_limit_side": None}]}
    result = Run(2, 0.1, "", report)
    assert audit_pilot(result, 22.0) == Pilot("failure_fraction", None, ("no_pass",), 2, (47, 0, 0, 0, 0))
    settings["bootstrap_attempts"] = json.dumps([success] * 46 + [failure])
    with pytest.raises(ValueError, match="incomplete"):
        audit_pilot(result, 22.0)


def test_pilot_assignment_is_by_record_before_eligibility(tmp_path: Path) -> None:
    assert "bootstrap" in settings_for(1, 15, 7)
    assert "bootstrap" not in settings_for(1, 16, 7)
    assert "bootstrap" not in settings_for(1, 15, 2026122100)
    (tmp_path / "annual.csv").write_text("Year,AMS\n1951,10\n", encoding="utf-8")
    config = tmp_path / "settings.json"
    write_json(config, settings_for(0, 0, 7))
    with pytest.raises(ValueError, match="differ"):
        read_case(tmp_path, (10.0,), settings_for(1, 0, 7))
    declared = read_json(config)
    with pytest.raises(ValueError, match="calibration_seed"):
        verify_controls({"settings": {"lh_shift": None, "calibration_seed": "42", "critical_z": 1.96}}, declared)
