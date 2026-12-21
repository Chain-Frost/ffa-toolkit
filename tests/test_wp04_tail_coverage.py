"""Coverage must account for every planned record and distinguish failures from misses."""

from dataclasses import asdict
from itertools import islice
from pathlib import Path
from typing import cast

import pytest

from scripts.wp04_operational_audit import Json, Run, bootstrap_audit, run_case
from scripts.wp04_operational_reference import arr_quantile, wilson
from scripts.wp04_tail_coverage import N_SELECTED, Outcome, audit, cases, summarize


@pytest.mark.parametrize("cell", range(6))
def test_fit_pairs_share_exact_records_and_bootstrap_streams(cell: int) -> None:
    fixed = list(islice(cases(cell, False), N_SELECTED))
    selected = list(cases(cell, True))
    assert len(selected) == N_SELECTED
    for (_, v, a), (_, w, b) in zip(fixed, selected, strict=True):
        assert v == w
        assert a["bootstrap"] == b["bootstrap"]
        assert a["lh_shift"] == 0
        assert b["calibration_seed"] == 7


def test_coverage_and_issuance_have_different_denominators() -> None:
    outcomes = [Outcome("outer:domain", None, None), Outcome("failure_fraction", 1.0, None, 1)]
    assert summarize(outcomes)["coverage_given_publication"] == asdict(wilson(0, 0))
    outcomes.extend([Outcome("published", 0.0, True, 0, False), Outcome("published", -3.0, False, 0, True)])
    d = summarize(outcomes)
    assert d["points"] == 3
    assert d["median_absolute_error"] == 1.0
    assert d["publication"] == asdict(wilson(2, 4))
    assert d["coverage_given_publication"] == asdict(wilson(1, 2))
    assert d["covering_publication"] == asdict(wilson(1, 4))
    assert d["published_upper_below_truth"] == 1


def test_requested_bootstrap_with_no_passing_candidate_requires_exit_two() -> None:
    settings: Json = {
        "bootstrap_status": "unavailable_without_selected_fit",
        "lh_shift": None,
        "bootstrap_attempted": 0,
        "bootstrap_successful": 0,
        "bootstrap_failed": 0,
        "bootstrap_attempts": "[]",
    }
    report: Json = {"settings": settings, "results": []}
    assert bootstrap_audit(Run(2, 0.0, "", report), 48, 1.0)["errors"] == []
    assert bootstrap_audit(Run(0, 0.0, "", report), 48, 1.0)["errors"]
    settings["bootstrap_attempts"] = "[{}]"
    assert bootstrap_audit(Run(2, 0.0, "", report), 48, 1.0)["errors"]


def test_published_interval_checks_target_and_monitored_bounds(tmp_path: Path) -> None:
    name, values, settings = list(islice(cases(0, False), 3))[-1]
    result = run_case(tmp_path / name, values, settings, mode="warm")
    outcome = audit(result, values, settings, arr_quantile(0.99, -0.2))
    assert outcome.status == "published"
    assert outcome.covers is False
    assert outcome.below_truth
    assert result.report is not None
    for row in cast(list[Json], result.report["diagnostics"]):
        if row["name"] == "bootstrap_f=0.99_lower_mc_lower":
            row["value"] = 1e6
    with pytest.raises(ValueError, match="precision"):
        audit(result, values, settings, arr_quantile(0.99, -0.2))
