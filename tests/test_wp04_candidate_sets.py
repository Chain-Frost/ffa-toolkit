"""Paired candidate-set denominators and predeclared selection semantics."""

from dataclasses import asdict
from unittest.mock import patch

import pytest

from ffa_methods.estimators.gev_lh_calibration import LHCalibrationStreams
from scripts.wp04_candidate_sets import Outcome, compare, decide, domain_counts, first_violation, paired
from scripts.wp04_length_risk import Screen
from scripts.wp04_operational_reference import regular_record, wilson


def test_domain_risk_counts_first_violation_once_per_unit() -> None:
    assert first_violation(Screen((4,), (1, 2, 3))) == 1
    assert first_violation(Screen((), ())) == 5
    for screen in (Screen((), (), "failed"), Screen((), (), nonpositive=True)):
        with pytest.raises(ValueError, match="positive"):
            first_violation(screen)
    blocks = [[1, 2], [5, 3], [5, 5]]
    assert domain_counts(blocks, 2) == {
        "record_domain": asdict(wilson(2, 6)),
        "block_domain": asdict(wilson(1, 3)),
        "freed_blocks": 1,
    }
    assert domain_counts(blocks, 4)["block_domain"] == asdict(wilson(2, 3))


def test_late_failure_overrides_earlier_pass_only_when_included() -> None:
    checks = ["reject", "pass", "cutoff"]
    assert decide(1, 5, checks) == "H=1"
    assert decide(2, 5, checks) == "cutoff"
    assert decide(4, 4, checks) == "domain"
    assert decide(1, 2, ["reject", "reject"]) == "no_pass"
    assert decide(2, 5, ["pass", "pass", "reject"]) == "H=0"
    assert decide(2, 5, ["pass", "variance"]) == "variance"


def test_paired_errors_keep_refusals_gains_and_losses_separate() -> None:
    refused, none = Outcome("domain"), Outcome("no_pass")
    one, two, three = Outcome("H=0", 23.0, -1.0), Outcome("H=1", 26.0, 2.0), Outcome("H=3", 20.0, -4.0)
    rows = [{1: refused, 4: refused}, {1: one, 4: one}, {1: two, 4: refused}, {1: none, 4: three}]
    assert paired(rows, 1) == {
        "decisions": {"domain": 1, "H=0": 1, "H=1": 1, "no_pass": 1},
        "selected": 2,
        "shared": 1,
        "median_absolute_error": 1.5,
        "gained_errors": [2.0],
        "lost_errors": [-4.0],
    }
    assert paired([{1: none, 4: none}], 1)["median_absolute_error"] is None
    with pytest.raises(ValueError, match="identical"):
        paired([{1: one, 4: two}], 1)
    with pytest.raises(ValueError, match="later winning"):
        paired([{1: none, 4: one}], 1)


def test_domain_in_larger_set_preserves_only_predeclared_short_search() -> None:
    with (
        patch("scripts.wp04_candidate_sets.candidate", side_effect=["pass", "reject"]) as audit,
        patch("scripts.wp04_candidate_sets.selection", return_value="domain"),
    ):
        row = compare(regular_record(20), Screen((), (2, 3)), LHCalibrationStreams(20, 7), 23.0)
    assert audit.call_count == 2
    assert row[1].decision == "H=0"
    assert row[1].point is not None
    assert row[1].error == row[1].point - 23.0
    assert row[2] == row[4] == Outcome("domain")
