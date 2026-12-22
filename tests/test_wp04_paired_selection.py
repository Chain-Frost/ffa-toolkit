"""Common-random-number pairing and gate replay for selected-H uncertainty."""

import json
from pathlib import Path
from typing import cast

import pytest

from scripts.wp04_operational_audit import Json, bootstrap_ledger, report_settings, run_case
from scripts.wp04_paired_selection import check_endpoints, compare_refits, pairs, replay


def test_pairs_share_controls_without_sharing_seeds_between_records() -> None:
    seeds: set[object] = set()
    for values, fixed, selected in pairs():
        assert len(values) == 40
        assert fixed["bootstrap"] == selected["bootstrap"]
        assert fixed["non_exceedance_probabilities"] == selected["non_exceedance_probabilities"] == [0.99]
        seeds.add(cast(Json, fixed["bootstrap"])["seed"])
    assert len(seeds) == 8


def test_failed_refit_still_consumes_its_random_record(tmp_path: Path) -> None:
    values, fixed, _ = next(pairs())
    report = run_case(tmp_path / "fixed", values, fixed, mode="warm").report
    assert report is not None
    draws = replay(report, values, selected=False)
    check_endpoints(report, "published", list(draws.values()))
    ledger = bootstrap_ledger(report)
    for row in ledger:
        row["selected_h"] = 0
    ledger[2].update(failure_stage="refit", failure_reason="test failure", selected_h=None)
    report_settings(report)["bootstrap_attempts"] = json.dumps(ledger)
    diag = cast(list[Json], report["diagnostics"])
    diag.extend({"name": f"bootstrap_successful_h{h}", "value": 47 if h == 0 else 0} for h in range(5))
    selected_draws = replay(report, values, selected=True)
    assert compare_refits(ledger, draws, selected_draws) == 47
    draws.pop(2)
    assert selected_draws == draws
    with pytest.raises(ValueError, match="at a common attempt"):
        compare_refits(ledger, {**draws, 3: draws[4]}, selected_draws)
    with pytest.raises(ValueError, match="refit failure"):
        check_endpoints(report, "published", list(draws.values()))
    diag[-1]["value"] = 1
    with pytest.raises(ValueError, match="counts"):
        replay(report, values, selected=True)


def test_endpoint_withholding_is_checked_even_if_no_interval_was_returned() -> None:
    check_endpoints({}, "endpoint_precision", list(range(48)))
    with pytest.raises(ValueError, match="publication decision"):
        check_endpoints({}, "endpoint_precision", [1.0] * 48)
