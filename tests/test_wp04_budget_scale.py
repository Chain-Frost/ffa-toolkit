"""Protect paired denominators and controls without running the study in CI."""

from pathlib import Path
from typing import cast

from scripts.wp04_budget_scale import DESIGNS, case, paired_summary, records
from scripts.wp04_operational_audit import Json
from scripts.wp04_tail_coverage import Outcome


def test_common_record_and_seed_across_budgets_and_scales(tmp_path: Path) -> None:
    i, flows = next(records(0))
    cases = [case(tmp_path, 0, i, d, flows) for d in DESIGNS]
    assert len({path for path, _, _ in cases}) == 6
    seeds: set[object] = set()
    for (_, values, settings), (count, scale, tolerance) in zip(cases, DESIGNS, strict=True):
        assert values == tuple(scale * q for q in flows)
        bootstrap = cast(Json, settings["bootstrap"])
        seeds.add(bootstrap["seed"])
        assert bootstrap["replications"] == count
        assert bootstrap["endpoint_tolerance"] == tolerance
        assert bootstrap["maximum_failure_fraction"] == 0
    assert len(seeds) == 1
    other = case(tmp_path, 0, i + 1, DESIGNS[0], flows)
    assert cast(Json, other[2]["bootstrap"])["seed"] not in seeds


def test_refusal_is_distinct_from_noncoverage_in_both_directions() -> None:
    passed = Outcome("published", 0.5, True)
    missed = Outcome("published", 2.0, False)
    refused = Outcome("endpoint_precision", 2.0, None)
    summary = paired_summary([[passed, missed], [refused, missed], [passed, refused], [missed, missed]], 0, 1)
    assert summary["gained"] == summary["lost"] == summary["changed_coverage_when_both_issued"] == 1
