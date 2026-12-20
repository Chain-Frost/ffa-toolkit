"""Opt-in selected-H fixed-law block study. See docs/work/wp04-length-risk.md."""

import argparse
import os
from collections import Counter
from dataclasses import asdict, dataclass
from itertools import product
from pathlib import Path
from random import Random
from typing import cast

from ffa_methods.estimators.gev_lh_calibration import (
    LHCalibrationStreams,
    LHDomainError,
    LHNumericalError,
    LHPrecisionError,
    evaluate_candidate_h,
)
from scripts.wp04_operational_audit import THREADS, Json, eligibility, write_json
from scripts.wp04_operational_checks import candidate_audit, candidate_errors, refusal_category
from scripts.wp04_operational_reference import synthetic_record, wilson

CELLS = tuple(product((20, 40, 60), (0.0, 0.3)))
BLOCKS, ATTEMPTS, SUBSET = 64, 48, 24
CUTOFF = 1.96


@dataclass(frozen=True)
class Screen:
    below: tuple[int, ...]
    above: tuple[int, ...]
    fit_error: str | None = None
    nonpositive: bool = False

    @property
    def domain(self) -> bool:
        return bool(self.below or self.above)

    @property
    def eligible(self) -> bool:
        return not (self.nonpositive or self.fit_error or self.domain)


def classify(record: tuple[float, ...]) -> Screen:
    info = eligibility(record)
    shapes = cast(list[float], info.get("shapes", []))
    result = Screen(
        tuple(h for h, k in enumerate(shapes) if k < -0.8),
        tuple(h for h, k in enumerate(shapes) if k > 0.6),
        cast(str | None, info.get("reason")),
        min(record) <= 0,
    )
    if result.eligible != info["eligible"]:
        msg = "candidate classification differs from eligibility"
        raise ValueError(msg)
    return result


def selection(record: tuple[float, ...], screen: Screen, streams: LHCalibrationStreams) -> str:
    """Run production selection once, checking admitted decisions with independent rank weights."""
    if screen.nonpositive:
        return "nonpositive"
    try:
        candidates, selected = evaluate_candidate_h(record, critical_z=CUTOFF, seed=7, streams=streams)
    except (LHDomainError, LHPrecisionError, LHNumericalError) as exc:
        category = refusal_category(str(exc))
        if category == "other" or (category == "domain") != screen.domain:
            raise
        return category
    if not screen.eligible or len(candidates) != 5:
        msg = "selected-H decision without five eligible shapes"
        raise ValueError(msg)
    passing: list[int] = []
    for h, candidate in enumerate(candidates):
        cal = candidate.calibration
        cov = cal.covariance
        schur = cov.kurtosis_variance - cov.covariance**2 / cov.skew_variance
        check = candidate_audit(
            record, candidate.fit, cov.conditional_variance, cal.variance_lower, cal.variance_upper, schur
        )
        if check.h != h or check.abs_z_lower <= CUTOFF < check.abs_z_upper or candidate_errors([asdict(check)]):
            msg = f"H={h} independent calibration check failed"
            raise ValueError(msg)
        if abs(check.z) <= CUTOFF:
            passing.append(h)
    if (passing[0] if passing else None) != selected:
        msg = "lowest passing H mismatch"
        raise ValueError(msg)
    return "no_pass" if selected is None else f"H={selected}"


def summarize(blocks: list[list[Screen]], outcomes: list[str]) -> Json:
    rows = [record for block in blocks for record in block]
    eligible = sum(block[0].eligible for block in blocks[: len(outcomes)])
    return {
        "record_domain": asdict(wilson(sum(r.domain for r in rows), len(rows))),
        "block_domain": asdict(wilson(sum(any(r.domain for r in block) for block in blocks), len(blocks))),
        "eligible": sum(r.eligible for r in rows),
        "fit_errors": sum(r.fit_error is not None for r in rows),
        "nonpositive": sum(r.nonpositive for r in rows),
        "below_by_h": [sum(h in r.below for r in rows) for h in range(5)],
        "above_by_h": [sum(h in r.above for r in rows) for h in range(5)],
        "selection": dict(Counter(outcomes)),
        "cutoff_given_eligible": asdict(wilson(outcomes.count("cutoff"), eligible)),
    }


def study(root: Path, cell: int) -> Json:
    n, shape = CELLS[cell]
    seed = 2026122060 + cell
    rng = Random(seed)  # noqa: S311
    streams = LHCalibrationStreams(n, 7)
    blocks: list[list[Screen]] = []
    outcomes: list[str] = []
    for i in range(BLOCKS):
        records = [synthetic_record(rng, n, shape) for _ in range(ATTEMPTS)]
        block = [classify(record) for record in records]
        blocks.append(block)
        if i < SUBSET:
            outcomes.append(selection(records[0], block[0], streams))
    summary = {"length": n, "shape": shape, "seed": seed, **summarize(blocks, outcomes)}
    ledger = [[asdict(r) for r in block] for block in blocks]
    write_json(root / f"cell-{cell}.json", {"summary": summary, "blocks": ledger, "subset": outcomes})
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    root = cast(Path, args.directory).resolve()
    if any(os.getenv(name) != "1" for name in THREADS):
        parser.error(f"set each of {THREADS} to 1 before launching Python")
    if root.is_relative_to(Path(__file__).resolve().parents[1]):
        parser.error("choose a new directory outside the checkout")
    root.mkdir()
    write_json(root / "summary.json", [study(root, i) for i in range(len(CELLS))])


if __name__ == "__main__":
    main()
