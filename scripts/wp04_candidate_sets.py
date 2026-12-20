"""Opt-in paired H candidate-set study. See docs/work/wp04-candidate-sets.md."""

import argparse
import os
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path
from random import Random
from statistics import median
from typing import cast

from scipy.stats import genextreme

from ffa_methods.estimators.gev_lh import fit_gev_lh
from ffa_methods.estimators.gev_lh_calibration import LHCalibrationStreams, LHPrecisionError, calibrate_fitted_lh
from scripts.wp04_length_risk import ATTEMPTS, BLOCKS, CELLS, CUTOFF, SUBSET, Screen, classify, selection
from scripts.wp04_operational_audit import THREADS, Json, write_json
from scripts.wp04_operational_checks import candidate_audit, candidate_errors
from scripts.wp04_operational_reference import synthetic_record, wilson

CAPS = (1, 2, 4)


@dataclass(frozen=True)
class Outcome:
    decision: str
    point: float | None = None
    error: float | None = None


def first_violation(screen: Screen) -> int:
    """Five denotes no violation. A prefix fails iff this index is at most its cap."""
    if screen.nonpositive or screen.fit_error is not None:
        msg = "length-study records must be positive with all five point fits available"
        raise ValueError(msg)
    return min((*screen.below, *screen.above), default=5)


def candidate(record: tuple[float, ...], h: int, streams: LHCalibrationStreams) -> str:
    """Evaluate one in-domain candidate using independent rank ratios and the original calibration."""
    fit = fit_gev_lh(record, shift=h)
    try:
        cal = calibrate_fitted_lh(len(record), fit.shape, h, seed=7 + h, streams=streams)
    except LHPrecisionError:
        return "variance"
    except (ValueError, ArithmeticError):
        return "numerical"
    cov = cal.covariance
    schur = cov.kurtosis_variance - cov.covariance**2 / cov.skew_variance
    audit = candidate_audit(record, fit, cov.conditional_variance, cal.variance_lower, cal.variance_upper, schur)
    if errors := candidate_errors([asdict(audit)]):
        raise ValueError(errors)
    if audit.abs_z_lower <= CUTOFF < audit.abs_z_upper:
        return "cutoff"
    return "pass" if abs(audit.z) <= CUTOFF else "reject"


def decide(cap: int, violation: int, checks: list[str]) -> str:
    if violation <= cap:
        return "domain"
    selected = "no_pass"
    for h in range(cap + 1):
        status = checks[h]
        if status not in ("pass", "reject"):
            return status
        if status == "pass" and selected == "no_pass":
            selected = f"H={h}"
    return selected


def compare(
    record: tuple[float, ...], screen: Screen, streams: LHCalibrationStreams, truth: float
) -> dict[int, Outcome]:
    violation = first_violation(screen)
    checks: list[str] = []
    # All sets share their common H streams and checks. A failed check binds
    # every longer domain-eligible search, even after an earlier pass.
    for h in range(max((cap for cap in CAPS if cap < violation), default=-1) + 1):
        checks.append(candidate(record, h, streams))
        if checks[-1] not in ("pass", "reject"):
            break
    results: dict[int, Outcome] = {}
    for cap in CAPS:
        decision = decide(cap, violation, checks)
        if decision.startswith("H="):
            point = fit_gev_lh(record, shift=int(decision[2:])).quantile(0.99)
            results[cap] = Outcome(decision, point, point - truth)
        else:
            results[cap] = Outcome(decision)
    if results[4].decision != selection(record, screen, streams):
        msg = "control differs from production selection"
        raise ValueError(msg)
    return results


def paired(rows: list[dict[int, Outcome]], cap: int) -> Json:
    gained: list[float] = []
    lost: list[float] = []
    errors: list[float] = []
    for row in rows:
        trial, control = row[cap], row[4]
        if trial.error is not None:
            errors.append(abs(trial.error))
            if control.error is None:
                gained.append(trial.error)
            elif trial != control:
                msg = "common estimates must be identical"
                raise ValueError(msg)
        elif control.error is not None:
            if int(control.decision[2:]) <= cap or trial.decision != "no_pass":
                msg = "lost estimate without a later winning H"
                raise ValueError(msg)
            lost.append(control.error)
    return {
        "decisions": dict(Counter(row[cap].decision for row in rows)),
        "selected": len(errors),
        "shared": len(errors) - len(gained),
        "median_absolute_error": median(errors) if errors else None,
        "gained_errors": gained,
        "lost_errors": lost,
    }


def domain_counts(blocks: list[list[int]], cap: int) -> Json:
    failures = sum(h <= cap for block in blocks for h in block)
    affected = sum(min(block) <= cap for block in blocks)
    return {
        "record_domain": asdict(wilson(failures, sum(map(len, blocks)))),
        "block_domain": asdict(wilson(affected, len(blocks))),
        "freed_blocks": sum(cap < min(block) <= 4 for block in blocks),
    }


def study(root: Path, cell: int) -> Json:
    n, shape = CELLS[cell]
    seed = 2026122060 + cell
    rng = Random(seed)  # noqa: S311
    streams = LHCalibrationStreams(n, 7)
    truth = float(genextreme.isf(0.01, shape, loc=20.0, scale=1.0))
    blocks: list[list[int]] = []
    rows: list[dict[int, Outcome]] = []
    for i in range(BLOCKS):
        records = [synthetic_record(rng, n, shape) for _ in range(ATTEMPTS)]
        screens = [classify(record) for record in records]
        blocks.append([first_violation(screen) for screen in screens])
        if i < SUBSET:
            rows.append(compare(records[0], screens[0], streams, truth))
    summary: Json = {
        "length": n,
        "shape": shape,
        "seed": seed,
        "truth": truth,
        "caps": {cap: {**domain_counts(blocks, cap), **paired(rows, cap)} for cap in CAPS},
    }
    ledger = [{cap: asdict(result) for cap, result in row.items()} for row in rows]
    write_json(root / f"cell-{cell}.json", {"summary": summary, "first_violation": blocks, "subset": ledger})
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
