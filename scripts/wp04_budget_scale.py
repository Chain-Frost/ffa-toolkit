"""Prospective paired fixed-H bootstrap sensitivity check, outside routine CI."""

import argparse
import json
import os
from collections.abc import Iterator
from itertools import product
from math import isclose
from pathlib import Path
from random import Random

from scripts.wp04_operational_audit import (
    THREADS,
    Json,
    bootstrap_ledger,
    fixed_settings,
    run_case,
    with_bootstrap,
)
from scripts.wp04_operational_reference import arr_quantile, synthetic_record
from scripts.wp04_short_records import read_case
from scripts.wp04_tail_coverage import Outcome, audit, summarize

CELLS = tuple(product((20, 60), (-0.2, 0.3)))
RECORDS = 64
# Each entry specifies number of refits, flow multiplier, absolute tolerance (m³/s).
DESIGNS = tuple((budget, scale, tolerance) for budget in (48, 192) for scale, tolerance in ((1, 1), (10, 1), (10, 10)))


def records(cell: int) -> Iterator[tuple[int, tuple[float, ...]]]:
    n, shape = CELLS[cell]
    rng = Random(202713000 + cell)  # noqa: S311
    for i in range(RECORDS):
        yield i, synthetic_record(rng, n, shape)


def case(
    root: Path, cell: int, i: int, design: tuple[int, int, int], flows: tuple[float, ...]
) -> tuple[Path, tuple[float, ...], Json]:
    budget, scale, tolerance = design
    base = {**fixed_settings(False), "lh_shift": 0, "non_exceedance_probabilities": [0.99]}
    settings = with_bootstrap(base, budget, seed=202714000 + 1000 * cell + i, tolerance=float(tolerance))
    return root / f"{cell}-{i:03d}-{budget}-{scale}-{tolerance}", tuple(scale * v for v in flows), settings


def run(root: Path) -> None:
    if any(os.getenv(name) != "1" for name in THREADS):
        message = f"Set each of {THREADS} to 1 before launching Python"
        raise ValueError(message)
    root.mkdir()
    for cell in range(len(CELLS)):
        for i, flows in records(cell):
            for design in DESIGNS:
                run_case(*case(root, cell, i, design, flows), mode="warm")


def audit_record(root: Path, cell: int, i: int, flows: tuple[float, ...]) -> list[Outcome]:
    outcomes: list[Outcome] = []
    truth = arr_quantile(0.99, CELLS[cell][1])
    prefixes: dict[int, list[Json]] = {}
    for design in DESIGNS:
        budget, scale, tolerance = design
        path, values, settings = case(root, cell, i, design, flows)
        result = read_case(path, values, settings)
        row = audit(result, values, settings, scale * truth, attempts=budget, tolerance=tolerance)
        if result.report is None or row.error is None:
            raise ValueError(path)
        prefix = bootstrap_ledger(result.report)[:48]
        if prefixes.setdefault(scale, prefix) != prefix:
            message = f"{path}: inconsistent initial failure ledger"
            raise ValueError(message)
        error = row.error / scale
        if outcomes and not isclose(outcomes[0].error or 0, error, abs_tol=1e-8, rel_tol=0):
            message = f"{path}: point estimate changed after rescaling"
            raise ValueError(message)
        outcomes.append(Outcome(row.status, error, row.covers, row.failures, row.below_truth))
    return outcomes


def paired_summary(rows: list[list[Outcome]], a: int, b: int) -> Json:
    return {
        "from": DESIGNS[a],
        "to": DESIGNS[b],
        "gained": sum(r[a].covers is None and r[b].covers is not None for r in rows),
        "lost": sum(r[a].covers is not None and r[b].covers is None for r in rows),
        "changed_coverage_when_both_issued": sum(
            r[a].covers is not None and r[b].covers is not None and r[a].covers != r[b].covers for r in rows
        ),
    }


def report_cell(root: Path, cell: int) -> Json:
    rows = [audit_record(root, cell, i, flows) for i, flows in records(cell)]
    return {
        "years": CELLS[cell][0],
        "shape": CELLS[cell][1],
        "designs": [{"design": d, **summarize([r[j] for r in rows])} for j, d in enumerate(DESIGNS)],
        "paired": [paired_summary(rows, a, b) for a, b in ((0, 3), (1, 4), (0, 1), (3, 4), (0, 2), (3, 5))],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "report"))
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    root = Path(args.root).resolve()
    if args.action == "run":
        run(root)
    else:
        print(json.dumps([report_cell(root, j) for j in range(len(CELLS))], indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
