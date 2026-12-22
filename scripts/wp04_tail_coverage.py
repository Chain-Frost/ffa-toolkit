"""Opt-in study of sampling error and interval availability at 1% AEP."""

import argparse
import json
import os
from collections import Counter
from collections.abc import Iterator
from dataclasses import asdict, dataclass
from itertools import product
from math import isclose, isfinite
from pathlib import Path
from random import Random
from typing import cast

import numpy as np
from scipy.stats import genextreme

from scripts.wp04_operational_audit import (
    THREADS,
    Json,
    Run,
    bootstrap_audit,
    bootstrap_ledger,
    candidate_from_report,
    diagnostics,
    fixed_settings,
    points,
    report_settings,
    run_case,
    settings_selected,
    with_bootstrap,
)
from scripts.wp04_operational_checks import refusal_category
from scripts.wp04_operational_reference import arr_quantile, synthetic_record, wilson
from scripts.wp04_short_records import read_case, verify_controls

CELLS = tuple(product((20, 60), (-0.2, 0.0, 0.3)))
N_FIXED = 512
N_SELECTED = 16
ATTEMPTS = 48


def cases(cell: int, selected: bool) -> Iterator[tuple[str, tuple[float, ...], Json]]:
    n, k = CELLS[cell]
    rng = Random(2027010100 + cell)  # noqa: S311
    label = "selected" if selected else "fixed"
    base = settings_selected() if selected else {**fixed_settings(False), "lh_shift": 0}
    base["non_exceedance_probabilities"] = [0.99]
    for i in range(N_SELECTED if selected else N_FIXED):
        yield (
            f"{label}-{cell}-{i:03d}",
            synthetic_record(rng, n, k),
            with_bootstrap(base, ATTEMPTS, seed=2027020000 + 1000 * cell + i),
        )


def run(root: Path, cell: int, selected: bool) -> None:
    if any(os.getenv(name) != "1" for name in THREADS):
        msg = f"Set each of {THREADS} to 1 before launching Python"
        raise ValueError(msg)
    for name, values, settings in cases(cell, selected):
        run_case(root.resolve() / name, values, settings, mode="warm")


@dataclass(frozen=True)
class Outcome:
    status: str
    error: float | None
    covers: bool | None
    failures: int | None = None
    below_truth: bool | None = None


def check_selection(report: Json, values: tuple[float, ...], shift: object) -> None:
    diag = diagnostics(report)
    checked = [candidate_from_report(values, h, diag, 1.96) for h in range(5)]
    if (
        any(errors for _, _, errors in checked)
        or next((h for h, (reject, _, _) in enumerate(checked) if not reject), None) != shift
    ):
        msg = "candidate audit disagrees with selection"
        raise ValueError(msg)


def audit(
    result: Run,
    values: tuple[float, ...],
    settings: Json,
    truth: float,
    *,
    attempts: int = ATTEMPTS,
    tolerance: float = 1.0,
) -> Outcome:
    details = bootstrap_audit(result, attempts, tolerance, probability=0.99)
    if details["errors"]:
        raise ValueError(details["errors"])
    report = result.report
    selected = "calibration_seed" in settings
    if report is None:
        reason = refusal_category(result.stderr)
        if not selected or reason == "other":
            raise ValueError(result.stderr)
        return Outcome(f"outer:{reason}", None, None)
    recorded = report_settings(report)
    shift = recorded["lh_shift"]
    if selected:
        check_selection(report, values, shift)
        verify_controls(report, settings)
    elif shift != 0 or any(
        recorded[f"bootstrap_{k}"] != (str(v) if k == "seed" else v)
        for k, v in cast(Json, settings["bootstrap"]).items()
    ):
        msg = "incorrect fixed-H controls"
        raise ValueError(msg)
    if details["status"] == "no_pass":
        if not selected or shift is not None or bootstrap_ledger(report):
            msg = "invalid no-pass state"
            raise ValueError(msg)
        return Outcome("no_pass", None, None)
    if shift is None:
        msg = "bootstrap without a point estimate"
        raise ValueError(msg)
    return fitted_outcome(report, selected, details, truth)


def fitted_outcome(report: Json, selected: bool, details: Json, truth: float) -> Outcome:
    rows = points(report)
    if any(r["input_non_exceedance_probability"] != 0.99 or not isfinite(cast(float, r["value"])) for r in rows):
        msg = "missing fit or incorrect probability"
        raise ValueError(msg)
    fitted = {r["coordinate"]: cast(float, r["point_estimate"]) for r in cast(list[Json], report["parameters"])}
    expected = float(
        genextreme.isf(0.01, fitted["arr.gev.shape_k"], loc=fitted["arr.gev.location"], scale=fitted["arr.gev.scale"])
    )
    estimate = cast(float, rows[0]["value"])
    if not isclose(estimate, expected, abs_tol=1e-8, rel_tol=0):
        msg = "fitted quantile does not match the reported GEV"
        raise ValueError(msg)
    error = estimate - truth
    ledger = bootstrap_ledger(report)
    if selected and any(row["failure_stage"] is None and row["selected_h"] not in range(5) for row in ledger):
        msg = "missing bootstrap selection"
        raise ValueError(msg)
    failures = sum(row["failure_stage"] is not None for row in ledger)
    if details["status"] == "refused":
        if details["refusal_code"] not in {"endpoint_precision", "failure_fraction"}:
            msg = f"unexpected refusal: {details}"
            raise ValueError(msg)
        return Outcome(str(details["refusal_code"]), error, None, failures)
    lo, hi = (cast(float, row["value"]) for row in rows[1:])
    if lo > hi or any(row["reported_probability_level"] != 0.8 for row in rows[1:]):
        msg = "invalid interval"
        raise ValueError(msg)
    return Outcome("published", error, lo <= truth <= hi, failures, hi < truth)


def summarize(outcomes: list[Outcome]) -> Json:
    errors = [o.error for o in outcomes if o.error is not None]
    published = sum(o.covers is not None for o in outcomes)
    hits = sum(o.covers is True for o in outcomes)
    return {
        "records": len(outcomes),
        "points": len(errors),
        "median_absolute_error": float(np.median(np.abs(errors))) if errors else None,
        "signed_p10_p90": np.quantile(errors, [0.1, 0.9], method="linear").tolist() if errors else None,
        "outcomes": dict(Counter(o.status for o in outcomes)),
        "publication": asdict(wilson(published, len(outcomes))),
        "published_upper_below_truth": sum(o.below_truth is True for o in outcomes),
        "coverage_given_publication": asdict(wilson(hits, published)),
        "covering_publication": asdict(wilson(hits, len(outcomes))),
    }


def report_cell(root: Path, cell: int, selected: bool) -> Json:
    n, k = CELLS[cell]
    truth = arr_quantile(0.99, k)
    if not isclose(truth, float(genextreme.isf(0.01, k, loc=20, scale=1)), rel_tol=1e-13):
        msg = "independent generating quantiles disagree"
        raise ValueError(msg)
    outcomes: list[Outcome] = []
    for name, values, config in cases(cell, selected):
        result = read_case(root / name, values, config)
        outcomes.append(audit(result, values, config, truth))
    return {
        "years": n,
        "shape": k,
        "truth": truth,
        "selected": selected,
        **summarize(outcomes),
        "records_in_order": [asdict(o) for o in outcomes],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("method", choices=("selected", "fixed"))
    parser.add_argument("cell", type=int, choices=range(len(CELLS)))
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    selected = args.method == "selected"
    if args.audit:
        print(json.dumps(report_cell(args.root, args.cell, selected), allow_nan=False, indent=2))
    else:
        run(args.root, args.cell, selected)


if __name__ == "__main__":
    main()
