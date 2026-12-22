"""Opt-in matched coverage study with independent replay of bootstrap publication gates."""

import argparse
import json
import os
from collections import Counter
from collections.abc import Iterator
from math import isclose
from pathlib import Path
from random import Random
from typing import cast

from scipy.stats import genextreme

from ffa_methods.estimators.gev_lh import fit_gev_lh
from scripts.wp04_operational_audit import (
    THREADS,
    Json,
    bootstrap_ledger,
    diagnostics,
    fixed_settings,
    points,
    report_settings,
    run_case,
    settings_selected,
    with_bootstrap,
)
from scripts.wp04_operational_reference import arr_quantile, endpoint_reference, synthetic_record
from scripts.wp04_short_records import failure_type, read_case
from scripts.wp04_tail_coverage import ATTEMPTS, Outcome, audit, summarize


def pairs() -> Iterator[tuple[tuple[float, ...], Json, Json]]:
    rng = Random(2027122300)  # noqa: S311
    fixed = {**fixed_settings(False), "lh_shift": 0}
    selected = settings_selected()
    for i in range(8):
        configs = [
            with_bootstrap({**cfg, "non_exceedance_probabilities": [0.99]}, ATTEMPTS, seed=2027122400 + i)
            for cfg in (fixed, selected)
        ]
        yield synthetic_record(rng, 40, 0.0), configs[0], configs[1]


def run(root: Path) -> None:
    if any(os.getenv(name) != "1" for name in THREADS):
        msg = f"set each of {THREADS} to 1 before starting Python"
        raise ValueError(msg)
    root.mkdir()
    for index, (values, fixed, selected) in enumerate(pairs()):
        for label, settings in (("fixed", fixed), ("selected", selected)):
            run_case(root / f"{label}-{index}", values, settings, mode="warm")


def replay(report: Json, values: tuple[float, ...], *, selected: bool) -> dict[int, float]:
    """Recreate successful draws conditional on reported reselections, without rerunning calibration."""
    settings = report_settings(report)
    rng = Random(int(str(settings["bootstrap_seed"])))  # noqa: S311
    fit = fit_gev_lh(values, shift=cast(int, settings["lh_shift"]))
    counts: Counter[int] = Counter()
    draws: dict[int, float] = {}
    for index, row in enumerate(bootstrap_ledger(report)):
        record = tuple(arr_quantile(max(rng.random(), 2**-53), fit.shape, fit.location, fit.scale) for _ in values)
        if row["failure_stage"] is not None:
            continue
        shift = row["selected_h"] if selected else 0
        if type(shift) is not int or shift not in range(5):
            msg = "invalid shift on successful bootstrap attempt"
            raise ValueError(msg)
        counts[shift] += 1
        refit = fit_gev_lh(record, shift=shift)
        draws[index] = float(genextreme.isf(0.01, refit.shape, loc=refit.location, scale=refit.scale))
    if selected:
        diag = diagnostics(report)
        if any(diag[f"bootstrap_successful_h{h}"] != counts[h] for h in range(5)):
            msg = "successful H counts disagree with the attempt ledger"
            raise ValueError(msg)
    return draws


def check_endpoints(report: Json, status: str, draws: list[float]) -> None:
    """Audit zero-failure and endpoint gates with explicit binomial sums."""
    if len(draws) < ATTEMPTS:
        if status != "failure_fraction":
            msg = "refit failure did not withhold interval"
            raise ValueError(msg)
        return
    passed = True
    for index, (side, p) in enumerate((("lower", 0.1), ("upper", 0.9)), start=1):
        reference = endpoint_reference(draws, p)
        if reference is None:
            msg = "expected finite endpoint ranks for 48 successful refits"
            raise ValueError(msg)
        point, low, high = reference
        passed &= max(point - low, high - point) <= 1.0
        if status == "published":
            diag = diagnostics(report)
            actual = (
                cast(float, points(report)[index]["value"]),
                diag[f"bootstrap_f=0.99_{side}_mc_lower"],
                diag[f"bootstrap_f=0.99_{side}_mc_upper"],
            )
            if any(not isclose(a, b, rel_tol=0, abs_tol=1e-8) for a, b in zip(actual, reference, strict=True)):
                msg = "bootstrap endpoint or numerical bound differs from replay"
                raise ValueError(msg)
    if status != ("published" if passed else "endpoint_precision"):
        msg = "publication decision differs from replay"
        raise ValueError(msg)


def compare_refits(ledger: list[Json], fixed_draws: dict[int, float], selected_draws: dict[int, float]) -> int:
    """Compare matched H=0 attempts by index, including gaps left by withheld draws."""
    common = 0
    for j, value in selected_draws.items():
        if ledger[j]["selected_h"] == 0:
            if fixed_draws.get(j) != value:
                msg = "paired H=0 refit differs at a common attempt"
                raise ValueError(msg)
            common += 1
    return common


def paired_summary(root: Path) -> Json:
    truth = arr_quantile(0.99, 0.0)
    fixed_results: list[Outcome] = []
    selected_results: list[Outcome] = []
    shifts: Counter[int] = Counter()
    failures: Counter[str] = Counter()
    matched = common = 0
    for index, (values, fixed, selected) in enumerate(pairs()):
        fixed_run = read_case(root / f"fixed-{index}", values, fixed)
        selected_run = read_case(root / f"selected-{index}", values, selected)
        fixed_results.append(audit(fixed_run, values, fixed, truth))
        selected_results.append(audit(selected_run, values, selected, truth))
        if fixed_run.report is None:
            msg = "fixed comparator missing"
            raise ValueError(msg)
        fixed_draws = replay(fixed_run.report, values, selected=False)
        check_endpoints(fixed_run.report, fixed_results[-1].status, list(fixed_draws.values()))
        report = selected_run.report
        if report is None or selected_results[-1].error is None:
            continue
        selected_draws = replay(report, values, selected=True)
        check_endpoints(report, selected_results[-1].status, list(selected_draws.values()))
        ledger = bootstrap_ledger(report)
        for row in ledger:
            if row["failure_stage"] is None:
                shifts[cast(int, row["selected_h"])] += 1
            else:
                failures[failure_type(row)] += 1
        if report_settings(report)["lh_shift"] == 0:
            if fixed_results[-1].error != selected_results[-1].error:
                msg = "paired H=0 point estimates differ"
                raise ValueError(msg)
            matched += 1
            common += compare_refits(ledger, fixed_draws, selected_draws)
    return {
        "truth": truth,
        "fixed": summarize(fixed_results),
        "selected": summarize(selected_results),
        "matched_original_h0": matched,
        "matched_h0_attempts": common,
        "successful_reselections": dict(shifts),
        "failed_reselections": dict(failures),
        "paired_statuses": dict(
            Counter(f"{a.status}/{b.status}" for a, b in zip(fixed_results, selected_results, strict=True))
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.audit:
        print(json.dumps(paired_summary(args.root), allow_nan=False, indent=2))
    else:
        run(args.root)
