"""Opt-in paired short-record study. See docs/work/wp04-short-record-study.md."""

import argparse
import json
import os
from collections import Counter
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
from pathlib import Path
from random import Random
from typing import cast

from scripts.wp04_operational_audit import (
    THREADS,
    Json,
    Run,
    bootstrap_audit,
    bootstrap_ledger,
    eligibility,
    points,
    read_json,
    report_settings,
    run_case,
    score_installed,
    settings_selected,
    summarize_scores,
    with_bootstrap,
)
from scripts.wp04_operational_checks import Score, refusal_category
from scripts.wp04_operational_reference import arr_quantile, synthetic_record, wilson

SHAPES = (0.0, 0.3)
SEEDS = (7, 2026122100)
RECORDS = 96
PILOT = 16
ATTEMPTS = 48


def settings_for(cell: int, index: int, seed: int) -> Json:
    settings = settings_selected(seed)
    if index < PILOT and seed == SEEDS[0]:
        return with_bootstrap(settings, ATTEMPTS, seed=2026123000 + 100 * cell + index)
    return settings


def run(root: Path) -> None:
    """Execute all warm CLI workloads without overwriting a previous run."""
    if any(os.getenv(name) != "1" for name in THREADS):
        message = f"set each of {THREADS} to 1 before launching Python"
        raise ValueError(message)
    root = root.resolve()
    root.mkdir()
    generators = [Random(2026122000 + cell) for cell in range(len(SHAPES))]  # noqa: S311
    for index in range(RECORDS):
        for cell, shape in enumerate(SHAPES):
            values = synthetic_record(generators[cell], 25, shape)
            for seed in SEEDS:
                settings = settings_for(cell, index, seed)
                run_case(root / f"{cell}-{index:02d}-{seed}", values, settings, mode="warm")


def read_case(path: Path, values: tuple[float, ...], settings: Json) -> Run:
    """Reject absent, swapped or unmatched inputs rather than shortening denominators."""
    ams, config = path / "annual.csv", path / "settings.json"
    expected = "Year,AMS\n" + "".join(f"{1951 + i},{v:.17g}\n" for i, v in enumerate(values))
    if ams.read_text(encoding="utf-8") != expected or read_json(config) != settings:
        message = f"{path.name}: input or settings differ from protocol"
        raise ValueError(message)
    finished = read_json(path / "finished.json")
    results = path / "report" / "results.json"
    report = read_json(results) if results.is_file() else None
    if report is not None:
        provenance = cast(Json, report["provenance"])
        for name, source in (("input_sha256", ams), ("settings_sha256", config)):
            if provenance[name] != sha256(source.read_bytes()).hexdigest():
                message = f"{path.name}: {name} mismatch"
                raise ValueError(message)
    stderr = (path / "stderr.txt").read_text(encoding="utf-8")
    return Run(cast(int, finished["status"]), cast(float, finished["seconds"]), stderr, report)


@dataclass(frozen=True)
class Pilot:
    status: str
    coverage: bool | None
    failures: tuple[str, ...] | None
    selected_h: int | None = None
    successful_h_counts: tuple[int, ...] = ()


def failure_type(row: Json) -> str:
    reason = str(row["failure_reason"])
    if "no bootstrap candidate passed" in reason:
        return "no_pass"
    return f"{row['failure_stage']}:{refusal_category(reason)}"


def verify_controls(report: Json, settings: Json) -> None:
    recorded = report_settings(report)
    expected = {"critical_z": settings["critical_z"], "calibration_seed": str(settings["calibration_seed"])}
    if "bootstrap" in settings and recorded["lh_shift"] is not None:
        for field, value in cast(Json, settings["bootstrap"]).items():
            expected[f"bootstrap_{field}"] = str(value) if field == "seed" else value
    for field, value in expected.items():
        if recorded[field] != value:
            message = f"report settings mismatch for {field}"
            raise ValueError(message)


def audit_pilot(result: Run, truth: float) -> Pilot:
    audit = bootstrap_audit(result, ATTEMPTS, 1.0)
    if audit["errors"]:
        raise ValueError(audit["errors"])
    report = result.report
    if report is None:
        return Pilot(f"outer:{refusal_category(result.stderr)}", None, None)
    if audit["status"] == "no_pass":
        return Pilot("no_pass", None, None)
    ledger = bootstrap_ledger(report)
    failures = tuple(failure_type(row) for row in ledger if row["failure_reason"] is not None)
    selected = cast(int, report_settings(report)["lh_shift"])
    counts = Counter(row["selected_h"] for row in ledger if row["failure_reason"] is None)
    successful = tuple(counts[h] for h in range(5))
    if selected not in range(5) or sum(successful) + len(failures) != ATTEMPTS:
        message = "missing or invalid selected H"
        raise ValueError(message)
    if audit["status"] == "refused":
        return Pilot(str(audit["refusal_code"]), None, failures, selected, successful)
    _, lower, upper = points(report)
    lo, hi = cast(float, lower["value"]), cast(float, upper["value"])
    if not lo <= hi:
        message = "invalid interval order"
        raise ValueError(message)
    return Pilot("published", lo <= truth <= hi, failures, selected, successful)


def pilot_summary(pilot: list[Pilot]) -> Json:
    selected = [p for p in pilot if p.failures is not None]
    published = sum(p.coverage is not None for p in pilot)
    hits = sum(p.coverage is True for p in pilot)
    return {
        "outcomes": dict(Counter(p.status for p in pilot)),
        "publication": asdict(wilson(published, len(pilot))),
        "publication_given_selection": asdict(wilson(published, len(selected))),
        "coverage_given_publication": asdict(wilson(hits, published)),
        "covering_publication": asdict(wilson(hits, len(pilot))),
        "records": [
            {**asdict(p), "failure_rate": asdict(wilson(len(p.failures), ATTEMPTS)) if p.failures is not None else None}
            for p in pilot
        ],
    }


def paired_summary(first: list[Score], second: list[Score]) -> Json:
    pairs = list(zip(first, second, strict=True))
    joint = [(a, b) for a, b in pairs if a.category == b.category == "admitted"]
    discordant = sum((a.category == "admitted") != (b.category == "admitted") for a, b in pairs)
    return {
        "admission_disagreement": asdict(wilson(discordant, len(pairs))),
        "selection_disagreement": asdict(wilson(sum(a.selected != b.selected for a, b in joint), len(joint))),
    }


def summarize(root: Path, cell: int) -> Json:
    shape = SHAPES[cell]
    rng = Random(2026122000 + cell)  # noqa: S311
    truth = arr_quantile(0.9, shape)
    scores: dict[int, list[Score]] = {seed: [] for seed in SEEDS}
    pilot: list[Pilot] = []
    eligible = 0
    for index in range(RECORDS):
        values = synthetic_record(rng, 25, shape)
        in_domain = bool(eligibility(values)["eligible"])
        eligible += int(in_domain)
        for seed in SEEDS:
            settings = settings_for(cell, index, seed)
            path = root / f"{cell}-{index:02d}-{seed}"
            result = read_case(path, values, settings)
            if result.report is not None:
                verify_controls(result.report, settings)
            if "bootstrap" in settings:
                pilot.append(audit_pilot(result, truth))
                # The full exit status, publication rows and ledger were audited above.
                # Compare just the original point with the independent reference.
                if result.report is not None:
                    point = {**result.report, "results": points(result.report)[:1]}
                    result = replace(result, status=0, report=point)
            score, errors = score_installed(result, values, 1.96)
            if score.category == "admitted" and not in_domain:
                errors.append("ineligible record admitted")
            if errors:
                message = f"{path.name}: {errors}"
                raise ValueError(message)
            scores[seed].append(score)
    return {
        "shape": shape,
        "truth": truth,
        "eligibility": asdict(wilson(eligible, RECORDS)),
        "by_seed": {str(seed): summarize_scores(series, eligible) for seed, series in scores.items()},
        **paired_summary(scores[SEEDS[0]], scores[SEEDS[1]]),
        "pilot": pilot_summary(pilot),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--audit-only", action="store_true", help="Read an existing complete run without simulation.")
    args = parser.parse_args()
    if not args.audit_only:
        run(args.output)
    print(json.dumps([summarize(args.output, cell) for cell in range(len(SHAPES))], indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
