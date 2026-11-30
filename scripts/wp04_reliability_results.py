"""Summarize the complete frozen WP04 selection, interval and profiling receipts without running fits."""

import argparse
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path
from typing import cast

from ffa_methods.estimators.gev_lh import GEVLHFit, sample_lh_moments, theoretical_gev_lh_moments
from scripts.wp04_operational_audit import (
    CUTOFFS,
    Json,
    bootstrap_ledger,
    points,
    read_json,
    report_settings,
    summarize_scores,
    write_json,
)
from scripts.wp04_operational_checks import Score, refusal_category
from scripts.wp04_operational_reference import candidate_reference, wilson
from scripts.wp04_reliability_bootstrap import CELLS, Work, workloads
from scripts.wp04_reliability_selection import SEEDS, SHAPES


def require(condition: bool, detail: object) -> None:
    if not condition:
        raise ValueError(detail)


def fraction(events: int, total: int) -> Json:
    return asdict(wilson(events, total))


def pairs(a: list[Score], b: list[Score], *, compare_seeds: bool = False) -> Json:
    paired = list(zip(a, b, strict=True))
    joint = [(x, y) for x, y in paired if x.category == y.category == "admitted"]
    discord = sum((x.category == "admitted") != (y.category == "admitted") for x, y in paired)
    disagreements = sum(x.selected != y.selected for x, y in joint)
    limits = wilson(disagreements, len(joint))
    result: Json = {
        "admission_disagreement": fraction(discord, len(paired)),
        "selected_h_disagreement": asdict(limits),
    }
    if compare_seeds:
        result["stable_screen"] = disagreements == 0 and limits.upper is not None and limits.upper <= 0.05
    return result


def first_three_candidate(values: tuple[float, ...], row: Json) -> Json:
    h, shape = cast(int, row["h"]), cast(float, row["shape"])
    first, second, skew, kurt = sample = sample_lh_moments(values, shift=h)
    unit = theoretical_gev_lh_moments(0, 1, shape, shift=h)
    scale = second / unit[1]
    location = first - scale * unit[0]
    fitted = theoretical_gev_lh_moments(location, scale, shape, shift=h)
    residual = kurt / second - fitted[3] / fitted[1]
    fit = GEVLHFit(h, location, scale, shape, sample, fitted, residual)
    ref = candidate_reference(values, h, shape)
    error = max(
        abs(skew / second - ref.sample_skew),
        abs(kurt / second - ref.sample_kurtosis),
        abs(fitted[2] / fitted[1] - ref.fitted_skew),
        abs(fitted[3] / fitted[1] - ref.fitted_kurtosis),
        abs(ref.fitted_skew - ref.sample_skew),
    )
    point_error = abs(fit.quantile(0.9) - ref.point)
    return {
        "h": h,
        "shape": shape,
        "installed_residual": residual,
        "reference_residual": ref.sample_kurtosis - ref.fitted_kurtosis,
        "reference_point": ref.point,
        "maximum_ratio_error": error,
        "point_error": point_error,
        "z": row.get("z"),
        "abs_z_lower": row.get("abs_z_lower"),
        "abs_z_upper": row.get("abs_z_upper"),
        "within_tolerances": error <= 1e-9 and point_error <= 1e-8,
    }


def first_three(root: Path) -> list[Json]:
    rows: list[Json] = []
    for path in sorted(root.glob("*/*/independent.json")):
        origin = read_json(path.parents[1] / "record.json")
        case = read_json(path)
        values = tuple(cast(list[float], origin["values"]))
        candidates = [first_three_candidate(values, r) for r in cast(list[Json], case["candidates"])]
        require(cast(int, origin["index"]) < 3 and len(candidates) == 5, path)
        rows.append(
            {"case": path.parent.relative_to(root).as_posix(), "score": case["score"], "candidates": candidates}
        )
    require(len(rows) == 144, "incomplete first-three replay evidence")
    return rows


def selection_cell(root: Path, n: int, j: int, shape: float) -> Json:
    cell = f"n{n}-seed{2026121100 + 10 * n + j}"
    streams: dict[tuple[int, float], list[Score]] = {(s, c): [] for s in SEEDS for c in CUTOFFS}
    patterns: Counter[str] = Counter()
    for index in range(100):
        origin = root / f"{cell}-{index:03d}"
        patterns[str(read_json(origin / "record.json")["pattern"])] += 1
        for (seed, cutoff), scores in streams.items():
            case = origin / f"{seed}-{cutoff}"
            audit = read_json(case / "audit.json")
            require(audit["errors"] == [], case)
            fields = cast(Json, audit["score"])
            if index < 3:
                require(read_json(case / "independent.json")["score"] == fields, case)
            scores.append(
                Score(
                    str(fields["category"]),
                    cast(int | None, fields["selected"]),
                    tuple(cast(list[bool], fields["rejected"])),
                )
            )
    summaries: dict[str, Json] = {}
    for (seed, cutoff), scores in streams.items():
        summary = summarize_scores(scores, patterns["00000"])
        ref = wilson(sum(s.category != "admitted" for s in scores), len(scores))
        require(ref.upper is not None and ref.lower is not None, cell)
        summary["refusal_screen"] = (
            "low" if cast(float, ref.upper) <= 0.1 else "high" if cast(float, ref.lower) > 0.1 else "indeterminate"
        )
        summaries[f"{seed}/{cutoff}"] = summary
    return {
        "n": n,
        "shape": shape,
        "patterns": dict(patterns),
        "streams": summaries,
        "seed_pairs": {str(c): pairs(streams[SEEDS[0], c], streams[SEEDS[1], c], compare_seeds=True) for c in CUTOFFS},
        "cutoff_pairs": {str(s): pairs(streams[s, CUTOFFS[0]], streams[s, CUTOFFS[1]]) for s in SEEDS},
    }


def interval_origin(work: Work) -> tuple[Json, Json, list[Json]]:
    audit = read_json(work.path / "audit.json")
    require(audit["errors"] == [], work.path)
    cli = work.path / str(audit["invocation"])
    report_path = cli / "report/results.json"
    report = read_json(report_path) if report_path.is_file() else None
    outcome = str(audit["refusal_code"] if audit["status"] == "refused" else audit["status"])
    if outcome == "outer_refusal":
        outcome = f"outer_{refusal_category(str(audit['reason']))}"
    outer = (
        {
            "point": points(report)[:1],
            "parameters": report["parameters"],
            "h": report_settings(report)["lh_shift"],
            "diagnostics": [
                d for d in cast(list[Json], report["diagnostics"]) if not str(d["name"]).startswith("bootstrap")
            ],
        }
        if report is not None
        else {"reason": audit["reason"]}
    )
    attempted = work.count if report is not None and outcome != "no_pass" else 0
    journals = [read_json(p) for p in sorted(work.path.glob("attempt-*.json"))]
    require(len(journals) == attempted and [row["index"] for row in journals] == list(range(attempted)), work.path)
    if attempted and report is not None:
        require(
            bootstrap_ledger(report)
            == [{k: t[k] for k in ("selected_h", "failure_stage", "failure_reason")} for t in journals],
            work.path,
        )
    failed = sum(j["failure_stage"] is not None for j in journals)
    transitions = Counter(str(j["selected_h"]) for j in journals if j["selected_h"] is not None)
    failures = Counter(str(j["failure_stage"]) for j in journals if j["failure_stage"] is not None)
    return (
        {
            "outcome": outcome,
            "published": outcome == "completed",
            "covers": audit["covers_true"],
            "attempted": attempted,
            "failed": failed,
            "failure_fraction": failed / attempted if attempted else None,
            "outer_h": outer.get("h"),
            "reselected_h": dict(transitions),
            "failure_stages": dict(failures),
        },
        outer,
        journals,
    )


def estimate(rows: list[Json]) -> Json:
    published = sum(r["published"] is True for r in rows)
    hits = sum(r["covers"] is True for r in rows)
    require(all((r["covers"] is not None) == r["published"] for r in rows), "undefined coverage indicator")
    return {
        "outcomes": dict(Counter(str(r["outcome"]) for r in rows)),
        "publication": fraction(published, len(rows)),
        "coverage_given_publication": fraction(hits, published),
        "covering_publication": fraction(hits, len(rows)),
        "failed_per_admitted_origin": dict(
            sorted(Counter(cast(int, r["failed"]) for r in rows if r["attempted"]).items())
        ),
    }


def intervals(root: Path) -> Json:
    groups: dict[tuple[int, int], list[Json]] = defaultdict(list)
    prefixes: dict[tuple[float, ...], tuple[Json, list[Json]]] = {}
    replayed = attempted = pairs_checked = 0
    for work in workloads(root):
        row, outer, journals = interval_origin(work)
        group = groups[len(work.record), work.count]
        group.append(row)
        attempted += len(journals)
        if work.count == 200:
            old, first = prefixes.pop(work.record)
            require(old == outer and first == journals[:48], work.path)
            replayed += len(first)
            pairs_checked += 1
        elif len(group) <= 20:
            prefixes[work.record] = outer, journals
    require(
        not prefixes and pairs_checked == 40 and attempted - replayed <= 15680 and replayed <= 1920, "paired budgets"
    )
    return {
        "executed_attempts": attempted,
        "unique_attempts": attempted - replayed,
        "intentional_replays": replayed,
        "pairs_checked": pairs_checked,
        "cells": {
            str(n): {
                "shape": k,
                "b48": estimate(groups[n, 48]),
                "paired_b48": estimate(groups[n, 48][:20]),
                "paired_b200": estimate(groups[n, 200]),
                "paired_publication_transitions": dict(
                    Counter(
                        f"{a['outcome']} -> {b['outcome']}"
                        for a, b in zip(groups[n, 48][:20], groups[n, 200], strict=True)
                    )
                ),
                "origins_b48": groups[n, 48],
                "origins_b200": groups[n, 200],
            }
            for n, k in CELLS
        },
    }


def profiles(root: Path) -> list[Json]:
    rows: list[Json] = []
    for n in (20, 60):
        for count in (24, 48):
            warm, profile = (root / f"n{n}-b{count}-{mode}" for mode in ("warm", "profile"))
            results: list[tuple[bytes | None, bytes, object]] = []
            for path in (warm, profile):
                audit = read_json(path / "audit.json")
                require(audit["errors"] == [], path)
                report = path / "report/results.json"
                results.append(
                    (
                        report.read_bytes() if report.is_file() else None,
                        (path / "stderr.txt").read_bytes(),
                        read_json(path / "finished.json")["status"],
                    )
                )
            require(results[0] == results[1], profile)
            rows.append(
                {
                    "n": n,
                    "b": count,
                    "warm_seconds": read_json(warm / "finished.json")["seconds"],
                    "profile_seconds": read_json(profile / "finished.json")["seconds"],
                    **read_json(profile / "audit.json"),
                }
            )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("c", "d", "profile", "first-three"))
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = Path(args.source)
    result: object
    if args.stage == "c":
        result = [selection_cell(source, n, j, k) for n in (20, 30, 60) for j, k in enumerate(SHAPES)]
    elif args.stage == "first-three":
        result = first_three(source)
    elif args.stage == "d":
        result = intervals(source)
    else:
        result = profiles(source)
    write_json(Path(args.output), result)
    if args.stage == "first-three":
        checks = [
            c["within_tolerances"] is True
            for case in cast(list[Json], result)
            for c in cast(list[Json], case["candidates"])
        ]
        require(len(checks) == 720 and all(checks), f"{checks.count(False)} candidate tolerance violations; see output")


if __name__ == "__main__":
    main()
