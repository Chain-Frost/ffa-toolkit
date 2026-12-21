"""Run the frozen WP04 operational protocol against a non-editable installed wheel.

Invoke as python -m scripts.wp04_operational_audit from the checkout, with all
five thread limits set before interpreter startup. Every stage requires a new
external output directory. See docs/wp04-operational-qualification-protocol.md.
"""

import argparse
import cProfile
import io
import json
import os
import platform
import pstats
import shutil
import subprocess
import sys
from collections import Counter
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import asdict, dataclass
from hashlib import sha256
from importlib.metadata import version
from importlib.util import find_spec
from math import isclose, sqrt
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter
from typing import cast

import numpy as np

from ffa_methods.cli import main as cli_main
from ffa_methods.deterministic_workflow import EXACT_ASSERTION
from ffa_methods.estimators.gev_lh import fit_gev_lh
from ffa_methods.estimators.gev_lh_calibration import calibrate_fitted_lh
from scripts.wp04_operational_checks import (
    Score,
    candidate_errors,
    independent_score,
    refusal_category,
    selected_bootstrap_replay,
)
from scripts.wp04_operational_reference import (
    arr_quantile,
    candidate_reference,
    regular_record,
    same_draw_variance,
    synthetic_record,
    wilson,
)

THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS")
SEEDS = (20261128, 20261129)
CUTOFFS = (1.96, 2.5758293035489004)
SHAPES = (-0.3, 0.0, 0.3)
Json = dict[str, object]


def write_json(path: Path, value: object) -> None:
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def read_json(path: Path) -> Json:
    return cast(Json, json.loads(path.read_text(encoding="utf-8")))


def report_settings(report: Json) -> Json:
    return cast(Json, report["settings"])


def points(report: Json) -> list[Json]:
    return cast(list[Json], report["results"])


def diagnostics(report: Json) -> dict[str, float]:
    return {cast(str, row["name"]): cast(float, row["value"]) for row in cast(list[Json], report["diagnostics"])}


def settings_selected(seed: int = 7, cutoff: float = 1.96) -> Json:
    return {
        "schema_version": "ffa-gev-selected-h/1",
        "estimator": "gev_lh_selected_h",
        "critical_z": cutoff,
        "calibration_seed": seed,
        "discharge_unit": "m3/s",
        "year_definition": "calendar",
        "source_classification": EXACT_ASSERTION,
        "non_exceedance_probabilities": [0.9],
    }


def with_bootstrap(
    settings: Json, count: int, seed: int = 42, confidence: float = 0.8, failures: float = 0.0, tolerance: float = 1.0
) -> Json:
    return {
        **settings,
        "bootstrap": {
            "replications": count,
            "seed": seed,
            "confidence": confidence,
            "maximum_failure_fraction": failures,
            "endpoint_tolerance": tolerance,
        },
    }


def fixed_settings(ordinary: bool) -> Json:
    settings = settings_selected()
    del settings["critical_z"]
    del settings["calibration_seed"]
    if ordinary:
        settings.update(schema_version="ffa-ordinary-lmoments/1", estimator="gumbel_lmoments")
    else:
        settings.update(schema_version="ffa-gev-fixed-h/1", estimator="gev_lh_fixed_h", lh_shift=1)
    return settings


@dataclass(frozen=True, slots=True)
class Run:
    status: int
    seconds: float
    stderr: str
    report: Json | None


def invoke_warm(args: list[str], profiler: cProfile.Profile | None) -> tuple[int, str, str]:
    stdout, stderr = io.StringIO(), io.StringIO()
    with redirect_stdout(stdout), redirect_stderr(stderr):
        try:
            code = cli_main(args) if profiler is None else profiler.runcall(cli_main, args)
        except SystemExit as exc:
            code = exc.code if isinstance(exc.code, int) else 1
    return code, stdout.getvalue(), stderr.getvalue()


def run_case(path: Path, values: tuple[float, ...], settings: Json, *, mode: str = "fresh") -> Run:
    path.mkdir()
    ams, config, target = path / "annual.csv", path / "settings.json", path / "report"
    ams.write_text(
        "Year,AMS\n" + "".join(f"{1951 + i},{value:.17g}\n" for i, value in enumerate(values)),
        encoding="utf-8",
    )
    write_json(config, settings)
    args = ["fit", "--ams", str(ams), "--settings", str(config), "--output", str(target)]
    command = [sys.executable, "-I", "-m", "ffa_methods", *args]
    write_json(path / "started.json", {"command": command, "mode": mode})
    profiler = cProfile.Profile() if mode == "profile" else None
    started = perf_counter()
    if mode == "fresh":
        process = subprocess.run(
            command, capture_output=True, text=True, encoding="utf-8", errors="replace", check=False
        )
        status, stdout, stderr = process.returncode, process.stdout, process.stderr
    else:
        status, stdout, stderr = invoke_warm(args, profiler)
    seconds = perf_counter() - started
    (path / "stdout.txt").write_text(stdout, encoding="utf-8")
    (path / "stderr.txt").write_text(stderr, encoding="utf-8")
    write_json(path / "finished.json", {"status": status, "seconds": seconds})
    if profiler is not None:
        profiler.dump_stats(str(path / "profile.pstats"))
        with (path / "profile.txt").open("x", encoding="utf-8") as stream:
            stats = pstats.Stats(profiler, stream=stream)
            stats.sort_stats("cumulative").print_stats(30)
            stats.sort_stats("time").print_stats(30)
    report_path = target / "results.json"
    return Run(status, seconds, stderr, read_json(report_path) if report_path.is_file() else None)


def candidate_from_report(
    values: tuple[float, ...], h: int, diag: dict[str, float], cutoff: float
) -> tuple[bool, float, list[str]]:
    fields = {name.removeprefix(f"h{h}_"): value for name, value in diag.items() if name.startswith(f"h{h}_")}
    ref = candidate_reference(values, h, fields["shape_k"])
    residual = ref.sample_kurtosis - ref.fitted_kurtosis
    variance = fields["conditional_variance"]
    z = residual / sqrt(variance)
    lo, hi = abs(residual) / sqrt(fields["variance_upper"]), abs(residual) / sqrt(fields["variance_lower"])
    schur = fields["kurtosis_variance"] - fields["skew_kurtosis_covariance"] ** 2 / fields["skew_variance"]
    errors = [
        f"H={h} {name} mismatch"
        for name in ("sample_skew", "sample_kurtosis", "fitted_skew", "fitted_kurtosis")
        if abs(fields[name] - cast(float, getattr(ref, name))) > 1e-9
    ]
    if abs(ref.sample_skew - ref.fitted_skew) > 1e-9 or abs(z - fields["z"]) > 1e-9:
        errors.append(f"H={h} skew matching or z mismatch")
    if abs(schur - variance) / variance > 1e-9 or lo <= cutoff < hi:
        errors.append(f"H={h} covariance or unresolved cutoff")
    rejected = abs(z) > cutoff
    if bool(fields["passes_cutoff"]) == rejected:
        errors.append(f"H={h} rejection mismatch")
    if (fields["variance_upper"] - variance) / variance > 0.02 or fields["calibration_count"] != 200_000:
        errors.append(f"H={h} variance precision/budget mismatch")
    return rejected, ref.point, errors


def score_installed(run: Run, values: tuple[float, ...], cutoff: float) -> tuple[Score, list[str]]:
    if run.report is None:
        category = refusal_category(run.stderr)
        errors = [] if run.status == 2 and category != "other" else ["unclassified installed refusal or I/O failure"]
        return Score(category, None), errors
    report = run.report
    diag = diagnostics(report)
    checked = [candidate_from_report(values, h, diag, cutoff) for h in range(5)]
    rejected = tuple(row[0] for row in checked)
    selected = next((h for h, reject in enumerate(rejected) if not reject), None)
    errors = [error for row in checked for error in row[2]]
    if report_settings(report)["lh_shift"] != selected or run.status != 0:
        errors.append("installed selection or status mismatch")
    if set(cast(Json, report["candidate_gev_support"])) != set("01234"):
        errors.append("missing candidate support")
    result = points(report)
    if selected is None:
        if result:
            errors.append("no-pass report has quantiles")
    elif len(result) != 1 or abs(cast(float, result[0]["value"]) - checked[selected][1]) > 1e-8:
        errors.append("selected point quantile mismatch")
    return Score("admitted", selected, rejected), errors


def eligibility(values: tuple[float, ...]) -> Json:
    try:
        shapes = [fit_gev_lh(values, shift=h).shape for h in range(5)]
    except (ValueError, ArithmeticError) as exc:
        return {"eligible": False, "reason": str(exc)}
    return {"eligible": all(-0.8 <= k <= 0.6 for k in shapes) and min(values) > 0, "shapes": shapes}


def summarize_scores(scores: list[Score], eligible: int) -> Json:
    admitted = [s for s in scores if s.category == "admitted"]
    refused = len(scores) - len(admitted)
    return {
        "refusal": asdict(wilson(refused, len(scores))),
        "refusal_categories": dict(Counter(s.category for s in scores if s.category != "admitted")),
        "eligible_count": eligible,
        "eligible_refusal": asdict(wilson(eligible - len(admitted), eligible)) if eligible >= len(admitted) else None,
        "rejection_by_h_given_admission": [
            asdict(wilson(sum(s.rejected[h] for s in admitted), len(admitted))) for h in range(5)
        ],
        "selected_h_given_admission": {
            str(h): asdict(wilson(sum(s.selected == h for s in admitted), len(admitted))) for h in (0, 1, 2, 3, 4, None)
        },
    }


def screen_cell(path: Path, n: int, i: int) -> Json:
    rng = Random(2026120100 + 10 * n + i)  # noqa: S311  # Frozen synthetic record stream.
    scores: dict[tuple[int, float], list[Score]] = {(seed, cutoff): [] for seed in SEEDS for cutoff in CUTOFFS}
    eligible = 0
    errors: list[str] = []
    path.mkdir()
    for index in range(20):
        values = synthetic_record(rng, n, SHAPES[i])
        info = eligibility(values)
        eligible += int(bool(info["eligible"]))
        write_json(path / f"record-{index:02d}.json", {"values": values, **info})
        for (seed, cutoff), stream_scores in scores.items():
            target = path / f"record-{index:02d}-{seed}-{cutoff}"
            run = run_case(target, values, settings_selected(seed, cutoff))
            actual, issues = score_installed(run, values, cutoff)
            stream_scores.append(actual)
            if actual.category == "admitted" and not info["eligible"]:
                issues.append("ineligible record admitted")
            if index == 0:
                expected, rows = independent_score(values, seed, cutoff)
                issues.extend(candidate_errors(rows))
                if expected != actual:
                    issues.append("independent decision replay mismatch")
                write_json(target / "independent.json", {"score": asdict(expected), "candidates": rows})
            write_json(target / "audit.json", {"score": asdict(actual), "errors": issues})
            errors.extend(f"{target.name}: {error}" for error in issues)
    paired: dict[str, object] = {}
    for cutoff in CUTOFFS:
        pairs = [
            (a, b)
            for a, b in zip(scores[SEEDS[0], cutoff], scores[SEEDS[1], cutoff], strict=True)
            if a.category == b.category == "admitted"
        ]
        paired[str(cutoff)] = asdict(wilson(sum(a.selected != b.selected for a, b in pairs), len(pairs)))
    return {
        "n": n,
        "shape": SHAPES[i],
        "domain_or_input_refusal": asdict(wilson(20 - eligible, 20)),
        "streams": {f"{seed}/{cutoff}": summarize_scores(s, eligible) for (seed, cutoff), s in scores.items()},
        "paired_disagreement": paired,
        "errors": errors,
    }


def screen(root: Path) -> None:
    for n in (30, 50):
        for i in range(3):
            cell = screen_cell(root / f"n{n}-shape{i}", n, i)
            write_json(root / f"n{n}-shape{i}.json", cell)


def covariance(root: Path) -> None:
    for n, shape, h in ((30, -0.3, 0), (50, 0.0, 2), (50, 0.3, 4)):
        seed = 2026120200 + h
        ref = same_draw_variance(n, shape, h, seed)
        row: Json = {"n": n, "shape": shape, "h": h, "seed": seed, "reference_variance": ref}
        try:
            cal = calibrate_fitted_lh(n, shape, h, seed=seed)
            actual = cal.covariance.conditional_variance
            error = abs(actual - ref) / ref
            row.update(
                actual=actual,
                lower=cal.variance_lower,
                upper=cal.variance_upper,
                relative_error=error,
                passed=error <= 1e-9,
            )
        except (ValueError, ArithmeticError) as exc:
            row.update(refusal=str(exc), passed=False)
        write_json(root / f"n{n}-h{h}.json", row)


def bootstrap_ledger(report: Json) -> list[Json]:
    return cast(list[Json], json.loads(cast(str, report_settings(report)["bootstrap_attempts"])))


def ledger_errors(settings: Json, ledger: list[Json], failed: int, count: int) -> list[str]:
    errors: list[str] = []
    if any((row["failure_stage"] is None) != (row["failure_reason"] is None) for row in ledger):
        errors.append("inconsistent failure reason/stage")
    if settings["bootstrap_interval_target"] != "conditional_on_successful_refits":
        errors.append("unexpected interval target")
    must_refuse = failed == count or failed / count > cast(float, settings["bootstrap_maximum_failure_fraction"])
    if must_refuse != (settings.get("bootstrap_refusal_code") == "failure_fraction"):
        errors.append("failure-fraction gate mismatch")
    return errors


def publication_errors(
    report: Json, exit_status: int, status: object, tolerance: float, *, probability: float = 0.9
) -> list[str]:
    sides = [point["probability_limit_side"] for point in points(report)]
    if status == "refused":
        return (
            []
            if exit_status == 2 and sides == [None]
            else ["refused interval did not preserve only the point fit with exit 2"]
        )
    if status != "completed":
        return ["unexpected bootstrap status"]
    if exit_status != 0 or sides != [None, "lower", "upper"]:
        return ["published interval has incorrect exit or rows"]
    diag = diagnostics(report)
    errors: list[str] = []
    for side, point in zip(("lower", "upper"), points(report)[1:], strict=True):
        estimate = cast(float, point["value"])
        lo, hi = (diag[f"bootstrap_f={probability}_{side}_mc_{bound}"] for bound in ("lower", "upper"))
        if not lo <= estimate <= hi or max(estimate - lo, hi - estimate) > tolerance:
            errors.append(f"{side} endpoint precision exceeded")
    return errors


def bootstrap_audit(run: Run, count: int, tolerance: float, *, probability: float = 0.9) -> Json:
    if run.report is None:
        return {"status": "outer_refusal", "reason": run.stderr, "errors": [] if run.status == 2 else ["bad exit"]}
    report = run.report
    settings = report_settings(report)
    status = settings["bootstrap_status"]
    if status == "unavailable_without_selected_fit":
        errors = (
            []
            if run.status == 2
            and settings["lh_shift"] is None
            and settings["bootstrap_attempted"] == settings["bootstrap_failed"] == settings["bootstrap_successful"] == 0
            and not bootstrap_ledger(report)
            and not points(report)
            else ["bad no-pass report"]
        )
        return {"status": "no_pass", "errors": errors}
    ledger = bootstrap_ledger(report)
    failed = sum(row["failure_stage"] is not None for row in ledger)
    errors: list[str] = []
    if len(ledger) != count or settings["bootstrap_attempted"] != count or settings["bootstrap_failed"] != failed:
        errors.append("incomplete or inconsistent attempt ledger")
    if settings["bootstrap_successful"] != count - failed:
        errors.append("inconsistent successful count")
    errors.extend(ledger_errors(settings, ledger, failed, count))
    errors.extend(publication_errors(report, run.status, status, tolerance, probability=probability))
    return {
        "status": status,
        "refusal_code": settings.get("bootstrap_refusal_code"),
        "failed": asdict(wilson(failed, count)),
        "errors": errors,
    }


def compare_replay(run: Run, expected: Json, ledger: list[Json], point: float, count: int) -> list[str]:
    if run.report is None:
        return ["missing regular-record bootstrap report"]
    report = run.report
    errors: list[str] = []
    if bootstrap_ledger(report)[: min(count, 48)] != ledger[: min(count, 48)]:
        errors.append("ordered attempt prefix differs from independent replay")
    if not points(report) or points(report)[0]["value"] != point:
        errors.append("point fit changed under bootstrap")
    settings = report_settings(report)
    actual = (
        settings.get("bootstrap_refusal_code")
        if settings["bootstrap_status"] == "refused"
        else settings["bootstrap_status"]
    )
    if expected["status"] != actual:
        errors.append("publication gate differs from independent replay")
    if actual == expected["status"] == "completed":
        diag = diagnostics(report)
        endpoints = cast(list[tuple[float, float, float]], expected["endpoints"])
        for side, p, reference in zip(("lower", "upper"), points(report)[1:], endpoints, strict=True):
            measured = (
                cast(float, p["value"]),
                diag[f"bootstrap_f=0.9_{side}_mc_lower"],
                diag[f"bootstrap_f=0.9_{side}_mc_upper"],
            )
            if any(not isclose(a, b, abs_tol=1e-8, rel_tol=0) for a, b in zip(measured, reference, strict=True)):
                errors.append(f"{side} independent endpoint mismatch")
    return errors


def bootstrap(root: Path) -> None:
    values = regular_record(50)
    point_run = run_case(root / "point", values, settings_selected())
    if point_run.report is None:
        msg = "regular-record point fit refused; retain the failed case"
        raise RuntimeError(msg)
    point = cast(float, points(point_run.report)[0]["value"])
    runs: dict[int, Run] = {}
    for count in (4, 24, 48, 200):
        config = (
            with_bootstrap(settings_selected(), count, confidence=0.5, failures=0.25, tolerance=2.0)
            if count == 24
            else with_bootstrap(settings_selected(), count)
        )
        run = run_case(root / f"selected-{count}", values, config)
        runs[count] = run
        write_json(root / f"selected-{count}-audit.json", bootstrap_audit(run, count, 2.0 if count == 24 else 1.0))
    for ordinary in (True, False):
        label = "ordinary" if ordinary else "fixed"
        run = run_case(root / label, values, with_bootstrap(fixed_settings(ordinary), 200))
        write_json(root / f"{label}-audit.json", bootstrap_audit(run, 200, 1.0))
    replay = selected_bootstrap_replay()
    write_json(root / "selected-replay.json", replay)
    prefixes = cast(dict[str, Json], replay["prefixes"])
    ledger = cast(list[Json], replay["attempts"])
    errors = cast(list[str], replay["errors"]).copy()
    for count in (4, 24, 48, 200):
        expected = prefixes.get(str(count), {"status": "failure_fraction"})
        errors.extend(f"B={count}: {error}" for error in compare_replay(runs[count], expected, ledger, point, count))
    report_200, report_48 = runs[200].report, runs[48].report
    if (
        report_200 is not None
        and report_48 is not None
        and bootstrap_ledger(report_200)[:48] != bootstrap_ledger(report_48)
    ):
        errors.append("48/200 installed attempt prefix mismatch")
    if {k: v["status"] for k, v in prefixes.items()} != {
        "4": "endpoint_count",
        "24": "completed",
        "48": "failure_fraction",
    }:
        errors.append("previously accepted 4/24/48 publication outcomes changed")
    write_json(root / "replay-comparison.json", {"errors": errors})


def coverage(root: Path) -> None:
    rng = Random(2026120300)  # noqa: S311  # Frozen independent outer records.
    true = arr_quantile(0.9, 0.0)
    published = covered = 0
    outcomes: Counter[str] = Counter()
    for index in range(20):
        values = synthetic_record(rng, 50, 0.0)
        run = run_case(
            root / f"outer-{index:02d}", values, with_bootstrap(settings_selected(), 48, seed=2026120400 + index)
        )
        audit = bootstrap_audit(run, 48, 1.0)
        outcomes[str(audit["status"])] += 1
        if audit["status"] == "completed" and run.report is not None:
            interval = points(run.report)
            hit = cast(float, interval[1]["value"]) <= true <= cast(float, interval[2]["value"])
            published += 1
            covered += int(hit)
            audit["covers_true"] = hit
        else:
            audit["covers_true"] = None
        write_json(root / f"outer-{index:02d}-audit.json", audit)
    write_json(
        root / "coverage.json",
        {
            "true_quantile": true,
            "outcomes": dict(outcomes),
            "publication": asdict(wilson(published, 20)),
            "coverage_given_publication": asdict(wilson(covered, published)),
            "covering_publication": asdict(wilson(covered, 20)),
        },
    )


def time_summary(runs: list[Run]) -> Json:
    seconds = [run.seconds for run in runs]
    return {
        "seconds": seconds,
        "median": median(seconds),
        "min": min(seconds),
        "max": max(seconds),
        "exits": [r.status for r in runs],
    }


def benchmark(root: Path) -> None:
    for n in (20, 50, 60):
        values = regular_record(n)
        fresh = [run_case(root / f"n{n}-fresh-{i}", values, settings_selected()) for i in range(3)]
        run_case(root / f"n{n}-warmup", values, settings_selected(), mode="warm")
        warm = [run_case(root / f"n{n}-warm-{i}", values, settings_selected(), mode="warm") for i in range(3)]
        write_json(root / f"n{n}-point-timing.json", {"fresh": time_summary(fresh), "warm": time_summary(warm)})
    values = regular_record(50)
    run_case(root / "bootstrap-warmup", values, settings_selected(), mode="warm")
    config = with_bootstrap(settings_selected(), 24, confidence=0.5, failures=0.25, tolerance=2.0)
    warm = [run_case(root / f"bootstrap-warm-{i}", values, config, mode="warm") for i in range(2)]
    write_json(
        root / "bootstrap-timing.json",
        {"warm": time_summary(warm), "audits": [bootstrap_audit(r, 24, 2.0) for r in warm]},
    )
    run_case(root / "point-profile", values, settings_selected(), mode="profile")
    profiled = run_case(root / "bootstrap-profile", values, config, mode="profile")
    write_json(root / "bootstrap-profile-audit.json", bootstrap_audit(profiled, 24, 2.0))


def metadata(wheel: Path, source_sha: str, notes: Path) -> Json:
    git = shutil.which("git")
    if git is None:
        msg = "git is required for source provenance"
        raise ValueError(msg)
    head = subprocess.run([git, "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    dirty = subprocess.run(
        [git, "status", "--porcelain", "--untracked-files=no"], capture_output=True, text=True, check=True
    )
    if dirty.stdout.strip():
        msg = "commit tracked changes before running the qualification protocol"
        raise ValueError(msg)
    if head != source_sha:
        msg = f"checkout head {head} differs from declared source {source_sha}"
        raise ValueError(msg)
    if any(os.environ.get(name) != "1" for name in THREADS):
        msg = "set all five documented thread variables to 1 before starting Python"
        raise ValueError(msg)
    spec = find_spec("ffa_methods")
    if spec is None or spec.origin is None or Path(spec.origin).resolve().is_relative_to(Path.cwd() / "src"):
        msg = "use a non-editable installed wheel, not the checkout source tree"
        raise ValueError(msg)
    blas = io.StringIO()
    with redirect_stdout(blas):
        np.show_config()
    return {
        "source_sha": source_sha,
        "wheel": str(wheel.resolve()),
        "wheel_sha256": sha256(wheel.read_bytes()).hexdigest(),
        "module": spec.origin,
        "python": sys.version,
        "executable": sys.executable,
        "numpy": version("numpy"),
        "scipy": version("scipy"),
        "ffa_toolkit": version("ffa-toolkit"),
        "platform": platform.platform(),
        "processor": platform.processor(),
        "logical_cpus": os.cpu_count(),
        "threads": {name: os.environ[name] for name in THREADS},
        "blas": blas.getvalue(),
        "hardware_notes": notes.read_text(encoding="utf-8"),
        "argv": sys.argv,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("covariance", "screen", "bootstrap", "coverage", "benchmark"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--hardware-notes", type=Path, required=True)
    args = parser.parse_args()
    root = cast(Path, args.output).resolve()
    info = metadata(cast(Path, args.wheel), cast(str, args.source_sha), cast(Path, args.hardware_notes))
    root.mkdir()
    write_json(root / "metadata.json", info)
    stages = {
        "covariance": covariance,
        "screen": screen,
        "bootstrap": bootstrap,
        "coverage": coverage,
        "benchmark": benchmark,
    }
    stages[cast(str, args.stage)](root)
    manifest = {
        str(p.relative_to(root)): sha256(p.read_bytes()).hexdigest() for p in sorted(root.rglob("*")) if p.is_file()
    }
    write_json(root / "manifest.json", manifest)
    print(f"Stage executed; inspect audits and refusals before qualification: {root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
