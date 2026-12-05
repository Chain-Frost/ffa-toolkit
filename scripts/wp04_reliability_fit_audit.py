"""Audit the Stage A/B reference results against the actual estimator core."""

import argparse
import cProfile
import json
import pstats
from dataclasses import asdict
from pathlib import Path
from time import perf_counter

from wp04_reliability_reference import write_json

from ffa_methods.estimators.gev_lh import fit_gev_lh
from ffa_methods.estimators.gev_lh_calibration import LHPrecisionError, calibrate_fitted_lh, evaluate_candidate_h


def fit_audit(source: Path, output: Path) -> None:
    with (output / "fits.jsonl").open("x", encoding="utf-8") as stream:
        for path in sorted(source.glob("n*-seed*.jsonl")):
            with path.open(encoding="utf-8") as inputs:
                for index in range(100):
                    row = json.loads(next(inputs))
                    record = tuple(float.fromhex(x) for x in row["record"])
                    shapes: list[float | None] = []
                    errors: list[str] = []
                    flags: list[str] = []
                    for h in range(5):
                        try:
                            fit = fit_gev_lh(record, shift=h)
                        except (ValueError, ArithmeticError) as exc:
                            errors.append(f"H={h}: {exc}")
                            shapes.append(None)
                            flags.append("x")
                            continue
                        shapes.append(fit.shape)
                        flags.append("1" if fit.shape < -0.8 else "2" if fit.shape > 0.6 else "0")
                    pattern = "".join(flags)
                    stream.write(
                        json.dumps(
                            {
                                "cell": path.stem,
                                "index": index,
                                "reference": row["pattern"],
                                "production": pattern,
                                "shapes": shapes,
                                "errors": errors,
                            }
                        )
                        + "\n"
                    )


def budget_audit(source: Path, output: Path) -> None:
    rows: list[dict[str, object]] = []
    for path in sorted(source.glob("budget-*.json")):
        item = json.loads(path.read_text(encoding="utf-8"))
        expected = item["budgets"][0]
        row = {key: item[key] for key in ("n", "k", "h", "seed")}
        start = perf_counter()
        try:
            result = calibrate_fitted_lh(item["n"], item["k"], item["h"], seed=item["seed"])
        except LHPrecisionError as exc:
            row.update({"admitted": False, "error": str(exc)})
        else:
            variance = result.covariance.conditional_variance
            row.update(
                {
                    "admitted": True,
                    "variance": variance,
                    "relative_error": abs(variance - expected["variance"]) / expected["variance"],
                    "calibration": asdict(result),
                }
            )
        row["elapsed_seconds"] = perf_counter() - start
        row["reference_admitted"] = expected["admitted_precision"]
        rows.append(row)
    write_json(output / "budget-production.json", rows)


def timed_selection(record: tuple[float, ...]) -> dict[str, object]:
    started = perf_counter()
    try:
        candidates, selected = evaluate_candidate_h(record, critical_z=1.96, seed=2026123100)
    except (ValueError, ArithmeticError) as exc:
        return {"refusal": str(exc), "seconds": perf_counter() - started}
    return {
        "selected": selected,
        "candidates": [asdict(candidate) for candidate in candidates],
        "seconds": perf_counter() - started,
    }


def profile_point(source: Path, output: Path) -> None:
    # Fixed first records of the n=20/60, k=-0.6 cells; do not substitute refusals.
    for n in (20, 60):
        seed = 2026121100 + 10 * n + 1
        with (source / f"n{n}-seed{seed}.jsonl").open(encoding="utf-8") as stream:
            record = tuple(float.fromhex(x) for x in json.loads(next(stream))["record"])

        unprofiled = timed_selection(record)
        profiler = cProfile.Profile()
        profiled = profiler.runcall(timed_selection, record)
        profiler.dump_stats(str(output / f"point-n{n}.prof"))
        with (output / f"point-n{n}-profile.txt").open("x", encoding="utf-8") as stream:
            pstats.Stats(profiler, stream=stream).sort_stats("cumulative").print_stats(30)
            pstats.Stats(profiler, stream=stream).sort_stats("tottime").print_stats(30)
        write_json(output / f"point-n{n}.json", {"unprofiled": unprofiled, "profiled": profiled})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage-a", required=True, type=Path)
    parser.add_argument("--stage-b", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=False)
    fit_audit(Path(args.stage_a), output)
    budget_audit(Path(args.stage_b), output)
    profile_point(Path(args.stage_a), output)


if __name__ == "__main__":
    main()
