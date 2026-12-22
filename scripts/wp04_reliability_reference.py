"""Independent Stage A/B screens; see docs/work/wp04-reliability-protocol.md."""

import argparse
import json
import os
import platform
import sys
from collections import Counter
from dataclasses import asdict
from hashlib import sha256
from math import fsum, sqrt
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from numpy.typing import NDArray
from scipy.special import stdtrit
from wp04_operational_reference import population_moments, rank_weight, wilson

Array = NDArray[np.float64]


def weights(n: int, h: int) -> Array:
    return np.asarray([[rank_weight(n, h, r, i) for r in (2, 3, 4)] for i in range(n)], dtype=np.float64)


def records(rng: np.random.Generator, n: int, k: float, size: int) -> Array:
    reduced = np.log(-np.log(np.maximum(rng.random((size, n)), 2.0**-53)))
    return -np.expm1(k * reduced) / k if k else -reduced


def boundary(k: float, h: int) -> float:
    moments = population_moments(k, h)
    return moments[2] / moments[1]


def write_json(path: Path, data: object) -> None:
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write("\n")


def screen_cell(output: Path, n: int, k: float, seed: int) -> None:
    rng = np.random.Generator(np.random.PCG64(seed))
    samples = 20.0 + records(rng, n, k, 2048)
    ordered = np.sort(samples, axis=1)
    valid = np.logical_and(np.isfinite(samples).all(axis=1), (samples > 0).all(axis=1))
    lower = np.asarray([boundary(0.6, h) for h in range(5)])
    upper = np.asarray([boundary(-0.8, h) for h in range(5)])
    if not (lower < upper).all():
        msg = "invalid independent skew boundaries"
        raise ValueError(msg)
    skews = np.column_stack([((m := ordered @ weights(n, h))[:, 1] / m[:, 0]) for h in range(5)])
    patterns: Counter[str] = Counter()
    counts = np.zeros((5, 3), dtype=np.int64)
    minimum = np.inf
    ties = 0
    invalid = 0
    outside = 0
    name = f"n{n}-seed{seed}"
    with (output / f"{name}.jsonl").open("x", encoding="utf-8") as stream:
        for index, sample in enumerate(samples):
            row = skews[index]
            if not valid[index] or not np.isfinite(row).all():
                invalid += 1
                pattern = "invalid"
            else:
                flags = np.where(row < lower, 2, np.where(row > upper, 1, 0))
                counts[np.arange(5), flags] += 1
                pattern = "".join(str(int(flag)) for flag in flags)
                outside += int(bool(flags.any()))
                distances = np.minimum(np.abs(row - lower), np.abs(row - upper))
                minimum = min(minimum, float(distances.min()))
                ties += int((distances == 0).sum())
            patterns[pattern] += 1
            stream.write(
                json.dumps(
                    {
                        "index": index,
                        "record": [float(x).hex() for x in sample],
                        "skews": [float(x).hex() for x in row],
                        "pattern": pattern,
                    }
                )
                + "\n"
            )
    write_json(
        output / f"{name}-summary.json",
        {
            "n": n,
            "k": k,
            "seed": seed,
            "patterns": dict(patterns),
            "counts_inside_lower_k_upper_k": counts.tolist(),
            "invalid": invalid,
            "outside": outside,
            "all_record_nonadmission": asdict(wilson(outside + invalid, 2048)),
            "min_boundary_distance": float(minimum),
            "ties": ties,
            "lower_skew": lower.tolist(),
            "upper_skew": upper.tolist(),
        },
    )


def covariance(pairs: Array) -> tuple[float, float, float, float, float]:
    centered = pairs - pairs.mean(axis=0)
    xx, yy = centered[:, 0], centered[:, 1]
    divisor = len(pairs) - 1
    vx = float(xx @ xx) / divisor
    vy = float(yy @ yy) / divisor
    cross = float(xx @ yy) / divisor
    residual = yy - (cross / vx) * xx
    variance = float(residual @ residual) / divisor
    error = abs((vy - cross**2 / vx) - variance) / variance
    return vx, vy, cross, variance, error


def budget_summary(pairs: Array, variances: list[float], elapsed: float) -> dict[str, object]:
    vx, vy, cross, variance, error = covariance(pairs.reshape(-1, 2))
    batches = len(variances)
    mean = fsum(variances) / batches
    se = sqrt(fsum((v - mean) ** 2 for v in variances) / (batches * (batches - 1)))
    half = float(stdtrit(batches - 1, 0.999)) * se + abs(mean - variance)
    return {
        "records": batches * 10000,
        "vx": vx,
        "vy": vy,
        "cross": cross,
        "variance": variance,
        "relative_algebra_error": error,
        "relative_half_width": half / variance,
        "admitted_precision": bool(0 < variance - half < variance + half and half / variance <= 0.02),
        "elapsed_seconds": elapsed,
    }


def budget_cell(output: Path, n: int, k: float, h: int, seed: int) -> None:
    rng = np.random.Generator(np.random.PCG64(seed))
    matrix = weights(n, h)
    pairs = np.empty((80, 10000, 2), dtype=np.float64)
    variances: list[float] = []
    errors: list[float] = []
    start = perf_counter()
    summaries: list[dict[str, object]] = []
    for i in range(80):
        peaks = records(rng, n, k, 10000)
        peaks.sort(axis=1)
        moments = peaks @ matrix
        if not np.isfinite(moments).all() or (moments[:, 0] <= 0).any():
            msg = f"invalid moments at {seed=} {i=}"
            raise ValueError(msg)
        pairs[i] = moments[:, 1:] / moments[:, :1]
        _, _, _, variance, error = covariance(pairs[i])
        variances.append(variance)
        errors.append(error)
        if i in (19, 79):
            summaries.append(budget_summary(pairs[: i + 1], variances, perf_counter() - start))
    write_json(
        output / f"budget-{seed}.json",
        {
            "n": n,
            "k": k,
            "h": h,
            "seed": seed,
            "batches": variances,
            "batch_algebra_errors": errors,
            "budgets": summaries,
        },
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--stage", choices=("a", "b", "all"), default="all")
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=False)
    write_json(
        output / "environment.json",
        {
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "platform": platform.platform(),
            "processor": platform.processor(),
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "threads": {
                key: os.environ.get(key)
                for key in (
                    "OPENBLAS_NUM_THREADS",
                    "OMP_NUM_THREADS",
                    "MKL_NUM_THREADS",
                    "BLIS_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS",
                )
            },
        },
    )
    if args.stage in ("a", "all"):
        for n in (20, 30, 60):
            for index, k in enumerate((-0.8, -0.6, 0.45, 0.6)):
                screen_cell(output, n, k, 2026121100 + 10 * n + index)
    if args.stage in ("b", "all"):
        for index, (n, k, h) in enumerate(((20, -0.8, 4), (20, 0.6, 4), (60, -0.8, 0), (60, 0.6, 4))):
            for stream in range(2):
                budget_cell(output, n, k, h, 2026122100 + 10 * index + stream)


if __name__ == "__main__":
    main()
