"""Bounded WP04 reusable calibration feasibility probe (research only)."""

import argparse
import json
import platform
import sys
from dataclasses import asdict
from hashlib import sha256
from math import fsum, sqrt
from pathlib import Path
from time import perf_counter
from typing import TypedDict

import numpy as np
import scipy
from numpy.typing import NDArray
from scipy.interpolate import PchipInterpolator
from scipy.special import stdtrit

from ffa_methods.estimators.gev_lh_calibration import (
    _covariance,  # pyright: ignore[reportPrivateUsage]
    _gap_weights,  # pyright: ignore[reportPrivateUsage]
    _simulate_pairs,  # pyright: ignore[reportPrivateUsage]
)

Array = NDArray[np.float64]
CASES = ((20, 4), (40, 2), (60, 0), (60, 4))
SHAPES = (-0.8, -0.6, -0.3, -1e-12, 0.0, 1e-12, 0.3, 0.45, 0.6)


class Summary(TypedDict):
    covariance: object
    batch_variances: list[float]
    values: list[float]
    relative_half_width: float
    admitted: bool
    refusal: str | None
    ratio_sha256: str


def prepare(n: int, seed: int) -> Array:
    rng = np.random.Generator(np.random.PCG64(seed))
    cache = np.empty((20, 10000, n), dtype=np.float64)
    for batch in cache:
        uniforms = rng.random((10000, n))
        reduced = np.log(-np.log(np.maximum(uniforms, 2.0**-53)))
        reduced.sort(axis=1)
        batch[:] = reduced[:, ::-1]
    return cache


def baseline(n: int, k: float, seed: int, weights: Array) -> Array:
    rng = np.random.Generator(np.random.PCG64(seed))
    ratios = np.empty((20, 10000, 2), dtype=np.float64)
    for batch in ratios:
        batch[:] = _simulate_pairs(rng, n, k, weights)
    return ratios


def reusable(cache: Array, k: float, weights: Array) -> Array | None:
    ratios = np.empty((20, 10000, 2), dtype=np.float64)
    for i, reduced in enumerate(cache):
        peaks = -reduced if k == 0 else -np.expm1(k * reduced) / k
        if (peaks[:, 1:] < peaks[:, :-1]).any():
            return None
        moments = (peaks[:, 1:] - peaks[:, :-1]) @ weights
        if not np.isfinite(moments).all() or (moments[:, 0] <= 0).any():
            msg = "invalid calibration moments"
            raise ValueError(msg)
        ratios[i] = moments[:, 1:] / moments[:, :1]
    return ratios


def summarize(ratios: Array) -> Summary:
    variances = [_covariance(batch).conditional_variance for batch in ratios]
    covariance = _covariance(ratios.reshape(-1, 2))
    variance = covariance.conditional_variance
    mean = fsum(variances) / 20
    se = sqrt(fsum((v - mean) ** 2 for v in variances) / (20 * 19))
    half = float(stdtrit(19, 1 - 0.01 / 10)) * se + abs(mean - variance)
    lower, upper = variance - half, variance + half
    admitted = 0 < lower < upper and np.isfinite(upper) and half / variance <= 0.02
    return {
        "covariance": asdict(covariance),
        "batch_variances": variances,
        "values": [variance, lower, upper],
        "relative_half_width": half / variance,
        "admitted": bool(admitted),
        "refusal": None
        if admitted
        else f"LH calibration failed the 2% relative variance precision target (half-width {half / variance:.3%})",
        "ratio_sha256": sha256(ratios.tobytes()).hexdigest(),
    }


def run_stream(n: int, h: int, seed: int) -> dict[str, object]:
    weights = _gap_weights(n, h)
    start = perf_counter()
    cache = prepare(n, seed)
    setup = perf_counter() - start
    rows: list[dict[str, object]] = []
    for i, k in enumerate(SHAPES):
        result: dict[str, tuple[Array, Summary, float]] = {}
        fallback = False
        for mode in ("baseline", "candidate") if i % 2 == 0 else ("candidate", "baseline"):
            start = perf_counter()
            if mode == "candidate":
                ratios = reusable(cache, k, weights)
                if ratios is None:
                    fallback = True
                    ratios = baseline(n, k, seed, weights)
            else:
                ratios = baseline(n, k, seed, weights)
            summary = summarize(ratios)
            result[mode] = (ratios, summary, perf_counter() - start)
        original, candidate = result["baseline"], result["candidate"]
        rows.append(
            {
                "shape": k,
                "baseline_seconds": original[2],
                "candidate_seconds": candidate[2],
                "equal_bits": bool(np.array_equal(original[0].view(np.uint64), candidate[0].view(np.uint64))),
                "equal_summary": original[1] == candidate[1],
                "fallback": fallback,
                "original": original[1],
                "candidate": candidate[1],
            }
        )
    return {"n": n, "h": h, "seed": seed, "setup_seconds": setup, "cache_bytes": cache.nbytes, "rows": rows}


def surface(n: int, h: int, seed: int) -> dict[str, object]:
    weights = _gap_weights(n, h)
    nodes = [i / 10 for i in range(-8, 7)]
    midpoints = [i / 20 for i in range(-15, 12, 2)]
    training = [summarize(baseline(n, k, seed, weights)) for k in nodes]
    actual = [summarize(baseline(n, k, seed, weights)) for k in midpoints]
    audit = [summarize(baseline(n, k, seed + 1, weights)) for k in midpoints]
    data: dict[str, object] = {
        "n": n,
        "h": h,
        "seed": seed,
        "nodes": nodes,
        "midpoints": midpoints,
        "training": training,
        "actual": actual,
        "audit": audit,
    }
    values = np.asarray([row["values"] for row in training], dtype=np.float64)
    if not np.isfinite(values).all() or (values <= 0).any():
        return {**data, "refusal": "nonpositive or nonfinite node"}
    logs = np.log(values)
    linear = np.exp(np.column_stack([np.interp(midpoints, nodes, logs[:, i]) for i in range(3)]))
    cubic = np.exp(PchipInterpolator(nodes, logs, axis=0)(midpoints))
    return {**data, "linear": linear.tolist(), "pchip": cubic.tolist()}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--stage", choices=("a", "b"), required=True)
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=False)
    metadata = {
        "python": sys.version,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "platform": platform.platform(),
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (output / "metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    for i, (n, h) in enumerate(CASES):
        seed = 2026125100 + 10 * i
        if args.stage == "a":
            for stream in range(2):
                result = run_stream(n, h, seed + stream)
                (output / f"stream-{seed + stream}.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
        elif h == 4:
            result = surface(n, h, seed)
            (output / f"surface-{seed}.json").write_text(json.dumps(result, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
