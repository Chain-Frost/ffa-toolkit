"""Profile actual Bayesian output stages using seeded synthetic importance particles.

Run against an identified editable checkout with one numerical thread. These
output-only probes are not fitted posteriors or scientific acceptance cases.
"""

import argparse
import cProfile
import json
import os
import platform
import pstats
import shutil
import subprocess
import sys
from collections.abc import Callable
from hashlib import sha256
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter, process_time

import numpy as np
import scipy

import ffa_methods
from ffa_methods.bayesian_outputs import (
    ImportanceParticles,
    KernelFactory,
    predictive_quantile,
    probability_outputs,
    quantile_outputs,
)
from ffa_methods.contracts import DistributionKernel, EvidenceStatus, RunProvenance
from ffa_methods.distributions import GEV, GeneralizedPareto, LogCoordinates, Lognormal, LogPearsonIII
from ffa_methods.estimated_scale_kernel import EstimatedScaleKernel
from ffa_methods.gp_scale_kernel import FixedLocationGPKernel
from ffa_methods.likelihood_integration import _as_shared_kernel  # pyright: ignore[reportPrivateUsage]
from ffa_methods.shape_posterior import _ShapeKernel  # pyright: ignore[reportPrivateUsage]


def peak_rss_bytes() -> int | None:
    """Unix high-water RSS; Windows measurement is not supplied by this driver."""
    if sys.platform == "win32":
        return None
    import resource  # noqa: PLC0415 - Unix-only process resource information.

    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if sys.platform == "darwin" else value * 1024)


def _draws(
    family: str, mode: str, location: float, eta: float, shape: float, count: int, seed: int
) -> tuple[tuple[str, ...], tuple[tuple[float, ...], ...]]:
    rng = Random(seed)  # noqa: S311 - reproducible numerical workload, not cryptography.
    if family == "gp":
        return ("log_scale",), tuple((rng.gauss(eta, 0.05),) for _ in range(count))
    coordinates = ("location",) if mode == "fixed" else ("location", "log_scale")
    if mode == "shape":
        coordinates += ("shape",)
    records: list[tuple[float, ...]] = []
    for _ in range(count):
        values = (rng.gauss(location, 0.12 if family in ("ln", "lp3") else 4.0),)
        if mode != "fixed":
            values += (rng.gauss(eta, 0.05),)
        if mode == "shape":
            values += (rng.gauss(shape, 0.02),)
        records.append(values)
    return coordinates, tuple(records)


def _factory(family: str, mode: str, eta: float, shape: float) -> KernelFactory:
    def kernel(values: tuple[float, ...]) -> DistributionKernel:
        if family == "gp":
            return FixedLocationGPKernel(GeneralizedPareto(10.0, values[0], shape))
        scale = eta if mode == "fixed" else values[1]
        skew = values[2] if mode == "shape" else shape
        if family == "ln":
            return _as_shared_kernel(Lognormal(LogCoordinates(values[0], scale)))
        raw = LogPearsonIII(LogCoordinates(values[0], scale), skew) if family == "lp3" else GEV(values[0], scale, skew)
        if family == "gumbel" or mode == "shape":
            return _ShapeKernel(raw)
        if mode == "fixed":
            return _as_shared_kernel(raw)
        return EstimatedScaleKernel(raw)

    return kernel


def workload(name: str, count: int, seed: int) -> tuple[ImportanceParticles, KernelFactory, float]:
    family, mode, sign = name.split("-")
    log_flow = family in ("ln", "lp3")
    location, eta = (4.5, -0.5) if log_flow else (100.0, 3.0)
    shape = {"positive": 0.4 if family == "lp3" else 0.15, "negative": -0.4 if family == "lp3" else -0.15, "zero": 0.0}[
        sign
    ]
    coordinates, draws = _draws(family, mode, location, eta, shape, count, seed)
    kernel = _factory(family, mode, eta, shape)

    zeros = (0.0,) * count
    particles = ImportanceParticles(
        coordinates=coordinates,
        draws=draws,
        log_likelihood=zeros,
        log_prior=zeros,
        log_proposal=zeros,
        provenance=RunProvenance(
            compatibility_profile="synthetic-performance-only",
            method_id="output-stage-probe",
            method_version="1",
            package_version=ffa_methods.__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=sha256(repr(draws).encode()).hexdigest(),
        ),
        proposal_description="synthetic equal-weight probe",
        random_stream_description=f"Python Random seed {seed}",
    )
    return particles, kernel, 30.0 if family == "gp" else 150.0


def git(repo: Path, *args: str) -> str:
    executable = shutil.which("git")
    if executable is None:
        msg = "git is required to identify the benchmark checkout"
        raise RuntimeError(msg)
    return subprocess.check_output([executable, "-C", str(repo), *args], text=True).strip()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--head", required=True)
    parser.add_argument("--case", required=True)
    parser.add_argument("--draws", type=int, required=True)
    parser.add_argument("--probability", type=float, default=0.99)
    parser.add_argument("--seed", type=int, default=8170)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--stage", choices=("inverse", "quantile", "probability"), default="inverse")
    parser.add_argument("--profile", action="store_true")
    args = parser.parse_args()
    repo = args.repo.resolve()
    head, tree = git(repo, "rev-parse", "HEAD"), git(repo, "rev-parse", "HEAD^{tree}")
    if head != args.head or git(repo, "status", "--porcelain", "--untracked-files=no"):
        parser.error("unexpected HEAD or modified tracked files")
    if not Path(ffa_methods.__file__).resolve().is_relative_to(repo / "src" / "ffa_methods"):
        parser.error("Toolkit import is not from the identified checkout")
    if args.draws <= 0 or args.repeats <= 0 or not 0 < args.probability < 1:
        parser.error("invalid draws, repetitions or probability")
    particles, factory, discharge = workload(args.case, args.draws, args.seed)
    print(
        json.dumps(
            {
                "head": head,
                "tree": tree,
                "case": args.case,
                "stage": args.stage,
                "draws": args.draws,
                "p": args.probability,
                "seed": args.seed,
                "input_sha256": particles.provenance.input_sha256,
                "python": platform.python_version(),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
                "platform": platform.platform(),
                "processor": platform.processor(),
                "cpu_count": os.cpu_count(),
                "threads": {
                    key: os.environ.get(key) for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
                },
                "rss_initial_bytes": peak_rss_bytes(),
                "warmup": "one unrelated Normal CDF",
            }
        ),
        flush=True,
    )
    scipy.special.ndtr(0.0)

    def calculate() -> str:
        if args.stage == "inverse":
            return predictive_quantile(particles, args.probability, factory, direct_upper_tail=True).hex()
        if args.stage == "quantile":
            return repr(
                quantile_outputs(particles, args.probability, factory, interval_mass=0.8, direct_upper_tail=True)
            )
        return repr(
            tuple(
                probability_outputs(particles, q, factory, interval_mass=0.8)
                for q in (discharge, 2 * discharge, discharge)
            )
        )

    def evaluate() -> tuple[str, str]:
        try:
            return "success", calculate()
        except (ArithmeticError, ValueError) as exc:
            return "refused", f"{type(exc).__name__}: {exc}"

    _measure(evaluate, args.repeats, profile=args.profile)


def _measure(evaluate: Callable[[], tuple[str, str]], repeats: int, *, profile: bool) -> None:
    reference: tuple[str, str] | None = None
    times: list[float] = []
    for repeat in range(repeats):
        start, cpu = perf_counter(), process_time()
        state = evaluate()
        elapsed, cpu_elapsed = perf_counter() - start, process_time() - cpu
        if reference is not None and state != reference:
            msg = "repeated result or refusal changed"
            raise RuntimeError(msg)
        reference = state
        times.append(elapsed)
        print(
            json.dumps(
                {
                    "repeat": repeat,
                    "wall_s": elapsed,
                    "cpu_s": cpu_elapsed,
                    "rss_peak_bytes": peak_rss_bytes(),
                    "state": state[0],
                    "output": state[1],
                    "output_sha256": sha256(repr(state).encode()).hexdigest(),
                }
            ),
            flush=True,
        )
    print(json.dumps({"median_s": median(times), "range_s": [min(times), max(times)]}), flush=True)
    if profile:
        profiler = cProfile.Profile()
        profiler.runcall(evaluate)
        pstats.Stats(profiler).strip_dirs().sort_stats("cumulative").print_stats(30)
        pstats.Stats(profiler).strip_dirs().sort_stats("time").print_stats(20)


if __name__ == "__main__":
    main()
