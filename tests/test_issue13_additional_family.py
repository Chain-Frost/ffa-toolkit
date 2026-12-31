"""Additional-family posterior regressions with frozen targets and live independent probabilities."""

import json
import os
import platform
from collections.abc import Callable
from dataclasses import asdict, dataclass
from itertools import combinations_with_replacement
from math import erfc, exp, expm1, fsum, isfinite, log, log1p, pi, sqrt
from pathlib import Path
from time import perf_counter
from typing import TypedDict, cast

import numpy as np
import pytest
import scipy
from numpy.polynomial.legendre import leggauss
from numpy.typing import NDArray
from scipy.optimize import brentq

from ffa_toolkit import __version__
from ffa_toolkit.bayesian_outputs import probability_outputs, quantile_outputs
from ffa_toolkit.family_posterior import PosteriorFamily
from ffa_toolkit.importance_sampling import ExplicitSamplingControls, IndependentSamplingResult
from tests.test_wp06_additional_posterior import (
    _model,  # pyright: ignore[reportPrivateUsage]
    _reference,  # pyright: ignore[reportPrivateUsage]
    sample_additional_case,
)

Array = NDArray[np.float64]
DRAWS = 1600
P = 0.99
MASS = 0.8
QUERY = 4.0
LOG10 = log(10.0)
OBSERVATIONS = (3.2, 3.8, 2.8, 2.7, 4.1, QUERY)


@dataclass(frozen=True)
class Case:
    name: str
    family: PosteriorFamily
    shape: float | None

    @property
    def gumbel(self) -> bool:
        return self.family == PosteriorFamily.GUMBEL

    @property
    def dimensions(self) -> int:
        return 2 if self.gumbel else 1

    def score(self, p: float) -> float:
        if self.gumbel:
            return -log(-log(p))
        assert self.shape is not None
        return expm1(-self.shape * log1p(-p)) / self.shape if self.shape else -log1p(-p)

    def design(self, mu: Array, eta: Array, p: float) -> Array:
        return mu + np.exp(eta) * self.score(p)

    def plugin(self, means: tuple[float, ...]) -> float:
        mu, eta = (means[0], means[1]) if self.gumbel else (1.0, means[0])
        return mu + exp(eta) * self.score(P)


CASES = (
    Case("gumbel", PosteriorFamily.GUMBEL, None),
    Case("gp-positive", PosteriorFamily.GP, 0.2),
    Case("gp-zero", PosteriorFamily.GP, 0.0),
    Case("gp-negative", PosteriorFamily.GP, -0.2),
)


def _phi(x: Array) -> Array:
    return np.exp(-(x**2) / 2) / sqrt(2 * pi)


def _law(case: Case, mu: Array, eta: Array, q: float) -> tuple[Array, Array, Array]:
    """Independent raw CDF, survival and density; no production kernels."""
    t = (q - mu) / np.exp(eta)
    if case.gumbel:
        with np.errstate(over="ignore", under="ignore"):
            rate = np.exp(-t)
            return np.exp(-rate), -np.expm1(-rate), np.exp(-rate - t - eta)
    s = case.shape
    assert s is not None
    interior = (t >= 0) & (1 + s * t > 0)
    inside = np.where(interior, t, 0.0)
    ls = -np.log1p(s * inside) / s if s else -inside
    f = np.where(interior, -np.expm1(ls), np.where(t < 0, 0.0, 1.0))
    sf = np.where(interior, np.exp(ls), np.where(t < 0, 1.0, 0.0))
    density = np.where(interior, np.exp((1 + s) * ls - eta), 0.0)
    return f, sf, density


@dataclass(frozen=True)
class Grid:
    mu: Array
    eta: Array
    mass: Array
    likelihood: Array


def _likelihood(case: Case, mu: Array, eta: Array) -> Array:
    exact, left, right, low, high = (_law(case, mu, eta, q) for q in OBSERVATIONS[:5])
    interval = np.where(low[0] + high[0] < 1, high[0] - low[0], low[1] - high[1])
    result = exact[2] ** 2 * left[0] * right[1] * interval
    assert np.all(result >= 0)
    return result


@dataclass(frozen=True)
class Metric:
    reference: float
    influence: float
    probability: float | None = None

    @property
    def tolerance(self) -> float:
        target = self.reference if self.probability is None else self.probability
        return 6 * sqrt(self.influence / DRAWS) + 3e-7 * (1 + abs(target))


class Reference:
    """Independent prior-axis quadrature, splitting at inverse/support boundaries."""

    def __init__(self, case: Case, radius: int, order: int) -> None:
        self.case = case
        self.radius = radius
        x, w = leggauss(order)
        self.nodes: Array = np.asarray(x, dtype=np.float64)
        self.weights: Array = np.asarray(w, dtype=np.float64)
        # Resolve the narrow conditional design transition on the outer axis.
        # Each fixed two-unit panel uses the full predeclared order.
        left = np.arange(-radius, radius, 2, dtype=np.float64)[:, None]
        v = (left + 1 + self.nodes[None, :]).reshape(-1, 1)
        self.eta = 0.16 * v
        self.mu_center = 3 + 0.25 * 0.45 * v
        self.mu_sd = 0.25 * sqrt(1 - 0.45**2)
        self.outer_mass = np.tile(self.weights, radius)[:, None] * _phi(v)
        if case.gumbel:
            self.grid = self._gumbel_grid(np.full_like(v, -radius), np.full_like(v, radius))
        else:
            self.grid = self._gp_grid(-radius, radius)
        self.first = self.grid.mass * self.grid.likelihood
        self.second = self.first * self.grid.likelihood
        self.z = float(np.sum(self.first))
        self.z2 = float(np.sum(self.second))
        assert self.z > 0
        self.tail = 8e6 * exp(9) * erfc((radius - 3) / sqrt(2)) / (2 * self.z**2)
        assert self.tail < 5e-8

    def _gumbel_grid(self, lower: Array, upper: Array) -> Grid:
        half = (upper - lower) / 2
        u = half * self.nodes[None, :] + lower + half
        mu = self.mu_center + self.mu_sd * u
        mass = self.outer_mass * half * self.weights[None, :] * _phi(u)
        return Grid(mu, self.eta, mass, _likelihood(self.case, mu, self.eta))

    def _gp_grid(self, lower: float, upper: float, *, query: float | None = None) -> Grid:
        """Split every relevant negative-GP endpoint transition analytically."""
        s = self.case.shape
        assert s is not None
        points = [lower, upper]
        if s < 0:
            queries = OBSERVATIONS if query is None else (*OBSERVATIONS, query)
            for q in queries:
                if q > 1:
                    boundary = (log(-s * (q - 1)) - log(2)) / 0.16
                    if lower < boundary < upper:
                        points.append(boundary)
        points = sorted(set(points))
        if len(points) == 1:
            points.append(upper)
        left = np.asarray(points[:-1])[:, None]
        right = np.asarray(points[1:])[:, None]
        half = (right - left) / 2
        u = half * self.nodes[None, :] + left + half
        eta = log(2) + 0.16 * u
        mu = np.ones_like(eta)
        mass = half * self.weights[None, :] * _phi(u)
        return Grid(mu, eta, mass, _likelihood(self.case, mu, eta))

    def expectation(self, h: Array) -> float:
        return float(np.sum(self.first * h) / self.z)

    def scalar(self, h: Array) -> Metric:
        mean = self.expectation(h)
        assert isfinite(mean)
        assert abs(mean) < 1000
        coefficient = float(np.sum(self.second * (h - mean) ** 2) / self.z**2)
        return Metric(mean, coefficient)

    def event(self, q: float, p: float, *, above: bool = False) -> tuple[float, float]:
        """Integrate the selected side of the exact conditional quantile boundary."""
        c = self.case
        k = c.score(p)
        if c.gumbel:
            threshold = np.clip((q - np.exp(self.eta) * k - self.mu_center) / self.mu_sd, -self.radius, self.radius)
            lo, hi = (
                (threshold, np.full_like(threshold, self.radius))
                if above
                else (np.full_like(threshold, -self.radius), threshold)
            )
            grid = self._gumbel_grid(lo, hi)
        else:
            threshold = (log((q - 1) / k) - log(2)) / 0.16 if q > 1 else -float(self.radius)
            u = max(-self.radius, min(self.radius, threshold))
            lo, hi = (u, float(self.radius)) if above else (-float(self.radius), u)
            grid = self._gp_grid(lo, hi)
        first = grid.mass * grid.likelihood
        return float(np.sum(first) / self.z), float(np.sum(first * grid.likelihood))

    def period_probability(self, period: float, *, survival: bool) -> tuple[float, float]:
        p = -expm1(-log(period))
        return self.event(QUERY, p, above=not survival)

    def inverse(self, level: float, *, period: bool = False) -> Metric:
        if period:
            survival = level > 0.5
            target = 1 - level if survival else level

            def probability(t: float) -> tuple[float, float]:
                return self.period_probability(t, survival=survival)

            root = float(brentq(lambda t: probability(t)[0] - target, 1 + 1e-8, 1e5, xtol=1e-10))
        else:
            target = level

            def probability(t: float) -> tuple[float, float]:
                return self.event(t, P)

            root = float(brentq(lambda t: probability(t)[0] - target, -20 if self.case.gumbel else 1, 200, xtol=1e-10))
        _, second = probability(root)
        coefficient = ((1 - target) ** 2 * second + target**2 * (self.z2 - second)) / self.z**2
        return Metric(root, coefficient, target)

    def predictive_probability(self, q: float) -> tuple[float, float]:
        # A negative GP has a query-dependent support transition as well.
        grid = self.grid if self.case.gumbel else self._gp_grid(-self.radius, self.radius, query=q)
        sf = _law(self.case, grid.mu, grid.eta, q)[1]
        first = grid.mass * grid.likelihood
        mean = float(np.sum(first * sf) / self.z)
        coefficient = float(np.sum(first * grid.likelihood * (sf - (1 - P)) ** 2) / self.z**2)
        return mean, coefficient

    def predictive(self) -> Metric:
        target = 1 - P
        root = float(
            brentq(
                lambda q: self.predictive_probability(q)[0] - target,
                -20 if self.case.gumbel else 1,
                200,
                xtol=1e-10,
            )
        )
        return Metric(root, self.predictive_probability(root)[1], target)

    def metrics(self) -> dict[str, Metric]:
        g, c = self.grid, self.case
        coords = (g.mu, g.eta) if c.gumbel else (g.eta,)
        means = tuple(self.scalar(x) for x in coords)
        centered = tuple(x - m.reference for x, m in zip(coords, means, strict=True))
        f, sf, _ = _law(c, g.mu, g.eta, QUERY)
        aep = self.scalar(sf)
        q = c.design(g.mu, g.eta, P)
        result = {
            "evidence": Metric(self.z, self.z2 - self.z**2),
            **{f"mean_{i}": m for i, m in enumerate(means)},
            **{
                f"cov_{i}_{j}": self.scalar(centered[i] * centered[j])
                for i, j in combinations_with_replacement(range(c.dimensions), 2)
            },
            "expected_f": self.scalar(f),
            "expected_aep": aep,
            "at_mean": Metric(c.plugin(tuple(m.reference for m in means)), 0.0),
            "raw_mean": self.scalar(q),
            "design_lower": self.inverse(0.1),
            "design_median": self.inverse(0.5),
            "design_upper": self.inverse(0.9),
            "predictive": self.predictive(),
            "return_period": Metric(1 / aep.reference, 0.0),
            "period_lower": self.inverse(0.1, period=True),
            "period_upper": self.inverse(0.9, period=True),
        }
        if not c.gumbel:
            log_q = np.log(q) / LOG10
            result["log_mean"] = self.scalar(log_q)
            result["log_var"] = self.scalar((log_q - result["log_mean"].reference) ** 2)
        return result


PLUGINS = ("at_mean", "return_period")


def _verify_refinement(case: Case, coarse: dict[str, Metric], fine: dict[str, Metric]) -> None:
    assert set(coarse) == set(fine)
    for key, metric in fine.items():
        old = coarse[key]
        assert abs(metric.reference - old.reference) <= 3e-7 * (1 + abs(metric.reference)), key
        if key in PLUGINS:
            continue
        assert isfinite(metric.influence), key
        assert metric.influence > 0, key
        assert abs(metric.influence - old.influence) <= 0.01 * metric.influence, key
    original, coefficients = _reference(case.family, case.shape, 12, 161)
    keys = ("evidence", *(f"mean_{i}" for i in range(case.dimensions)), "expected_aep")
    for key, value, coefficient in zip(keys, original, coefficients, strict=True):
        metric = fine[key]
        assert abs(metric.reference - value) <= 3e-7 * (1 + abs(value)), key
        assert abs(metric.influence - coefficient) <= 0.01 * coefficient, key


def reference_receipt(case: Case) -> tuple[Reference, dict[str, Metric], dict[str, object]]:
    first, second = Reference(case, 14, 96), Reference(case, 16, 128)
    coarse, fine = first.metrics(), second.metrics()
    receipt: dict[str, object] = {
        "case": case.name,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "normalizers": (first.z, second.z),
        "tail_bounds_over_z_squared": (first.tail, second.tail),
        "coarse": {key: asdict(metric) for key, metric in coarse.items()},
        "refined": {key: asdict(metric) for key, metric in fine.items()},
    }
    try:
        _verify_refinement(case, coarse, fine)
    except AssertionError:
        print("ISSUE13_ADDITIONAL_REFERENCE_UNRESOLVED " + json.dumps(receipt, sort_keys=True))
        raise
    return second, fine, receipt


@dataclass(frozen=True)
class Check:
    reference: float
    sample: float
    target: float
    comparison: float
    tolerance: float
    status: str


def _check(metric: Metric, sample: float, *, comparison: float | None = None) -> Check:
    assert isfinite(sample), "nonfinite sample output; no finite surrogate"
    target = metric.reference if metric.probability is None else metric.probability
    value = sample if comparison is None else comparison
    assert isfinite(value)
    status = "pass" if abs(value - target) <= metric.tolerance else "mismatch"
    if metric.probability is not None and metric.tolerance >= min(target, 1 - target):
        status = "indeterminate"
    return Check(metric.reference, sample, target, value, metric.tolerance, status)


def _plugin_check(metric: Metric, sample: float, expected: float) -> Check:
    assert isfinite(sample)
    tolerance = 3e-7 * (1 + abs(expected))
    status = "pass" if abs(sample - expected) <= tolerance else "mismatch"
    return Check(metric.reference, sample, expected, sample, tolerance, status)


def _parameters(case: Case, run: IndependentSamplingResult, metrics: dict[str, Metric]) -> dict[str, Check]:
    particles = run.particles
    evidence = (
        fsum(
            exp(ll + lp - lq)
            for ll, lp, lq in zip(particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True)
        )
        / DRAWS
    )
    means = tuple(p.mean for p in run.moments.parameters)
    checks = {"evidence": _check(metrics["evidence"], evidence)}
    for i, mean in enumerate(means):
        checks[f"mean_{i}"] = _check(metrics[f"mean_{i}"], mean)
    for i, j in combinations_with_replacement(range(case.dimensions), 2):
        name = f"cov_{i}_{j}"
        cov = run.moments.covariance[i][j]
        centered = cov + (means[i] - metrics[f"mean_{i}"].reference) * (means[j] - metrics[f"mean_{j}"].reference)
        checks[name] = _check(metrics[name], cov, comparison=centered)
    return checks


def _outputs(
    case: Case, run: IndependentSamplingResult, ref: Reference, metrics: dict[str, Metric], checks: dict[str, Check]
) -> None:
    model = _model(case.family, case.shape)
    output = quantile_outputs(
        run.particles,
        P,
        model.kernel,
        interval_mass=MASS,
        direct_upper_tail=True,
        log_undefined_reason="positive posterior mass of nonpositive Gumbel design quantiles" if case.gumbel else None,
    )
    means = tuple(p.mean for p in run.moments.parameters)
    checks["at_mean"] = _plugin_check(metrics["at_mean"], output.at_expected_parameters, case.plugin(means))
    assert output.mean_of_quantiles is not None
    checks["raw_mean"] = _check(metrics["raw_mean"], output.mean_of_quantiles)
    for key, estimate in (
        ("design_lower", output.probability_limits[0]),
        ("design_median", output.median_of_quantiles),
        ("design_upper", output.probability_limits[1]),
    ):
        checks[key] = _check(metrics[key], estimate, comparison=ref.event(estimate, P)[0])
    q = output.predictive_quantile
    checks["predictive"] = _check(metrics["predictive"], q, comparison=ref.predictive_probability(q)[0])
    if case.gumbel:
        assert output.mean_log10_quantile is None
        assert output.standard_deviation_log10_quantile is None
        assert output.log_undefined_reason is not None
    else:
        assert output.mean_log10_quantile is not None
        assert output.standard_deviation_log10_quantile is not None
        mean = output.mean_log10_quantile
        variance = output.standard_deviation_log10_quantile**2
        checks["log_mean"] = _check(metrics["log_mean"], mean)
        centered = variance + (mean - metrics["log_mean"].reference) ** 2
        checks["log_var"] = _check(metrics["log_var"], variance, comparison=centered)


def _supported(case: Case, draw: tuple[float, ...], q: float) -> bool:
    return case.shape is None or case.shape >= 0 or 1 + case.shape * (q - 1) / exp(draw[0]) > 0


def _stream(case: Case, seed: int, ref: Reference, metrics: dict[str, Metric]) -> dict[str, object]:
    receipt: dict[str, object] = {"seed": seed, "status": "execution_error"}
    checks: dict[str, Check] = {}
    try:
        model = _model(case.family, case.shape)
        run = sample_additional_case(
            case.family,
            case.shape,
            ExplicitSamplingControls(
                draw_count=DRAWS, random_seed=seed, minimum_effective_size=300, maximum_single_weight=0.03
            ),
        )
        particles = run.particles
        support = tuple(_supported(case, draw, 3.2) for draw in particles.draws)
        mismatches = sum(ok != isfinite(ll) for ok, ll in zip(support, particles.log_likelihood, strict=True))
        zeros = sum(ok and weight == 0 for ok, weight in zip(support, particles.weights, strict=True))
        receipt.update(
            input_sha256=model.source_sha256,
            coordinates=model.coordinates,
            ess=run.moments.effective_sample_size,
            largest_weight=run.moments.largest_weight,
            support_rejected=support.count(False),
            support_mismatches=mismatches,
            numerical_zero_weights_on_support=zeros,
            log_moments="undefined" if case.gumbel else "finite",
        )
        checks.update(_parameters(case, run, metrics))
        probability = probability_outputs(particles, QUERY, model.kernel, interval_mass=MASS)
        receipt["zero_survival_weight"] = probability.zero_survival_weight
        checks["expected_f"] = _check(metrics["expected_f"], probability.expected_non_exceedance)
        checks["expected_aep"] = _check(metrics["expected_aep"], probability.expected_aep)
        checks["return_period"] = _plugin_check(
            metrics["return_period"], probability.return_period, 1 / probability.expected_aep
        )
        for key, estimate, survival in (
            ("period_lower", probability.return_period_limits[0], False),
            ("period_upper", probability.return_period_limits[1], True),
        ):
            assert isfinite(estimate), f"{key}: infinite period; no finite surrogate"
            assert estimate > 1, key
            checks[key] = _check(
                metrics[key], estimate, comparison=ref.period_probability(estimate, survival=survival)[0]
            )
        _outputs(case, run, ref, metrics, checks)
        passed = not mismatches and not zeros and set(checks) == set(metrics)
        receipt["status"] = "pass" if passed and all(c.status == "pass" for c in checks.values()) else "nonpass"
    except (ArithmeticError, AssertionError, ValueError) as exc:
        receipt["reason"] = repr(exc)
    receipt["comparisons"] = {key: asdict(check) for key, check in checks.items()}
    return receipt


class FrozenMetric(TypedDict):
    reference: float
    influence: float
    probability: float | None


class FrozenCase(TypedDict):
    case: str
    normalizers: list[float]
    tail_bounds_over_z_squared: list[float]
    coarse: dict[str, FrozenMetric]
    refined: dict[str, FrozenMetric]


class FrozenReference(TypedDict):
    schema: str
    reference_source_head: str
    reference_source_tree: str
    reference_run: int
    reference_job: int
    cases: dict[str, FrozenCase]


def _load_frozen_reference() -> FrozenReference:
    frozen = cast(
        FrozenReference,
        json.loads(Path(__file__).with_name("issue13_additional_reference_v1.json").read_text("utf-8")),
    )
    assert frozen["schema"] == "issue13-additional-family-reference/1"
    assert set(frozen["cases"]) == {case.name for case in CASES}
    return frozen


def _frozen_metrics(case: Case, frozen: FrozenReference) -> dict[str, Metric]:
    record = frozen["cases"][case.name]
    assert record["case"] == case.name
    metrics = {key: Metric(**value) for key, value in record["refined"].items()}
    assert set(metrics) == set(record["coarse"])
    for key, metric in metrics.items():
        assert isfinite(metric.reference), key
        assert isfinite(metric.influence), key
        if key in PLUGINS:
            assert metric.influence == 0, key
        else:
            assert metric.influence > 0, key
    return metrics


def verify_frozen_references() -> None:
    """Reconstruct and cross-check the independent targets without running the sampler."""
    frozen = _load_frozen_reference()
    for case in CASES:
        start = perf_counter()
        _, metrics, receipt = reference_receipt(case)
        expected = _frozen_metrics(case, frozen)
        assert set(metrics) == set(expected)
        for key, metric in metrics.items():
            target = expected[key]
            assert metric.probability == target.probability, key
            assert abs(metric.reference - target.reference) <= 3e-7 * (1 + abs(metric.reference)), key
            assert abs(metric.influence - target.influence) <= 0.01 * metric.influence, key
        receipt["elapsed_s"] = perf_counter() - start
        print("ISSUE13_ADDITIONAL_REFERENCE_VERIFIED " + json.dumps(receipt, sort_keys=True, allow_nan=False))


@pytest.mark.parametrize("case", CASES, ids=[case.name for case in CASES])
def test_issue13_additional_family(
    case: Case, record_property: Callable[[str, object], None], issue13_seeds: tuple[int, ...]
) -> None:
    receipt: dict[str, object] = {
        "schema": "issue13-additional-family-comparator/1",
        "case": case.name,
        "checkout": os.environ.get("GITHUB_SHA", "local: record git rev-parse HEAD"),
        "toolkit": __version__,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "seeds": issue13_seeds,
        "qualification_mode": "routine_regression" if len(issue13_seeds) == 1 else "full_comparator",
        "draw_count": DRAWS,
        "design_f": P,
        "credible_mass": MASS,
        "shape": case.shape,
    }
    try:
        start = perf_counter()
        frozen = _load_frozen_reference()
        metrics = _frozen_metrics(case, frozen)
        receipt["reference_mode"] = "frozen_targets_live_probability"
        receipt["reference_source_head"] = frozen["reference_source_head"]
        receipt["reference_source_tree"] = frozen["reference_source_tree"]
        receipt["reference_run"] = frozen["reference_run"]
        receipt["reference_job"] = frozen["reference_job"]
        receipt["reference"] = frozen["cases"][case.name]

        # Keep the original refined integration, including negative-GP
        # support subdivisions, for probabilities at the actual sampled
        # design quantiles, predictive inverse and return-period limits.
        ref = Reference(case, 16, 128)
        evidence = metrics["evidence"]
        assert abs(ref.z - evidence.reference) <= 3e-7 * (1 + abs(evidence.reference))
        assert abs(ref.z2 - ref.z**2 - evidence.influence) <= 0.01 * evidence.influence
        receipt["live_reference"] = {"normalizer": ref.z, "tail_bound_over_z_squared": ref.tail}
        receipt["reference_setup_seconds"] = perf_counter() - start
        start = perf_counter()
        streams: list[dict[str, object]] = []
        receipt["streams"] = streams
        streams.extend(_stream(case, seed, ref, metrics) for seed in issue13_seeds)
        receipt["sampling_and_comparison_seconds"] = perf_counter() - start
        assert all(stream["status"] == "pass" for stream in streams), streams
    except (ArithmeticError, AssertionError, ValueError) as exc:
        receipt["nonpass"] = repr(exc)
        raise
    finally:
        record_property(
            "comparator_receipt", "ISSUE13_ADDITIONAL_RECEIPT " + json.dumps(receipt, sort_keys=True, allow_nan=False)
        )


if __name__ == "__main__":
    verify_frozen_references()
