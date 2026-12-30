"""Bounded-shape posterior regression against frozen independent targets and live tail integrals."""

import json
import os
import platform
from collections.abc import Callable
from dataclasses import asdict, dataclass
from itertools import combinations_with_replacement
from math import erfc, exp, fsum, isfinite, log, pi, sqrt
from pathlib import Path
from time import perf_counter
from typing import TypedDict, cast

import numpy as np
import pytest
import scipy
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
from numpy.typing import NDArray
from scipy.optimize import brentq
from scipy.special import gammainc, gammaincc, gammainccinv, gammaincinv, gammaln

from ffa_methods import __version__
from ffa_methods.bayesian_outputs import probability_outputs, quantile_outputs
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.importance_sampling import ExplicitSamplingControls
from ffa_methods.shape_posterior import ExecutedShapePosterior
from tests.test_wp06_shape_reference import sample_shape_case, shape_reference, synthetic_shape_model

Array = NDArray[np.float64]
P = 0.9
MASS = 0.8
DRAWS = 1600
PAIRS = tuple(combinations_with_replacement(range(3), 2))
LOG10 = log(10.0)


@dataclass(frozen=True)
class Case:
    name: str
    family: PosteriorFamily
    bounds: tuple[float, float]

    @property
    def gev(self) -> bool:
        return self.family == PosteriorFamily.GEV

    @property
    def center(self) -> float:
        return 3.0 if self.gev else 0.0

    def flow(self, offset: float) -> float:
        return 3 + offset if self.gev else 2 * exp(offset)


CASES = (
    Case("gev", PosteriorFamily.GEV, (-0.35, 0.35)),
    Case("lp3-positive", PosteriorFamily.LP3, (0.55, 1.25)),
    Case("lp3-negative", PosteriorFamily.LP3, (-1.25, -0.55)),
)


def _law(case: Case, t: Array, shape: Array) -> tuple[Array, Array, Array]:
    """Independent standardized CDF, SF and density including exterior support."""
    s = np.broadcast_to(shape, t.shape)
    if case.gev:
        interior = 1 + t * s > 0
        log_base = np.log1p(np.where(interior, t * s, 0.0))
        log_rate = np.divide(-log_base, s, out=-t.copy(), where=s != 0)
        with np.errstate(over="ignore", under="ignore"):
            rate = np.exp(log_rate)
            density = np.exp(log_rate - rate - log_base)
        return (
            np.where(interior, np.exp(-rate), np.where(s > 0, 0.0, 1.0)),
            np.where(interior, -np.expm1(-rate), np.where(s > 0, 1.0, 0.0)),
            np.where(interior, density, 0.0),
        )
    alpha = 4 / s**2
    x = np.maximum(0.0, alpha + 2 * t / s)
    f, sf = np.asarray(gammainc(alpha, x)), np.asarray(gammaincc(alpha, x))
    with np.errstate(divide="ignore", under="ignore"):
        density = 2 / np.abs(s) * np.exp((alpha - 1) * np.log(x) - x - gammaln(alpha))
    return np.where(s > 0, f, sf), np.where(s > 0, sf, f), density


def _score(case: Case, s: Array, p: float) -> Array:
    if case.gev:
        g = -log(-log(p))
        return np.divide(np.expm1(s * g), s, out=np.full_like(s, g), where=s != 0)
    a = 4 / s**2
    x = np.where(s > 0, gammaincinv(a, p), gammainccinv(a, p))
    return (s / 2) * (x - a)


def _plugin(case: Case, mu: float, eta: float, shape: float) -> float:
    score = float(_score(case, np.asarray([shape], dtype=np.float64), P)[0])
    value = mu + exp(eta) * score
    return value if case.gev else 2 * exp(value)


@dataclass(frozen=True)
class Grid:
    mu: Array
    eta: Array
    shape: Array
    scale: Array
    mass: Array
    likelihood: Array


@dataclass(frozen=True)
class Metric:
    reference: float
    influence: float
    probability: float | None = None

    @property
    def tolerance(self) -> float:
        center = self.reference if self.probability is None else self.probability
        return 6 * sqrt(self.influence / DRAWS) + 3e-7 * (1 + abs(center))


class Reference:
    """Full eta/logit Normal axes and a split conditional-location axis."""

    def __init__(self, case: Case, outer: int, inner: int, radius: int) -> None:
        self.case = case
        self.radius = radius
        nodes, weights = hermgauss(outer)
        u = sqrt(2) * nodes[:, None, None]
        v = sqrt(2) * nodes[None, :, None]
        # Reorder the exact original prior factor to eta, logit, location.
        eta_sd = sqrt(0.08**2 + 0.14**2)
        zu = (0.08 * 0.20 - 0.14 * 0.15) / eta_sd
        zv = sqrt(0.20**2 + 0.15**2 + 0.60**2 - zu**2)
        mu_u = 0.25 * 0.08 / eta_sd
        mu_v = (0.25 * 0.20 - mu_u * zu) / zv
        self.mu_sd = sqrt(0.25**2 - mu_u**2 - mu_v**2)
        self.mu_center = case.center + mu_u * u + mu_v * v
        self.eta = np.broadcast_to(eta_sd * u, self.mu_center.shape)
        z = zu * u + zv * v
        a, b = case.bounds
        self.shape = a + (b - a) / (1 + np.exp(-z))
        self.scale = np.exp(self.eta)
        self.outer_mass = weights[:, None, None] * weights[None, :, None] / pi
        x, w = leggauss(inner)
        self.nodes = np.asarray(x, dtype=np.float64)[None, None, :]
        self.weights = np.asarray(w, dtype=np.float64)[None, None, :]
        self.grid = self._grid(np.full_like(self.mu_center, radius))
        self.first = self.grid.mass * self.grid.likelihood
        self.second = self.first * self.grid.likelihood
        self.z = float(np.sum(self.first))
        self.z2 = float(np.sum(self.second))
        assert self.z > 0
        self.tail = 8e8 * exp(13.5) * erfc((radius - 3) / sqrt(2)) / 2 / self.z**2
        assert self.tail < 5e-8

    def _grid(self, upper: Array) -> Grid:
        half = (upper + self.radius) / 2
        w = half * self.nodes + upper - half
        mu = self.mu_center + self.mu_sd * w
        mass = self.outer_mass * self.weights * half * np.exp(-(w**2) / 2) / sqrt(2 * pi)
        exact, left, right, low, high = (
            _law(self.case, (self.case.center + x - mu) / self.scale, self.shape) for x in (0.2, 0.8, -0.2, -0.3, 1.1)
        )
        interval = np.where(low[0] + high[0] < 1, high[0] - low[0], low[1] - high[1])
        jacobian = 1.0 if self.case.gev else 1 / self.case.flow(0.2)
        likelihood = (jacobian * exact[2] / self.scale) ** 2 * left[0] * right[1] * interval
        assert np.all(likelihood >= 0)
        return Grid(mu, self.eta, self.shape, self.scale, mass, likelihood)

    def expectation(self, h: Array) -> float:
        return float(np.sum(self.first * h) / self.z)

    def scalar(self, h: Array) -> Metric:
        center = self.expectation(h)
        assert isfinite(center)
        assert abs(center) < 1000
        return Metric(center, float(np.sum(self.second * (h - center) ** 2) / self.z**2))

    def design_probability(self, t: float) -> tuple[float, float]:
        threshold = t - self.scale * _score(self.case, self.shape, P)
        upper = np.clip((threshold - self.mu_center) / self.mu_sd, -self.radius, self.radius)
        grid = self._grid(upper)
        mass = grid.mass * grid.likelihood
        return float(np.sum(mass) / self.z), float(np.sum(mass * grid.likelihood))

    def output(self, t: float) -> float:
        return t if self.case.gev else 2 * exp(t)

    def coordinate(self, q: float) -> float:
        return q if self.case.gev else log(q / 2)

    def design(self, level: float) -> Metric:
        root = float(brentq(lambda t: self.design_probability(t)[0] - level, -12, 30, xtol=1e-10))
        _, second = self.design_probability(root)
        coefficient = ((1 - level) ** 2 * second + level**2 * (self.z2 - second)) / self.z**2
        return Metric(self.output(root), coefficient, level)

    def survival(self, t: float) -> Array:
        return _law(self.case, (t - self.grid.mu) / self.scale, self.shape)[1]

    def predictive(self) -> Metric:
        target = 1 - P
        root = float(brentq(lambda t: self.expectation(self.survival(t)) - target, -12, 30, xtol=1e-10))
        coefficient = float(np.sum(self.second * (self.survival(root) - target) ** 2) / self.z**2)
        return Metric(self.output(root), coefficient, target)

    def metrics(self) -> dict[str, Metric]:
        g = self.grid
        coords = (g.mu, g.eta, g.shape)
        means = tuple(self.scalar(x) for x in coords)
        centered = tuple(x - m.reference for x, m in zip(coords, means, strict=True))
        aep = self.scalar(self.survival(self.case.center + 1))
        f = self.scalar(_law(self.case, (self.case.center + 1 - g.mu) / g.scale, g.shape)[0])
        result = {
            "evidence": Metric(self.z, self.z2 - self.z**2),
            **{f"mean_{i}": m for i, m in enumerate(means)},
            **{f"cov_{i}_{j}": self.scalar(centered[i] * centered[j]) for i, j in PAIRS},
            "expected_f": f,
            "expected_aep": aep,
            "at_mean": Metric(_plugin(self.case, means[0].reference, means[1].reference, means[2].reference), 0.0),
            "design_lower": self.design(0.1),
            "design_median": self.design(0.5),
            "design_upper": self.design(0.9),
            "predictive": self.predictive(),
        }
        design = g.mu + g.scale * _score(self.case, g.shape, P)
        if self.case.gev:
            result["raw_mean"] = self.scalar(design)
        else:
            log_design = (log(2) + design) / LOG10
            result["log_mean"] = self.scalar(log_design)
            result["log_var"] = self.scalar((log_design - result["log_mean"].reference) ** 2)
            lower = g.mu + g.scale * _score(self.case, g.shape, 0.1)
            result["lower_raw_mean"] = self.scalar(2 * np.exp(lower))
        return result


def _verify_refinement(case: Case, coarse: dict[str, Metric], fine: dict[str, Metric]) -> None:
    assert set(coarse) == set(fine)
    for key, value in fine.items():
        previous = coarse[key]
        assert abs(value.reference - previous.reference) <= 3e-7 * (1 + abs(value.reference)), key
        if key == "at_mean":
            continue
        assert isfinite(value.influence), key
        assert value.influence > 0, key
        assert abs(value.influence - previous.influence) <= 0.01 * value.influence, key

    # Cross-check original-coordinate independently integrated WP06 scalars.
    original = shape_reference(case.family, case.bounds, 56)
    keys = ("evidence", "mean_0", "mean_1", "mean_2", *(f"cov_{i}_{j}" for i, j in PAIRS), "expected_aep")
    for key, value, coefficient in zip(keys, original.values[:-1], original.variance_coefficients[:-1], strict=True):
        metric = fine[key]
        assert abs(metric.reference - value) <= 3e-7 * (1 + abs(value)), key
        assert abs(metric.influence - coefficient) <= 0.01 * coefficient, key


def reference_receipt(case: Case) -> tuple[Reference, dict[str, Metric], dict[str, object]]:
    """Compute reference-only evidence; no actual sampler execution."""
    first, second = Reference(case, 32, 64, 14), Reference(case, 56, 96, 16)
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
        print("ISSUE13_SHAPE_REFERENCE_UNRESOLVED " + json.dumps(receipt, sort_keys=True))
        raise
    return second, fine, receipt


def _supported(case: Case, draw: tuple[float, ...]) -> bool:
    mu, eta, s = draw
    # The exact tied observation is strictly inside all three censor events,
    # so its support condition implies positive mass for those events.
    if s == 0:
        return True
    factor = 1 if case.gev else 0.5
    return 1 + factor * s * (case.center + 0.2 - mu) / exp(eta) > 0


@dataclass(frozen=True)
class Check:
    reference: float
    sample: float
    target: float
    comparison: float
    tolerance: float
    status: str


def _check(metric: Metric, sample: float, *, comparison: float | None = None) -> Check:
    target = metric.reference if metric.probability is None else metric.probability
    value = sample if comparison is None else comparison
    status = "pass" if isfinite(value) and abs(value - target) <= metric.tolerance else "mismatch"
    if metric.probability is not None and metric.tolerance >= min(target, 1 - target):
        status = "indeterminate"
    return Check(metric.reference, sample, target, value, metric.tolerance, status)


def _parameters(run: ExecutedShapePosterior, metrics: dict[str, Metric]) -> dict[str, Check]:
    means = tuple(x.mean for x in run.moments.parameters)
    checks = {"evidence": _check(metrics["evidence"], exp(run.log_evidence))}
    for i, mean in enumerate(means):
        checks[f"mean_{i}"] = _check(metrics[f"mean_{i}"], mean)
    for i, j in PAIRS:
        name = f"cov_{i}_{j}"
        cov = run.moments.covariance[i][j]
        centered = cov + (means[i] - metrics[f"mean_{i}"].reference) * (means[j] - metrics[f"mean_{j}"].reference)
        checks[name] = _check(metrics[name], cov, comparison=centered)
    return checks


def _outputs(
    case: Case, run: ExecutedShapePosterior, reference: Reference, metrics: dict[str, Metric], checks: dict[str, Check]
) -> None:
    model = synthetic_shape_model(case.family, case.bounds)
    reason = model.raw_mean_undefined_reason(P)
    assert (reason is None) == case.gev
    assert model.raw_mean_undefined_reason(0.1) is None
    output = quantile_outputs(
        run.particles,
        P,
        model.kernel,
        interval_mass=MASS,
        mean_undefined_reason=reason,
        log_undefined_reason="positive posterior mass of nonpositive GEV designs" if case.gev else None,
        direct_upper_tail=True,
    )
    means = tuple(x.mean for x in run.moments.parameters)
    plug = _plugin(case, means[0], means[1], means[2])
    value = output.at_expected_parameters
    tol = 3e-7 * (1 + abs(plug))
    checks["at_mean"] = Check(
        metrics["at_mean"].reference, value, plug, value, tol, "pass" if abs(value - plug) <= tol else "mismatch"
    )
    for key, estimate in (
        ("design_lower", output.probability_limits[0]),
        ("design_median", output.median_of_quantiles),
        ("design_upper", output.probability_limits[1]),
    ):
        probability, _ = reference.design_probability(reference.coordinate(estimate))
        checks[key] = _check(metrics[key], estimate, comparison=probability)
    q = output.predictive_quantile
    checks["predictive"] = _check(
        metrics["predictive"], q, comparison=reference.expectation(reference.survival(reference.coordinate(q)))
    )
    if case.gev:
        assert output.mean_of_quantiles is not None
        checks["raw_mean"] = _check(metrics["raw_mean"], output.mean_of_quantiles)
        assert output.mean_log10_quantile is None
        assert output.standard_deviation_log10_quantile is None
    else:
        assert output.mean_of_quantiles is None
        assert output.mean_undefined_reason == reason
        assert output.mean_log10_quantile is not None
        assert output.standard_deviation_log10_quantile is not None
        log_mean = output.mean_log10_quantile
        variance = output.standard_deviation_log10_quantile**2
        checks["log_mean"] = _check(metrics["log_mean"], log_mean)
        centered = variance + (log_mean - metrics["log_mean"].reference) ** 2
        checks["log_var"] = _check(metrics["log_var"], variance, comparison=centered)
        lower = fsum(
            w * model.kernel(draw).ppf(0.1) for w, draw in zip(run.particles.weights, run.particles.draws, strict=True)
        )
        checks["lower_raw_mean"] = _check(metrics["lower_raw_mean"], lower)


def _stream(case: Case, seed: int, reference: Reference, metrics: dict[str, Metric]) -> dict[str, object]:
    receipt: dict[str, object] = {"seed": seed, "status": "execution_error"}
    checks: dict[str, Check] = {}
    try:
        model = synthetic_shape_model(case.family, case.bounds)
        run = sample_shape_case(
            case.family,
            case.bounds,
            ExplicitSamplingControls(
                draw_count=DRAWS, random_seed=seed, minimum_effective_size=300, maximum_single_weight=0.03
            ),
        )
        support = tuple(_supported(case, draw) for draw in run.particles.draws)
        mismatches = sum(ok != isfinite(ll) for ok, ll in zip(support, run.particles.log_likelihood, strict=True))
        zeros = sum(ok and w == 0 for ok, w in zip(support, run.particles.weights, strict=True))
        receipt.update(
            input_sha256=model.source_sha256,
            coordinates=model.coordinates,
            ess=run.moments.effective_sample_size,
            largest_weight=run.moments.largest_weight,
            support_rejected=support.count(False),
            support_mismatches=mismatches,
            numerical_zero_weights_on_support=zeros,
            undefined="log10 design moments" if case.gev else "upper raw design mean",
        )
        checks.update(_parameters(run, metrics))
        probability = probability_outputs(run.particles, case.flow(1), model.kernel, interval_mass=MASS)
        checks["expected_f"] = _check(metrics["expected_f"], probability.expected_non_exceedance)
        checks["expected_aep"] = _check(metrics["expected_aep"], probability.expected_aep)
        _outputs(case, run, reference, metrics, checks)
        passed = not mismatches and not zeros and set(checks) == set(metrics)
        receipt["status"] = "pass" if passed and all(c.status == "pass" for c in checks.values()) else "nonpass"
    except (ArithmeticError, AssertionError, ValueError) as exc:
        receipt["reason"] = repr(exc)
    receipt["comparisons"] = {name: asdict(check) for name, check in checks.items()}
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
        FrozenReference, json.loads(Path(__file__).with_name("issue13_shape_reference_v1.json").read_text("utf-8"))
    )
    assert frozen["schema"] == "issue13-bounded-shape-reference/1"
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
        if key == "at_mean":
            assert metric.influence == 0
        else:
            assert metric.influence > 0, key
    return metrics


def verify_frozen_references() -> None:
    """Explicit reference-only requalification; never rewrite the frozen targets."""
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
        print("ISSUE13_SHAPE_REFERENCE_VERIFIED " + json.dumps(receipt, sort_keys=True, allow_nan=False))


@pytest.mark.parametrize("case", CASES, ids=[c.name for c in CASES])
def test_issue13_bounded_shape(
    case: Case, record_property: Callable[[str, object], None], issue13_seeds: tuple[int, ...]
) -> None:
    receipt: dict[str, object] = {
        "schema": "issue13-bounded-shape-comparator/1",
        "case": case.name,
        "checkout": os.environ.get("GITHUB_SHA", "local: record git rev-parse HEAD"),
        "toolkit": __version__,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "seeds": issue13_seeds,
        "qualification_mode": "routine_regression" if len(issue13_seeds) == 1 else "full_comparator",
        "draw_count": DRAWS,
        "p": P,
        "credible_mass": MASS,
        "shape_bounds": case.bounds,
    }
    try:
        start = perf_counter()
        frozen = _load_frozen_reference()
        metrics = _frozen_metrics(case, frozen)
        record = frozen["cases"][case.name]
        receipt["reference_mode"] = "frozen_targets_live_probability"
        receipt["reference_source_head"] = frozen["reference_source_head"]
        receipt["reference_source_tree"] = frozen["reference_source_tree"]
        receipt["reference_run"] = frozen["reference_run"]
        receipt["reference_job"] = frozen["reference_job"]
        receipt["reference"] = record

        # Reuse the pre-sampling targets and coefficients. A single refined
        # independent grid still evaluates population CDF/SF at the actual
        # sampled design limits and predictive inverse in each stream.
        ref = Reference(case, 56, 96, 16)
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
        assert all(s["status"] == "pass" for s in streams), streams
    except (ArithmeticError, AssertionError, ValueError) as exc:
        receipt["nonpass"] = repr(exc)
        raise
    finally:
        record_property(
            "comparator_receipt", "ISSUE13_SHAPE_RECEIPT " + json.dumps(receipt, sort_keys=True, allow_nan=False)
        )


if __name__ == "__main__":
    verify_frozen_references()
