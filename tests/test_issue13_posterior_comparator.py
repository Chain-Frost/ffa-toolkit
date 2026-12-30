"""Issue #13 matched one-coordinate posterior comparator; independent frozen references.

The frozen model/criteria specification is docs/work/issue13-posterior-comparator.md.
Only synthetic inputs. Independent integration uses SciPy scalar quadrature and
special functions, not the Toolkit likelihood, normalization or output routines.
"""

import json
import os
import platform
from collections.abc import Callable
from dataclasses import asdict, dataclass
from hashlib import sha256
from math import erfc, exp, expm1, inf, isfinite, log, log10, pi, sqrt
from pathlib import Path
from statistics import NormalDist
from time import perf_counter
from typing import TypedDict, cast

import numpy as np
import pytest
import scipy
from scipy.integrate import quad
from scipy.special import gammainc, gammaincc, gammainccinv, gammaincinv

from ffa_methods import __version__
from ffa_methods.additional_posterior import GP_COORDINATES, ClassifiedAdditionalPosterior
from ffa_methods.bayesian_outputs import ProbabilityOutputs, QuantileOutputs, probability_outputs, quantile_outputs
from ffa_methods.contracts import (
    AnnualObservation,
    EvidenceStatus,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
    RunProvenance,
)
from ffa_methods.family_posterior import GEV_LOCATION, LP3_MEAN, ClassifiedFixedFamilyPosterior, PosteriorFamily
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    SamplingError,
    independent_importance_sample,
)
from ffa_methods.lognormal_posterior import MEAN_COORDINATE, SOURCE_CLASSIFICATION, ClassifiedLognormalPosterior
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode

P = 0.99
MASS = 0.8
DRAWS = 3200
NORMAL = NormalDist()
Scalar = Callable[[float], float]
Model = ClassifiedLognormalPosterior | ClassifiedFixedFamilyPosterior | ClassifiedAdditionalPosterior


def _phi(x: float) -> float:
    return exp(-0.5 * x * x) / sqrt(2 * pi)


def _sf(x: float) -> float:
    return erfc(x / sqrt(2)) / 2


@dataclass(frozen=True)
class Case:
    name: str
    family: str
    shape: float
    prior_mean: float
    prior_sd: float

    @property
    def log_flow(self) -> bool:
        return self.family in ("ln", "lp3")

    def flow(self, value: float) -> float:
        return 2 * exp(value) if self.log_flow else 3 + value

    @property
    def exact(self) -> tuple[float, ...]:
        return (self.flow(-0.4), self.flow(0.5)) if self.name == "ln-exact" else (self.flow(0.2),)

    @property
    def censors(self) -> tuple[float, ...]:
        return () if self.name == "ln-exact" else tuple(self.flow(x) for x in (0.8, -0.2, -0.3, 1.1))

    @property
    def fixed_q(self) -> float:
        return self.flow(1.0)

    @property
    def log_reason(self) -> str | None:
        if self.name == "gev-positive":
            return "positive likelihood extends to locations with nonpositive design discharge"
        return None

    def boundary(self, q: float) -> float | None:
        if self.family == "gev":
            return q + 1 / self.shape
        if self.family == "lp3":
            return log(q / 2) + 2 * self.shape
        if self.family == "gp" and q > 1:
            return log((q - 1) / 2)
        return None

    def supported(self, theta: float) -> bool:
        boundary = self.boundary(self.exact[0])
        if boundary is None:
            return True
        return theta < boundary if self.shape > 0 else theta > boundary

    def _log_law(self, theta: float, q: float) -> tuple[float, float, float]:
        if q <= 0:
            return 0.0, 1.0, 0.0
        y = log(q / 2) - theta
        if self.family == "ln":
            return _sf(-y), _sf(y), _phi(y) / q
        x = 4 + 2 * y / self.shape
        if x <= 0:
            return (0.0, 1.0, 0.0) if self.shape > 0 else (1.0, 0.0, 0.0)
        f, s = float(gammainc(4, x)), float(gammaincc(4, x))
        density = exp(3 * log(x) - x) / (3 * q)
        return (f, s, density) if self.shape > 0 else (s, f, density)

    def law(self, theta: float, q: float) -> tuple[float, float, float]:
        """Independent raw CDF, direct survival and raw density."""
        if self.log_flow:
            return self._log_law(theta, q)
        if self.family == "gev":
            t = 1 + self.shape * (q - theta)
            if t <= 0:
                return (0.0, 1.0, 0.0) if self.shape > 0 else (1.0, 0.0, 0.0)
            a = t ** (-1 / self.shape)
            f = exp(-a)
            return f, -expm1(-a), a * f / t
        scale = exp(theta)
        if q < 1:
            return 0.0, 1.0, 0.0
        t = 1 - (q - 1) / (2 * scale)
        if t <= 0:
            return 1.0, 0.0, 0.0
        return -expm1(2 * log(t)), t * t, t / scale

    def likelihood(self, theta: float) -> float:
        if not self.supported(theta):
            return 0.0
        result = 1.0
        for q in self.exact:
            result *= self.law(theta, q)[2]
        if self.censors:
            left, right, low, high = (self.law(theta, q) for q in self.censors)
            interval = high[0] - low[0] if low[0] < 0.5 else low[1] - high[1]
            result *= left[0] * right[1] * interval
        return result

    @property
    def design_offset(self) -> float:
        if self.family == "ln":
            return NORMAL.inv_cdf(P)
        if self.family == "lp3":
            x = float(gammaincinv(4, P) if self.shape > 0 else gammainccinv(4, P))
            return self.shape * (x - 4) / 2
        if self.family == "gev":
            return expm1(-self.shape * log(-log(P))) / self.shape
        return 2 * (1 - sqrt(1 - P))

    def design(self, theta: float) -> float:
        offset = self.design_offset
        if self.log_flow:
            return 2 * exp(theta + offset)
        if self.family == "gev":
            return theta + offset
        return 1 + offset * exp(theta)

    def design_coordinate(self, q: float) -> float:
        offset = self.design_offset
        if self.log_flow:
            return log(q / 2) - offset if q > 0 else -inf
        if self.family == "gev":
            return q - offset
        return log((q - 1) / offset) if q > 1 else -inf


CASES = (
    Case("ln-exact", "ln", 0.0, 0.0, 0.5),
    Case("ln-censored", "ln", 0.0, 0.0, 0.5),
    Case("gev-positive", "gev", 0.5, 3.0, 0.75),
    Case("gev-negative", "gev", -0.5, 3.0, 0.75),
    Case("lp3-positive", "lp3", 1.0, 0.0, 0.75),
    Case("lp3-negative", "lp3", -1.0, 0.0, 0.75),
    Case("gp-negative", "gp", -0.5, log(1.5), 0.4),
)


def _model(case: Case) -> Model:
    rows = [
        AnnualObservation(year=2000 + i, kind=ObservationKind.EXACT, exposure=ExposureKind.SYSTEMATIC, value=q)
        for i, q in enumerate(case.exact)
    ]
    if case.censors:
        left, right, low, high = case.censors
        rows.extend(
            (
                AnnualObservation(
                    year=2001, kind=ObservationKind.LEFT_CENSORED, exposure=ExposureKind.SYSTEMATIC, upper_bound=left
                ),
                AnnualObservation(
                    year=2002, kind=ObservationKind.RIGHT_CENSORED, exposure=ExposureKind.SYSTEMATIC, lower_bound=right
                ),
                AnnualObservation(
                    year=2003,
                    kind=ObservationKind.INTERVAL_CENSORED,
                    exposure=ExposureKind.SYSTEMATIC,
                    lower_bound=low,
                    upper_bound=high,
                ),
                AnnualObservation(year=2004, kind=ObservationKind.MISSING, exposure=ExposureKind.SYSTEMATIC),
                AnnualObservation(
                    year=2005, kind=ObservationKind.EXCLUDED, exposure=ExposureKind.SYSTEMATIC, value=0.0
                ),
            )
        )
    coordinates = (
        (MEAN_COORDINATE,)
        if case.family == "ln"
        else (LP3_MEAN,)
        if case.family == "lp3"
        else (GEV_LOCATION,)
        if case.family == "gev"
        else GP_COORDINATES
    )
    series = ObservationSeries(discharge_unit="m3/s", annual=tuple(rows), year_definition="calendar year")
    prior = JointGaussianPrior(
        coordinates=coordinates,
        means=(case.prior_mean,),
        covariance=((case.prior_sd**2,),),
        source="issue #13 explicit Gaussian source-coordinate density",
        mode=LegacyPriorMode.SUPPLIED,
    )
    digest = sha256(repr((case, rows)).encode()).hexdigest()
    source = "issue #13 synthetic " + case.name
    if case.family == "ln":
        return ClassifiedLognormalPosterior(
            series=series,
            source=source,
            source_sha256=digest,
            source_classification=SOURCE_CLASSIFICATION,
            reference_discharge=2.0,
            fixed_log_sd=0.0,
            prior=prior,
        )
    if case.family == "gp":
        return ClassifiedAdditionalPosterior(
            family=PosteriorFamily.GP,
            series=series,
            source=source,
            source_sha256=digest,
            source_classification=SOURCE_CLASSIFICATION,
            reference_discharge=None,
            fixed_location=1.0,
            fixed_shape=case.shape,
            prior=prior,
        )
    return ClassifiedFixedFamilyPosterior(
        family=PosteriorFamily.GEV if case.family == "gev" else PosteriorFamily.LP3,
        series=series,
        source=source,
        source_sha256=digest,
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=2.0 if case.log_flow else None,
        fixed_log_scale=0.0,
        fixed_shape=case.shape,
        prior=prior,
    )


@dataclass(frozen=True)
class Metric:
    reference: float
    influence: float
    probability: float | None = None

    @property
    def tolerance(self) -> float:
        center = self.reference if self.probability is None else self.probability
        return 6 * sqrt(self.influence / DRAWS) + 5e-8 * (1 + abs(center))


class Reference:
    """Quadrature on prior innovations, with explicit omitted-tail accounting."""

    def __init__(self, case: Case, radius: int, accuracy: float) -> None:
        self.case = case
        self.radius = radius
        self.accuracy = accuracy
        self.max_error = 0.0
        self.normalizer, self.normalizer_error = self._integral(lambda _: 1.0)
        assert 0 < self.normalizer <= 1
        assert self.normalizer_error <= 5e-8
        self.tail = 2e6 * exp(8) * _sf(radius - 4)
        assert self.tail / self.normalizer**2 < 5e-8

    def _integral(self, h: Scalar, *, squared: bool = False, extra: tuple[float, ...] = ()) -> tuple[float, float]:
        case = self.case
        boundaries = tuple(case.boundary(q) for q in (*case.exact, *case.censors))
        points = sorted(
            {
                z
                for x in (*boundaries, *extra)
                if x is not None
                for z in ((x - case.prior_mean) / case.prior_sd,)
                if -self.radius < z < self.radius
            }
        )

        def integrand(z: float) -> float:
            theta = case.prior_mean + case.prior_sd * z
            weight = case.likelihood(theta)
            if weight == 0:
                return 0.0
            assert 0 < weight <= 1
            return _phi(z) * (weight**2 if squared else weight) * h(theta)

        value, error = quad(
            integrand, -self.radius, self.radius, points=points, epsabs=self.accuracy, epsrel=self.accuracy, limit=200
        )
        assert isfinite(value)
        assert isfinite(error)
        return value, error

    def _normalized(self, h: Scalar, *, squared: bool = False, extra: tuple[float, ...] = ()) -> float:
        value, error = self._integral(h, squared=squared, extra=extra)
        power = 2 if squared else 1
        normalized = value / self.normalizer**power
        estimate = error / self.normalizer**power + power * abs(normalized) * self.normalizer_error / self.normalizer
        self.max_error = max(self.max_error, estimate)
        budget = 1e-6 if squared else 5e-8
        assert estimate <= budget * (1 + abs(normalized))
        return normalized

    def expect(self, h: Scalar, extra: tuple[float, ...] = ()) -> float:
        return self._normalized(h, extra=extra)

    def coefficient(self, h: Scalar, center: float, extra: tuple[float, ...] = ()) -> float:
        return self._normalized(lambda t: (h(t) - center) ** 2, squared=True, extra=extra)

    def scalar(self, h: Scalar, extra: tuple[float, ...] = ()) -> Metric:
        center = self.expect(h, extra)
        return Metric(center, self.coefficient(h, center, extra))

    def coordinate_cdf(self, theta: float) -> float:
        return self.expect(lambda t: float(t <= theta), (theta,))

    def survival(self, q: float) -> float:
        boundary = self.case.boundary(q)
        return self.expect(lambda t: self.case.law(t, q)[1], () if boundary is None else (boundary,))

    def _root(self, fn: Scalar, target: float, low: float, high: float) -> float:
        assert fn(low) <= target <= fn(high)
        for _ in range(48):
            midpoint = (low + high) / 2
            if fn(midpoint) < target:
                low = midpoint
            else:
                high = midpoint
        return (low + high) / 2

    def posterior_inverse(self, p: float) -> Metric:
        case = self.case
        theta = self._root(
            self.coordinate_cdf,
            p,
            case.prior_mean - self.radius * case.prior_sd,
            case.prior_mean + self.radius * case.prior_sd,
        )
        return Metric(case.design(theta), self.coefficient(lambda t: float(t <= theta), p, (theta,)), p)

    def predictive_inverse(self) -> Metric:
        case = self.case
        q = self._root(
            lambda x: 1 - self.survival(x),
            P,
            case.design(case.prior_mean - self.radius * case.prior_sd),
            case.design(case.prior_mean + self.radius * case.prior_sd),
        )
        boundary = case.boundary(q)
        return Metric(
            q,
            self.coefficient(lambda t: case.law(t, q)[1], 1 - P, () if boundary is None else (boundary,)),
            1 - P,
        )

    def matrix(self) -> dict[str, Metric]:
        case = self.case
        mean = self.scalar(lambda t: t)
        boundary = case.boundary(case.fixed_q)
        extra = () if boundary is None else (boundary,)
        metrics = {
            "parameter_mean": mean,
            "parameter_variance": self.scalar(lambda t: (t - mean.reference) ** 2),
            "design_mean": self.scalar(case.design),
            "expected_f": self.scalar(lambda t: case.law(t, case.fixed_q)[0], extra),
            "expected_aep": self.scalar(lambda t: case.law(t, case.fixed_q)[1], extra),
            "design_lower": self.posterior_inverse(0.1),
            "design_median": self.posterior_inverse(0.5),
            "design_upper": self.posterior_inverse(0.9),
            "predictive_design": self.predictive_inverse(),
        }
        if case.log_reason is None:
            log_mean = self.scalar(lambda t: log10(case.design(t)))
            metrics["log_design_mean"] = log_mean
            metrics["log_design_variance"] = self.scalar(lambda t: (log10(case.design(t)) - log_mean.reference) ** 2)
        return metrics


class FrozenCase(TypedDict):
    normalizers: list[float]
    max_reference_refinement_difference: float
    max_influence_refinement_difference: float
    radius14_tail_over_z_squared: float
    metrics: dict[str, list[float | None]]


class FrozenReference(TypedDict):
    schema: str
    baseline: str
    frozen_specification_commit: str
    method: str
    python: str
    numpy: str
    scipy: str
    cases: dict[str, FrozenCase]


def _load_frozen_reference() -> FrozenReference:
    path = Path(__file__).with_name("issue13_reference_v1.json")
    frozen = cast(FrozenReference, json.loads(path.read_text(encoding="utf-8")))
    assert frozen["schema"] == "issue13-independent-reference/1"
    assert set(frozen["cases"]) == {case.name for case in CASES}
    return frozen


def _frozen_metrics(case: Case, frozen: FrozenReference) -> dict[str, Metric]:
    values = frozen["cases"][case.name]["metrics"]
    expected = {
        "parameter_mean",
        "parameter_variance",
        "design_mean",
        "expected_f",
        "expected_aep",
        "design_lower",
        "design_median",
        "design_upper",
        "predictive_design",
    }
    if case.log_reason is None:
        expected.update(("log_design_mean", "log_design_variance"))
    assert set(values) == expected | {"expected_parameter_design"}
    levels = {"design_lower": 0.1, "design_median": 0.5, "design_upper": 0.9, "predictive_design": 1 - P}
    metrics: dict[str, Metric] = {}
    for name in expected:
        value, coefficient = values[name]
        assert value is not None, name
        assert isfinite(value), name
        assert coefficient is not None, name
        assert isfinite(coefficient), name
        assert coefficient > 0, name
        metrics[name] = Metric(value, coefficient, levels.get(name))
    plugin, coefficient = values["expected_parameter_design"]
    assert plugin is not None
    assert isfinite(plugin)
    assert coefficient is None
    assert abs(plugin - case.design(metrics["parameter_mean"].reference)) <= 5e-8 * (1 + abs(plugin))
    return metrics


def _check_frozen_reference(case: Case, ref: Reference, metrics: dict[str, Metric]) -> None:
    """Cross-check adaptive quadrature against retained, separate Legendre results."""
    row = _load_frozen_reference()["cases"][case.name]
    assert abs(ref.normalizer - row["normalizers"][1]) <= 5e-8 * (1 + ref.normalizer)
    assert set(row["metrics"]) == {*metrics, "expected_parameter_design"}
    for name, metric in metrics.items():
        reference, coefficient = row["metrics"][name]
        assert reference is not None
        assert coefficient is not None
        assert abs(reference - metric.reference) <= 5e-8 * (1 + abs(reference)), name
        assert abs(coefficient - metric.influence) <= 1e-6 * (1 + abs(coefficient)), name
    expected = row["metrics"]["expected_parameter_design"][0]
    assert expected is not None
    assert abs(expected - case.design(metrics["parameter_mean"].reference)) <= 5e-8 * (1 + abs(expected))


def _check_conjugate(metrics: dict[str, Metric], case: Case) -> None:
    """Existing exact Normal posterior identities, independently of quadrature."""
    variance = 1 / 6
    mean = 0.1 * variance
    posterior = NormalDist(mean, sqrt(variance))
    expected = {
        "parameter_mean": mean,
        "parameter_variance": variance,
        "design_mean": 2 * exp(mean + NORMAL.inv_cdf(P) + variance / 2),
        "expected_f": NORMAL.cdf((1 - mean) / sqrt(1 + variance)),
        "expected_aep": _sf((1 - mean) / sqrt(1 + variance)),
        "design_lower": case.design(posterior.inv_cdf(0.1)),
        "design_median": case.design(mean),
        "design_upper": case.design(posterior.inv_cdf(0.9)),
        "predictive_design": 2 * exp(mean + sqrt(1 + variance) * NORMAL.inv_cdf(P)),
        "log_design_mean": log10(2) + (mean + NORMAL.inv_cdf(P)) / log(10),
        "log_design_variance": variance / log(10) ** 2,
    }
    for name, value in expected.items():
        assert abs(metrics[name].reference - value) <= 5e-8 * (1 + abs(value)), name


def _sample_outputs(
    case: Case, run: IndependentSamplingResult, output: QuantileOutputs, probability: ProbabilityOutputs
) -> tuple[dict[str, float], list[str]]:
    failures: list[str] = []
    sample_mean = run.moments.parameters[0].mean
    sample_variance = run.moments.covariance[0][0]
    sample: dict[str, float] = {
        "parameter_mean": sample_mean,
        "parameter_variance": sample_variance,
        "expected_f": probability.expected_non_exceedance,
        "expected_aep": probability.expected_aep,
        "design_lower": output.probability_limits[0],
        "design_median": output.median_of_quantiles,
        "design_upper": output.probability_limits[1],
        "predictive_design": output.predictive_quantile,
    }
    if output.mean_of_quantiles is None:
        failures.append("missing finite raw design mean")
    else:
        sample["design_mean"] = output.mean_of_quantiles
    if case.log_reason is None:
        if output.mean_log10_quantile is None or output.standard_deviation_log10_quantile is None:
            failures.append("missing finite log design moments")
        else:
            sample["log_design_mean"] = output.mean_log10_quantile
            sample["log_design_variance"] = output.standard_deviation_log10_quantile**2
    elif output.mean_log10_quantile is not None or output.standard_deviation_log10_quantile is not None:
        failures.append("undefined log moments emitted")
    return sample, failures


def _compare(
    case: Case, ref: Reference, metrics: dict[str, Metric], sample: dict[str, float], expected_parameter: float
) -> tuple[dict[str, object], list[str]]:
    comparisons: dict[str, object] = {}
    failures: list[str] = []
    sample_mean = sample["parameter_mean"]
    for name, value in sample.items():
        metric = metrics[name]
        actual = value
        target = metric.reference
        if name == "parameter_variance":
            actual += (sample_mean - metrics["parameter_mean"].reference) ** 2
        elif name == "log_design_variance":
            actual += (sample["log_design_mean"] - metrics["log_design_mean"].reference) ** 2
        elif metric.probability is not None:
            target = metric.probability
            actual = (
                ref.survival(value)
                if name == "predictive_design"
                else ref.coordinate_cdf(case.design_coordinate(value))
            )
        tolerance = metric.tolerance
        indeterminate = metric.probability is not None and not tolerance < min(target, 1 - target)
        passed = not indeterminate and abs(actual - target) <= tolerance
        comparisons[name] = {
            "sample": value,
            "comparison_value": actual,
            "target": target,
            "absolute_error": abs(actual - target),
            "tolerance": tolerance,
            "status": "indeterminate" if indeterminate else "pass" if passed else "mismatch",
        }
        if not passed:
            failures.append(name + (": indeterminate" if indeterminate else ": mismatch"))
    mean = metrics["parameter_mean"]
    lower = case.design(mean.reference - mean.tolerance)
    upper = case.design(mean.reference + mean.tolerance)
    plug_in = case.design(sample_mean)
    expected_parameter_pass = lower <= expected_parameter <= upper and abs(expected_parameter - plug_in) <= 5e-8 * (
        1 + abs(plug_in)
    )
    comparisons["expected_parameter_design"] = {
        "reference": case.design(mean.reference),
        "sample": expected_parameter,
        "independent_sample_plugin": plug_in,
        "lower": lower,
        "upper": upper,
        "status": "pass" if expected_parameter_pass else "mismatch",
    }
    if not expected_parameter_pass:
        failures.append("expected-parameter design mismatch")
    return comparisons, failures


def _stream(case: Case, ref: Reference, metrics: dict[str, Metric], seed: int) -> tuple[dict[str, object], list[str]]:
    model = _model(case)
    prior = model.prior
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates, means=prior.means, covariance=prior.covariance, source="frozen prior proposal"
    )
    controls = ExplicitSamplingControls(
        draw_count=DRAWS, random_seed=seed, minimum_effective_size=300, maximum_single_weight=0.03
    )
    try:
        run = independent_importance_sample(
            proposal=proposal,
            target=model.target(),
            controls=controls,
            provenance=RunProvenance(
                compatibility_profile="independent synthetic issue #13",
                method_id="quantile-estimands",
                method_version="matched-comparator/1",
                package_version=__version__,
                evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
                input_sha256=model.source_sha256,
            ),
        )
    except SamplingError as exc:
        cause = str(exc.__cause__)
        status = "weight_refusal" if "weight adequacy limits" in cause else "sampling_error"
        return {"seed": seed, "status": status, "reason": str(exc), "cause": cause}, [str(exc)]
    particles = run.particles
    support_rejected = 0
    support_mismatches = 0
    numerical_zeros = 0
    for theta, like, weight in zip(particles.draws, particles.log_likelihood, particles.weights, strict=True):
        supported = case.supported(theta[0])
        support_rejected += not supported
        support_mismatches += supported == (like == -inf)
        numerical_zeros += supported and weight == 0
    summary: dict[str, object] = {
        "seed": seed,
        "input_sha256": model.source_sha256,
        "coordinates": model.coordinates,
        "prior_covariance": prior.covariance,
        "ess": run.moments.effective_sample_size,
        "largest_weight": run.moments.largest_weight,
        "support_rejected": support_rejected,
        "support_mismatches": support_mismatches,
        "numerical_zero_weights_on_support": numerical_zeros,
    }
    failures = ["support mismatch"] if support_mismatches else []
    try:
        output = quantile_outputs(
            particles, P, model.kernel, interval_mass=MASS, log_undefined_reason=case.log_reason, direct_upper_tail=True
        )
        probability = probability_outputs(particles, case.fixed_q, model.kernel, interval_mass=MASS)
    except (ArithmeticError, ValueError) as exc:
        summary.update(status="output_error", reason=str(exc))
        return summary, [*failures, str(exc)]
    sample, output_failures = _sample_outputs(case, run, output, probability)
    comparisons, comparison_failures = _compare(case, ref, metrics, sample, output.at_expected_parameters)
    failures.extend(output_failures)
    failures.extend(comparison_failures)
    summary.update(
        status="pass" if not failures else "nonpass",
        comparisons=comparisons,
        log_moment_reason=case.log_reason,
        failures=failures,
    )
    return summary, failures


@pytest.mark.parametrize("case", CASES, ids=[case.name for case in CASES])
def test_matched_posterior(
    case: Case, record_property: Callable[[str, object], None], issue13_seeds: tuple[int, ...]
) -> None:
    """Emit only aggregate synthetic results, including nonpasses, into CI logs."""
    receipt: dict[str, object] = {
        "schema": "issue13-comparator/1",
        "case": asdict(case),
        "exact": case.exact,
        "censors": case.censors,
        "design_f": P,
        "credible_mass": MASS,
        "fixed_discharge": case.fixed_q,
        "draw_count": DRAWS,
        "seeds": issue13_seeds,
        "qualification_mode": "routine_regression" if len(issue13_seeds) == 1 else "full_comparator",
        "minimum_ess": 300,
        "maximum_single_weight": 0.03,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "toolkit": __version__,
        "checkout": os.environ.get("GITHUB_SHA", "local: record git rev-parse HEAD"),
    }
    try:
        start = perf_counter()
        frozen = _load_frozen_reference()
        second = _frozen_metrics(case, frozen)
        row = frozen["cases"][case.name]
        refined = Reference(case, 16, 2e-12)
        assert abs(refined.normalizer - row["normalizers"][1]) <= 5e-8 * (1 + refined.normalizer)
        if case.name == "ln-exact":
            _check_conjugate(second, case)
        receipt["reference_mode"] = "frozen_targets_live_probability"
        receipt["reference_provenance"] = {
            "baseline": frozen["baseline"],
            "specification": frozen["frozen_specification_commit"],
            "method": frozen["method"],
            "python": frozen["python"],
            "numpy": frozen["numpy"],
            "scipy": frozen["scipy"],
        }
        receipt["reference"] = row
        receipt["live_reference"] = {
            "normalizer": refined.normalizer,
            "normalizer_error": refined.normalizer_error,
            "tail_bound_over_z_squared": refined.tail / refined.normalizer**2,
        }
        receipt["reference_setup_seconds"] = perf_counter() - start
        start = perf_counter()
        # The references and influence coefficients are resolved before any draw.
        streams: list[dict[str, object]] = []
        failures: list[str] = []
        for seed in issue13_seeds:
            stream: dict[str, object]
            try:
                stream, reasons = _stream(case, refined, second, seed)
            except (ArithmeticError, AssertionError, ValueError) as exc:
                stream = {"seed": seed, "status": "execution_error", "reason": repr(exc)}
                reasons = [repr(exc)]
            streams.append(stream)
            failures.extend(f"{seed}: {reason}" for reason in reasons)
        receipt["streams"] = streams
        receipt["sampling_and_comparison_seconds"] = perf_counter() - start
        receipt["live_max_normalized_quad_error"] = refined.max_error
        assert not failures, failures
    except (ArithmeticError, AssertionError, ValueError) as exc:
        receipt["nonpass"] = repr(exc)
        raise
    finally:
        record_property("comparator_receipt", "ISSUE13_RECEIPT " + json.dumps(receipt, allow_nan=False, sort_keys=True))


def verify_frozen_references() -> None:
    """Reconstruct both original adaptive references and compare the frozen fixture."""
    for case in CASES:
        start = perf_counter()
        coarse = Reference(case, 14, 2e-11)
        refined = Reference(case, 16, 2e-12)
        first, second = coarse.matrix(), refined.matrix()
        assert abs(coarse.normalizer - refined.normalizer) <= 5e-8 * (1 + refined.normalizer)
        for name, value in second.items():
            initial = first[name]
            assert abs(initial.reference - value.reference) <= 5e-8 * (1 + abs(value.reference)), name
            assert abs(initial.influence - value.influence) <= 1e-6 * (1 + abs(value.influence)), name
        _check_frozen_reference(case, refined, second)
        if case.name == "ln-exact":
            _check_conjugate(second, case)
        receipt: dict[str, object] = {
            "case": case.name,
            "normalizers": [coarse.normalizer, refined.normalizer],
            "normalizer_errors": [coarse.normalizer_error, refined.normalizer_error],
            "max_normalized_quad_errors": [coarse.max_error, refined.max_error],
            "tail_bounds_over_z_squared": [coarse.tail / coarse.normalizer**2, refined.tail / refined.normalizer**2],
            "coarse": {name: asdict(value) for name, value in first.items()},
            "refined": {name: asdict(value) for name, value in second.items()},
        }
        receipt["elapsed_s"] = perf_counter() - start
        print("ISSUE13_REFERENCE_VERIFIED " + json.dumps(receipt, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    verify_frozen_references()
