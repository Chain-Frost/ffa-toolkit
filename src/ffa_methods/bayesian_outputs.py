"""WP06: weighted Bayesian outputs, without an unverified legacy proposal algorithm.

Inputs must already be in the source parameter coordinates. This is an internal
composition component, not a complete FLIKE-compatible fitting workflow.
"""

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from math import exp, fsum, inf, isfinite, ldexp, log, nextafter
from sys import float_info
from typing import TypeAlias, cast

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import norm
from scipy.optimize import brentq

from .contracts import DistributionKernel, ParameterSummary, RunProvenance
from .estimated_scale_kernel import EstimatedScaleKernel

KernelFactory: TypeAlias = Callable[[tuple[float, ...]], DistributionKernel]
FloatArray: TypeAlias = NDArray[np.float64]
FloatValues: TypeAlias = Sequence[float] | FloatArray


def _density_log_ratio(log_likelihood: float, log_prior: float, log_proposal: float) -> float:
    """Preserve finite large ratios without overflowing intermediate sums.

    math.fsum itself can overflow before cancellation, so try each possible
    pair first. A representable sum of three finite terms has at least one
    ordering without an overflowing intermediate.
    """
    for terms in (
        (log_likelihood, log_prior, -log_proposal),
        (log_likelihood, -log_proposal, log_prior),
        (log_prior, -log_proposal, log_likelihood),
    ):
        try:
            return fsum(terms)
        except OverflowError:
            continue
    msg = "importance density ratio is not finite"
    raise ValueError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class ImportanceParticles:
    """Proposal draws and unaltered density terms, with explicit run custody.

    Values must be densities in *the same named coordinates*. WP05 is responsible
    for the source prior and all transformation Jacobians. No proposal or default
    density is manufactured by this class.
    """

    coordinates: tuple[str, ...]
    draws: tuple[tuple[float, ...], ...]
    log_likelihood: tuple[float, ...]
    log_prior: tuple[float, ...]
    log_proposal: tuple[float, ...]
    provenance: RunProvenance
    proposal_description: str
    random_stream_description: str
    weights: tuple[float, ...] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        """Validate density and shape without dropping invalid samples silently."""
        n = len(self.draws)
        if not self.coordinates or len(set(self.coordinates)) != len(self.coordinates):
            msg = "parameter coordinates must be nonempty and unique"
            raise ValueError(msg)
        if not n or any(len(a) != n for a in (self.log_likelihood, self.log_prior, self.log_proposal)):
            msg = "density terms must have one entry per nonempty draw set"
            raise ValueError(msg)
        if any(len(draw) != len(self.coordinates) or any(not isfinite(x) for x in draw) for draw in self.draws):
            msg = "each proposal draw must have finite coordinates in the declared order"
            raise ValueError(msg)
        if not self.proposal_description.strip() or not self.random_stream_description.strip():
            msg = "proposal and random-stream provenance must be explicit"
            raise ValueError(msg)
        if any(not isfinite(x) for x in self.log_proposal):
            msg = "the proposal log density must be finite for each sampled draw"
            raise ValueError(msg)
        if any(x != x or x == inf for x in (*self.log_likelihood, *self.log_prior)):
            msg = "target log densities must be finite or negative infinity"
            raise ValueError(msg)
        log_weights = tuple(
            _density_log_ratio(a, b, c)
            for a, b, c in zip(self.log_likelihood, self.log_prior, self.log_proposal, strict=True)
        )
        if any(w != w or w == inf for w in log_weights):
            msg = "importance density ratio is not finite"
            raise ValueError(msg)
        greatest = max(log_weights)
        if greatest == -inf:
            msg = "all importance weights are zero; posterior is not represented"
            raise ValueError(msg)
        scaled = tuple(exp(w - greatest) for w in log_weights)
        total = fsum(scaled)
        weights = tuple(w / total for w in scaled)
        object.__setattr__(self, "weights", weights)


@dataclass(frozen=True, slots=True, kw_only=True)
class PosteriorMoments:
    """Population moments in original coordinates, not rescaled library coordinates."""

    parameters: tuple[ParameterSummary, ...]
    covariance: tuple[tuple[float, ...], ...]
    correlation: tuple[tuple[float | None, ...], ...]
    effective_sample_size: float
    effective_fraction: float
    largest_weight: float
    zero_weight_count: int
    entropy_effective_size: float


@dataclass(frozen=True, slots=True, kw_only=True)
class QuantileOutputs:
    """Posterior and predictive quantiles at one annual probability.

    Attributes
    ----------
    non_exceedance : float
        Annual non-exceedance fraction in (0, 1).
    at_expected_parameters : float
        Quantile evaluated at the weighted mean of the source parameters,
        in the fitted discharge unit.
    mean_of_quantiles, median_of_quantiles : float or None
        Weighted mean and median of component quantiles in the fitted
        discharge unit. Only the mean may be undefined.
    predictive_quantile : float
        Quantile of the mixture of the weighted component distributions,
        in the fitted discharge unit.
    probability_limits : tuple of float
        Lower and upper pointwise posterior limits on the component
        quantiles, in the fitted discharge unit.
    mean_log10_quantile, standard_deviation_log10_quantile : float or None
        Weighted moments of the base-10 logarithms of component quantiles.
        Both are omitted for nonpositive quantiles with positive weight or
        when the model supplies an explicit reason.
    nonpositive_quantile_weight : float
        Total normalised posterior weight of component quantiles at or
        below zero.
    interval_mass : float
        Central posterior mass as a fraction in (0, 1).
    lower_limit_effective_size, upper_limit_effective_size : float
        Effective particle counts in the respective tails of the
        component quantiles at the reported limits.
    mean_undefined_reason, log_undefined_reason : str or None
        Model-supplied explanations for omitting raw mean or log summaries.
    """

    non_exceedance: float
    at_expected_parameters: float
    mean_of_quantiles: float | None
    median_of_quantiles: float
    predictive_quantile: float
    probability_limits: tuple[float, float]
    mean_log10_quantile: float | None
    standard_deviation_log10_quantile: float | None
    nonpositive_quantile_weight: float
    interval_mass: float
    lower_limit_effective_size: float
    upper_limit_effective_size: float
    mean_undefined_reason: str | None = None
    log_undefined_reason: str | None = None


@dataclass(frozen=True, slots=True, kw_only=True)
class ProbabilityOutputs:
    """Posterior mean probabilities and return periods for one discharge.

    Attributes
    ----------
    discharge : float
        Fixed discharge in the fitted discharge unit.
    expected_non_exceedance, expected_aep : float
        Posterior mean annual CDF and survival probabilities as fractions,
        evaluated separately. The legacy *Expected probability* column
        corresponds to the CDF.
    return_period : float
        Reciprocal of expected AEP in years. A zero expected AEP gives infinity.
    return_period_limits : tuple of float
        Lower and upper equal-tailed posterior limits in years. These
        are weighted quantiles of individual reciprocal AEPs.
    interval_mass : float
        Central posterior mass as a fraction in (0, 1).
    zero_survival_weight : float
        Sum of normalised posterior weights for components with zero AEP.

    Examples
    --------
    Two equally weighted components have annual exceedance probabilities
    of 0.50 and 0.25 at the same discharge. The point return period uses
    the reciprocal of the weighted probability.

    >>> weights = (0.5, 0.5)
    >>> survival = (0.50, 0.25)
    >>> aep = weighted_probability_mean(weights, survival)
    >>> aep, round(1.0 / aep, 3)
    (0.375, 2.667)
    >>> periods = tuple(1.0 / p for p in survival)
    >>> tuple(weighted_quantile(periods, weights, p) for p in (0.05, 0.95))
    (2.0, 4.0)
    """

    discharge: float
    expected_non_exceedance: float
    expected_aep: float
    return_period: float
    return_period_limits: tuple[float, float]
    interval_mass: float
    zero_survival_weight: float

    @classmethod
    def certain_exceedance(cls, discharge: float, *, interval_mass: float) -> "ProbabilityOutputs":
        """Represent a known support identity without summing rounded particle weights."""
        if not isfinite(discharge):
            msg = "fixed discharge must be finite"
            raise ValueError(msg)
        _interval_mass(interval_mass)
        return cls(
            discharge=discharge,
            expected_non_exceedance=0.0,
            expected_aep=1.0,
            return_period=1.0,
            return_period_limits=(1.0, 1.0),
            interval_mass=interval_mass,
            zero_survival_weight=0.0,
        )


def _level(probability: float) -> None:
    if not isfinite(probability) or not 0.0 < probability < 1.0:
        msg = "probability must be finite and strictly between zero and one"
        raise ValueError(msg)


def _interval_mass(interval_mass: float) -> None:
    _level(interval_mass)


def weighted_quantile(values: Sequence[float], weights: Sequence[float], probability: float) -> float:
    """Generalized inverse of the weighted empirical CDF, without interpolation."""
    return _weighted_quantiles(values, weights, (probability,))[0]


def _exact_mass_index(weights: FloatArray, probability: float) -> int:
    """Resolve an ambiguous empirical step, where rounding could select another observation."""
    ratios = [float(weight).as_integer_ratio() for weight in weights]
    bits = max(divisor.bit_length() for _, divisor in ratios)
    masses = [numerator << (bits - divisor.bit_length()) for numerator, divisor in ratios]
    p_num, p_den = probability.as_integer_ratio()
    target = (sum(masses) * p_num + p_den - 1) // p_den
    cumulative = 0
    for i, mass in enumerate(masses):
        cumulative += mass
        if cumulative >= target:
            return i
    msg = "positive total empirical mass must reach the requested probability"
    raise AssertionError(msg)


def _ordered_positive_weights(values: FloatValues, weights: FloatValues) -> tuple[FloatArray, FloatArray]:
    x = np.asarray(values, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    if not x.size or x.ndim != 1 or x.shape != w.shape:
        msg = "values and weights must be nonempty and equally sized"
        raise ValueError(msg)
    if np.any(np.isnan(x) | np.isneginf(x)):
        msg = "quantile values must not include NaN or negative infinity"
        raise ValueError(msg)
    if np.any(~np.isfinite(w) | (w < 0)):
        msg = "weights must be finite and nonnegative"
        raise ValueError(msg)
    positive = w > 0
    if not np.any(positive):
        msg = "positive finite total weight is required"
        raise ValueError(msg)
    x, w = x[positive], w[positive]
    order = np.argsort(x, kind="stable")
    return x[order], w[order]


def _weighted_quantiles(
    values: FloatValues, weights: FloatValues, probabilities: tuple[float, ...]
) -> tuple[float, ...]:
    if any(not isfinite(p) or not 0.0 <= p <= 1.0 for p in probabilities):
        msg = "weighted quantile probability must be within [0, 1]"
        raise ValueError(msg)
    x, w = _ordered_positive_weights(values, weights)
    count = int(x.size)
    equal = bool(np.all(w == w[0]))
    # Scaling prevents overflow for unnormalized finite weights. Preserve the
    # supplied weights for the rare ambiguous step comparison.
    cumulative = np.cumsum(w / np.max(w))
    total = float(cumulative[-1])
    # Sequential nonnegative summation has an O(n*eps) relative error bound;
    # leave margin for scaling and the target product. This is only a trigger
    # for resolving a discrete choice, not an output precision certificate.
    margin = 8 * float_info.epsilon * count * total
    result: list[float] = []
    for p in probabilities:
        if p == 0:
            index = 0
        elif p == 1:
            index = count - 1
        elif equal:
            numerator, denominator = p.as_integer_ratio()
            index = (count * numerator + denominator - 1) // denominator - 1
        else:
            target = p * total
            index = min(int(np.searchsorted(cumulative, target, side="left")), count - 1)
            if abs(float(cumulative[index]) - target) <= margin or (
                index > 0 and abs(float(cumulative[index - 1]) - target) <= margin
            ):
                index = _exact_mass_index(w, p)
        result.append(float(x[index]))
    return tuple(result)


def _centered_parameter_moments(
    weights: FloatArray, draws: FloatArray, means: FloatArray
) -> tuple[tuple[tuple[float, ...], ...], tuple[float, ...], tuple[tuple[float | None, ...], ...]]:
    """Population covariance as the Gram matrix of square-root weighted residuals."""
    positive = weights > 0
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        centered: FloatArray = np.sqrt(weights[positive, None]) * (draws[positive] - means)
        covariance = centered.T @ centered
    if not np.all(np.isfinite(centered)) or not np.all(np.isfinite(covariance)):
        msg = "posterior moments overflow; parameter scaling or proposal is inadequate"
        raise ValueError(msg)
    # BLAS's scaled Euclidean norm avoids squaring tiny residuals first.
    deviations = np.asarray([cast(float, norm(column)) for column in centered.T], dtype=np.float64)
    standardized = np.divide(centered, deviations, out=np.zeros_like(centered), where=deviations > 0)
    correlation = np.clip(standardized.T @ standardized, -1.0, 1.0)
    dim = len(means)
    return (
        tuple(tuple(float(value) for value in row) for row in covariance),
        tuple(float(value) for value in deviations),
        tuple(
            tuple(float(correlation[i, j]) if deviations[i] > 0 and deviations[j] > 0 else None for j in range(dim))
            for i in range(dim)
        ),
    )


def posterior_moments(particles: ImportanceParticles) -> PosteriorMoments:
    """Weighted covariance uses posterior-population (not unbiased sample) units."""
    weights = np.asarray(particles.weights, dtype=np.float64)
    draws = np.asarray(particles.draws, dtype=np.float64)
    means = np.asarray([weighted_expectation(weights, column) for column in draws.T], dtype=np.float64)
    if not np.all(np.isfinite(means)):
        msg = "posterior moments overflow; parameter scaling or proposal is inadequate"
        raise ValueError(msg)
    covariance, deviations, correlations = _centered_parameter_moments(weights, draws, means)
    if not all(isfinite(value) for value in deviations):
        msg = "posterior moments overflow; parameter scaling or proposal is inadequate"
        raise ValueError(msg)
    ess = 1.0 / float(np.dot(weights, weights))
    positive = weights[weights > 0]
    entropy = exp(-float(np.dot(positive, np.log(positive))))
    return PosteriorMoments(
        parameters=tuple(
            ParameterSummary(name=name, coordinate=name, mean=float(mean), standard_deviation=std)
            for name, mean, std in zip(particles.coordinates, means, deviations, strict=True)
        ),
        covariance=covariance,
        correlation=correlations,
        effective_sample_size=ess,
        effective_fraction=ess / len(weights),
        largest_weight=float(np.max(weights)),
        zero_weight_count=int(np.count_nonzero(weights == 0.0)),
        entropy_effective_size=entropy,
    )


def require_weight_adequacy(
    particles: ImportanceParticles, *, minimum_effective_size: float, maximum_single_weight: float
) -> PosteriorMoments:
    """Fail on caller-defined proposal-quality limits; there is no legacy default.

    These global weight checks do NOT certify rare-quantile tail precision.
    """
    if not isfinite(minimum_effective_size) or minimum_effective_size <= 0:
        msg = "minimum effective sample size must be finite and positive"
        raise ValueError(msg)
    if not isfinite(maximum_single_weight) or not 0 < maximum_single_weight <= 1:
        msg = "maximum single weight must be in (0, 1]"
        raise ValueError(msg)
    summary = posterior_moments(particles)
    if summary.effective_sample_size < minimum_effective_size or summary.largest_weight > maximum_single_weight:
        msg = "importance proposal fails the explicitly requested weight adequacy limits"
        raise ValueError(msg)
    return summary


def tail_effective_sample_size(
    weights: Sequence[float], quantiles: Sequence[float], bound: float, *, upper: bool
) -> float:
    """Weight-only tail resolution diagnostic, not Monte Carlo standard error."""
    return _tail_effective_sample_size(
        np.asarray(weights, dtype=np.float64), np.asarray(quantiles, dtype=np.float64), bound, upper=upper
    )


def _tail_effective_sample_size(weights: FloatArray, quantiles: FloatArray, bound: float, *, upper: bool) -> float:
    if not weights.size or weights.ndim != 1 or weights.shape != quantiles.shape:
        msg = "tail weights and quantiles must be nonempty and equally sized"
        raise ValueError(msg)
    if np.any(~np.isfinite(weights) | (weights < 0)):
        msg = "tail weights must be finite and nonnegative"
        raise ValueError(msg)
    if bound != bound or bound == -inf or np.any(np.isnan(quantiles) | np.isneginf(quantiles)):
        msg = "tail quantiles and bound must not contain NaN or negative infinity"
        raise ValueError(msg)
    tail = weights[(quantiles >= bound if upper else quantiles <= bound) & (weights > 0)]
    if not tail.size:
        return 0.0
    relative = tail / np.max(tail)
    total = float(np.sum(relative))
    return total * total / float(np.dot(relative, relative))


def _kernels(particles: ImportanceParticles, factory: KernelFactory) -> tuple[DistributionKernel, ...]:
    """Do not omit failed posterior components or change distributions."""
    return tuple(factory(draw) for draw in particles.draws)


def _component_probabilities(discharge: float, kernels: Sequence[DistributionKernel], *, survival: bool) -> FloatArray:
    batch = EstimatedScaleKernel.batch_probabilities(discharge, kernels, survival=survival)
    if batch is not None:
        return batch
    if survival:
        return np.fromiter((kernel.sf(discharge) for kernel in kernels), dtype=np.float64, count=len(kernels))
    return np.fromiter((kernel.cdf(discharge) for kernel in kernels), dtype=np.float64, count=len(kernels))


def _valid_probabilities(values: FloatArray) -> bool:
    return bool(np.all(np.isfinite(values) & (values >= 0) & (values <= 1)))


def _mixture_probability(
    discharge: float, kernels: Sequence[DistributionKernel], weights: FloatArray, *, survival: bool
) -> float:
    probabilities = _component_probabilities(discharge, kernels, survival=survival)
    if not _valid_probabilities(probabilities):
        kind = "survival" if survival else "non-exceedance"
        msg = f"a posterior component returned an invalid {kind} probability"
        raise ValueError(msg)
    return weighted_probability_mean(weights, probabilities)


def _widen_bracket(bound: float, score: Callable[[float], float], *, upper: bool) -> tuple[float, float]:
    """Correct component PPF roundoff with a bounded real-space expansion."""
    direction = inf if upper else -inf
    adjacent = nextafter(bound, direction)
    if isfinite(adjacent):
        value = score(adjacent)
        if (value >= 0) == upper:
            return adjacent, value
    # An absolute discharge-scale floor escapes rounded CDF plateaus at zero.
    # The adjacent-float trial above retains an inexpensive exact crossing.
    step = max(abs(bound), 1.0) * 1e-12
    for _ in range(32):
        candidate = bound + step if upper else bound - step
        if not isfinite(candidate):
            break
        value = score(candidate)
        if (value >= 0) == upper:
            return candidate, value
        step *= 2
    msg = "posterior-predictive quantile cannot be bracketed at float64 resolution"
    raise ValueError(msg)


def predictive_quantile(
    particles: ImportanceParticles, non_exceedance: float, factory: KernelFactory, *, direct_upper_tail: bool = False
) -> float:
    """Invert the weighted posterior-predictive annual-maximum CDF.

    Parameters
    ----------
    particles : ImportanceParticles
        Weighted draws in the source parameter coordinates.
    non_exceedance : float
        Annual non-exceedance fraction F strictly between zero and one.
    factory : KernelFactory
        Maps source coordinates to the conditional annual-maximum law.
    direct_upper_tail : bool, optional
        Use the component survival functions to resolve the upper tail.

    Returns
    -------
    float
        Predictive quantile in the distribution's discharge unit.

    Raises
    ------
    ValueError
        If the level, component quantiles or inverse cannot be resolved.

    Notes
    -----
    The predictive CDF is the weighted sum of conditional CDFs. Component
    quantiles bracket its inverse in practical float64 discharge tolerance.
    At an atom, retain the crossing instead of interpolating across the
    jump. This quantity includes annual variability and differs from the
    posterior median of conditional design quantiles.

    References
    ----------
    ARR Book 3, chapter 2, sections 2.5 and 2.6.3; method register entry
    ``quantile-estimands``.

    Examples
    --------
    For a design request at F = 0.99, compute the AEP fraction as:

    >>> round(1.0 - 0.99, 2)
    0.01

    The bundled `bayesian-fixed-settings.json` illustrates both conditional
    design and predictive quantiles.
    """
    _level(non_exceedance)
    kernels = _kernels(particles, factory)
    brackets = tuple(kernel.ppf(non_exceedance) for kernel in kernels)
    if any(not isfinite(x) for x in brackets):
        msg = "cannot bracket the predictive quantile: non-finite component quantile"
        raise ValueError(msg)
    return _invert_mixture(non_exceedance, kernels, particles.weights, brackets, direct_upper_tail=direct_upper_tail)


def _invert_mixture(
    non_exceedance: float,
    kernels: Sequence[DistributionKernel],
    weights: FloatValues,
    brackets: FloatValues,
    *,
    direct_upper_tail: bool,
) -> float:
    """Use Brent's solver on the monotone mixture tail and retain its reached side."""
    survival = direct_upper_tail and non_exceedance > 0.5
    target = 1 - non_exceedance if survival else non_exceedance
    w = np.asarray(weights, dtype=np.float64)
    q = np.asarray(brackets, dtype=np.float64)
    positive = w > 0
    low, high = float(np.min(q[positive])), float(np.max(q[positive]))
    left, right = -inf, inf

    def score(discharge: float) -> float:
        nonlocal left, right
        tail = _mixture_probability(discharge, kernels, w, survival=survival)
        residual = target - tail if survival else tail - target
        if residual >= 0:
            right = min(right, discharge)
        else:
            left = max(left, discharge)
        # A plateau exactly at the target is already reached. Do not let
        # a root solver choose an arbitrary point within the plateau.
        return residual if residual != 0 else float_info.min

    low, high = _initial_mixture_bracket(low, high, score)
    if low < 0 < high:
        # Preserve the exact zero atom when it is the crossing.
        if score(0.0) >= 0 and score(nextafter(0.0, -inf)) < 0:
            return 0.0
        low, high = max(low, left), min(high, right)
    if nextafter(high, -inf) <= low:
        return right
    _solve_mixture_bracket(low, high, score)
    if not isfinite(right):
        msg = "posterior-predictive quantile is not finite"
        raise ValueError(msg)
    # Discrete jumps at component quantiles can be returned exactly, without
    # a universal search of adjacent binary64 keys.
    candidates = q[(q > left) & (q <= right) & positive]
    if candidates.size:
        candidate = float(np.min(candidates))
        if score(candidate) >= 0:
            return candidate
    return right


def _initial_mixture_bracket(low: float, high: float, score: Callable[[float], float]) -> tuple[float, float]:
    """Ensure the lower endpoint has not reached the crossing and the upper has."""
    if score(low) >= 0:
        previous = nextafter(low, -inf)
        if isfinite(previous) and score(previous) < 0:
            return previous, low
        low, _ = _widen_bracket(low, score, upper=False)
    if score(high) < 0:
        high, _ = _widen_bracket(high, score, upper=True)
    return low, high


def _solve_mixture_bracket(low: float, high: float, score: Callable[[float], float]) -> None:
    """Solve on the real or log-discharge coordinate; score records the reached side."""
    try:
        if low > 0 and high - low <= 1e-6 * high:
            # A discharge-relative tolerance may span the entire interval for a
            # tightly concentrated mixture. Precondition the same Brent solve
            # on the unit bracket, retaining the evaluated reached-side flow.
            width = high - low

            def scaled_score(value: float) -> float:
                return score(min(high, max(low, low + width * value)))

            brentq(scaled_score, 0.0, 1.0, xtol=1e-12, rtol=4 * float_info.epsilon, maxiter=128)
        elif low > 0 and high / low > 1e8:
            a, b = log(low), log(high)
            low_score, high_score = score(low), score(high)

            def log_score(value: float) -> float:
                if value == a:
                    return low_score
                if value == b:
                    return high_score
                return score(min(high, max(low, exp(value))))

            brentq(log_score, a, b, xtol=1e-12, rtol=4 * float_info.epsilon, maxiter=128)
        else:
            brentq(score, low, high, xtol=float_info.min, rtol=1e-12, maxiter=128)
    except RuntimeError as exc:
        msg = "posterior-predictive quantile did not converge within the float64 solver budget"
        raise ValueError(msg) from exc


def weighted_expectation(weights: FloatValues, values: FloatValues) -> float:
    """Shared stored-weight reduction for ordinary outputs and audit replay.

    Integrands bounded in magnitude by one use a fixed binary scale to
    limit early underflow. In particular this is monotone for probabilities.
    The general finite-value path uses the same supplied normalized weights,
    without further normalization.
    """
    w = np.asarray(weights, dtype=np.float64)
    x = np.asarray(values, dtype=np.float64)
    if w.shape != x.shape:
        msg = "weights and values must be equally sized"
        raise ValueError(msg)
    positive = w > 0
    if np.max(np.abs(x), where=positive, initial=0.0) <= 1.0:
        scaled = np.ldexp(x, 512, out=np.zeros_like(x), where=positive)
        return ldexp(float(np.sum(w * scaled)), -512)
    return float(np.dot(w, x))


def weighted_probability_mean(weights: FloatValues, probabilities: FloatValues) -> float:
    """Use the same float64 reduction as general expectations and audit replay."""
    return weighted_expectation(weights, probabilities)


def log10_quantiles(values: FloatValues, weights: FloatValues) -> FloatArray:
    """Logarithms of finite positive-mass quantiles; zero mass contributes zero."""
    x = np.asarray(values, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    return np.log10(x, out=np.zeros_like(x), where=w > 0)


def weighted_standard_deviation(weights: FloatValues, values: FloatValues, mean: float) -> float:
    """Population SD about the same reported weighted mean, using a scaled norm."""
    w = np.asarray(weights, dtype=np.float64)
    x = np.asarray(values, dtype=np.float64)
    return float(norm(np.sqrt(w) * (x - mean)))


def quantile_outputs(
    particles: ImportanceParticles,
    non_exceedance: float,
    factory: KernelFactory,
    *,
    interval_mass: float,
    mean_undefined_reason: str | None = None,
    log_undefined_reason: str | None = None,
    direct_upper_tail: bool = False,
) -> QuantileOutputs:
    """Summarise distinct Bayesian flood quantile estimands at one level.

    Parameters
    ----------
    particles : ImportanceParticles
        Weighted draws in the source parameter coordinates.
    non_exceedance : float
        Annual non-exceedance fraction F strictly between zero and one.
    factory : KernelFactory
        Maps source coordinates to the conditional annual-maximum law.
    interval_mass : float
        Central posterior interval mass as a fraction strictly inside (0, 1).
    mean_undefined_reason : str or None, optional
        Model-based reason to omit a mathematically undefined raw mean.
    log_undefined_reason : str or None, optional
        Model-based reason to omit log10 summaries.
    direct_upper_tail : bool, optional
        Use the component survival functions to resolve the upper tail.

    Returns
    -------
    QuantileOutputs
        Expected-parameter quantile, posterior design-quantile summaries,
        interval limits, predictive quantile and applicable warnings.

    Raises
    ------
    ValueError
        If probabilities or a required component evaluation are invalid.

    Notes
    -----
    Expected-parameter output evaluates the law at the posterior mean of
    source coordinates. Conditional design summaries take the quantile
    within each component first. Predictive output inverts the mixture CDF.
    Design limits are pointwise posterior probability limits. A finite
    sample average cannot supply a model mean known to diverge.

    References
    ----------
    ARR Book 3, chapter 2, sections 2.5 and 2.6.3; method register entry
    ``quantile-estimands``.
    """
    return quantile_series(
        particles,
        (non_exceedance,),
        factory,
        interval_mass=interval_mass,
        mean_undefined_reasons=(mean_undefined_reason,),
        log_undefined_reason=log_undefined_reason,
        direct_upper_tail=direct_upper_tail,
    )[0]


def quantile_series(
    particles: ImportanceParticles,
    levels: tuple[float, ...],
    factory: KernelFactory,
    *,
    interval_mass: float,
    mean_undefined_reasons: tuple[str | None, ...] | None = None,
    log_undefined_reason: str | None = None,
    direct_upper_tail: bool = False,
) -> tuple[QuantileOutputs, ...]:
    """Evaluate a single series without retaining its components beyond this call."""
    return PosteriorEvaluator(particles, factory).quantiles(
        levels,
        interval_mass=interval_mass,
        mean_undefined_reasons=mean_undefined_reasons,
        log_undefined_reason=log_undefined_reason,
        direct_upper_tail=direct_upper_tail,
    )


def _quantile_at_level(
    kernels: tuple[DistributionKernel, ...],
    weights: FloatArray,
    expected: DistributionKernel,
    non_exceedance: float,
    *,
    interval_mass: float,
    mean_undefined_reason: str | None,
    log_undefined_reason: str | None,
    direct_upper_tail: bool,
) -> QuantileOutputs:
    quantiles = np.fromiter((k.ppf(non_exceedance) for k in kernels), dtype=np.float64, count=len(kernels))
    if not np.all(np.isfinite(quantiles)):
        msg = "a posterior component produced a non-finite quantile"
        raise ValueError(msg)
    at_expected = expected.ppf(non_exceedance)
    if not isfinite(at_expected):
        msg = "expected-parameter quantile is not finite"
        raise ValueError(msg)
    tail = (1.0 - interval_mass) / 2.0
    lower_limit, median, upper_limit = _weighted_quantiles(quantiles, weights, (tail, 0.5, 1.0 - tail))
    nonpositive = float(np.sum(weights[quantiles <= 0]))
    if nonpositive or log_undefined_reason:
        mean_log = sd_log = None
    else:
        log_quantiles = log10_quantiles(quantiles, weights)
        mean_log = weighted_expectation(weights, log_quantiles)
        sd_log = weighted_standard_deviation(weights, log_quantiles, mean_log)
    return QuantileOutputs(
        non_exceedance=non_exceedance,
        at_expected_parameters=at_expected,
        mean_of_quantiles=weighted_expectation(weights, quantiles) if mean_undefined_reason is None else None,
        median_of_quantiles=median,
        predictive_quantile=_invert_mixture(
            non_exceedance, kernels, weights, quantiles, direct_upper_tail=direct_upper_tail
        ),
        probability_limits=(lower_limit, upper_limit),
        mean_log10_quantile=mean_log,
        standard_deviation_log10_quantile=sd_log,
        nonpositive_quantile_weight=nonpositive,
        interval_mass=interval_mass,
        lower_limit_effective_size=_tail_effective_sample_size(weights, quantiles, lower_limit, upper=False),
        upper_limit_effective_size=_tail_effective_sample_size(weights, quantiles, upper_limit, upper=True),
        mean_undefined_reason=mean_undefined_reason,
        log_undefined_reason=log_undefined_reason,
    )


def _return_period_limits(periods: FloatArray, weights: FloatArray, tail: float) -> tuple[float, float]:
    lower, upper = _weighted_quantiles(periods, weights, (tail, 1.0 - tail))
    return lower, upper


def probability_outputs(
    particles: ImportanceParticles, discharge: float, factory: KernelFactory, *, interval_mass: float
) -> ProbabilityOutputs:
    """Evaluate a single fixed discharge."""
    return PosteriorEvaluator(particles, factory).probability(discharge, interval_mass=interval_mass)


@dataclass(frozen=True)
class PosteriorEvaluator:
    """Share components only for one set of output particles and one distribution law.

    Defer work until a requested output needs it. A support identity needs no
    components, and probability-only tables need no expected-parameter kernel.
    """

    particles: ImportanceParticles
    factory: KernelFactory

    @cached_property
    def _weights(self) -> FloatArray:
        return np.asarray(self.particles.weights, dtype=np.float64)

    @cached_property
    def _kernels(self) -> tuple[DistributionKernel, ...]:
        return _kernels(self.particles, self.factory)

    @cached_property
    def _expected(self) -> DistributionKernel:
        means = tuple(p.mean for p in posterior_moments(self.particles).parameters)
        return self.factory(means)

    def probabilities(self, discharges: tuple[float, ...], *, interval_mass: float) -> tuple[ProbabilityOutputs, ...]:
        """Evaluate fixed-discharge probabilities in request order.

        Parameters
        ----------
        discharges : tuple of float
            Finite discharges in the fitted distribution's units.
        interval_mass : float
            Central posterior mass as a fraction strictly between zero and one.

        Returns
        -------
        tuple of ProbabilityOutputs
            One result per discharge, including duplicates. See `probability`
            for the return-period estimate and posterior limits.

        Raises
        ------
        ValueError
            If any requested evaluation has invalid inputs or probabilities.
        """
        return tuple(self.probability(q, interval_mass=interval_mass) for q in discharges)

    def quantiles(
        self,
        levels: tuple[float, ...],
        *,
        interval_mass: float,
        mean_undefined_reasons: tuple[str | None, ...] | None = None,
        log_undefined_reason: str | None = None,
        direct_upper_tail: bool = False,
    ) -> tuple[QuantileOutputs, ...]:
        """Evaluate flood quantiles using the same posterior at each level.

        Parameters
        ----------
        levels : tuple of float
            Annual non-exceedance fractions strictly between zero and one.
        interval_mass : float
            Central posterior mass as a fraction strictly between zero and one.
        mean_undefined_reasons : tuple of str or None, optional
            One entry per level, with a reason where the raw mean is undefined
            and None elsewhere. Omit to supply no reasons.
        log_undefined_reason : str or None, optional
            Reason to omit log10 summaries across all levels.
        direct_upper_tail : bool, optional
            Use component survival functions to resolve the upper tail.

        Returns
        -------
        tuple of QuantileOutputs
            Expected-parameter, conditional design and predictive quantiles
            in request order. Design limits are pointwise. An empty request
            returns an empty tuple without evaluating the posterior.

        Raises
        ------
        ValueError
            If probabilities or component evaluations are invalid, or a
            non-empty request has a different number of levels and reasons.

        See Also
        --------
        quantile_outputs : Definitions of the individual quantile estimands.
        """
        if not levels:
            return ()
        for level in levels:
            _level(level)
        _interval_mass(interval_mass)
        reasons = (None,) * len(levels) if mean_undefined_reasons is None else mean_undefined_reasons
        return tuple(
            _quantile_at_level(
                self._kernels,
                self._weights,
                self._expected,
                level,
                interval_mass=interval_mass,
                mean_undefined_reason=reason,
                log_undefined_reason=log_undefined_reason,
                direct_upper_tail=direct_upper_tail,
            )
            for level, reason in zip(levels, reasons, strict=True)
        )

    def probability(self, discharge: float, *, interval_mass: float) -> ProbabilityOutputs:
        """Estimate annual probabilities and return periods at a fixed discharge.

        Parameters
        ----------
        discharge : float
            Finite discharge in the same units as the component distributions.
        interval_mass : float
            Central posterior probability mass as a fraction strictly between
            zero and one.

        Returns
        -------
        ProbabilityOutputs
            Expected non-exceedance and exceedance probabilities as fractions,
            return period and equal-tailed limits in years, and posterior weight
            of components with zero survival probability.

        Raises
        ------
        ValueError
            If the discharge or interval mass is invalid or a component
            probability falls outside [0, 1] or is non-finite.

        Notes
        -----
        Average the component CDF and survival probabilities separately to
        preserve tail precision. The reported return period is the reciprocal
        of the expected AEP. Its limits are weighted posterior quantiles of
        the individual component return periods. A zero AEP gives an infinite
        return period.

        References
        ----------
        ARR Book 3, chapter 2, sections 2.5 and 2.6.3; method register entry
        ``quantile-estimands``.
        """
        if not isfinite(discharge):
            msg = "fixed discharge must be finite"
            raise ValueError(msg)
        _interval_mass(interval_mass)
        kernels, weights = self._kernels, self._weights
        non_exceedances = _component_probabilities(discharge, kernels, survival=False)
        survivals = _component_probabilities(discharge, kernels, survival=True)
        if not _valid_probabilities(non_exceedances) or not _valid_probabilities(survivals):
            msg = "posterior component probability is outside [0, 1]"
            raise ValueError(msg)
        expected_f = weighted_probability_mean(weights, non_exceedances)
        expected_aep = weighted_probability_mean(weights, survivals)
        with np.errstate(divide="ignore", over="ignore"):
            periods = np.reciprocal(survivals)
        tail = (1.0 - interval_mass) / 2.0
        return ProbabilityOutputs(
            discharge=discharge,
            expected_non_exceedance=expected_f,
            expected_aep=expected_aep,
            return_period=inf if expected_aep == 0 else 1.0 / expected_aep,
            return_period_limits=_return_period_limits(periods, weights, tail),
            interval_mass=interval_mass,
            zero_survival_weight=float(np.sum(weights[survivals == 0])),
        )
