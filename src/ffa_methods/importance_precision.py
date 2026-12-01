"""Fixed-budget output precision for a bounded, analytically admitted lognormal model.

See docs/wp06-output-precision.md. Conditional numerical integration audit,
not posterior uncertainty, general convergence certification or native defaults.
"""

from collections.abc import Callable
from dataclasses import dataclass, replace
from decimal import Context, Decimal, localcontext
from enum import StrEnum
from fractions import Fraction
from math import erfc, exp, fsum, hypot, inf, isfinite, log, nextafter, sqrt
from statistics import NormalDist
from typing import Literal

from ffa_methods.additional_posterior import ClassifiedAdditionalPosterior
from ffa_methods.bayesian_outputs import ImportanceParticles, predictive_quantile, weighted_quantile
from ffa_methods.censored_inverse_reference import (
    FixedScaleInverseReference,
    InverseEndpoint,
    InverseReferenceReservation,
    fixed_scale_inverse_reference,
    inverse_reference_reservation,
    posterior_design_indicators,
)
from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    ReferenceControls,
    ReferenceKind,
    ReferenceRequest,
    ReferenceValue,
)
from ffa_methods.contracts import EvidenceStatus, ObservationKind, ResultMeaning, RunProvenance
from ffa_methods.estimated_inverse_reference import (
    EstimatedScaleDesignEndpoint,
    EstimatedScaleDesignReference,
    EstimatedScalePredictiveReference,
    estimated_scale_design_reference,
    estimated_scale_predictive_reference,
)
from ffa_methods.estimated_scale_log_moments import centered_log10_sd_reference
from ffa_methods.estimated_scale_reference import (
    EstimatedScaleControls,
    EstimatedScaleKind,
    EstimatedScaleRequest,
    EstimatedScaleValue,
    estimated_scale_reference_terms,
    reciprocal_probability_reference,
)
from ffa_methods.estimated_scale_transforms import (
    expected_parameter_quantile_reference,
    log10_quantile_mean_reference,
)
from ffa_methods.fixed_scale_transforms import (
    centered_location_mean_reference,
    fixed_scale_design_moment_reference,
    fixed_scale_log_design_offset_reference,
)
from ffa_methods.gp_precision_reference import (
    GPDesignInverseReference,
    GPInverseReference,
    GPPeriodInverseReference,
    GPProbabilityReference,
    gp_reference_cell_terms,
)
from ffa_methods.importance_censor_reference import BoundFixedScaleReference, bound_fixed_scale_reference
from ffa_methods.importance_estimated_reference import BoundEstimatedScaleReference, bound_estimated_scale_reference
from ffa_methods.importance_ratio_envelope import RatioEnvelopeError, normalized_log_ratio_bound
from ffa_methods.importance_reflection_reference import (
    has_reflection_symmetry,
    reflected_discharge,
    reflected_discharge_bounds,
)
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitSamplingControls,
    independent_importance_sample,
)
from ffa_methods.lognormal_coordinates import normal_score
from ffa_methods.lognormal_posterior import ClassifiedLognormalPosterior
from ffa_methods.return_period_reference import (
    ReturnPeriodEndpoint,
    ReturnPeriodInverseReference,
    estimated_scale_return_period_reference,
    fixed_scale_return_period_reference,
)

_NORMAL = NormalDist()
_MEAN = ResultMeaning.POSTERIOR_MEAN_QUANTILE
_MEDIAN = ResultMeaning.POSTERIOR_MEDIAN_QUANTILE
_PREDICTIVE = ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE
_QUANTILE_LIMIT = ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT
_PERIOD_LIMIT = ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT
_PERIOD = ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP
_AEP = ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY
_CDF = ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY
_LOG = ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT
_AT_MEAN = ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS
_QUANTILES = frozenset((_MEAN, _MEDIAN, _PREDICTIVE, _QUANTILE_LIMIT, _LOG, _AT_MEAN))
_FLOWS = frozenset((_AEP, _CDF, _PERIOD, _PERIOD_LIMIT))
_LIMITS = frozenset((_QUANTILE_LIMIT, _PERIOD_LIMIT))
_INVERSES = frozenset((_MEDIAN, _PREDICTIVE, _QUANTILE_LIMIT, _PERIOD_LIMIT))
_FIXED_SCALE_INVERSES = frozenset((_MEDIAN, _PREDICTIVE, _QUANTILE_LIMIT))


class PrecisionState(StrEnum):
    CONDITIONAL_PASS = "conditional_pass"  # noqa: S105 -- numerical decision state, not a credential
    CRITERIA_NOT_MET = "criteria_not_met"
    INDETERMINATE = "indeterminate"
    UNDEFINED = "undefined"
    POSITIVE_INFINITY = "positive_infinity"
    EXECUTION_FAILED = "execution_failed"


class PrecisionUnavailableError(ValueError):
    """Unsupported mathematical admission or insufficient numerical resolution."""


def _level(value: float | None) -> float:
    if value is None or not isfinite(value) or not 0 < value < 1:
        msg = "precision probability must be strictly between zero and one"
        raise ValueError(msg)
    return value


@dataclass(frozen=True, slots=True, kw_only=True)
class PrecisionRequest:
    """Complete output identity; levels are non-exceedance fractions, not AEP."""

    meaning: ResultMeaning | Literal["parameter_mean"]
    absolute_tolerance: float
    non_exceedance: float | None = None
    discharge: float | None = None
    interval_mass: float | None = None
    side: Literal["lower", "upper"] | None = None
    log_moment: Literal["mean", "standard_deviation"] | None = None

    def __post_init__(self) -> None:
        if not isfinite(self.absolute_tolerance) or self.absolute_tolerance <= 0:
            msg = "precision tolerance must be finite and positive in the output unit"
            raise ValueError(msg)
        self._check_axes()
        self._check_summary()

    def _check_axes(self) -> None:
        if self.meaning in _QUANTILES:
            _level(self.non_exceedance)
            if self.discharge is None:
                return
        elif self.meaning in _FLOWS:
            if (
                self.non_exceedance is None
                and self.discharge is not None
                and isfinite(self.discharge)
                and self.discharge > 0
            ):
                return
        elif self.meaning == "parameter_mean" and self.non_exceedance is None and self.discharge is None:
            return
        msg = "unsupported output meaning or mismatched probability/discharge axis"
        raise ValueError(msg)

    def _check_summary(self) -> None:
        if self.meaning in _LIMITS:
            _level(self.interval_mass)
            if self.side not in ("lower", "upper"):
                msg = "a posterior probability limit needs an explicit side"
                raise ValueError(msg)
            _level(self.inverse_level)
        elif self.interval_mass is not None or self.side is not None:
            msg = "interval mass/side apply only to posterior limits"
            raise ValueError(msg)
        if self.meaning == _LOG:
            if self.log_moment not in ("mean", "standard_deviation"):
                msg = "a log10 moment needs its explicit kind"
                raise ValueError(msg)
        elif self.log_moment is not None:
            msg = "log10 moment kind applies only to logarithmic moments"
            raise ValueError(msg)

    @property
    def inverse_level(self) -> float:
        if self.meaning == _PREDICTIVE:
            return _level(self.non_exceedance)
        if self.meaning == _MEDIAN:
            return 0.5
        tail = (1 - _level(self.interval_mass)) / 2
        return _level(tail if self.side == "lower" else 1 - tail)

    @property
    def unit_is_discharge(self) -> bool:
        return self.meaning in _QUANTILES and self.meaning != _LOG


def _is_estimated_transform(request: PrecisionRequest) -> bool:
    return request.meaning == _AT_MEAN or (request.meaning == _LOG and request.log_moment == "mean")


def _is_estimated_sd(request: PrecisionRequest) -> bool:
    return request.meaning == _LOG and request.log_moment == "standard_deviation"


def _request_reservation(
    request: PrecisionRequest,
    *,
    estimated: bool,
    fixed_scale_inverse: bool = False,
    estimated_scale_predictive_inverse: bool = False,
    estimated_scale_inverse: bool = False,
    return_period_inverse: bool = False,
    fixed_scale_moments: bool = False,
    gp_predictive_inverse: bool = False,
) -> tuple[int, int, int]:
    """Per-draw evaluations, fixed evaluations per stream, one-sided bounds per audit."""
    if fixed_scale_moments and request.meaning in (_MEAN, _AT_MEAN, _LOG):
        if request.log_moment == "standard_deviation":
            return 12, 8, 4
        return 8, 400, 2
    if return_period_inverse and request.meaning == _PERIOD_LIMIT:
        # Direct component survival, reciprocal, two directed indicator comparisons and weighted checks.
        return 16, 0, 4
    if estimated and request.meaning == _AT_MEAN:
        # Two means and two deterministic transforms per stream. Each
        # inverse Normal reserves 129 point evaluations plus its transform.
        return 8, 260, 4
    if estimated and request.meaning == _LOG and request.log_moment == "mean":
        return 4, 130, 2
    if estimated and _is_estimated_sd(request):
        # Two centered moments, a stably centered sample variance, and
        # bounded reference/replicate transforms. The grid separately
        # reserves the certified inverse Normal and omitted-tail work.
        return 12, 8, 4
    if (estimated_scale_predictive_inverse or estimated_scale_inverse or gp_predictive_inverse) and (
        request.meaning == _PREDICTIVE
    ):
        return 260, 0, 4
    if estimated_scale_inverse and request.meaning in (_MEDIAN, _QUANTILE_LIMIT):
        # Raw inverse, two directed log-space comparisons and their weighted checks.
        return 16, 0, 4
    if fixed_scale_inverse and request.meaning in _FIXED_SCALE_INVERSES:
        # Both sides of both endpoint intervals enter the simultaneous check.
        return (260 if request.meaning == _PREDICTIVE else 6), 0, 4
    return (
        260 if request.meaning == _PREDICTIVE else 4,
        0,
        4 if request.log_moment == "standard_deviation" else 2,
    )


def _gp_posterior_reservation(request: PrecisionRequest) -> tuple[int, int, int]:
    if request.meaning == _PERIOD_LIMIT:
        # Finite endpoints and structural infinity mass always reserved.
        return 24, 0, 6
    if request.meaning in (_MEDIAN, _QUANTILE_LIMIT):
        return 16, 0, 4
    return _request_reservation(request, estimated=False, gp_predictive_inverse=True)


@dataclass(frozen=True, slots=True, kw_only=True)
class PrecisionPlan:
    """Predeclared primary and audit streams, resource and scientific policy."""

    primary: ExplicitSamplingControls
    audit_seeds: tuple[int, ...]
    maximum_total_draws: int
    maximum_scalar_evaluations: int
    alpha: float
    minimum_side_count: int
    minimum_side_ess: float
    maximum_log_ratio: float
    criterion_source: str
    censored_reference_controls: ReferenceControls | None = None
    estimated_scale_reference_controls: EstimatedScaleControls | None = None
    fixed_scale_inverse: bool = False
    estimated_scale_predictive_inverse: bool = False
    estimated_scale_inverse: bool = False
    return_period_inverse: bool = False
    fixed_scale_moments: bool = False
    gp_probability_reference_controls: ReferenceControls | None = None
    gp_predictive_inverse: bool = False
    gp_posterior_inverse: bool = False

    def __post_init__(self) -> None:
        self._check_reference_routes()
        if (
            len(self.audit_seeds) < 2
            or len(set(self.seeds)) != len(self.seeds)
            or any(type(seed) is not int or not 0 <= seed < 2**64 for seed in self.seeds)
        ):
            msg = "one primary and at least two distinct uint64 audit seeds are required"
            raise ValueError(msg)
        if (
            type(self.maximum_total_draws) is not int
            or type(self.maximum_scalar_evaluations) is not int
            or not 0 < self.total_draws <= self.maximum_total_draws
            or self.maximum_scalar_evaluations <= 0
        ):
            msg = "fixed stream schedule exceeds the declared resource budget"
            raise ValueError(msg)
        _level(self.alpha)
        if (
            type(self.minimum_side_count) is not int
            or not 0 < self.minimum_side_count <= self.primary.draw_count // 2
            or not isfinite(self.minimum_side_ess)
            or not 0 < self.minimum_side_ess <= self.primary.draw_count // 2
            or not isfinite(self.maximum_log_ratio)
            or self.maximum_log_ratio <= 0
            or not self.criterion_source.strip()
        ):
            msg = "explicit feasible side-resolution criteria and log-ratio ceiling are required"
            raise ValueError(msg)

    def _check_gp_reference_routes(self) -> None:
        if type(self.gp_posterior_inverse) is not bool or (
            self.gp_posterior_inverse and not self.gp_predictive_inverse
        ):
            msg = "GP posterior inverse requires the explicit GP predictive inverse route"
            raise ValueError(msg)
        if type(self.gp_predictive_inverse) is not bool or (
            self.gp_predictive_inverse and self.gp_probability_reference_controls is None
        ):
            msg = "GP predictive inverse requires explicit GP reference controls"
            raise ValueError(msg)
        if self.gp_probability_reference_controls is not None and (
            self.censored_reference_controls is not None or self.estimated_scale_reference_controls is not None
        ):
            msg = "choose exactly one deterministic reference route"
            raise ValueError(msg)

    def _check_reference_routes(self) -> None:
        self._check_gp_reference_routes()
        if type(self.fixed_scale_inverse) is not bool or (
            self.fixed_scale_inverse and self.censored_reference_controls is None
        ):
            msg = "fixed-scale inverse precision requires explicit censored reference controls"
            raise ValueError(msg)
        if type(self.estimated_scale_predictive_inverse) is not bool or (
            self.estimated_scale_predictive_inverse and self.estimated_scale_reference_controls is None
        ):
            msg = "estimated-scale predictive inverse precision requires explicit estimated-scale reference controls"
            raise ValueError(msg)
        if type(self.estimated_scale_inverse) is not bool or (
            self.estimated_scale_inverse and self.estimated_scale_reference_controls is None
        ):
            msg = "estimated-scale inverse precision requires explicit estimated-scale reference controls"
            raise ValueError(msg)
        if type(self.return_period_inverse) is not bool or (
            self.return_period_inverse and not (self.fixed_scale_inverse or self.estimated_scale_inverse)
        ):
            msg = "return period inverse precision requires explicit full fixed- or estimated-scale inverse controls"
            raise ValueError(msg)
        if type(self.fixed_scale_moments) is not bool or (
            self.fixed_scale_moments and not (self.fixed_scale_inverse and self.return_period_inverse)
        ):
            msg = "fixed-scale moment precision requires explicit full censored inverse controls"
            raise ValueError(msg)
        if self.estimated_scale_predictive_inverse and self.estimated_scale_inverse:
            msg = "choose exactly one estimated-scale inverse route"
            raise ValueError(msg)
        if self.censored_reference_controls is not None and self.estimated_scale_reference_controls is not None:
            msg = "choose exactly one deterministic reference route"
            raise ValueError(msg)

    @property
    def inverse_enabled(self) -> bool:
        return (
            self.fixed_scale_inverse
            or self.estimated_scale_predictive_inverse
            or self.estimated_scale_inverse
            or self.gp_predictive_inverse
        )

    @property
    def seeds(self) -> tuple[int, ...]:
        return (self.primary.random_seed, *self.audit_seeds)

    @property
    def total_draws(self) -> int:
        return len(self.seeds) * self.primary.draw_count

    def preflight(self, requests: tuple[PrecisionRequest, ...]) -> tuple[int, float]:
        if not requests or len(set(requests)) != len(requests):
            msg = "a nonempty unique precision request set is required"
            raise ValueError(msg)
        # Conservative per-draw reservation: existing binary64 predictive inverse
        # uses at most 2*64 bracket expansions + 64 search evaluations, plus
        # component PPFs and two fixed-point audit evaluations.
        costs = tuple(
            _gp_posterior_reservation(item)
            if self.gp_posterior_inverse
            else _request_reservation(
                item,
                estimated=self.estimated_scale_reference_controls is not None,
                fixed_scale_inverse=self.fixed_scale_inverse,
                estimated_scale_predictive_inverse=self.estimated_scale_predictive_inverse,
                estimated_scale_inverse=self.estimated_scale_inverse,
                return_period_inverse=self.return_period_inverse,
                fixed_scale_moments=self.fixed_scale_moments,
                gp_predictive_inverse=self.gp_predictive_inverse,
            )
            for item in requests
        )
        evaluations = self.total_draws * sum(cost[0] for cost in costs) + len(self.seeds) * sum(
            cost[1] for cost in costs
        )
        if evaluations > self.maximum_scalar_evaluations:
            msg = "precision output evaluations exceed the declared budget"
            raise ValueError(msg)
        # Keep slots for unsupported and failed outputs; never recycle alpha.
        bounds = len(self.audit_seeds) * sum(cost[2] for cost in costs)
        tail = self.alpha / bounds
        # The allocated binary64 tail must not exceed the exact share, especially
        # when subnormal spacing is a substantial fraction of that share.
        if Fraction(tail) * bounds > Fraction(self.alpha):
            tail = nextafter(tail, 0.0)
        if not 0 < tail < 0.5:
            msg = "simultaneous one-sided normal critical value is not representable"
            raise ValueError(msg)
        critical = -_NORMAL.inv_cdf(tail)
        if not isfinite(critical) or critical <= 0:
            msg = "simultaneous one-sided normal critical value is not finite and positive"
            raise ValueError(msg)
        return evaluations, critical


@dataclass(frozen=True, slots=True)
class Bounds:
    lower: float
    upper: float

    def contains(self, value: float) -> bool:
        return self.lower <= value <= self.upper


def _window(estimate: float, tolerance: float) -> Bounds:
    # One inward ulp is conservative for a single rounded addition/subtraction.
    lower = nextafter(estimate - tolerance, inf)
    upper = nextafter(estimate + tolerance, -inf)
    if not isfinite(estimate - tolerance) or not isfinite(estimate + tolerance) or not lower < estimate < upper:
        msg = "requested precision window cannot be represented"
        raise PrecisionUnavailableError(msg)
    return Bounds(lower, upper)


def _interval(estimate: float, mcse: float, critical: float) -> Bounds:
    half = critical * mcse
    if not isfinite(half) or half <= 0:
        msg = "stochastic interval half-width is not positive and finite"
        raise PrecisionUnavailableError(msg)
    half = nextafter(half, inf)
    lower, upper = estimate - half, estimate + half
    if not lower < estimate < upper or not isfinite(lower) or not isfinite(upper):
        msg = "stochastic interval cannot be represented"
        raise PrecisionUnavailableError(msg)
    result = Bounds(nextafter(lower, -inf), nextafter(upper, inf))
    if not isfinite(result.lower) or not isfinite(result.upper):
        msg = "outward-rounded stochastic interval is not finite"
        raise PrecisionUnavailableError(msg)
    return result


@dataclass(frozen=True, slots=True)
class SideResolution:
    count: int
    mass: float
    effective_size: float


def _side(terms: list[tuple[float, float]]) -> SideResolution:
    if not terms:
        return SideResolution(0, 0.0, 0.0)
    largest = max(value for value, _ in terms)
    scaled = tuple(value / largest for value, _ in terms)
    return SideResolution(
        len(terms), fsum(weight for _, weight in terms), fsum(scaled) ** 2 / fsum(x * x for x in scaled)
    )


@dataclass(frozen=True, slots=True)
class ScalarCheck:
    estimate: float
    approximate_mcse: float | None
    interval: Bounds | None
    positive: SideResolution
    negative: SideResolution
    reference: float | ReferenceBounds | None
    reason: str | None = None


def _weighted_mean(
    particles: ImportanceParticles, values: tuple[float, ...], *, structural_zeros: bool = False
) -> float:
    if len(values) != len(particles.weights) or any(not isfinite(value) for value in values):
        msg = "invalid or nonfinite scalar integrand"
        raise PrecisionUnavailableError(msg)
    # Normal targets retain the original all-positive gate. The GP route
    # permits only true zero likelihood, not lost positive weights.
    if any(
        weight <= 0 and not (structural_zeros and weight == 0 and like == -inf)
        for weight, like in zip(particles.weights, particles.log_likelihood, strict=True)
    ):
        msg = "positive target weight lost numerical resolution"
        raise PrecisionUnavailableError(msg)
    products = tuple(w * x for w, x in zip(particles.weights, values, strict=True))
    if any(
        product == 0 and value != 0 and weight > 0
        for product, value, weight in zip(products, values, particles.weights, strict=True)
    ):
        msg = "weighted integrand underflow"
        raise PrecisionUnavailableError(msg)
    estimate = fsum(products)
    if not isfinite(estimate):
        msg = "weighted expectation is not finite"
        raise PrecisionUnavailableError(msg)
    return estimate


def _scalar_check(
    particles: ImportanceParticles,
    values: tuple[float, ...],
    reference: float | ReferenceBounds | None,
    plan: PrecisionPlan,
    critical: float,
    *,
    structural_zeros: bool = False,
) -> ScalarCheck:
    estimate = _weighted_mean(particles, values, structural_zeros=structural_zeros)
    positive: list[tuple[float, float]] = []
    negative: list[tuple[float, float]] = []
    for weight, value in zip(particles.weights, values, strict=True):
        if structural_zeros and weight == 0:
            continue
        residual = value - estimate
        product = weight * residual if isfinite(residual) else weight * value - weight * estimate
        if not isfinite(product) or (product == 0 and value != estimate):
            msg = "weighted centered residual is not representable"
            raise PrecisionUnavailableError(msg)
        if product > 0:
            positive.append((product, weight))
        elif product < 0:
            negative.append((-product, weight))
    pos, neg = _side(positive), _side(negative)
    if any(side.count < plan.minimum_side_count or side.effective_size < plan.minimum_side_ess for side in (pos, neg)):
        return ScalarCheck(estimate, None, None, pos, neg, reference, "insufficient centered-contribution resolution")
    # hypot uses scaled Euclidean norm, avoiding premature square underflow.
    mcse = hypot(*(value for value, _ in (*positive, *negative)))
    try:
        interval = _interval(estimate, mcse, critical)
    except PrecisionUnavailableError as exc:
        return ScalarCheck(estimate, None, None, pos, neg, reference, str(exc))
    return ScalarCheck(estimate, mcse, interval, pos, neg, reference)


def _normal_probability(z: float, *, survival: bool) -> float:
    value = 0.5 * erfc(z / sqrt(2) if survival else -z / sqrt(2))
    if not 0 < value < 1:
        msg = "analytic probability has saturated or underflowed"
        raise PrecisionUnavailableError(msg)
    return value


def _positive(value: float) -> float:
    if not isfinite(value) or value <= 0:
        msg = "positive finite quantity is not representable"
        raise PrecisionUnavailableError(msg)
    return value


def _discharge(request: PrecisionRequest) -> float:
    if request.discharge is None:
        msg = "missing discharge for flow-axis output"
        raise ValueError(msg)
    return request.discharge


@dataclass(frozen=True, slots=True)
class NormalAdmission:
    location: Decimal
    posterior_variance: Decimal
    sigma: Decimal
    reference: Decimal
    log_ratio_bound: float

    @property
    def mean(self) -> float:
        return float(self.location)

    @property
    def variance(self) -> float:
        return float(self.posterior_variance)

    def centered(self, discharge: float) -> Decimal:
        return (Decimal(discharge) / self.reference).ln() - self.location

    def predictive_sd(self) -> Decimal:
        return (self.posterior_variance + self.sigma * self.sigma).sqrt()

    def design_shift(self, request: PrecisionRequest) -> Decimal:
        return self.sigma * normal_score(_level(request.non_exceedance))

    def probability(self, discharge: float, *, survival: bool) -> float:
        with localcontext(Context(prec=384)):
            return _normal_probability(float(self.centered(discharge) / self.predictive_sd()), survival=survival)

    def inverse_probability(self, request: PrecisionRequest, bound: float, *, survival: bool) -> float:
        if request.meaning == _PREDICTIVE:
            return self.probability(bound, survival=survival)
        with localcontext(Context(prec=384)):
            if request.meaning == _PERIOD_LIMIT:
                if bound <= 1:
                    return 1.0 if survival else 0.0
                threshold = self.centered(_discharge(request)) + self.sigma * normal_score(_level(1 / bound))
                return _normal_probability(float(threshold / self.posterior_variance.sqrt()), survival=not survival)
            threshold = self.centered(bound) - self.design_shift(request)
            return _normal_probability(float(threshold / self.posterior_variance.sqrt()), survival=survival)


def _needs_nonconjugate_admission(model: ClassifiedLognormalPosterior) -> bool:
    return model.fixed_log_sd is None or any(
        row.kind not in (ObservationKind.EXACT, ObservationKind.MISSING, ObservationKind.EXCLUDED)
        for row in model.series.annual
    )


def _admit(
    model: ClassifiedLognormalPosterior, proposal: ExplicitNormalProposal, plan: PrecisionPlan
) -> NormalAdmission:
    if model.fixed_log_sd is None or _needs_nonconjugate_admission(model):
        msg = "precision admission currently requires known log-SD and exact included observations"
        raise PrecisionUnavailableError(msg)
    if model.coordinates != proposal.coordinates:
        msg = "proposal and target coordinates differ"
        raise ValueError(msg)
    sigma = _positive(exp(model.fixed_log_sd))
    prior_variance = model.prior.covariance[0][0]
    proposal_variance = proposal.covariance[0][0]
    # Exact observations strictly reduce prior variance. This conservative
    # sufficient condition avoids a nearly equal variance comparison being
    # mistaken for proof of a globally bounded normalized importance ratio.
    if proposal_variance < prior_variance:
        msg = "bounded-ratio admission requires proposal variance at least the supplied prior variance"
        raise PrecisionUnavailableError(msg)
    # Retain binary64 representability gates. Evaluate the independent conjugate
    # solution from the original inputs, without projecting each log onto a float.
    sigma2 = _positive(sigma * sigma)
    flows = tuple(
        row.value for row in model.series.annual if row.kind == ObservationKind.EXACT and row.value is not None
    )
    _positive(1 / (1 / prior_variance + len(flows) / sigma2))
    reference = Decimal.from_float(model.reference_discharge)  # noqa: FURB164
    with localcontext(Context(prec=384)):
        scale = Decimal(model.fixed_log_sd).exp()
        prior = Decimal(prior_variance)
        log_sum = sum((Decimal(flow) / reference).ln() for flow in flows)
        post_variance = 1 / (1 / prior + len(flows) / scale**2)
        location = post_variance * (Decimal(model.prior.means[0]) / prior + log_sum / scale**2)
    mean, variance = float(location), _positive(float(post_variance))
    gap = _positive(proposal_variance - variance)
    displacement = (proposal.means[0] - mean) / sqrt(gap)
    log_bound = 0.5 * fsum((log(proposal_variance), -log(variance), displacement * displacement))
    if not isfinite(mean) or not isfinite(log_bound) or log_bound > plan.maximum_log_ratio:
        msg = "analytical ratio envelope exceeds the explicit ceiling or is not resolved"
        raise PrecisionUnavailableError(msg)
    return NormalAdmission(location, post_variance, scale, reference, log_bound)


@dataclass(frozen=True, slots=True)
class ReflectionAdmission:
    """Independently exact scalar references from posterior reflection."""

    reference_discharge: float
    log_ratio_bound: float

    def reference(self, request: PrecisionRequest) -> float | None:
        if request.meaning == "parameter_mean":
            return 0.0
        if request.discharge == self.reference_discharge:
            if request.meaning in (_CDF, _AEP):
                return 0.5
            if request.meaning == _PERIOD:
                return 2.0
        if request.non_exceedance == 0.5:
            if request.meaning in (_AT_MEAN, _MEDIAN, _PREDICTIVE):
                return self.reference_discharge
            if request.meaning == _LOG and request.log_moment == "mean" and self.reference_discharge == 1:
                return 0.0
        return None


def _reflection_admit(
    model: ClassifiedLognormalPosterior,
    proposal: ExplicitNormalProposal,
    plan: PrecisionPlan,
    requests: tuple[PrecisionRequest, ...],
) -> ReflectionAdmission:
    if not has_reflection_symmetry(model):
        msg = "independent production reference is unavailable for this censored or estimated-scale model"
        raise PrecisionUnavailableError(msg)
    bound = normalized_log_ratio_bound(model, proposal)
    if bound > plan.maximum_log_ratio:
        msg = "normalized ratio envelope exceeds the explicit ceiling"
        raise PrecisionUnavailableError(msg)
    admission = ReflectionAdmission(model.reference_discharge, bound)
    if not any(admission.reference(request) is not None for request in requests):
        msg = "independent reference for the requested outputs is unavailable"
        raise PrecisionUnavailableError(msg)
    return admission


def _reference_value(request: PrecisionRequest, admission: NormalAdmission) -> float:
    if request.meaning in (_CDF, _AEP, _PERIOD):
        probability = admission.probability(_discharge(request), survival=request.meaning != _CDF)
        return _positive(1 / probability) if request.meaning == _PERIOD else probability
    if request.meaning == "parameter_mean":
        return admission.mean
    with localcontext(Context(prec=384)):
        posterior_sd = admission.posterior_variance.sqrt()
        if request.meaning == _PERIOD_LIMIT:
            displacement = admission.centered(_discharge(request)) + posterior_sd * normal_score(request.inverse_level)
            return _positive(1 / _normal_probability(float(displacement / admission.sigma), survival=True))
        if request.meaning == _PREDICTIVE:
            centre = admission.location + admission.predictive_sd() * normal_score(request.inverse_level)
        else:
            centre = admission.location + admission.design_shift(request)
            if request.meaning == _LOG:
                statistic = (
                    posterior_sd if request.log_moment == "standard_deviation" else admission.reference.ln() + centre
                )
                return float(statistic / Decimal(10).ln())
            if request.meaning == _MEAN:
                centre += admission.posterior_variance / 2
            elif request.meaning in (_QUANTILE_LIMIT, _MEDIAN):
                centre += posterior_sd * normal_score(request.inverse_level)
        return _positive(float(admission.reference * centre.exp()))


def _probability_values(
    model: ClassifiedLognormalPosterior, particles: ImportanceParticles, discharge: float, *, survival: bool
) -> tuple[float, ...]:
    kernels = tuple(model.kernel(draw) for draw in particles.draws)
    values = tuple(kernel.sf(discharge) if survival else kernel.cdf(discharge) for kernel in kernels)
    # For strictly positive finite discharge, this model has 0 < F,S < 1.
    # Never substitute 1-CDF for rare SF or accept rounded zero as true support.
    if any(not 0 < value < 1 for value in values):
        msg = "component probability has saturated or underflowed"
        raise PrecisionUnavailableError(msg)
    return values


@dataclass(frozen=True, slots=True)
class SampleOutput:
    estimate: float
    values: tuple[float, ...]
    centering_mean: float | None = None


def _sample_output(
    model: ClassifiedLognormalPosterior, particles: ImportanceParticles, request: PrecisionRequest
) -> SampleOutput:
    if any(weight <= 0 for weight in particles.weights):
        msg = "positive target weight lost numerical resolution"
        raise PrecisionUnavailableError(msg)
    if request.meaning == _PREDICTIVE:
        return SampleOutput(_positive(predictive_quantile(particles, request.inverse_level, model.kernel)), ())
    if request.meaning in _FLOWS:
        values = _probability_values(model, particles, _discharge(request), survival=request.meaning != _CDF)
        if request.meaning == _PERIOD_LIMIT:
            periods = tuple(_positive(1 / value) for value in values)
            return SampleOutput(weighted_quantile(periods, particles.weights, request.inverse_level), periods)
        mean = _weighted_mean(particles, values)
        if not 0 < mean < 1:
            msg = "weighted probability has saturated or underflowed"
            raise PrecisionUnavailableError(msg)
        return SampleOutput(_positive(1 / mean) if request.meaning == _PERIOD else mean, values)
    return _sample_quantile_output(model, particles, request)


def _sample_quantile_output(
    model: ClassifiedLognormalPosterior, particles: ImportanceParticles, request: PrecisionRequest
) -> SampleOutput:
    if request.meaning == "parameter_mean":
        values = tuple(draw[0] for draw in particles.draws)
    elif request.meaning == _LOG:
        # log10(q_p) is affine in mu at known scale. Discharge-space
        # exponentiation is unnecessary and can overflow/underflow even when
        # the requested logarithmic moment is representable.
        if model.fixed_log_sd is None and request.non_exceedance != 0.5:
            msg = "scale-dependent logarithmic precision requires an independent reference"
            raise PrecisionUnavailableError(msg)
        score = normal_score(_level(request.non_exceedance))
        with localcontext(Context(prec=96)):
            shift = Decimal(model.reference_discharge).ln()
            if model.fixed_log_sd is not None:
                shift += Decimal(model.fixed_log_sd).exp() * score
            log_ten = Decimal(10).ln()
            values = tuple(float((shift + Decimal(draw[0])) / log_ten) for draw in particles.draws)
    elif request.meaning == _AT_MEAN:
        values = tuple(draw[0] for draw in particles.draws)
        mean = _weighted_mean(particles, values)
        if request.non_exceedance == 0.5 and _needs_nonconjugate_admission(model):
            return SampleOutput(_positive(reflected_discharge(model.reference_discharge, mean)), values)
        return SampleOutput(_positive(model.kernel((mean,)).ppf(_level(request.non_exceedance))), values)
    else:
        values = tuple(_positive(model.kernel(draw).ppf(_level(request.non_exceedance))) for draw in particles.draws)
    if request.meaning in (_MEDIAN, _QUANTILE_LIMIT):
        return SampleOutput(weighted_quantile(values, particles.weights, request.inverse_level), values)
    estimate = _weighted_mean(particles, values)
    if request.log_moment == "standard_deviation":
        sd = _positive(sqrt(_weighted_mean(particles, tuple(_square(value - estimate) for value in values))))
        return SampleOutput(sd, values, centering_mean=estimate)
    return SampleOutput(estimate, values)


@dataclass(frozen=True, slots=True)
class InverseEndpointCheck:
    discharge: float
    state: PrecisionState
    scalar_check: ScalarCheck | None
    reason: str | None


@dataclass(frozen=True, slots=True)
class ReturnPeriodEndpointCheck:
    return_period: float
    state: PrecisionState
    scalar_check: ScalarCheck | None
    reason: str | None


@dataclass(frozen=True, slots=True)
class OutputCheck:
    request: PrecisionRequest
    state: PrecisionState
    estimate: float | None
    reference: float | None
    window: Bounds | None
    scalar_checks: tuple[ScalarCheck, ...] = ()
    reason: str | None = None
    centering_mean: float | None = None
    integration_interval: Bounds | None = None
    reference_interval: ReferenceBounds | None = None
    inverse_reference: (
        FixedScaleInverseReference
        | EstimatedScalePredictiveReference
        | EstimatedScaleDesignReference
        | GPInverseReference
        | GPDesignInverseReference
        | None
    ) = None
    inverse_endpoint_checks: tuple[InverseEndpointCheck, ...] = ()
    return_period_reference: ReturnPeriodInverseReference | GPPeriodInverseReference | None = None
    return_period_endpoint_checks: tuple[ReturnPeriodEndpointCheck, ...] = ()
    return_period_mass_check: ScalarCheck | None = None
    return_period_mass_estimate: float | None = None
    return_period_sample_infinite: bool | None = None


@dataclass(frozen=True, slots=True)
class AuditDecision:
    checks: tuple[ScalarCheck, ...]
    accepted: bool
    integration_interval: Bounds | None = None
    indeterminate_reason: str | None = None


def _bracket_check(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    sample: SampleOutput,
    window: Bounds,
    admission: NormalAdmission | ReflectionAdmission,
    plan: PrecisionPlan,
    critical: float,
) -> AuditDecision:
    probability = request.inverse_level
    survival = probability > 0.5
    target = 1 - probability if survival else probability
    checks: list[ScalarCheck] = []
    decisions: list[bool] = []
    for bound, is_lower in ((window.lower, True), (window.upper, False)):
        if request.meaning != _PERIOD_LIMIT and bound <= 0:
            return AuditDecision(
                tuple(checks), False, indeterminate_reason="quantile audit window must have positive finite endpoints"
            )
        try:
            if request.meaning == _PREDICTIVE:
                values = _probability_values(model, particles, bound, survival=survival)
            else:
                values = tuple(float(value > bound if survival else value <= bound) for value in sample.values)
            reference = (
                admission.inverse_probability(request, bound, survival=survival)
                if isinstance(admission, NormalAdmission)
                else None
            )
            check = _scalar_check(particles, values, reference, plan, critical)
        except PrecisionUnavailableError as exc:
            return AuditDecision(tuple(checks), False, indeterminate_reason=str(exc))
        checks.append(check)
        if check.interval is None or reference is None:
            decisions.append(False)
            continue
        # CDF: H(L)<b<H(U); SF: K(L)>1-b>K(U).
        # Only the required one-sided bound is counted. The independently
        # derived probability is an additional model-specific check.
        if is_lower != survival:
            decisions.append(reference <= check.interval.upper < target)
        else:
            decisions.append(reference >= check.interval.lower > target)
    if isinstance(admission, ReflectionAdmission):
        return AuditDecision(
            tuple(checks), False, indeterminate_reason="independent inverse endpoint probability bounds unavailable"
        )
    return AuditDecision(tuple(checks), all(decisions))


def _square(value: float) -> float:
    square = value * value
    if not isfinite(square) or (square == 0 and value != 0):
        msg = "squared centered log contribution is not representable"
        raise PrecisionUnavailableError(msg)
    return square


def _sd_interval(a: Bounds, b: Bounds) -> Bounds:
    # For variance = b-a², independently bound a² over the whole interval.
    a_low, a_high = _square(a.lower), _square(a.upper)
    minimum_square = 0.0 if a.contains(0.0) else max(0.0, nextafter(min(a_low, a_high), -inf))
    maximum_square = nextafter(max(a_low, a_high), inf)
    lower = max(0.0, nextafter(b.lower - maximum_square, -inf))
    upper = nextafter(b.upper - minimum_square, inf)
    if not isfinite(maximum_square) or not isfinite(lower) or not isfinite(upper) or upper <= lower:
        msg = "centered second-moment variance interval is unresolved"
        raise PrecisionUnavailableError(msg)
    return Bounds(max(0.0, nextafter(sqrt(lower), -inf)), nextafter(sqrt(upper), inf))


def _sd_check(
    particles: ImportanceParticles,
    request: PrecisionRequest,
    sample: SampleOutput,
    primary: OutputCheck,
    admission: NormalAdmission,
    window: Bounds,
    plan: PrecisionPlan,
    critical: float,
) -> AuditDecision:
    if primary.centering_mean is None:
        msg = "primary log10 mean unavailable for centered variance audit"
        raise PrecisionUnavailableError(msg)
    # Conditional on the primary stream, this centering constant is fixed.
    residuals = tuple(value - primary.centering_mean for value in sample.values)
    with localcontext(Context(prec=384)):
        log_design = admission.reference.ln() + admission.location + admission.design_shift(request)
        a_ref = float(log_design / Decimal(10).ln() - Decimal(primary.centering_mean))
    b_ref = admission.variance / log(10) ** 2 + _square(a_ref)
    a = _scalar_check(particles, residuals, a_ref, plan, critical)
    try:
        b = _scalar_check(particles, tuple(_square(value) for value in residuals), b_ref, plan, critical)
    except PrecisionUnavailableError as exc:
        return AuditDecision((a,), False, indeterminate_reason=str(exc))
    checks = (a, b)
    if a.interval is None or b.interval is None:
        return AuditDecision(checks, False)
    try:
        interval = _sd_interval(a.interval, b.interval)
    except PrecisionUnavailableError as exc:
        return AuditDecision(checks, False, indeterminate_reason=str(exc))
    accepted = (
        a.interval.contains(a_ref)
        and b.interval.contains(b_ref)
        and window.contains(interval.lower)
        and window.contains(interval.upper)
    )
    return AuditDecision(checks, accepted, interval)


def _transform_interval(
    request: PrecisionRequest, interval: Bounds, admission: NormalAdmission | ReflectionAdmission
) -> Bounds:
    if request.meaning == _PERIOD:
        if interval.lower <= 0:
            msg = "expected-AEP interval is not strictly positive"
            raise PrecisionUnavailableError(msg)
        lower = nextafter(1 / min(interval.upper, 1.0), -inf)
        upper = nextafter(1 / interval.lower, inf)
    elif request.meaning == _AT_MEAN:
        # Known scale: the conditional design quantile is strictly increasing
        # in the sole free coordinate. Transform its scalar mean interval.
        if isinstance(admission, ReflectionAdmission):
            lower, upper = reflected_discharge_bounds(admission.reference_discharge, interval.lower, interval.upper)
        else:
            with localcontext(Context(prec=384)):
                shift = admission.design_shift(request)
                low = admission.reference * (Decimal(interval.lower) + shift).exp()
                high = admission.reference * (Decimal(interval.upper) + shift).exp()
                lower, upper = nextafter(_positive(float(low)), -inf), nextafter(_positive(float(high)), inf)
    else:
        return interval
    if not isfinite(lower) or not isfinite(upper) or lower <= 0 or lower >= upper:
        msg = "transformed integration interval is not resolved"
        raise PrecisionUnavailableError(msg)
    return Bounds(lower, upper)


def _expectation_check(
    particles: ImportanceParticles,
    request: PrecisionRequest,
    sample: SampleOutput,
    reference: float,
    window: Bounds,
    admission: NormalAdmission | ReflectionAdmission,
    plan: PrecisionPlan,
    critical: float,
) -> AuditDecision:
    scalar_reference = reference
    if request.meaning == _PERIOD:
        scalar_reference = (
            admission.probability(_discharge(request), survival=True) if isinstance(admission, NormalAdmission) else 0.5
        )
    elif request.meaning == _AT_MEAN:
        scalar_reference = admission.mean if isinstance(admission, NormalAdmission) else 0.0
    check = _scalar_check(particles, sample.values, scalar_reference, plan, critical)
    if check.interval is None:
        return AuditDecision((check,), False)
    try:
        interval = _transform_interval(request, check.interval, admission)
    except (PrecisionUnavailableError, ArithmeticError) as exc:
        return AuditDecision((check,), False, indeterminate_reason=str(exc))
    accepted = (
        check.interval.contains(scalar_reference)
        and window.contains(interval.lower)
        and window.contains(interval.upper)
    )
    return AuditDecision((check,), accepted, interval)


def _audit_output(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: NormalAdmission | ReflectionAdmission | BoundFixedScaleReference | BoundEstimatedScaleReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    if isinstance(admission, (BoundFixedScaleReference, BoundEstimatedScaleReference)) and _bounded_inverse_admitted(
        request, admission, plan
    ):
        if request.meaning == _PERIOD_LIMIT:
            return _audit_period_inverse(
                model, particles, request, admission, plan, critical, primary, is_primary=is_primary
            )
        return _audit_bounded_inverse(
            model, particles, request, admission, plan, critical, primary, is_primary=is_primary
        )
    if isinstance(admission, BoundFixedScaleReference) and plan.fixed_scale_moments:
        if _is_estimated_sd(request):
            return _audit_fixed_scale_sd(
                model, particles, request, admission, plan, critical, primary, is_primary=is_primary
            )
        if request.meaning in (_MEAN, _AT_MEAN, _LOG):
            return _audit_fixed_scale_transform(
                model, particles, request, admission, plan, critical, primary, is_primary=is_primary
            )
    if isinstance(admission, BoundEstimatedScaleReference) and _is_estimated_sd(request):
        return _audit_estimated_sd(model, particles, request, admission, plan, critical, primary, is_primary=is_primary)
    if isinstance(admission, BoundEstimatedScaleReference) and _is_estimated_transform(request):
        return _audit_estimated_transform(
            model, particles, request, admission, plan, critical, primary, is_primary=is_primary
        )
    if isinstance(admission, (BoundFixedScaleReference, BoundEstimatedScaleReference)):
        return _audit_censored_scalar(
            model, particles, request, admission, plan, critical, primary, is_primary=is_primary
        )
    return _audit_point_reference(model, particles, request, admission, plan, critical, primary, is_primary=is_primary)


def _audit_point_reference(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: NormalAdmission | ReflectionAdmission,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    reference: float | None = None
    sample: SampleOutput | None = None
    window: Bounds | None = None
    try:
        if isinstance(admission, NormalAdmission):
            reference = _reference_value(request, admission)
        else:
            reference = admission.reference(request)
            if reference is None:
                return _unavailable(request, model, "independent reference for this output is unavailable")
        sample = _sample_output(model, particles, request)
        if is_primary:
            window = _window(sample.estimate, request.absolute_tolerance)
            state = PrecisionState.CONDITIONAL_PASS if window.contains(reference) else PrecisionState.CRITERIA_NOT_MET
            if isinstance(admission, ReflectionAdmission) and request.meaning in _INVERSES:
                return OutputCheck(
                    request,
                    PrecisionState.INDETERMINATE if window.contains(reference) else PrecisionState.CRITERIA_NOT_MET,
                    sample.estimate,
                    reference,
                    window,
                    reason="independent inverse endpoint probability bounds unavailable",
                )
            return OutputCheck(request, state, sample.estimate, reference, window, centering_mean=sample.centering_mean)
        if primary is None or primary.window is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                sample.estimate,
                reference,
                None,
                reason="primary precision window unavailable",
            )
        window = primary.window
        if request.meaning in _INVERSES:
            decision = _bracket_check(model, particles, request, sample, window, admission, plan, critical)
        elif isinstance(admission, NormalAdmission) and request.log_moment == "standard_deviation":
            decision = _sd_check(particles, request, sample, primary, admission, window, plan, critical)
        else:
            decision = _expectation_check(particles, request, sample, reference, window, admission, plan, critical)
        return _output_decision(request, sample, reference, window, decision)
    except PrecisionUnavailableError as exc:
        return OutputCheck(
            request,
            PrecisionState.INDETERMINATE,
            None if sample is None else sample.estimate,
            reference,
            window,
            reason=str(exc),
        )
    except (ArithmeticError, ValueError) as exc:
        return OutputCheck(request, PrecisionState.EXECUTION_FAILED, None, reference, window, reason=str(exc))


def _censored_scalar_request(request: PrecisionRequest) -> ReferenceRequest | None:
    if request.meaning == "parameter_mean":
        return ReferenceRequest(kind=ReferenceKind.MEAN_MU)
    if request.meaning in (_AEP, _CDF):
        kind = ReferenceKind.EXPECTED_AEP if request.meaning == _AEP else ReferenceKind.EXPECTED_F
        return ReferenceRequest(kind=kind, argument=_discharge(request))
    return None


def _fixed_reference_requests(
    model: ClassifiedLognormalPosterior, request: PrecisionRequest, plan: PrecisionPlan
) -> tuple[ReferenceRequest, ...]:
    if plan.fixed_scale_moments:
        if request.meaning == _MEAN:
            return (ReferenceRequest(kind=ReferenceKind.EXP_MU),)
        if request.meaning in (_AT_MEAN, _LOG):
            first = ReferenceRequest(kind=ReferenceKind.MEAN_MU)
            if request.log_moment == "standard_deviation":
                return first, ReferenceRequest(kind=ReferenceKind.CENTERED_SECOND_MU, argument=model.prior.means[0])
            return (first,)
        if request.meaning == _PERIOD:
            return (ReferenceRequest(kind=ReferenceKind.EXPECTED_AEP, argument=_discharge(request)),)
    scalar = _censored_scalar_request(request)
    return () if scalar is None else (scalar,)


def _estimated_scalar_request(request: PrecisionRequest) -> EstimatedScaleRequest | None:
    if request.meaning == _MEAN and _level(request.non_exceedance) <= 0.5:
        return EstimatedScaleRequest(kind=EstimatedScaleKind.LOWER_DESIGN_MEAN, non_exceedance=request.non_exceedance)
    if request.meaning == "parameter_mean":
        return EstimatedScaleRequest(kind=EstimatedScaleKind.MEAN_MU)
    if request.meaning in (_AEP, _CDF, _PERIOD):
        kind = EstimatedScaleKind.EXPECTED_F if request.meaning == _CDF else EstimatedScaleKind.EXPECTED_AEP
        return EstimatedScaleRequest(kind=kind, argument=_discharge(request))
    return None


def _estimated_sd_center(model: ClassifiedLognormalPosterior, probability: float) -> float:
    """Choose the natural-log ratio center before any sampler stream is drawn."""
    location = model.prior.means[0]
    if probability == 0.5:
        return location
    try:
        center = fsum((location, _NORMAL.inv_cdf(probability) * exp(model.prior.means[1])))
    except (ArithmeticError, ValueError):
        # Centering is a numerical choice, not a prior or likelihood change.
        return location
    return center if isfinite(center) else location


def _estimated_sd_requests(
    model: ClassifiedLognormalPosterior, request: PrecisionRequest
) -> tuple[EstimatedScaleRequest, EstimatedScaleRequest]:
    probability = _level(request.non_exceedance)
    center = _estimated_sd_center(model, probability)
    return (
        EstimatedScaleRequest(kind=EstimatedScaleKind.CENTERED_LOG_MEAN, argument=center, non_exceedance=probability),
        EstimatedScaleRequest(kind=EstimatedScaleKind.CENTERED_LOG_SECOND, argument=center, non_exceedance=probability),
    )


def _estimated_reference_requests(
    model: ClassifiedLognormalPosterior, request: PrecisionRequest
) -> tuple[EstimatedScaleRequest, ...]:
    if _is_estimated_sd(request):
        return _estimated_sd_requests(model, request)
    if _is_estimated_transform(request):
        other = EstimatedScaleKind.MEAN_ETA if request.meaning == _AT_MEAN else EstimatedScaleKind.EXP_ETA
        return (EstimatedScaleRequest(kind=EstimatedScaleKind.MEAN_MU), EstimatedScaleRequest(kind=other))
    scalar = _estimated_scalar_request(request)
    return () if scalar is None else (scalar,)


def _reference_containment(window: Bounds, reference: ReferenceBounds) -> PrecisionState:
    # These conversions must bypass ambient FloatOperation traps.
    lower = Decimal.from_float(window.lower)  # noqa: FURB164
    upper = Decimal.from_float(window.upper)  # noqa: FURB164
    if lower <= reference.lower and reference.upper <= upper:
        return PrecisionState.CONDITIONAL_PASS
    if reference.upper < lower or upper < reference.lower:
        return PrecisionState.CRITERIA_NOT_MET
    return PrecisionState.INDETERMINATE


def _reciprocal_integration_interval(interval: Bounds) -> Bounds:
    if interval.lower <= 0 or interval.upper <= 0:
        msg = "expected-AEP interval is not strictly positive"
        raise PrecisionUnavailableError(msg)
    lower = nextafter(1 / min(interval.upper, 1.0), -inf)
    upper = nextafter(1 / interval.lower, inf)
    if not isfinite(upper) or lower <= 0 or lower >= upper:
        msg = "reciprocal integration interval is not resolved"
        raise PrecisionUnavailableError(msg)
    return Bounds(lower, upper)


def _bounded_scalar_value(
    request: PrecisionRequest, admission: BoundFixedScaleReference | BoundEstimatedScaleReference, plan: PrecisionPlan
) -> EstimatedScaleValue | ReferenceValue | None:
    if isinstance(admission, BoundEstimatedScaleReference):
        estimated_identity = _estimated_scalar_request(request)
        return next((item for item in admission.reference.values if item.request == estimated_identity), None)
    identities = _fixed_reference_requests(admission.model, request, plan)
    if len(identities) != 1:
        return None
    return next((item for item in admission.reference.values if item.request == identities[0]), None)


def _bounded_replicate(
    particles: ImportanceParticles,
    request: PrecisionRequest,
    sample: SampleOutput,
    scalar_reference: ReferenceBounds,
    reference: ReferenceBounds,
    window: Bounds,
    plan: PrecisionPlan,
    critical: float,
    *,
    interval_transform: Callable[[Bounds], Bounds] | None = None,
    structural_zeros: bool = False,
) -> OutputCheck:
    check = _scalar_check(particles, sample.values, scalar_reference, plan, critical, structural_zeros=structural_zeros)
    interval = check.interval
    reason = check.reason
    state = PrecisionState.INDETERMINATE
    if interval is not None:
        state = _reference_containment(interval, scalar_reference)
        if state == PrecisionState.INDETERMINATE:
            reason = "reference enclosure straddles the stochastic interval"
        if request.meaning == _PERIOD or interval_transform is not None:
            try:
                interval = (
                    _reciprocal_integration_interval(interval)
                    if interval_transform is None
                    else interval_transform(interval)
                )
            except (PrecisionUnavailableError, CensoredReferenceError) as exc:
                return OutputCheck(
                    request,
                    PrecisionState.INDETERMINATE,
                    sample.estimate,
                    None,
                    window,
                    (check,),
                    reason=str(exc),
                    reference_interval=reference,
                )
        if not (
            window.contains(interval.lower) and window.contains(interval.upper) and window.contains(sample.estimate)
        ):
            state = PrecisionState.CRITERIA_NOT_MET
            reason = None
    return OutputCheck(
        request,
        state,
        sample.estimate,
        None,
        window,
        (check,),
        reason=reason,
        integration_interval=interval,
        reference_interval=reference,
    )


def _audit_censored_scalar(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: BoundFixedScaleReference | BoundEstimatedScaleReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    value = _bounded_scalar_value(request, admission, plan)
    if value is None or value.bounds is None:
        unsupported = (
            "censored precision route is not admitted"
            if isinstance(admission, BoundFixedScaleReference)
            else "independent scalar reference is not admitted"
        )
        return _unavailable(request, model, value.reason if value is not None and value.reason else unsupported)
    scalar_reference = value.bounds
    reference: ReferenceBounds | None = scalar_reference if request.meaning != _PERIOD else None
    estimate: float | None = None
    window = primary.window if primary is not None else None
    try:
        reference = (
            reciprocal_probability_reference(scalar_reference) if request.meaning == _PERIOD else scalar_reference
        )
        sample = _sample_output(model, particles, request)
        estimate = sample.estimate
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            state = _reference_containment(window, reference)
            reason = (
                "reference enclosure straddles the precision window" if state == PrecisionState.INDETERMINATE else None
            )
            return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)
        if window is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                None,
                reason="primary precision window unavailable",
                reference_interval=reference,
            )
        return _bounded_replicate(particles, request, sample, scalar_reference, reference, window, plan, critical)
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state = PrecisionState.INDETERMINATE
        reason = str(exc)
    except (ArithmeticError, ValueError) as exc:
        state = PrecisionState.EXECUTION_FAILED
        reason = str(exc)
    return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)


def _strict_endpoint_state(reference: ReferenceBounds, target: float, *, below: bool) -> PrecisionState:
    """A complete reference must lie strictly on the required side."""
    probability = Decimal.from_float(target)  # noqa: FURB164
    if reference.upper < probability if below else reference.lower > probability:
        return PrecisionState.CONDITIONAL_PASS
    if reference.lower >= probability if below else reference.upper <= probability:
        return PrecisionState.CRITERIA_NOT_MET
    return PrecisionState.INDETERMINATE


def _inverse_values(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    endpoint: InverseEndpoint | EstimatedScaleDesignEndpoint | ReturnPeriodEndpoint,
    *,
    survival: bool,
) -> tuple[float, ...]:
    if isinstance(endpoint, ReturnPeriodEndpoint):
        if endpoint.indicator.request.survival != survival:
            msg = "return period endpoint survival identity mismatch"
            raise PrecisionUnavailableError(msg)
        return endpoint.indicator.sample_values(particles.draws, fixed_log_sd=model.fixed_log_sd)
    if isinstance(endpoint, EstimatedScaleDesignEndpoint):
        if endpoint.indicator.survival != survival:
            msg = "design endpoint survival identity mismatch"
            raise PrecisionUnavailableError(msg)
        return endpoint.indicator.sample_values(particles.draws)
    if endpoint.location_threshold is None:
        return _probability_values(model, particles, endpoint.discharge, survival=survival)
    return posterior_design_indicators(
        tuple(draw[0] for draw in particles.draws), endpoint.location_threshold, survival=survival
    )


def _inverse_endpoint_check(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    endpoint: InverseEndpoint | EstimatedScaleDesignEndpoint | ReturnPeriodEndpoint,
    plan: PrecisionPlan,
    critical: float,
    target: float,
    *,
    survival: bool,
    below: bool,
    is_primary: bool,
) -> tuple[PrecisionState, ScalarCheck | None, str | None]:
    reference = endpoint.probability
    if reference is None:
        return PrecisionState.INDETERMINATE, None, endpoint.reason
    reference_state = _strict_endpoint_state(reference, target, below=below)
    try:
        values = _inverse_values(model, particles, endpoint, survival=survival)
        if is_primary:
            # Confirm the actual sampled inverse brackets the level, and
            # refuse lost positive contributions. No primary MC interval.
            estimate = _weighted_mean(particles, values)
            state = (
                PrecisionState.CONDITIONAL_PASS
                if (estimate < target if below else estimate > target)
                else PrecisionState.CRITERIA_NOT_MET
            )
            return _aggregate((reference_state, state)), None, None
        check = _scalar_check(particles, values, reference, plan, critical)
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        return PrecisionState.INDETERMINATE, None, str(exc)
    if check.interval is None:
        return PrecisionState.INDETERMINATE, check, check.reason
    containment = _reference_containment(check.interval, reference)
    orientation = (
        PrecisionState.CONDITIONAL_PASS
        if (check.interval.upper < target if below else check.interval.lower > target)
        else PrecisionState.CRITERIA_NOT_MET
    )
    return _aggregate((reference_state, containment, orientation)), check, None


def _inverse_sample(
    model: ClassifiedLognormalPosterior, particles: ImportanceParticles, request: PrecisionRequest
) -> SampleOutput:
    if any(weight <= 0 for weight in particles.weights):
        msg = "positive target weight lost numerical resolution"
        raise PrecisionUnavailableError(msg)
    if request.meaning == _PREDICTIVE:
        return SampleOutput(
            _positive(predictive_quantile(particles, request.inverse_level, model.kernel, direct_upper_tail=True)), ()
        )
    if request.meaning == _PERIOD_LIMIT:
        sample = _sample_output(model, particles, request)
        if not isfinite(sample.estimate) or any(not isfinite(value) or value <= 1 for value in sample.values):
            msg = "component return period is not finite and strictly greater than one"
            raise PrecisionUnavailableError(msg)
        return sample
    return _sample_quantile_output(model, particles, request)


def _estimated_predictive_requested(request: PrecisionRequest, plan: PrecisionPlan) -> bool:
    return (plan.estimated_scale_predictive_inverse or plan.estimated_scale_inverse) and request.meaning == _PREDICTIVE


def _estimated_design_requested(request: PrecisionRequest, plan: PrecisionPlan) -> bool:
    return plan.estimated_scale_inverse and request.meaning in (_MEDIAN, _QUANTILE_LIMIT)


def _period_inverse_requested(request: PrecisionRequest, plan: PrecisionPlan) -> bool:
    return plan.return_period_inverse and request.meaning == _PERIOD_LIMIT


def _fixed_inverse_requested(request: PrecisionRequest, plan: PrecisionPlan) -> bool:
    return (plan.fixed_scale_inverse and request.meaning in _FIXED_SCALE_INVERSES) or _period_inverse_requested(
        request, plan
    )


def _estimated_inverse_requested(request: PrecisionRequest, plan: PrecisionPlan) -> bool:
    return (
        _estimated_predictive_requested(request, plan)
        or _estimated_design_requested(request, plan)
        or _period_inverse_requested(request, plan)
    )


def _bounded_inverse_admitted(
    request: PrecisionRequest,
    admission: BoundFixedScaleReference | BoundEstimatedScaleReference,
    plan: PrecisionPlan,
) -> bool:
    if isinstance(admission, BoundFixedScaleReference):
        return _fixed_inverse_requested(request, plan)
    return _estimated_inverse_requested(request, plan)


def _bounded_inverse_reference(
    admission: BoundFixedScaleReference | BoundEstimatedScaleReference,
    request: PrecisionRequest,
    window: Bounds,
    *,
    survival: bool,
) -> FixedScaleInverseReference | EstimatedScalePredictiveReference | EstimatedScaleDesignReference:
    if isinstance(admission, BoundEstimatedScaleReference):
        if request.meaning != _PREDICTIVE:
            return estimated_scale_design_reference(
                admission.reference.inputs,
                admission.reference.controls,
                lower=window.lower,
                upper=window.upper,
                survival=survival,
                design_non_exceedance=_level(request.non_exceedance),
            )
        return estimated_scale_predictive_reference(
            admission.reference.inputs,
            admission.reference.controls,
            lower=window.lower,
            upper=window.upper,
            survival=survival,
        )
    return fixed_scale_inverse_reference(
        admission.reference.inputs,
        admission.reference.controls,
        lower=window.lower,
        upper=window.upper,
        survival=survival,
        design_non_exceedance=None if request.meaning == _PREDICTIVE else request.non_exceedance,
        partition=admission.partition,
    )


def _audit_bounded_inverse(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: BoundFixedScaleReference | BoundEstimatedScaleReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    estimate: float | None = None
    window = primary.window if primary is not None else None
    reference = primary.inverse_reference if primary is not None else None
    if isinstance(reference, (GPInverseReference, GPDesignInverseReference)):
        msg = "GP inverse reference cannot be reused for a lognormal audit"
        raise TypeError(msg)
    checks: list[ScalarCheck] = []
    endpoint_checks: list[InverseEndpointCheck] = []
    try:
        estimate = _inverse_sample(model, particles, request).estimate
        survival = request.inverse_level > 0.5
        target = 1 - request.inverse_level if survival else request.inverse_level
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            reference = _bounded_inverse_reference(admission, request, window, survival=survival)
        if window is None or reference is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                window,
                reason="primary inverse window or deterministic endpoint enclosure unavailable",
                inverse_reference=reference,
            )
        states = [PrecisionState.CONDITIONAL_PASS if window.contains(estimate) else PrecisionState.CRITERIA_NOT_MET]
        reasons: list[str] = []
        for index, endpoint in enumerate(reference.endpoints):
            state, check, reason = _inverse_endpoint_check(
                model,
                particles,
                endpoint,
                plan,
                critical,
                target,
                survival=survival,
                below=(index == 0) != survival,
                is_primary=is_primary,
            )
            states.append(state)
            endpoint_checks.append(InverseEndpointCheck(endpoint.discharge, state, check, reason))
            if check is not None:
                checks.append(check)
            if reason is not None:
                reasons.append(reason)
        state = _aggregate(tuple(states))
        reason = "; ".join(reasons) or (
            None if state == PrecisionState.CONDITIONAL_PASS else "strict inverse endpoint criteria not established"
        )
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state, reason = PrecisionState.INDETERMINATE, str(exc)
    except (ArithmeticError, ValueError) as exc:
        state, reason = PrecisionState.EXECUTION_FAILED, str(exc)
    return OutputCheck(
        request,
        state,
        estimate,
        None,
        window,
        tuple(checks),
        reason=reason,
        inverse_reference=reference,
        inverse_endpoint_checks=tuple(endpoint_checks),
    )


def _period_reference(
    admission: BoundFixedScaleReference | BoundEstimatedScaleReference,
    request: PrecisionRequest,
    window: Bounds,
    *,
    survival: bool,
) -> ReturnPeriodInverseReference:
    discharge = _discharge(request)
    if isinstance(admission, BoundFixedScaleReference):
        return fixed_scale_return_period_reference(
            admission.reference.inputs,
            admission.reference.controls,
            discharge=discharge,
            lower=window.lower,
            upper=window.upper,
            survival=survival,
            partition=admission.partition,
        )
    return estimated_scale_return_period_reference(
        admission.reference.inputs,
        admission.reference.controls,
        discharge=discharge,
        lower=window.lower,
        upper=window.upper,
        survival=survival,
    )


def _audit_period_inverse(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: BoundFixedScaleReference | BoundEstimatedScaleReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    estimate: float | None = None
    window = primary.window if primary is not None else None
    reference = primary.return_period_reference if primary is not None else None
    if isinstance(reference, GPPeriodInverseReference):
        msg = "GP return-period reference cannot be reused for a lognormal audit"
        raise TypeError(msg)
    checks: list[ScalarCheck] = []
    endpoints: list[ReturnPeriodEndpointCheck] = []
    try:
        estimate = _inverse_sample(model, particles, request).estimate
        survival = request.inverse_level > 0.5
        target = 1 - request.inverse_level if survival else request.inverse_level
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            reference = _period_reference(admission, request, window, survival=survival)
        if window is None or reference is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                window,
                reason="primary return period window or deterministic endpoint enclosure unavailable",
                return_period_reference=reference,
            )
        states = [PrecisionState.CONDITIONAL_PASS if window.contains(estimate) else PrecisionState.CRITERIA_NOT_MET]
        reasons: list[str] = []
        for index, endpoint in enumerate(reference.endpoints):
            state, check, reason = _inverse_endpoint_check(
                model,
                particles,
                endpoint,
                plan,
                critical,
                target,
                survival=survival,
                below=(index == 0) != survival,
                is_primary=is_primary,
            )
            states.append(state)
            endpoints.append(ReturnPeriodEndpointCheck(endpoint.return_period, state, check, reason))
            if check is not None:
                checks.append(check)
            if reason is not None:
                reasons.append(reason)
        state = _aggregate(tuple(states))
        reason = "; ".join(reasons) or (
            None
            if state == PrecisionState.CONDITIONAL_PASS
            else "strict return period endpoint criteria not established"
        )
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state, reason = PrecisionState.INDETERMINATE, str(exc)
    except (ArithmeticError, ValueError) as exc:
        state, reason = PrecisionState.EXECUTION_FAILED, str(exc)
    return OutputCheck(
        request,
        state,
        estimate,
        None,
        window,
        tuple(checks),
        reason=reason,
        return_period_reference=reference,
        return_period_endpoint_checks=tuple(endpoints),
    )


def _fixed_moment_reference(admission: BoundFixedScaleReference, identity: ReferenceRequest) -> ReferenceBounds:
    value = next((item for item in admission.reference.values if item.request == identity), None)
    if value is None or value.bounds is None:
        msg = value.reason if value is not None and value.reason else "fixed-scale moment reference unavailable"
        raise PrecisionUnavailableError(msg)
    return value.bounds


def _fixed_model_design_offset(model: ClassifiedLognormalPosterior, request: PrecisionRequest) -> ReferenceBounds:
    if model.fixed_log_sd is None:
        msg = "fixed-scale design transform requires known scale"
        raise PrecisionUnavailableError(msg)
    return fixed_scale_log_design_offset_reference(
        model.reference_discharge, model.fixed_log_sd, _level(request.non_exceedance)
    )


def _audit_fixed_scale_transform(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: BoundFixedScaleReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    reference: ReferenceBounds | None = None
    estimate: float | None = None
    window = primary.window if primary is not None else None
    try:
        (identity,) = _fixed_reference_requests(model, request, plan)
        coordinate = _fixed_moment_reference(admission, identity)
        offset = _fixed_model_design_offset(model, request)
        kind: Literal["raw_mean", "at_mean", "log_mean"] = (
            "raw_mean" if request.meaning == _MEAN else "at_mean" if request.meaning == _AT_MEAN else "log_mean"
        )
        reference = fixed_scale_design_moment_reference(offset, coordinate, kind=kind)
        sample = _sample_output(model, particles, request)
        estimate = sample.estimate
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            state = _reference_containment(window, reference)
            reason = (
                "transformed fixed-scale reference straddles the precision window"
                if state == PrecisionState.INDETERMINATE
                else None
            )
            return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)
        if window is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                window,
                reason="primary precision window unavailable",
                reference_interval=reference,
            )
        if request.meaning == _AT_MEAN:

            def transform(interval: Bounds) -> Bounds:
                return _discharge_interval(
                    fixed_scale_design_moment_reference(offset, _decimal_interval(interval), kind="at_mean")
                )

            return _bounded_replicate(
                particles, request, sample, coordinate, reference, window, plan, critical, interval_transform=transform
            )
        return _bounded_replicate(particles, request, sample, reference, reference, window, plan, critical)
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state, reason = PrecisionState.INDETERMINATE, str(exc)
    except (ArithmeticError, ValueError) as exc:
        state, reason = PrecisionState.EXECUTION_FAILED, str(exc)
    return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)


def _estimated_moment_reference(
    admission: BoundEstimatedScaleReference, identity: EstimatedScaleRequest
) -> ReferenceBounds:
    value = next((item for item in admission.reference.values if item.request == identity), None)
    if value is None or value.bounds is None:
        msg = value.reason if value is not None and value.reason else "independent transformed reference unavailable"
        raise PrecisionUnavailableError(msg)
    return value.bounds


def _decimal_interval(interval: Bounds) -> ReferenceBounds:
    # Exact conversion even under an ambient FloatOperation trap.
    return ReferenceBounds(Decimal.from_float(interval.lower), Decimal.from_float(interval.upper))  # noqa: FURB164


def _discharge_interval(reference: ReferenceBounds) -> Bounds:
    lower, upper = nextafter(float(reference.lower), -inf), nextafter(float(reference.upper), inf)
    if not isfinite(lower) or not isfinite(upper) or not 0 < lower < upper:
        msg = "two-coordinate discharge interval is not representable"
        raise PrecisionUnavailableError(msg)
    return Bounds(lower, upper)


@dataclass(frozen=True, slots=True)
class _TransformedSample:
    estimate: float
    integrands: tuple[tuple[float, ...], ...]


def _transformed_sample(
    model: ClassifiedLognormalPosterior, particles: ImportanceParticles, request: PrecisionRequest
) -> _TransformedSample:
    p = _level(request.non_exceedance)
    if request.meaning == _AT_MEAN:
        location = tuple(draw[0] for draw in particles.draws)
        scale = tuple(draw[1] for draw in particles.draws)
        means = (_weighted_mean(particles, location), _weighted_mean(particles, scale))
        return _TransformedSample(_positive(model.kernel(means).ppf(p)), (location, scale))
    score = normal_score(p)
    with localcontext(Context(prec=96)):
        offset = Decimal(model.reference_discharge).ln()
        log_ten = Decimal(10).ln()
        values = tuple(float((_log_design(draw, score) + offset) / log_ten) for draw in particles.draws)
    return _TransformedSample(_weighted_mean(particles, values), (values,))


def _joint_coordinate_replicate(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    sample: _TransformedSample,
    references: tuple[ReferenceBounds, ReferenceBounds],
    reference: ReferenceBounds,
    window: Bounds,
    plan: PrecisionPlan,
    critical: float,
) -> OutputCheck:
    checks: list[ScalarCheck] = []
    integration: Bounds | None = None
    state = PrecisionState.INDETERMINATE
    reason: str | None = None
    try:
        for values, oracle in zip(sample.integrands, references, strict=True):
            checks.append(_scalar_check(particles, values, oracle, plan, critical))
        location, scale = checks
        if location.interval is None or scale.interval is None:
            reason = location.reason or scale.reason or "joint coordinate interval unavailable"
        else:
            state = _aggregate(
                (
                    _reference_containment(location.interval, references[0]),
                    _reference_containment(scale.interval, references[1]),
                    _reference_containment(window, reference),
                )
            )
            transformed = expected_parameter_quantile_reference(
                model.reference_discharge,
                _level(request.non_exceedance),
                _decimal_interval(location.interval),
                _decimal_interval(scale.interval),
            )
            integration = _discharge_interval(transformed)
            if not (
                window.contains(integration.lower)
                and window.contains(integration.upper)
                and window.contains(sample.estimate)
            ):
                state = PrecisionState.CRITERIA_NOT_MET
            elif state == PrecisionState.INDETERMINATE:
                reason = "joint coordinate reference enclosure is not fully contained"
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state, reason = PrecisionState.INDETERMINATE, str(exc)
    except (ArithmeticError, ValueError) as exc:
        state, reason = PrecisionState.EXECUTION_FAILED, str(exc)
    return OutputCheck(
        request,
        state,
        sample.estimate,
        None,
        window,
        tuple(checks),
        reason=reason,
        integration_interval=integration,
        reference_interval=reference,
    )


def _audit_estimated_transform(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: BoundEstimatedScaleReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    reference: ReferenceBounds | None = None
    estimate: float | None = None
    window = primary.window if primary is not None else None
    try:
        location_id, scale_id = _estimated_reference_requests(model, request)
        references = (
            _estimated_moment_reference(admission, location_id),
            _estimated_moment_reference(admission, scale_id),
        )
        if request.meaning == _AT_MEAN:
            reference = expected_parameter_quantile_reference(
                model.reference_discharge, _level(request.non_exceedance), *references
            )
        else:
            reference = log10_quantile_mean_reference(
                model.reference_discharge, _level(request.non_exceedance), *references
            )
        sample = _transformed_sample(model, particles, request)
        estimate = sample.estimate
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            state = _reference_containment(window, reference)
            reason = (
                "transformed reference straddles the precision window"
                if state == PrecisionState.INDETERMINATE
                else None
            )
            return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)
        if window is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                None,
                reason="primary precision window unavailable",
                reference_interval=reference,
            )
        if request.meaning == _AT_MEAN:
            return _joint_coordinate_replicate(
                model, particles, request, sample, references, reference, window, plan, critical
            )
        return _bounded_replicate(
            particles,
            request,
            SampleOutput(estimate, sample.integrands[0]),
            reference,
            reference,
            window,
            plan,
            critical,
        )
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state, reason = PrecisionState.INDETERMINATE, str(exc)
    except (ArithmeticError, ValueError) as exc:
        state, reason = PrecisionState.EXECUTION_FAILED, str(exc)
    return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)


def _log_design(draw: tuple[float, ...], score: Decimal, *, center: Decimal | None = None) -> Decimal:
    mu = Decimal(draw[0])
    if center is not None:
        # Remove the shared location before a small scale contribution is added.
        mu -= center
    if score == 0:
        return mu
    # Preserve the existing binary64 scale/product representability checks
    # before evaluating the centered sum in original coordinates.
    try:
        rounded_term = float(score) * exp(draw[1])
    except OverflowError as exc:
        msg = "scale-dependent logarithmic contribution is not representable"
        raise PrecisionUnavailableError(msg) from exc
    if rounded_term == 0 or not isfinite(rounded_term):
        msg = "scale-dependent logarithmic contribution is not representable"
        raise PrecisionUnavailableError(msg)
    sigma = Decimal(draw[1]).exp()
    term = sigma * score
    if float(term) == 0 or not isfinite(float(term)):
        msg = "scale-dependent logarithmic contribution is not representable"
        raise PrecisionUnavailableError(msg)
    return mu + term


def _centered_sd_sample(particles: ImportanceParticles, identity: EstimatedScaleRequest) -> _TransformedSample:
    if identity.argument is None:
        msg = "centered log moment identity lacks its natural-log center"
        raise PrecisionUnavailableError(msg)
    score = normal_score(_level(identity.non_exceedance))
    with localcontext(Context(prec=96)):
        center = Decimal(identity.argument)
        residuals = tuple(float(_log_design(draw, score, center=center)) for draw in particles.draws)
    squares = tuple(_square(value) for value in residuals)
    mean = _weighted_mean(particles, residuals)
    # Center the empirical variance about its own weighted mean for
    # numerical stability; the replicate checks still use the fixed c.
    variance = _weighted_mean(particles, tuple(_square(value - mean) for value in residuals))
    estimate = _positive(sqrt(variance) / log(10))
    return _TransformedSample(estimate, (residuals, squares))


def _centered_sd_interval(mean: Bounds, second: Bounds) -> Bounds:
    if second.upper <= 0:
        msg = "centered second-moment interval has no positive upper bound"
        raise PrecisionUnavailableError(msg)
    # H squared is nonnegative. Intersect the stochastic second-moment
    # interval with that support before applying the directed transform.
    supported = Bounds(max(0.0, second.lower), second.upper)
    reference = centered_log10_sd_reference(_decimal_interval(mean), _decimal_interval(supported))
    lower = max(0.0, nextafter(float(reference.lower), -inf))
    upper = nextafter(float(reference.upper), inf)
    if not isfinite(upper) or not lower < upper:
        msg = "centered log10 SD integration interval is not resolved"
        raise PrecisionUnavailableError(msg)
    return Bounds(lower, upper)


def _centered_sd_replicate(
    particles: ImportanceParticles,
    request: PrecisionRequest,
    sample: _TransformedSample,
    references: tuple[ReferenceBounds, ReferenceBounds],
    reference: ReferenceBounds,
    window: Bounds,
    plan: PrecisionPlan,
    critical: float,
) -> OutputCheck:
    checks: list[ScalarCheck] = []
    integration: Bounds | None = None
    state = PrecisionState.INDETERMINATE
    reason: str | None = None
    try:
        for values, oracle in zip(sample.integrands, references, strict=True):
            checks.append(_scalar_check(particles, values, oracle, plan, critical))
        first, second = checks
        if first.interval is None or second.interval is None:
            reason = first.reason or second.reason or "centered moment interval unavailable"
        else:
            state = _aggregate(
                (
                    _reference_containment(first.interval, references[0]),
                    _reference_containment(second.interval, references[1]),
                    _reference_containment(window, reference),
                )
            )
            integration = _centered_sd_interval(first.interval, second.interval)
            if not (
                window.contains(integration.lower)
                and window.contains(integration.upper)
                and window.contains(sample.estimate)
            ):
                state = PrecisionState.CRITERIA_NOT_MET
            elif state == PrecisionState.INDETERMINATE:
                reason = "centered moment reference enclosure is not fully contained"
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state, reason = PrecisionState.INDETERMINATE, str(exc)
    except (ArithmeticError, ValueError) as exc:
        state, reason = PrecisionState.EXECUTION_FAILED, str(exc)
    return OutputCheck(
        request,
        state,
        sample.estimate,
        None,
        window,
        tuple(checks),
        reason=reason,
        integration_interval=integration,
        reference_interval=reference,
    )


def _fixed_scale_sd_sample(particles: ImportanceParticles, center: float) -> _TransformedSample:
    residuals = tuple(fsum((draw[0], -center)) for draw in particles.draws)
    squares = tuple(_square(value) for value in residuals)
    mean = _weighted_mean(particles, residuals)
    variance = _weighted_mean(particles, tuple(_square(value - mean) for value in residuals))
    estimate = _positive(sqrt(variance) / log(10))
    return _TransformedSample(estimate, (residuals, squares))


def _audit_fixed_scale_sd(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: BoundFixedScaleReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    reference: ReferenceBounds | None = None
    estimate: float | None = None
    window = primary.window if primary is not None else None
    try:
        first, second = _fixed_reference_requests(model, request, plan)
        center = model.prior.means[0]
        references = (
            centered_location_mean_reference(_fixed_moment_reference(admission, first), center),
            _fixed_moment_reference(admission, second),
        )
        reference = centered_log10_sd_reference(*references)
        sample = _fixed_scale_sd_sample(particles, center)
        estimate = sample.estimate
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            state = _reference_containment(window, reference)
            reason = (
                "fixed-scale SD reference straddles the precision window"
                if state == PrecisionState.INDETERMINATE
                else None
            )
            return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)
        if window is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                window,
                reason="primary precision window unavailable",
                reference_interval=reference,
            )
        return _centered_sd_replicate(particles, request, sample, references, reference, window, plan, critical)
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state, reason = PrecisionState.INDETERMINATE, str(exc)
    except (ArithmeticError, ValueError) as exc:
        state, reason = PrecisionState.EXECUTION_FAILED, str(exc)
    return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)


def _audit_estimated_sd(
    model: ClassifiedLognormalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    admission: BoundEstimatedScaleReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    reference: ReferenceBounds | None = None
    estimate: float | None = None
    window = primary.window if primary is not None else None
    try:
        first_id, second_id = _estimated_sd_requests(model, request)
        references = (
            _estimated_moment_reference(admission, first_id),
            _estimated_moment_reference(admission, second_id),
        )
        reference = centered_log10_sd_reference(*references)
        sample = _centered_sd_sample(particles, first_id)
        estimate = sample.estimate
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            state = _reference_containment(window, reference)
            reason = (
                "centered SD reference straddles the precision window"
                if state == PrecisionState.INDETERMINATE
                else None
            )
            return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)
        if window is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                None,
                reason="primary precision window unavailable",
                reference_interval=reference,
            )
        return _centered_sd_replicate(particles, request, sample, references, reference, window, plan, critical)
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state, reason = PrecisionState.INDETERMINATE, str(exc)
    except (ArithmeticError, ValueError) as exc:
        state, reason = PrecisionState.EXECUTION_FAILED, str(exc)
    return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)


def _output_decision(
    request: PrecisionRequest, sample: SampleOutput, reference: float, window: Bounds, decision: AuditDecision
) -> OutputCheck:
    if decision.indeterminate_reason or any(check.interval is None for check in decision.checks):
        state = PrecisionState.INDETERMINATE
    elif decision.accepted and window.contains(reference) and window.contains(sample.estimate):
        state = PrecisionState.CONDITIONAL_PASS
    else:
        state = PrecisionState.CRITERIA_NOT_MET
    return OutputCheck(
        request,
        state,
        sample.estimate,
        reference,
        window,
        decision.checks,
        reason=decision.indeterminate_reason,
        centering_mean=sample.centering_mean,
        integration_interval=decision.integration_interval,
    )


@dataclass(frozen=True, slots=True)
class Attempt:
    seed: int
    requested_draws: int
    completed_draws: int | None
    attempted: bool
    effective_size: float | None
    largest_weight: float | None
    stream: str | None
    outputs: tuple[OutputCheck, ...]
    reason: str | None = None


@dataclass(frozen=True, slots=True)
class PrecisionAudit:
    """All fixed-budget attempts and complete model, proposal and output identities."""

    model: ClassifiedLognormalPosterior | ClassifiedAdditionalPosterior
    proposal: ExplicitNormalProposal
    provenance: RunProvenance
    plan: PrecisionPlan
    requests: tuple[PrecisionRequest, ...]
    admission: NormalAdmission | ReflectionAdmission | None
    reserved_evaluations: int
    critical_value: float
    attempts: tuple[Attempt, ...]
    censored_reference: BoundFixedScaleReference | None = None
    estimated_scale_reference: BoundEstimatedScaleReference | None = None
    gp_probability_reference: GPProbabilityReference | None = None

    @property
    def attempted_count(self) -> int:
        return sum(attempt.attempted for attempt in self.attempts)

    @property
    def completed_count(self) -> int:
        """Completed sampler runs, not necessarily accepted outputs."""
        return sum(attempt.completed_draws == attempt.requested_draws for attempt in self.attempts)

    @property
    def failed_count(self) -> int:
        """Attempts with a sampling or output execution failure."""
        return sum(
            any(output.state == PrecisionState.EXECUTION_FAILED for output in attempt.outputs)
            for attempt in self.attempts
        )

    @property
    def not_attempted_count(self) -> int:
        return len(self.plan.seeds) - self.attempted_count

    @property
    def indeterminate_count(self) -> int:
        """Attempts with any indeterminate output; counts can overlap."""
        return sum(
            any(output.state == PrecisionState.INDETERMINATE for output in attempt.outputs) for attempt in self.attempts
        )

    @property
    def inverse_reference_reservation(self) -> InverseReferenceReservation | None:
        if not isinstance(self.model, ClassifiedLognormalPosterior):
            controls = self.plan.gp_probability_reference_controls
            if not self.plan.gp_predictive_inverse or controls is None:
                return None
            terms = sum(
                3
                if request.meaning == _PERIOD_LIMIT and self.plan.gp_posterior_inverse
                else 2
                if request.meaning == _PREDICTIVE
                or (self.plan.gp_posterior_inverse and request.meaning in (_MEDIAN, _QUANTILE_LIMIT))
                else 1
                for request in self.requests
            )
            return InverseReferenceReservation(
                controls.cells, gp_reference_cell_terms(controls, len(self.model.series.annual), terms)
            )
        if self.plan.estimated_scale_predictive_inverse or self.plan.estimated_scale_inverse:
            return _estimated_inverse_reservation(self.model, self.plan, self.requests)
        if self.plan.fixed_scale_inverse:
            return _fixed_scale_inverse_reservation(self.model, self.plan, self.requests)
        return None

    def _complete_schedule(self) -> bool:
        return tuple(attempt.seed for attempt in self.attempts) == self.plan.seeds and all(
            attempt.requested_draws == self.plan.primary.draw_count
            and tuple(output.request for output in attempt.outputs) == self.requests
            for attempt in self.attempts
        )

    @property
    def states(self) -> tuple[PrecisionState, ...]:
        if not self._complete_schedule():
            return (PrecisionState.INDETERMINATE,) * len(self.requests)
        return tuple(
            _aggregate(tuple(attempt.outputs[i].state for attempt in self.attempts)) for i in range(len(self.requests))
        )

    @property
    def state(self) -> PrecisionState:
        return _aggregate(self.states)

    @property
    def replicate_spreads(self) -> tuple[float | None, ...]:
        """Descriptive max-minus-min, only with the full set of finite estimates."""
        if not self._complete_schedule():
            return (None,) * len(self.requests)
        spreads: list[float | None] = []
        for index in range(len(self.requests)):
            estimates = tuple(attempt.outputs[index].estimate for attempt in self.attempts)
            values = tuple(value for value in estimates if value is not None and isfinite(value))
            if len(values) != len(self.plan.seeds):
                spreads.append(None)
                continue
            spread = max(values) - min(values)
            spreads.append(spread if isfinite(spread) else None)
        return tuple(spreads)


def _aggregate(states: tuple[PrecisionState, ...]) -> PrecisionState:
    if not states:
        return PrecisionState.INDETERMINATE
    for state in (
        PrecisionState.UNDEFINED,
        PrecisionState.EXECUTION_FAILED,
        PrecisionState.INDETERMINATE,
        PrecisionState.CRITERIA_NOT_MET,
    ):
        if state in states:
            return state
    if PrecisionState.POSITIVE_INFINITY in states:
        return PrecisionState.POSITIVE_INFINITY
    return PrecisionState.CONDITIONAL_PASS


def _fixed_scale_inverse_reservation(
    model: ClassifiedLognormalPosterior, plan: PrecisionPlan, requests: tuple[PrecisionRequest, ...]
) -> InverseReferenceReservation:
    controls = plan.censored_reference_controls
    if controls is None:
        msg = "fixed-scale inverse requires censored reference controls"
        raise PrecisionUnavailableError(msg)
    return inverse_reference_reservation(
        controls,
        exact_count=sum(row.kind == ObservationKind.EXACT for row in model.series.annual),
        censor_count=sum(
            row.kind
            in (ObservationKind.LEFT_CENSORED, ObservationKind.RIGHT_CENSORED, ObservationKind.INTERVAL_CENSORED)
            for row in model.series.annual
        ),
        scalar_count=len(
            {mapped for request in requests for mapped in _fixed_reference_requests(model, request, plan)}
        ),
        predictive_count=sum(request.meaning == _PREDICTIVE for request in requests),
        design_count=sum(request.meaning in (_MEDIAN, _QUANTILE_LIMIT) for request in requests),
        period_count=sum(_period_inverse_requested(request, plan) for request in requests),
    )


def _prepare_censored_reference(
    model: ClassifiedLognormalPosterior,
    proposal: ExplicitNormalProposal,
    plan: PrecisionPlan,
    controls: ReferenceControls,
    requests: tuple[PrecisionRequest, ...],
) -> BoundFixedScaleReference:
    reference_requests = tuple(
        dict.fromkeys(mapped for request in requests for mapped in _fixed_reference_requests(model, request, plan))
    )
    if plan.fixed_scale_inverse:
        reservation = _fixed_scale_inverse_reservation(model, plan, requests)
        if reservation.cells > controls.maximum_cells or reservation.cell_terms > controls.maximum_cell_terms:
            msg = "aggregate inverse reference cell or cell-term budget exceeded"
            raise PrecisionUnavailableError(msg)
    if not reference_requests and not any(_fixed_inverse_requested(request, plan) for request in requests):
        msg = "no requested censored precision route is admitted"
        raise PrecisionUnavailableError(msg)
    controls = replace(controls, maximum_log_ratio=min(controls.maximum_log_ratio, plan.maximum_log_ratio))
    return bound_fixed_scale_reference(
        model=model,
        proposal=proposal,
        controls=controls,
        requests=reference_requests,
        retain_partition=plan.fixed_scale_inverse,
    )


def _estimated_inverse_reservation(
    model: ClassifiedLognormalPosterior, plan: PrecisionPlan, requests: tuple[PrecisionRequest, ...]
) -> InverseReferenceReservation:
    controls = plan.estimated_scale_reference_controls
    if controls is None:
        msg = "estimated-scale inverse requires reference controls"
        raise PrecisionUnavailableError(msg)
    reference_requests = tuple(
        dict.fromkeys(mapped for request in requests for mapped in _estimated_reference_requests(model, request))
    )
    predictive_pairs = sum(_estimated_predictive_requested(request, plan) for request in requests)
    design_pairs = sum(_estimated_design_requested(request, plan) for request in requests)
    period_pairs = sum(_period_inverse_requested(request, plan) for request in requests)
    terms = estimated_scale_reference_terms(
        controls,
        reference_requests,
        exact_count=sum(row.kind == ObservationKind.EXACT for row in model.series.annual),
        censor_count=sum(
            row.kind
            in (ObservationKind.LEFT_CENSORED, ObservationKind.RIGHT_CENSORED, ObservationKind.INTERVAL_CENSORED)
            for row in model.series.annual
        ),
        predictive_pairs=predictive_pairs,
        design_pairs=design_pairs,
        period_pairs=period_pairs,
    )
    return InverseReferenceReservation(
        cells=controls.cells * (1 + predictive_pairs + design_pairs + period_pairs), cell_terms=terms
    )


def _prepare_estimated_reference(
    model: ClassifiedLognormalPosterior,
    proposal: ExplicitNormalProposal,
    plan: PrecisionPlan,
    controls: EstimatedScaleControls,
    requests: tuple[PrecisionRequest, ...],
) -> BoundEstimatedScaleReference:
    if model.fixed_log_sd is not None:
        msg = "estimated-scale reference requires both free lognormal coordinates"
        raise CensoredReferenceError(msg)
    reference_requests = tuple(
        dict.fromkeys(mapped for request in requests for mapped in _estimated_reference_requests(model, request))
    )
    if plan.estimated_scale_predictive_inverse or plan.estimated_scale_inverse:
        reservation = _estimated_inverse_reservation(model, plan, requests)
        if reservation.cells > controls.maximum_cells or reservation.cell_terms > controls.maximum_cell_terms:
            msg = "aggregate estimated-scale inverse reference cell or cell-term budget exceeded"
            raise PrecisionUnavailableError(msg)
    if not reference_requests and not any(_estimated_inverse_requested(request, plan) for request in requests):
        msg = "no requested estimated-scale precision route is admitted"
        raise PrecisionUnavailableError(msg)
    return bound_estimated_scale_reference(
        model=model,
        proposal=proposal,
        controls=controls,
        requests=reference_requests,
        maximum_log_ratio=plan.maximum_log_ratio,
    )


def _unavailable(request: PrecisionRequest, model: ClassifiedLognormalPosterior, reason: str) -> OutputCheck:
    if model.fixed_log_sd is None and request.meaning == _MEAN and _level(request.non_exceedance) > 0.5:
        return OutputCheck(
            request,
            PrecisionState.UNDEFINED,
            None,
            None,
            None,
            reason="upper design-flood mean diverges for this untruncated Gaussian log-SD model",
        )
    return OutputCheck(request, PrecisionState.INDETERMINATE, None, None, None, reason=reason)


def _select_reference(
    model: ClassifiedLognormalPosterior,
    proposal: ExplicitNormalProposal,
    plan: PrecisionPlan,
    requests: tuple[PrecisionRequest, ...],
) -> NormalAdmission | ReflectionAdmission | BoundFixedScaleReference | BoundEstimatedScaleReference:
    estimated_controls = plan.estimated_scale_reference_controls
    if estimated_controls is not None:
        return _prepare_estimated_reference(model, proposal, plan, estimated_controls, requests)
    controls = plan.censored_reference_controls
    if (
        controls is not None
        and model.fixed_log_sd is not None
        and any(
            row.kind
            in (ObservationKind.LEFT_CENSORED, ObservationKind.RIGHT_CENSORED, ObservationKind.INTERVAL_CENSORED)
            for row in model.series.annual
        )
    ):
        return _prepare_censored_reference(model, proposal, plan, controls, requests)
    if plan.fixed_scale_inverse:
        msg = "fixed-scale inverse requires the classified known-scale censored model"
        raise PrecisionUnavailableError(msg)
    if _needs_nonconjugate_admission(model):
        return _reflection_admit(model, proposal, plan, requests)
    return _admit(model, proposal, plan)


def _reference_problem(
    reference: BoundFixedScaleReference | BoundEstimatedScaleReference, *, allow_inverse: bool = False
) -> str | None:
    if isinstance(reference, BoundFixedScaleReference):
        eligible, reason = reference.reference.ratio_eligible, reference.reference.ratio_reason
    else:
        eligible, reason = reference.ratio_eligible, reference.ratio_reason
    if not eligible:
        return reason or "normalized ratio enclosure unavailable"
    if not allow_inverse and all(value.bounds is None for value in reference.reference.values):
        return "no requested deterministic reference enclosure resolved"
    return None


def audit_lognormal_precision(
    *,
    model: ClassifiedLognormalPosterior,
    proposal: ExplicitNormalProposal,
    provenance: RunProvenance,
    plan: PrecisionPlan,
    requests: tuple[PrecisionRequest, ...],
) -> PrecisionAudit:
    """Execute one fixed primary and every scheduled audit stream; no adaptive stopping.

    Explicit deterministic controls select the matching fixed- or estimated-scale route.
    Without those controls, nonconjugate cases require exact reflection. All routes
    require a normalized ratio ceiling. Conjugate models use the exact-record gate.
    """
    if plan.gp_probability_reference_controls is not None:
        msg = "GP precision controls cannot be used for a lognormal audit"
        raise ValueError(msg)
    reserved, critical = plan.preflight(requests)
    if (
        proposal.coordinates != model.coordinates
        or provenance.input_sha256 != model.source_sha256
        or provenance.evidence_status == EvidenceStatus.QUALIFIED_REFERENCE
    ):
        msg = "audit provenance or proposal does not identify the bound source model"
        raise ValueError(msg)
    admission: NormalAdmission | ReflectionAdmission | None = None
    censored: BoundFixedScaleReference | None = None
    estimated: BoundEstimatedScaleReference | None = None
    reason: str | None = None
    try:
        selected = _select_reference(model, proposal, plan, requests)
        if isinstance(selected, BoundFixedScaleReference):
            censored = selected
            reason = _reference_problem(
                censored,
                allow_inverse=any(_fixed_inverse_requested(request, plan) for request in requests),
            )
        elif isinstance(selected, BoundEstimatedScaleReference):
            estimated = selected
            reason = _reference_problem(
                estimated, allow_inverse=any(_estimated_inverse_requested(request, plan) for request in requests)
            )
        else:
            admission = selected
    except (PrecisionUnavailableError, CensoredReferenceError, RatioEnvelopeError, ArithmeticError) as exc:
        reason = str(exc)
    executable = admission or censored or estimated
    if reason is not None or executable is None:
        reason = reason or "precision admission unavailable"
        outputs = tuple(_unavailable(request, model, reason) for request in requests)
        attempts = tuple(
            Attempt(seed, plan.primary.draw_count, None, False, None, None, None, outputs, reason)
            for seed in plan.seeds
        )
    else:
        attempts = _run_attempts(model, proposal, provenance, plan, requests, executable, critical)
    if censored is not None and censored.partition is not None:
        censored = replace(censored, partition=None)
    return PrecisionAudit(
        model, proposal, provenance, plan, requests, admission, reserved, critical, attempts, censored, estimated
    )


def _failed_output(
    model: ClassifiedLognormalPosterior,
    request: PrecisionRequest,
    admission: NormalAdmission | ReflectionAdmission | BoundFixedScaleReference | BoundEstimatedScaleReference,
    reason: str,
    plan: PrecisionPlan,
) -> OutputCheck:
    if (
        isinstance(admission, BoundFixedScaleReference)
        and not _fixed_reference_requests(model, request, plan)
        and not _fixed_inverse_requested(request, plan)
    ):
        return _unavailable(request, model, "censored precision route is not admitted")
    if (
        isinstance(admission, BoundEstimatedScaleReference)
        and not _estimated_reference_requests(model, request)
        and not _estimated_inverse_requested(request, plan)
    ):
        return _unavailable(request, model, "independent scalar reference is not admitted")
    if model.fixed_log_sd is None and request.meaning == _MEAN and _level(request.non_exceedance) > 0.5:
        return _unavailable(request, model, reason)
    return OutputCheck(request, PrecisionState.EXECUTION_FAILED, None, None, None, reason=reason)


def _run_attempts(
    model: ClassifiedLognormalPosterior,
    proposal: ExplicitNormalProposal,
    provenance: RunProvenance,
    plan: PrecisionPlan,
    requests: tuple[PrecisionRequest, ...],
    admission: NormalAdmission | ReflectionAdmission | BoundFixedScaleReference | BoundEstimatedScaleReference,
    critical: float,
) -> tuple[Attempt, ...]:
    attempts: list[Attempt] = []
    target = model.target()
    for seed in plan.seeds:
        controls = replace(plan.primary, random_seed=seed)
        try:
            run = independent_importance_sample(
                proposal=proposal, target=target, controls=controls, provenance=provenance
            )
        except (ArithmeticError, ValueError) as exc:
            failed = tuple(_failed_output(model, request, admission, str(exc), plan) for request in requests)
            attempts.append(Attempt(seed, controls.draw_count, None, True, None, None, None, failed, str(exc)))
            continue
        outputs = tuple(
            _audit_output(
                model,
                run.particles,
                request,
                admission,
                plan,
                critical,
                attempts[0].outputs[index] if attempts else None,
                is_primary=not attempts,
            )
            for index, request in enumerate(requests)
        )
        attempts.append(
            Attempt(
                seed,
                controls.draw_count,
                len(run.particles.draws),
                True,
                run.moments.effective_sample_size,
                run.moments.largest_weight,
                run.particles.random_stream_description,
                outputs,
            )
        )
    return tuple(attempts)
