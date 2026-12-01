"""Fixed-budget posterior GP design and return-period inverse audits."""

from dataclasses import dataclass, replace
from fractions import Fraction
from math import inf, isfinite

from ffa_methods.additional_posterior import ClassifiedAdditionalPosterior
from ffa_methods.bayesian_outputs import ImportanceParticles, weighted_quantile
from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    _point,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.gp_precision_reference import (
    GPDesignInverseReference,
    GPIndicator,
    GPIndicatorValue,
    GPPeriodInverseReference,
    PreparedGPInverseReference,
)
from ffa_methods.importance_precision import (
    Bounds,
    InverseEndpointCheck,
    OutputCheck,
    PrecisionPlan,
    PrecisionRequest,
    PrecisionState,
    PrecisionUnavailableError,
    ReturnPeriodEndpointCheck,
    ScalarCheck,
    _aggregate,  # pyright: ignore[reportPrivateUsage]
    _reference_containment,  # pyright: ignore[reportPrivateUsage]
    _scalar_check,  # pyright: ignore[reportPrivateUsage]
    _weighted_mean,  # pyright: ignore[reportPrivateUsage]
    _window,  # pyright: ignore[reportPrivateUsage]
)


def _indicator_values(particles: ImportanceParticles, indicator: GPIndicator) -> tuple[float, ...]:
    values: list[float] = []
    for draw, weight in zip(particles.draws, particles.weights, strict=True):
        if weight == 0:
            values.append(0.0)
            continue
        bound = indicator.bounds(_point(draw[0]))
        if bound.lower != bound.upper:
            msg = "GP sampled indicator comparison is unresolved"
            raise PrecisionUnavailableError(msg)
        values.append(float(bound.lower))
    return tuple(values)


def _orientation(interval: ReferenceBounds | Bounds, target: Fraction, *, below: bool) -> PrecisionState:
    lower, upper = Fraction(interval.lower), Fraction(interval.upper)
    if upper < target if below else lower > target:
        return PrecisionState.CONDITIONAL_PASS
    if lower >= target if below else upper <= target:
        return PrecisionState.CRITERIA_NOT_MET
    return PrecisionState.INDETERMINATE


@dataclass(frozen=True, slots=True)
class _IndicatorCheck:
    state: PrecisionState
    estimate: float
    scalar: ScalarCheck | None = None
    reason: str | None = None


def _check_indicator(
    particles: ImportanceParticles,
    value: GPIndicatorValue,
    values: tuple[float, ...],
    plan: PrecisionPlan,
    critical: float,
    target: Fraction,
    *,
    below: bool,
    is_primary: bool,
) -> _IndicatorCheck:
    reference = value.probability
    ref_state = _orientation(reference, target, below=below)
    estimate = _weighted_mean(particles, values, structural_zeros=True)
    if value.indicator.constant is not None:
        constant = float(value.indicator.constant)
        if any(x != constant for x, weight in zip(values, particles.weights, strict=True) if weight > 0):
            msg = "GP sampled indicator contradicts structural constant"
            raise PrecisionUnavailableError(msg)
        return _IndicatorCheck(ref_state, constant)
    if not 0 < estimate < 1:
        return _IndicatorCheck(PrecisionState.INDETERMINATE, estimate, reason="sampled indicator has collapsed")
    if is_primary:
        state = _orientation(Bounds(estimate, estimate), target, below=below)
        return _IndicatorCheck(_aggregate((ref_state, state)), estimate)
    check = _scalar_check(particles, values, reference, plan, critical, structural_zeros=True)
    if check.interval is None:
        return _IndicatorCheck(PrecisionState.INDETERMINATE, estimate, check, check.reason)
    containment = _reference_containment(check.interval, reference)
    orientation = _orientation(check.interval, target, below=below)
    return _IndicatorCheck(_aggregate((ref_state, containment, orientation)), estimate, check)


def _design_sample(
    model: ClassifiedAdditionalPosterior, particles: ImportanceParticles, request: PrecisionRequest
) -> float:
    probability = request.non_exceedance
    if probability is None:
        msg = "GP design inverse needs its conditional flood probability"
        raise PrecisionUnavailableError(msg)
    quantiles = tuple(model.kernel(draw).ppf(probability) for draw in particles.draws)
    if any(not isfinite(q) or q <= 0 for q in quantiles):
        msg = "GP design quantiles are not finite and positive"
        raise PrecisionUnavailableError(msg)
    return weighted_quantile(quantiles, particles.weights, request.inverse_level)


def check_gp_design_inverse(
    model: ClassifiedAdditionalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    prepared: PreparedGPInverseReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    estimate: float | None = None
    window = primary.window if primary is not None else None
    previous = primary.inverse_reference if primary is not None else None
    reference = previous if isinstance(previous, GPDesignInverseReference) else None
    endpoint_checks: list[InverseEndpointCheck] = []
    checks: list[ScalarCheck] = []
    try:
        estimate = _design_sample(model, particles, request)
        probability = request.non_exceedance
        if probability is None:
            return OutputCheck(
                request, PrecisionState.INDETERMINATE, estimate, None, window, reason="missing GP design probability"
            )
        level = Fraction(request.inverse_level)
        survival = level > Fraction(1, 2)
        target = 1 - level if survival else level
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            reference = prepared.design_endpoints(window.lower, window.upper, probability, survival=survival)
        if window is None or reference is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                window,
                reason="primary GP design window or deterministic endpoint enclosure unavailable",
                inverse_reference=reference,
            )
        states = [PrecisionState.CONDITIONAL_PASS if window.contains(estimate) else PrecisionState.CRITERIA_NOT_MET]
        for index, endpoint in enumerate(reference.endpoints):
            check = _check_indicator(
                particles,
                GPIndicatorValue(endpoint.indicator, endpoint.probability),
                _indicator_values(particles, endpoint.indicator),
                plan,
                critical,
                target,
                below=(index == 0) != survival,
                is_primary=is_primary,
            )
            states.append(check.state)
            endpoint_checks.append(InverseEndpointCheck(endpoint.value, check.state, check.scalar, check.reason))
            if check.scalar is not None:
                checks.append(check.scalar)
        state = _aggregate(tuple(states))
        reason = (
            None if state == PrecisionState.CONDITIONAL_PASS else "strict GP design inverse criteria not established"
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


def _component_period(survival: float, atom: float, *, positive_weight: bool) -> float:
    if not isfinite(survival) or not 0 <= survival <= 1:
        msg = "GP sampled survival is invalid"
        raise PrecisionUnavailableError(msg)
    if positive_weight and (survival == 0) != bool(atom):
        msg = "GP sampled zero survival is not certified by the original-coordinate atom indicator"
        raise PrecisionUnavailableError(msg)
    period = inf if survival == 0 else 1 / survival
    if positive_weight and survival > 0 and not isfinite(period):
        msg = "finite GP component return period is not representable"
        raise PrecisionUnavailableError(msg)
    return period


def _period_sample(
    model: ClassifiedAdditionalPosterior,
    particles: ImportanceParticles,
    reference: GPPeriodInverseReference,
    level: float,
) -> tuple[float, tuple[float, ...]]:
    atoms = _indicator_values(particles, reference.infinity_mass.indicator)
    if reference.classification == "constant_one":
        return 1.0, atoms
    periods: list[float] = []
    for draw, weight, atom in zip(particles.draws, particles.weights, atoms, strict=True):
        survival = model.kernel(draw).sf(reference.discharge)
        periods.append(_component_period(survival, atom, positive_weight=weight > 0))
    return weighted_quantile(tuple(periods), particles.weights, level), atoms


@dataclass(slots=True)
class _PeriodCheck:
    request: PrecisionRequest
    reference: GPPeriodInverseReference | None
    window: Bounds | None
    estimate: float | None = None
    sampled_infinite: bool | None = None
    mass_estimate: float | None = None
    mass_check: ScalarCheck | None = None
    checks: tuple[ScalarCheck, ...] = ()
    endpoints: tuple[ReturnPeriodEndpointCheck, ...] = ()

    def output(self, state: PrecisionState, reason: str | None = None) -> OutputCheck:
        return OutputCheck(
            self.request,
            state,
            self.estimate,
            None,
            self.window,
            self.checks,
            reason=reason,
            return_period_reference=self.reference,
            return_period_endpoint_checks=self.endpoints,
            return_period_mass_check=self.mass_check,
            return_period_mass_estimate=self.mass_estimate,
            return_period_sample_infinite=self.sampled_infinite,
        )


def _finite_period_checks(
    result: _PeriodCheck,
    particles: ImportanceParticles,
    prepared: PreparedGPInverseReference,
    plan: PrecisionPlan,
    critical: float,
    mass_state: PrecisionState,
    *,
    is_primary: bool,
) -> OutputCheck:
    reference, estimate = result.reference, result.estimate
    if reference is None or estimate is None:
        return result.output(PrecisionState.CRITERIA_NOT_MET, "sampled GP period limit is not finite")
    if is_primary:
        result.window = _window(estimate, result.request.absolute_tolerance)
        endpoints = prepared.period_endpoints(reference, result.window.lower, result.window.upper)
        reference = replace(reference, endpoints=endpoints)
        result.reference = reference
    window = result.window
    if window is None or len(reference.endpoints) != 2:
        return result.output(PrecisionState.INDETERMINATE, "primary GP finite-period endpoint enclosure unavailable")
    level = Fraction(result.request.inverse_level)
    target = 1 - level if reference.survival else level
    states = [
        mass_state,
        PrecisionState.CONDITIONAL_PASS if window.contains(estimate) else PrecisionState.CRITERIA_NOT_MET,
    ]
    checks: list[ScalarCheck] = []
    endpoint_checks: list[ReturnPeriodEndpointCheck] = []
    for index, endpoint in enumerate(reference.endpoints):
        check = _check_indicator(
            particles,
            GPIndicatorValue(endpoint.indicator, endpoint.probability),
            _indicator_values(particles, endpoint.indicator),
            plan,
            critical,
            target,
            below=(index == 0) != reference.survival,
            is_primary=is_primary,
        )
        states.append(check.state)
        endpoint_checks.append(ReturnPeriodEndpointCheck(endpoint.value, check.state, check.scalar, check.reason))
        if check.scalar is not None:
            checks.append(check.scalar)
    result.checks = tuple(checks)
    result.endpoints = tuple(endpoint_checks)
    state = _aggregate(tuple(states))
    return result.output(
        state, None if state == PrecisionState.CONDITIONAL_PASS else "strict GP finite-period criteria not established"
    )


def check_gp_period_inverse(
    model: ClassifiedAdditionalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    prepared: PreparedGPInverseReference,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    previous = primary.return_period_reference if primary is not None else None
    reference = previous if isinstance(previous, GPPeriodInverseReference) else None
    result = _PeriodCheck(request, reference, primary.window if primary is not None else None)
    try:
        if is_primary and request.discharge is not None:
            result.reference = prepared.period_mass(model, request.discharge, request.inverse_level)
        reference = result.reference
        if reference is None:
            return result.output(PrecisionState.INDETERMINATE, "primary GP infinity-mass enclosure unavailable")
        estimate, atoms = _period_sample(model, particles, reference, request.inverse_level)
        result.sampled_infinite = estimate == inf
        result.estimate = None if estimate == inf else estimate
        result.mass_estimate = _weighted_mean(particles, atoms, structural_zeros=True)
        if reference.classification == "indeterminate":
            return result.output(PrecisionState.INDETERMINATE, "GP infinity-mass interval straddles requested level")
        infinite = reference.classification == "positive_infinity"
        mass = _check_indicator(
            particles,
            reference.infinity_mass,
            atoms,
            plan,
            critical,
            1 - Fraction(request.inverse_level),
            below=not infinite,
            is_primary=is_primary,
        )
        result.mass_estimate, result.mass_check = mass.estimate, mass.scalar
        if mass.state != PrecisionState.CONDITIONAL_PASS:
            return result.output(mass.state, mass.reason or "GP infinity-mass criteria not established")
        if infinite != result.sampled_infinite:
            return result.output(
                PrecisionState.CRITERIA_NOT_MET, "sampled period and certified infinity class disagree"
            )
        if infinite:
            return result.output(PrecisionState.POSITIVE_INFINITY, "structural positive-infinity period limit")
        if reference.classification == "constant_one":
            return result.output(PrecisionState.CONDITIONAL_PASS, "analytic fixed lower-support period of one year")
        return _finite_period_checks(result, particles, prepared, plan, critical, mass.state, is_primary=is_primary)
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        return result.output(PrecisionState.INDETERMINATE, str(exc))
    except (ArithmeticError, ValueError) as exc:
        return result.output(PrecisionState.EXECUTION_FAILED, str(exc))
