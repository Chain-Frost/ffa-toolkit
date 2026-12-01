"""Fixed-budget precision for direct expected GP annual-maximum probabilities."""

from dataclasses import replace
from math import isfinite

from ffa_methods.additional_posterior import ClassifiedAdditionalPosterior, execute_additional_posterior
from ffa_methods.bayesian_outputs import ImportanceParticles, predictive_quantile
from ffa_methods.censored_reference import CensoredReferenceError, ReferenceBounds
from ffa_methods.contracts import EvidenceStatus, ResultMeaning, RunProvenance
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.gp_indicator_precision import check_gp_design_inverse, check_gp_period_inverse
from ffa_methods.gp_precision_reference import (
    GPInverseEndpoint,
    GPInverseReference,
    GPProbabilityReference,
    GPProbabilityRequest,
    PreparedGPInverseReference,
    gp_probability_reference,
    prepare_gp_inverse_reference,
)
from ffa_methods.importance_precision import (
    Attempt,
    InverseEndpointCheck,
    OutputCheck,
    PrecisionAudit,
    PrecisionPlan,
    PrecisionRequest,
    PrecisionState,
    PrecisionUnavailableError,
    SampleOutput,
    _aggregate,  # pyright: ignore[reportPrivateUsage]
    _bounded_replicate,  # pyright: ignore[reportPrivateUsage]
    _reference_containment,  # pyright: ignore[reportPrivateUsage]
    _scalar_check,  # pyright: ignore[reportPrivateUsage]
    _strict_endpoint_state,  # pyright: ignore[reportPrivateUsage]
    _weighted_mean,  # pyright: ignore[reportPrivateUsage]
    _window,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.importance_sampling import ExplicitNormalProposal

_PROBABILITIES = frozenset(
    (ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY)
)


def gp_probability_request(request: PrecisionRequest) -> GPProbabilityRequest:
    if request.meaning not in _PROBABILITIES or request.discharge is None:
        msg = "GP precision currently admits only expected annual CDF and direct AEP"
        raise PrecisionUnavailableError(msg)
    return GPProbabilityRequest(
        discharge=request.discharge, survival=request.meaning == ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY
    )


_PREDICTIVE = ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE
_DESIGN = frozenset((ResultMeaning.POSTERIOR_MEDIAN_QUANTILE, ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT))
_PERIOD_LIMIT = ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT


def validate_gp_precision_request(request: PrecisionRequest, *, predictive: bool, posterior: bool = False) -> None:
    if predictive and request.meaning == _PREDICTIVE:
        return
    if posterior and (request.meaning in _DESIGN or request.meaning == _PERIOD_LIMIT):
        return
    gp_probability_request(request)


def _sample(
    model: ClassifiedAdditionalPosterior, particles: ImportanceParticles, identity: GPProbabilityRequest
) -> SampleOutput:
    if model.fixed_location is not None and identity.discharge <= model.fixed_location:
        return SampleOutput(float(identity.survival), ())
    values: list[float] = []
    for draw, weight in zip(particles.draws, particles.weights, strict=True):
        if weight == 0:
            # The actual sampler rejects loss of positive weights. A true
            # zero-likelihood draw has no contribution to any expectation.
            values.append(0.0)
            continue
        kernel = model.kernel(draw)
        value = kernel.sf(identity.discharge) if identity.survival else kernel.cdf(identity.discharge)
        if not isfinite(value) or not 0 <= value <= 1:
            msg = "invalid GP component probability"
            raise PrecisionUnavailableError(msg)
        values.append(value)
    integrands = tuple(values)
    estimate = _weighted_mean(particles, integrands, structural_zeros=True)
    if not 0 < estimate < 1:
        msg = "sampled GP probability has saturated or collapsed"
        raise PrecisionUnavailableError(msg)
    return SampleOutput(estimate, integrands)


def _check(
    model: ClassifiedAdditionalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    reference: ReferenceBounds,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    estimate: float | None = None
    window = primary.window if primary is not None else None
    try:
        identity = gp_probability_request(request)
        sample = _sample(model, particles, identity)
        estimate = sample.estimate
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            return OutputCheck(
                request, _reference_containment(window, reference), estimate, None, window, reference_interval=reference
            )
        if window is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                None,
                reason="primary GP precision window unavailable",
                reference_interval=reference,
            )
        if model.fixed_location is not None and identity.discharge <= model.fixed_location:
            return OutputCheck(
                request,
                _reference_containment(window, reference),
                estimate,
                None,
                window,
                reason="analytic fixed lower-support identity",
                reference_interval=reference,
            )
        return _bounded_replicate(
            particles, request, sample, reference, reference, window, plan, critical, structural_zeros=True
        )
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        state = PrecisionState.INDETERMINATE
        reason = str(exc)
    except (ArithmeticError, ValueError) as exc:
        state = PrecisionState.EXECUTION_FAILED
        reason = str(exc)
    return OutputCheck(request, state, estimate, None, window, reason=reason, reference_interval=reference)


def _inverse_endpoint(
    model: ClassifiedAdditionalPosterior,
    particles: ImportanceParticles,
    endpoint: GPInverseEndpoint,
    plan: PrecisionPlan,
    critical: float,
    target: float,
    *,
    survival: bool,
    below: bool,
    is_primary: bool,
) -> InverseEndpointCheck:
    reference = endpoint.probability
    reference_state = _strict_endpoint_state(reference, target, below=below)
    try:
        sample = _sample(model, particles, GPProbabilityRequest(discharge=endpoint.discharge, survival=survival))
        if is_primary:
            orientation = (
                PrecisionState.CONDITIONAL_PASS
                if (sample.estimate < target if below else sample.estimate > target)
                else PrecisionState.CRITERIA_NOT_MET
            )
            return InverseEndpointCheck(endpoint.discharge, _aggregate((reference_state, orientation)), None, None)
        check = _scalar_check(particles, sample.values, reference, plan, critical, structural_zeros=True)
    except (PrecisionUnavailableError, CensoredReferenceError) as exc:
        return InverseEndpointCheck(endpoint.discharge, PrecisionState.INDETERMINATE, None, str(exc))
    if check.interval is None:
        return InverseEndpointCheck(endpoint.discharge, PrecisionState.INDETERMINATE, check, check.reason)
    containment = _reference_containment(check.interval, reference)
    orientation = (
        PrecisionState.CONDITIONAL_PASS
        if (check.interval.upper < target if below else check.interval.lower > target)
        else PrecisionState.CRITERIA_NOT_MET
    )
    return InverseEndpointCheck(
        endpoint.discharge, _aggregate((reference_state, containment, orientation)), check, None
    )


def _positive_predictive_estimate(value: float) -> float:
    if not isfinite(value) or value <= 0:
        msg = "GP predictive inverse is not finite and positive"
        raise PrecisionUnavailableError(msg)
    return value


def _check_inverse(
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
    reference = previous if isinstance(previous, GPInverseReference) else None
    endpoint_checks: tuple[InverseEndpointCheck, ...] = ()
    try:
        probability = request.inverse_level
        survival = probability > 0.5
        target = 1 - probability if survival else probability
        estimate = _positive_predictive_estimate(
            predictive_quantile(particles, probability, model.kernel, direct_upper_tail=True)
        )
        if is_primary:
            window = _window(estimate, request.absolute_tolerance)
            reference = prepared.endpoints(window.lower, window.upper, survival=survival)
        if window is None or reference is None:
            return OutputCheck(
                request,
                PrecisionState.INDETERMINATE,
                estimate,
                None,
                window,
                reason="primary GP inverse window or deterministic endpoint enclosure unavailable",
                inverse_reference=reference,
            )
        endpoint_checks = tuple(
            _inverse_endpoint(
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
            for index, endpoint in enumerate(reference.endpoints)
        )
        inside = PrecisionState.CONDITIONAL_PASS if window.contains(estimate) else PrecisionState.CRITERIA_NOT_MET
        state = _aggregate((inside, *(endpoint.state for endpoint in endpoint_checks)))
        reason = (
            None if state == PrecisionState.CONDITIONAL_PASS else "strict GP inverse endpoint criteria not established"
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
        tuple(check.scalar_check for check in endpoint_checks if check.scalar_check is not None),
        reason=reason,
        inverse_reference=reference,
        inverse_endpoint_checks=endpoint_checks,
    )


def _check_request(
    model: ClassifiedAdditionalPosterior,
    particles: ImportanceParticles,
    request: PrecisionRequest,
    reference: GPProbabilityReference,
    prepared: PreparedGPInverseReference | None,
    plan: PrecisionPlan,
    critical: float,
    primary: OutputCheck | None,
    *,
    is_primary: bool,
) -> OutputCheck:
    if prepared is not None:
        if request.meaning == _PREDICTIVE:
            return _check_inverse(model, particles, request, prepared, plan, critical, primary, is_primary=is_primary)
        if request.meaning in _DESIGN:
            return check_gp_design_inverse(
                model, particles, request, prepared, plan, critical, primary, is_primary=is_primary
            )
        if request.meaning == _PERIOD_LIMIT:
            return check_gp_period_inverse(
                model, particles, request, prepared, plan, critical, primary, is_primary=is_primary
            )
    identity = gp_probability_request(request)
    bounds = next(value.bounds for value in reference.values if value.request == identity)
    return _check(model, particles, request, bounds, plan, critical, primary, is_primary=is_primary)


def _unavailable(requests: tuple[PrecisionRequest, ...], state: PrecisionState, reason: str) -> tuple[OutputCheck, ...]:
    return tuple(OutputCheck(request, state, None, None, None, reason=reason) for request in requests)


def _attempts(
    model: ClassifiedAdditionalPosterior,
    provenance: RunProvenance,
    plan: PrecisionPlan,
    requests: tuple[PrecisionRequest, ...],
    reference: GPProbabilityReference,
    critical: float,
    prepared: PreparedGPInverseReference | None = None,
) -> tuple[Attempt, ...]:
    attempts: list[Attempt] = []
    for seed in plan.seeds:
        controls = replace(plan.primary, random_seed=seed)
        try:
            run = execute_additional_posterior(model, sampling=controls, settings_sha256=provenance.settings_sha256)
        except (ArithmeticError, ValueError) as exc:
            reason = str(exc)
            failed = _unavailable(requests, PrecisionState.EXECUTION_FAILED, reason)
            attempts.append(Attempt(seed, controls.draw_count, None, True, None, None, None, failed, reason))
            continue
        if run.particles.provenance != provenance:
            reason = "GP audit stream provenance differs from the installed primary"
            failed = _unavailable(requests, PrecisionState.EXECUTION_FAILED, reason)
            attempts.append(Attempt(seed, controls.draw_count, None, True, None, None, None, failed, reason))
            continue
        outputs = tuple(
            _check_request(
                model,
                run.particles,
                request,
                reference,
                prepared,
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


def audit_gp_probability_precision(
    *,
    model: ClassifiedAdditionalPosterior,
    provenance: RunProvenance,
    plan: PrecisionPlan,
    requests: tuple[PrecisionRequest, ...],
) -> PrecisionAudit:
    """Audit the actual supplied-prior GP sampler under a frozen stream schedule."""
    controls = plan.gp_probability_reference_controls
    if (
        controls is None
        or model.family != PosteriorFamily.GP
        or provenance.input_sha256 != model.source_sha256
        or provenance.evidence_status == EvidenceStatus.QUALIFIED_REFERENCE
    ):
        msg = "GP audit requires matching GP model, explicit reference controls and source provenance"
        raise ValueError(msg)
    reserved, critical = plan.preflight(requests)
    for request in requests:
        validate_gp_precision_request(
            request, predictive=plan.gp_predictive_inverse, posterior=plan.gp_posterior_inverse
        )
    if len({replace(request, absolute_tolerance=1.0) for request in requests}) != len(requests):
        msg = "GP precision output identities must be unique regardless of tolerance"
        raise ValueError(msg)
    identities = tuple(gp_probability_request(request) for request in requests if request.meaning in _PROBABILITIES)
    inverse_count = sum(request.meaning == _PREDICTIVE or request.meaning in _DESIGN for request in requests)
    period_count = sum(request.meaning == _PERIOD_LIMIT for request in requests)
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=model.prior.means,
        covariance=model.prior.covariance,
        source=f"supplied Gaussian prior proposal; gamma=1; {model.prior.source}",
    )
    reference: GPProbabilityReference | None = None
    prepared: PreparedGPInverseReference | None = None
    reason: str | None = None
    try:
        controls = replace(controls, maximum_log_ratio=min(controls.maximum_log_ratio, plan.maximum_log_ratio))
        if inverse_count or period_count:
            prepared = prepare_gp_inverse_reference(
                model, controls, identities, inverse_count=inverse_count, period_count=period_count
            )
            reference = prepared.reference
        else:
            reference = gp_probability_reference(model, controls, identities)
        reason = reference.ratio_reason
    except (CensoredReferenceError, ArithmeticError) as exc:
        reason = str(exc)
    if reference is None or reason is not None:
        reason = reason or "GP probability reference unavailable"
        outputs = _unavailable(requests, PrecisionState.INDETERMINATE, reason)
        attempts = tuple(
            Attempt(seed, plan.primary.draw_count, None, False, None, None, None, outputs, reason)
            for seed in plan.seeds
        )
    else:
        attempts = _attempts(model, provenance, plan, requests, reference, critical, prepared)
    return PrecisionAudit(
        model,
        proposal,
        provenance,
        plan,
        requests,
        None,
        reserved,
        critical,
        attempts,
        gp_probability_reference=reference,
    )
