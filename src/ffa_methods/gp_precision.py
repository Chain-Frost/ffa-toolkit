"""Fixed-budget precision for direct expected GP annual-maximum probabilities."""

from dataclasses import replace
from math import isfinite

from ffa_methods.additional_posterior import ClassifiedAdditionalPosterior, execute_additional_posterior
from ffa_methods.bayesian_outputs import ImportanceParticles
from ffa_methods.censored_reference import CensoredReferenceError, ReferenceBounds
from ffa_methods.contracts import EvidenceStatus, ResultMeaning, RunProvenance
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.gp_precision_reference import GPProbabilityReference, GPProbabilityRequest, gp_probability_reference
from ffa_methods.importance_precision import (
    Attempt,
    OutputCheck,
    PrecisionAudit,
    PrecisionPlan,
    PrecisionRequest,
    PrecisionState,
    PrecisionUnavailableError,
    SampleOutput,
    _bounded_replicate,  # pyright: ignore[reportPrivateUsage]
    _reference_containment,  # pyright: ignore[reportPrivateUsage]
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


def _unavailable(requests: tuple[PrecisionRequest, ...], state: PrecisionState, reason: str) -> tuple[OutputCheck, ...]:
    return tuple(OutputCheck(request, state, None, None, None, reason=reason) for request in requests)


def _attempts(
    model: ClassifiedAdditionalPosterior,
    provenance: RunProvenance,
    plan: PrecisionPlan,
    requests: tuple[PrecisionRequest, ...],
    reference: GPProbabilityReference,
    critical: float,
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
            _check(
                model,
                run.particles,
                request,
                value.bounds,
                plan,
                critical,
                attempts[0].outputs[index] if attempts else None,
                is_primary=not attempts,
            )
            for index, (request, value) in enumerate(zip(requests, reference.values, strict=True))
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
    identities = tuple(gp_probability_request(request) for request in requests)
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=model.prior.means,
        covariance=model.prior.covariance,
        source=f"supplied Gaussian prior proposal; gamma=1; {model.prior.source}",
    )
    reference: GPProbabilityReference | None = None
    reason: str | None = None
    try:
        reference = gp_probability_reference(
            model,
            replace(controls, maximum_log_ratio=min(controls.maximum_log_ratio, plan.maximum_log_ratio)),
            identities,
        )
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
        attempts = _attempts(model, provenance, plan, requests, reference, critical)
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
