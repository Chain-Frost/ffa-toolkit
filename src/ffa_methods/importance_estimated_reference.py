"""Bind two-dimensional deterministic reference evidence to the classified model."""

from dataclasses import dataclass
from math import isfinite

from ffa_methods.censored_reference import CensoredReferenceError, CensorEvent
from ffa_methods.contracts import ObservationKind
from ffa_methods.estimated_scale_reference import (
    EstimatedScaleControls,
    EstimatedScaleInputs,
    EstimatedScaleReference,
    EstimatedScaleRequest,
    estimated_scale_reference,
)
from ffa_methods.importance_ratio_envelope import RatioEnvelopeError, normalized_log_ratio_from_normalizer
from ffa_methods.importance_sampling import ExplicitNormalProposal
from ffa_methods.lognormal_posterior import ClassifiedLognormalPosterior


@dataclass(frozen=True, slots=True)
class BoundEstimatedScaleReference:
    """Keep the complete model/proposal and independently bounded normalizer identity."""

    model: ClassifiedLognormalPosterior
    proposal: ExplicitNormalProposal
    reference: EstimatedScaleReference
    log_ratio_upper: float | None
    ratio_reason: str | None

    @property
    def ratio_eligible(self) -> bool:
        return self.log_ratio_upper is not None and self.ratio_reason is None


def bound_estimated_scale_reference(
    *,
    model: ClassifiedLognormalPosterior,
    proposal: ExplicitNormalProposal,
    controls: EstimatedScaleControls,
    requests: tuple[EstimatedScaleRequest, ...],
    maximum_log_ratio: float,
) -> BoundEstimatedScaleReference:
    """Enclose the actual target; do not construct or replace its proposal."""
    if model.fixed_log_sd is not None:
        msg = "estimated-scale reference requires both free lognormal coordinates"
        raise CensoredReferenceError(msg)
    if model.coordinates != proposal.coordinates:
        msg = "reference proposal and model coordinates differ"
        raise CensoredReferenceError(msg)
    if not isfinite(maximum_log_ratio) or maximum_log_ratio <= 0:
        msg = "reference ratio ceiling must be finite and positive"
        raise CensoredReferenceError(msg)
    prior = model.prior
    inputs = EstimatedScaleInputs(
        prior_mean=(prior.means[0], prior.means[1]),
        prior_covariance=(
            (prior.covariance[0][0], prior.covariance[0][1]),
            (prior.covariance[1][0], prior.covariance[1][1]),
        ),
        reference_discharge=model.reference_discharge,
        exact_flows=tuple(
            row.value for row in model.series.annual if row.kind == ObservationKind.EXACT and row.value is not None
        ),
        censor_events=tuple(
            CensorEvent(lower=row.lower_bound, upper=row.upper_bound)
            for row in model.series.annual
            if row.kind
            in (ObservationKind.LEFT_CENSORED, ObservationKind.RIGHT_CENSORED, ObservationKind.INTERVAL_CENSORED)
        ),
    )
    reference = estimated_scale_reference(inputs, controls, requests)
    try:
        cap = normalized_log_ratio_from_normalizer(model, proposal, reference.normalizer.lower)
    except RatioEnvelopeError as exc:
        return BoundEstimatedScaleReference(model, proposal, reference, None, str(exc))
    reason = "normalized ratio ceiling exceeded" if cap > maximum_log_ratio else None
    return BoundEstimatedScaleReference(model, proposal, reference, cap, reason)
