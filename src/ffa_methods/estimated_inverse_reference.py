"""Independent bounded endpoint evidence for the estimated-scale predictive inverse."""

from dataclasses import dataclass
from math import isfinite

from ffa_methods.censored_inverse_reference import InverseEndpoint
from ffa_methods.censored_reference import CensoredReferenceError
from ffa_methods.estimated_scale_reference import (
    EstimatedScaleControls,
    EstimatedScaleInputs,
    EstimatedScaleKind,
    EstimatedScaleReference,
    EstimatedScaleRequest,
    estimated_scale_reference,
)


@dataclass(frozen=True, slots=True)
class EstimatedScalePredictiveReference:
    """The entire ordered pair of probabilities and its normalized reference."""

    survival: bool
    endpoints: tuple[InverseEndpoint, InverseEndpoint]
    evidence: EstimatedScaleReference


def estimated_scale_predictive_reference(
    inputs: EstimatedScaleInputs,
    controls: EstimatedScaleControls,
    *,
    lower: float,
    upper: float,
    survival: bool,
) -> EstimatedScalePredictiveReference:
    """Evaluate exactly the two primary endpoints, not an adaptive inverse solver."""
    if not isfinite(lower) or not isfinite(upper) or not 0 < lower < upper:
        msg = "estimated-scale inverse reference requires finite positive ordered endpoints"
        raise CensoredReferenceError(msg)
    kind = EstimatedScaleKind.EXPECTED_AEP if survival else EstimatedScaleKind.EXPECTED_F
    requests = (EstimatedScaleRequest(kind=kind, argument=lower), EstimatedScaleRequest(kind=kind, argument=upper))
    evidence = estimated_scale_reference(inputs, controls, requests)
    first, second = evidence.values
    return EstimatedScalePredictiveReference(
        survival,
        (
            InverseEndpoint(lower, None, first.bounds, first.reason),
            InverseEndpoint(upper, None, second.bounds, second.reason),
        ),
        evidence,
    )
