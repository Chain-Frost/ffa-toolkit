"""Independent bounded endpoint evidence for the estimated-scale predictive inverse."""

from dataclasses import dataclass
from math import isfinite

from ffa_methods.censored_inverse_reference import InverseEndpoint
from ffa_methods.censored_reference import CensoredReferenceError, ReferenceBounds
from ffa_methods.estimated_scale_design import EstimatedDesignIndicator, estimated_design_indicator
from ffa_methods.estimated_scale_reference import (
    EstimatedScaleControls,
    EstimatedScaleInputs,
    EstimatedScaleKind,
    EstimatedScaleReference,
    EstimatedScaleRequest,
    estimated_scale_reference,
)
from ffa_methods.estimated_scale_transforms import normal_quantile_reference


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


@dataclass(frozen=True, slots=True)
class EstimatedScaleDesignEndpoint:
    discharge: float
    indicator: EstimatedDesignIndicator
    probability: ReferenceBounds | None
    reason: str | None


@dataclass(frozen=True, slots=True)
class EstimatedScaleDesignReference:
    survival: bool
    design_non_exceedance: float
    endpoints: tuple[EstimatedScaleDesignEndpoint, EstimatedScaleDesignEndpoint]
    evidence: EstimatedScaleReference


def estimated_scale_design_reference(
    inputs: EstimatedScaleInputs,
    controls: EstimatedScaleControls,
    *,
    lower: float,
    upper: float,
    survival: bool,
    design_non_exceedance: float,
) -> EstimatedScaleDesignReference:
    """Enclose posterior design probabilities at a fixed primary-window pair."""
    if not isfinite(lower) or not isfinite(upper) or not 0 < lower < upper:
        msg = "estimated-scale design reference requires finite positive ordered endpoints"
        raise CensoredReferenceError(msg)
    kind = EstimatedScaleKind.DESIGN_SF if survival else EstimatedScaleKind.DESIGN_CDF
    requests = (
        EstimatedScaleRequest(kind=kind, argument=lower, non_exceedance=design_non_exceedance),
        EstimatedScaleRequest(kind=kind, argument=upper, non_exceedance=design_non_exceedance),
    )
    evidence = estimated_scale_reference(inputs, controls, requests)
    score = normal_quantile_reference(design_non_exceedance)
    first, second = evidence.values
    low = estimated_design_indicator(inputs.reference_discharge, lower, score, survival=survival)
    high = estimated_design_indicator(inputs.reference_discharge, upper, score, survival=survival)
    return EstimatedScaleDesignReference(
        survival,
        design_non_exceedance,
        (
            EstimatedScaleDesignEndpoint(lower, low, first.bounds, first.reason),
            EstimatedScaleDesignEndpoint(upper, high, second.bounds, second.reason),
        ),
        evidence,
    )
