"""Bounded return-period inverse endpoint evidence for admitted lognormal targets."""

from dataclasses import dataclass
from decimal import DecimalException
from math import isfinite

from ffa_methods.censored_inverse_reference import (
    _indicator_requests,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.censored_reference import (
    CensoredReferenceError,
    FixedScaleReference,
    FixedScaleReferenceInputs,
    PreparedFixedScaleReference,
    ReferenceBounds,
    ReferenceControls,
    ReferenceRequest,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
    _point,  # pyright: ignore[reportPrivateUsage]
    fixed_scale_reference,
)
from ffa_methods.estimated_scale_reference import (
    EstimatedScaleControls,
    EstimatedScaleInputs,
    EstimatedScaleReference,
    estimated_scale_reference,
)
from ffa_methods.return_period_indicators import (
    ReturnPeriodIndicator,
    ReturnPeriodProbabilityRequest,
    return_period_indicator,
)


@dataclass(frozen=True, slots=True)
class ReturnPeriodEndpoint:
    return_period: float
    indicator: ReturnPeriodIndicator
    probability: ReferenceBounds | None
    reason: str | None


@dataclass(frozen=True, slots=True)
class ReturnPeriodInverseReference:
    """Endpoints in years, conditional on the fixed physical discharge."""

    discharge: float
    survival: bool
    endpoints: tuple[ReturnPeriodEndpoint, ReturnPeriodEndpoint]
    evidence: FixedScaleReference | EstimatedScaleReference


def _requests(
    discharge: float, lower: float, upper: float, *, survival: bool
) -> tuple[ReturnPeriodProbabilityRequest, ReturnPeriodProbabilityRequest]:
    if not isfinite(lower) or not isfinite(upper) or not 1 < lower < upper:
        msg = "return period inverse reference requires finite ordered endpoints strictly greater than one"
        raise CensoredReferenceError(msg)
    return (
        ReturnPeriodProbabilityRequest(discharge=discharge, return_period=lower, survival=survival),
        ReturnPeriodProbabilityRequest(discharge=discharge, return_period=upper, survival=survival),
    )


def _fixed_requests(
    indicator: ReturnPeriodIndicator, inputs: FixedScaleReferenceInputs
) -> tuple[ReferenceRequest, ReferenceRequest]:
    a = _Arithmetic()
    try:
        sigma = a.exp(_point(inputs.fixed_log_sd))
        threshold = indicator.threshold(a, sigma)
    except DecimalException as exc:
        msg = "fixed-scale return period threshold enclosure unresolved"
        raise CensoredReferenceError(msg) from exc
    # Under the continuous conditional Gaussian location law, equality
    # at the threshold has zero population mass. CDF(T) uses location SF;
    # SF(T) uses location CDF. Sampled equality is handled separately.
    return _indicator_requests(threshold, survival=not indicator.request.survival)


def _fixed_endpoint(
    indicator: ReturnPeriodIndicator, requests: tuple[ReferenceRequest, ReferenceRequest], evidence: FixedScaleReference
) -> ReturnPeriodEndpoint:
    values = {value.request: value for value in evidence.values}
    low, high = values[requests[0]], values[requests[1]]
    if low.bounds is None or high.bounds is None:
        return ReturnPeriodEndpoint(
            indicator.request.return_period, indicator, None, low.reason or high.reason or "endpoint unresolved"
        )
    return ReturnPeriodEndpoint(
        indicator.request.return_period, indicator, ReferenceBounds(low.bounds.lower, high.bounds.upper), None
    )


def fixed_scale_return_period_reference(
    inputs: FixedScaleReferenceInputs,
    controls: ReferenceControls,
    *,
    discharge: float,
    lower: float,
    upper: float,
    survival: bool,
    partition: PreparedFixedScaleReference | None = None,
) -> ReturnPeriodInverseReference:
    """Retain the same fixed-scale partition and both directed period endpoints."""
    if not inputs.censor_events:
        msg = "fixed-scale censored return period reference requires at least one censor event"
        raise CensoredReferenceError(msg)
    if partition is not None and (partition.inputs != inputs or partition.controls != controls):
        msg = "reused reference partition does not identify the same inputs and controls"
        raise CensoredReferenceError(msg)
    low_request, high_request = _requests(discharge, lower, upper, survival=survival)
    low = return_period_indicator(inputs.reference_discharge, low_request)
    high = return_period_indicator(inputs.reference_discharge, high_request)
    low_requests, high_requests = _fixed_requests(low, inputs), _fixed_requests(high, inputs)
    requests = tuple(dict.fromkeys((*low_requests, *high_requests)))
    evidence = fixed_scale_reference(inputs, controls, requests) if partition is None else partition.evaluate(requests)
    return ReturnPeriodInverseReference(
        discharge,
        survival,
        (_fixed_endpoint(low, low_requests, evidence), _fixed_endpoint(high, high_requests, evidence)),
        evidence,
    )


def estimated_scale_return_period_reference(
    inputs: EstimatedScaleInputs,
    controls: EstimatedScaleControls,
    *,
    discharge: float,
    lower: float,
    upper: float,
    survival: bool,
) -> ReturnPeriodInverseReference:
    """Use the full two-dimensional reference and direct complementary indicators."""
    requests = _requests(discharge, lower, upper, survival=survival)
    evidence = estimated_scale_reference(inputs, controls, requests)
    first, second = evidence.values
    low = return_period_indicator(inputs.reference_discharge, requests[0])
    high = return_period_indicator(inputs.reference_discharge, requests[1])
    return ReturnPeriodInverseReference(
        discharge,
        survival,
        (
            ReturnPeriodEndpoint(lower, low, first.bounds, first.reason),
            ReturnPeriodEndpoint(upper, high, second.bounds, second.reason),
        ),
        evidence,
    )
