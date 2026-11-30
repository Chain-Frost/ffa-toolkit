"""Bounded endpoint probabilities for fixed-scale censored lognormal inverses.

The deterministic grid is not an inverse solver: only the two endpoints of
the primary tolerance window are evaluated. No adaptive refinement is used.
"""

from dataclasses import dataclass
from decimal import Decimal, DecimalException
from math import inf, isfinite, nextafter

from ffa_methods.censored_reference import (
    CensoredReferenceError,
    FixedScaleReference,
    FixedScaleReferenceInputs,
    PreparedFixedScaleReference,
    ReferenceBounds,
    ReferenceControls,
    ReferenceKind,
    ReferenceRequest,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
    _point,  # pyright: ignore[reportPrivateUsage]
    fixed_scale_reference,
)
from ffa_methods.estimated_scale_transforms import normal_quantile_reference


@dataclass(frozen=True, slots=True)
class InverseReferenceReservation:
    cells: int
    cell_terms: int


def inverse_reference_reservation(
    controls: ReferenceControls,
    *,
    exact_count: int,
    censor_count: int,
    scalar_count: int,
    predictive_count: int,
    design_count: int,
    period_count: int = 0,
) -> InverseReferenceReservation:
    """Reserve the initial grid and every possible endpoint grid before drawing.

    A design output uses at most four indicator evaluations on each cell.
    Reserve 160 additional terms for the bounded Normal inversion and
    endpoint transforms. The grid evaluator may deduplicate requests, but
    that never reduces the predeclared reservation.
    """
    grids = 1 + predictive_count + design_count + period_count
    requests = scalar_count + 2 * predictive_count + 4 * (design_count + period_count)
    return InverseReferenceReservation(
        cells=controls.cells * grids,
        cell_terms=(
            controls.cells * (grids * (1 + censor_count) + requests)
            + grids * (exact_count + 2 * censor_count + 8)
            + 3 * requests
            + 160 * design_count
            + 386 * period_count
        ),
    )


@dataclass(frozen=True, slots=True)
class InverseEndpoint:
    discharge: float
    location_threshold: ReferenceBounds | None
    probability: ReferenceBounds | None
    reason: str | None = None


@dataclass(frozen=True, slots=True)
class FixedScaleInverseReference:
    survival: bool
    design_non_exceedance: float | None
    endpoints: tuple[InverseEndpoint, InverseEndpoint]
    evidence: FixedScaleReference


def _threshold(
    arithmetic: _Arithmetic, inputs: FixedScaleReferenceInputs, discharge: float, offset: ReferenceBounds
) -> ReferenceBounds:
    return arithmetic.sub(
        arithmetic.sub(arithmetic.ln(_point(discharge)), arithmetic.ln(_point(inputs.reference_discharge))),
        offset,
    )


def _indicator_requests(threshold: ReferenceBounds, *, survival: bool) -> tuple[ReferenceRequest, ReferenceRequest]:
    lower = nextafter(float(threshold.lower), -inf)
    upper = nextafter(float(threshold.upper), inf)
    if not isfinite(lower) or not isfinite(upper):
        msg = "posterior design threshold cannot be enclosed in binary64"
        raise CensoredReferenceError(msg)
    kind = ReferenceKind.MU_SF if survival else ReferenceKind.MU_CDF
    # SF decreases with threshold, CDF increases with threshold. The first
    # request supplies the lower probability bound; the second supplies upper.
    return (
        ReferenceRequest(kind=kind, argument=upper if survival else lower),
        ReferenceRequest(kind=kind, argument=lower if survival else upper),
    )


def _endpoint(
    discharge: float,
    threshold: ReferenceBounds | None,
    requests: tuple[ReferenceRequest, ...],
    evidence: FixedScaleReference,
) -> InverseEndpoint:
    values = {value.request: value for value in evidence.values}
    low, high = values[requests[0]], values[requests[-1]]
    if low.bounds is None or high.bounds is None:
        return InverseEndpoint(discharge, threshold, None, low.reason or high.reason or "endpoint unresolved")
    return InverseEndpoint(discharge, threshold, ReferenceBounds(low.bounds.lower, high.bounds.upper))


def fixed_scale_inverse_reference(
    inputs: FixedScaleReferenceInputs,
    controls: ReferenceControls,
    *,
    lower: float,
    upper: float,
    survival: bool,
    design_non_exceedance: float | None,
    partition: PreparedFixedScaleReference | None = None,
) -> FixedScaleInverseReference:
    """Enclose predictive or posterior-design probabilities at positive L<U.

    For a posterior design quantile at p, Q_p=R exp(mu+sigma Phi^-1(p)).
    Compare mu against an outward enclosure of log(q/R)-sigma Phi^-1(p).
    """
    if partition is not None and (partition.inputs != inputs or partition.controls != controls):
        msg = "reused reference partition does not identify the same inputs and controls"
        raise CensoredReferenceError(msg)
    if not inputs.censor_events:
        msg = "inverse reference requires at least one censor event"
        raise CensoredReferenceError(msg)
    if not isfinite(lower) or not isfinite(upper) or not 0 < lower < upper:
        msg = "inverse reference requires finite positive ordered endpoints"
        raise CensoredReferenceError(msg)
    low_threshold: ReferenceBounds | None = None
    high_threshold: ReferenceBounds | None = None
    low_requests: tuple[ReferenceRequest, ...]
    high_requests: tuple[ReferenceRequest, ...]
    if design_non_exceedance is None:
        kind = ReferenceKind.EXPECTED_AEP if survival else ReferenceKind.EXPECTED_F
        low_requests = (ReferenceRequest(kind=kind, argument=lower),)
        high_requests = (ReferenceRequest(kind=kind, argument=upper),)
    else:
        try:
            arithmetic = _Arithmetic()
            offset = arithmetic.mul(
                arithmetic.exp(_point(inputs.fixed_log_sd)), normal_quantile_reference(design_non_exceedance)
            )
            low_threshold = _threshold(arithmetic, inputs, lower, offset)
            high_threshold = _threshold(arithmetic, inputs, upper, offset)
        except DecimalException as exc:
            msg = "posterior design threshold enclosure unresolved"
            raise CensoredReferenceError(msg) from exc
        low_requests = _indicator_requests(low_threshold, survival=survival)
        high_requests = _indicator_requests(high_threshold, survival=survival)
    requests = tuple(dict.fromkeys((*low_requests, *high_requests)))
    evidence = fixed_scale_reference(inputs, controls, requests) if partition is None else partition.evaluate(requests)
    return FixedScaleInverseReference(
        survival,
        design_non_exceedance,
        (
            _endpoint(lower, low_threshold, low_requests, evidence),
            _endpoint(upper, high_threshold, high_requests, evidence),
        ),
        evidence,
    )


def posterior_design_indicators(
    locations: tuple[float, ...], threshold: ReferenceBounds, *, survival: bool
) -> tuple[float, ...]:
    """Resolve the real-model indicator without rounding the threshold to a point.

    A draw inside an uncertain threshold enclosure is indeterminate, not
    arbitrarily assigned to either tail. Genuine indicator zeros are allowed.
    """
    values: list[float] = []
    for location in locations:
        if not isfinite(location):
            msg = "posterior location is not finite"
            raise CensoredReferenceError(msg)
        exact = Decimal.from_float(location)  # noqa: FURB164
        if exact <= threshold.lower:
            values.append(0.0 if survival else 1.0)
        elif exact > threshold.upper:
            values.append(1.0 if survival else 0.0)
        else:
            msg = "posterior draw comparison with design threshold is unresolved"
            raise CensoredReferenceError(msg)
    return tuple(values)
