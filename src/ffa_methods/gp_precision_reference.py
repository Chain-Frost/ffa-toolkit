"""Independent bounded probability references for fixed-location/shape GP annual maxima.

The real-valued model is evaluated on the exact stored binary64 inputs.
No production GP probability or density routine is used.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from decimal import Decimal, DecimalException
from fractions import Fraction
from math import isfinite
from typing import Literal

from ffa_methods.additional_posterior import ClassifiedAdditionalPosterior
from ffa_methods.censored_reference import (
    _ONE,  # pyright: ignore[reportPrivateUsage]
    _ZERO,  # pyright: ignore[reportPrivateUsage]
    CensoredReferenceError,
    ReferenceBounds,
    ReferenceControls,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
    _point,  # pyright: ignore[reportPrivateUsage]
    _probability,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.contracts import ObservationKind
from ffa_methods.family_posterior import PosteriorFamily


@dataclass(frozen=True, slots=True, kw_only=True)
class GPProbabilityRequest:
    discharge: float
    survival: bool

    def __post_init__(self) -> None:
        if not isfinite(self.discharge) or self.discharge <= 0 or type(self.survival) is not bool:
            msg = "GP probability reference requires a finite positive discharge and explicit tail"
            raise CensoredReferenceError(msg)


@dataclass(frozen=True, slots=True)
class GPProbabilityValue:
    request: GPProbabilityRequest
    bounds: ReferenceBounds


@dataclass(frozen=True, slots=True)
class GPProbabilityReference:
    controls: ReferenceControls
    normalizer: ReferenceBounds
    omitted_mass: ReferenceBounds
    log_ratio_upper: Decimal | None
    ratio_reason: str | None
    reserved_cell_terms: int
    values: tuple[GPProbabilityValue, ...]

    @property
    def ratio_eligible(self) -> bool:
        return self.log_ratio_upper is not None and self.ratio_reason is None


@dataclass(frozen=True, slots=True)
class GPInverseEndpoint:
    discharge: float
    probability: ReferenceBounds


@dataclass(frozen=True, slots=True)
class GPInverseReference:
    survival: bool
    endpoints: tuple[GPInverseEndpoint, GPInverseEndpoint]


@dataclass(frozen=True, slots=True)
class GPIndicator:
    """Directed event in the exact stored log-scale coordinate."""

    threshold: ReferenceBounds | None
    relation: Literal["le", "lt", "ge", "gt"]
    constant: bool | None = None

    def bounds(self, eta: ReferenceBounds) -> ReferenceBounds:
        if self.constant is not None:
            return _point(int(self.constant))
        threshold = self.threshold
        if threshold is None:
            msg = "GP indicator threshold is unavailable"
            raise CensoredReferenceError(msg)
        if self.relation == "le":
            yes, no = eta.upper <= threshold.lower, eta.lower > threshold.upper
        elif self.relation == "lt":
            yes, no = eta.upper < threshold.lower, eta.lower >= threshold.upper
        elif self.relation == "ge":
            yes, no = eta.lower >= threshold.upper, eta.upper < threshold.lower
        else:
            yes, no = eta.lower > threshold.upper, eta.upper <= threshold.lower
        if yes:
            return _ONE
        if no:
            return _ZERO
        return ReferenceBounds(Decimal(0), Decimal(1))


@dataclass(frozen=True, slots=True)
class GPIndicatorValue:
    indicator: GPIndicator
    probability: ReferenceBounds


@dataclass(frozen=True, slots=True)
class GPIndicatorEndpoint:
    value: float
    indicator: GPIndicator
    probability: ReferenceBounds


@dataclass(frozen=True, slots=True)
class GPDesignInverseReference:
    survival: bool
    design_non_exceedance: float
    endpoints: tuple[GPIndicatorEndpoint, GPIndicatorEndpoint]


@dataclass(frozen=True, slots=True)
class GPPeriodInverseReference:
    discharge: float
    survival: bool
    infinity_mass: GPIndicatorValue
    classification: Literal["finite", "positive_infinity", "indeterminate", "constant_one"]
    endpoints: tuple[GPIndicatorEndpoint, ...] = ()


def _coefficient(a: _Arithmetic, intensity: ReferenceBounds, shape: ReferenceBounds) -> ReferenceBounds:
    if shape.lower == 0:
        return intensity
    result = a.div(a.sub(a.exp(a.mul(shape, intensity)), _ONE), shape)
    if result.lower <= 0:
        msg = "GP inverse coefficient enclosure is not strictly positive"
        raise CensoredReferenceError(msg)
    return result


def _threshold(a: _Arithmetic, gp: _GP, discharge: float, intensity: ReferenceBounds) -> ReferenceBounds:
    distance = a.sub(_point(discharge), _point(gp.location))
    if distance.lower <= 0:
        msg = "GP indicator requires discharge strictly above the fixed location"
        raise CensoredReferenceError(msg)
    return a.ln(a.div(distance, _coefficient(a, intensity, gp.shape)))


def _design_indicator(gp: _GP, discharge: float, probability: float, *, survival: bool) -> GPIndicator:
    a = _Arithmetic()
    intensity = a.sub(_ZERO, a.ln(a.sub(_ONE, _point(probability))))
    return GPIndicator(_threshold(a, gp, discharge, intensity), "gt" if survival else "le")


def _period_indicator(gp: _GP, discharge: float, period: float, *, survival: bool) -> GPIndicator:
    a = _Arithmetic()
    if not isfinite(period) or period <= 1:
        msg = "GP finite return-period inverse endpoint must exceed one year"
        raise CensoredReferenceError(msg)
    return GPIndicator(_threshold(a, gp, discharge, a.ln(_point(period))), "lt" if survival else "ge")


def _infinity_indicator(model: ClassifiedAdditionalPosterior, gp: _GP, discharge: float) -> GPIndicator:
    if gp.shape.lower >= 0 or discharge <= gp.location:
        return GPIndicator(None, "le", False)
    # On posterior support an exact or right/interval-censored lower bound
    # must be strictly interior. If one such flow is >= q, the atom is
    # structurally absent. Missing, excluded and left-censored rows impose
    # no lower bound on the upper endpoint.
    for row in model.series.annual:
        bound = (
            row.value
            if row.kind == ObservationKind.EXACT
            else row.lower_bound
            if row.kind in (ObservationKind.RIGHT_CENSORED, ObservationKind.INTERVAL_CENSORED)
            else None
        )
        if bound is not None and bound >= discharge:
            return GPIndicator(None, "le", False)
    a = _Arithmetic()
    distance = a.sub(_point(discharge), _point(gp.location))
    threshold = a.ln(a.mul(a.sub(_ZERO, gp.shape), distance))
    return GPIndicator(threshold, "le")


def classify_gp_period(
    mass: ReferenceBounds, level: float
) -> Literal["finite", "positive_infinity", "indeterminate"]:
    """Compare with the exact complement of the encoded posterior level."""
    target = 1 - Fraction(level)
    if Fraction(mass.lower) > target:
        return "positive_infinity"
    if Fraction(mass.upper) < target:
        return "finite"
    return "indeterminate"


def _power(a: _Arithmetic, base: ReferenceBounds, exponent: ReferenceBounds) -> ReferenceBounds:
    """Positive exponent, including a zero lower endpoint."""
    if exponent.lower <= 0 or base.lower < 0:
        msg = "GP reference power domain is not resolved"
        raise CensoredReferenceError(msg)
    if base.upper == 0:
        return _ZERO
    upper = a.exp(a.mul(a.ln(_point(base.upper)), exponent)).upper
    lower = Decimal(0) if base.lower == 0 else a.exp(a.mul(a.ln(_point(base.lower)), exponent)).lower
    return ReferenceBounds(lower, upper)


def _survival(a: _Arithmetic, z: ReferenceBounds, shape: ReferenceBounds) -> ReferenceBounds:
    if shape.lower == 0:
        return _probability(a.exp(a.sub(_ZERO, z)))
    base = a.add(_ONE, a.mul(shape, z))
    exponent = a.div(_point(-1), shape)
    if shape.upper < 0:
        if base.upper <= 0:
            return _ZERO
        # A moving upper endpoint cuts the cell: include exterior zero
        # and the largest admissible interior survival, never extrapolate.
        positive = ReferenceBounds(max(Decimal(0), base.lower), base.upper)
        return _probability(_power(a, positive, exponent))
    return _probability(a.exp(a.mul(a.ln(base), exponent)))


@dataclass(frozen=True, slots=True)
class _GP:
    location: float
    shape: ReferenceBounds

    def sf(self, a: _Arithmetic, q: float, scale: ReferenceBounds) -> ReferenceBounds:
        if q <= self.location:
            return _ONE
        z = a.div(a.sub(_point(q), _point(self.location)), scale)
        return _survival(a, z, self.shape)

    def exact(self, a: _Arithmetic, q: float, scale: ReferenceBounds) -> ReferenceBounds:
        # d*f(q|eta) = z*S**(1+xi) <= 1 globally for d=q-location>0.
        z = a.div(a.sub(_point(q), _point(self.location)), scale)
        survival = _survival(a, z, self.shape)
        return _probability(a.mul(z, _power(a, survival, a.add(_ONE, self.shape))))

    def event(
        self, a: _Arithmetic, lower: float | None, upper: float | None, scale: ReferenceBounds
    ) -> ReferenceBounds:
        left = _ONE if lower is None else self.sf(a, lower, scale)
        right = _ZERO if upper is None else self.sf(a, upper, scale)
        return _probability(a.sub(left, right))

    def probability(self, a: _Arithmetic, request: GPProbabilityRequest, scale: ReferenceBounds) -> ReferenceBounds:
        sf = self.sf(a, request.discharge, scale)
        return sf if request.survival else _probability(a.sub(_ONE, sf))


def _likelihood(
    a: _Arithmetic, gp: _GP, model: ClassifiedAdditionalPosterior, scale: ReferenceBounds
) -> ReferenceBounds:
    value = _ONE
    for row in model.series.annual:
        if row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
            continue
        if row.kind == ObservationKind.EXACT and row.value is not None:
            factor = gp.exact(a, row.value, scale)
        else:
            factor = gp.event(a, row.lower_bound, row.upper_bound, scale)
        value = _probability(a.mul(value, factor))
    return value


def gp_probability_reference(
    model: ClassifiedAdditionalPosterior,
    controls: ReferenceControls,
    requests: tuple[GPProbabilityRequest, ...],
) -> GPProbabilityReference:
    """Enclose normalized expectations and the dimensionless likelihood normalizer.

    The partition integrates the supplied prior in standard Normal coordinates.
    A cell uses the range of its integrand and a directed rectangle enclosure
    of its Normal mass. The omitted region contributes [0, omitted_mass.upper]
    to every bounded numerator and the normalizer. No sampled normalizer enters.
    """
    location, shape = model.fixed_location, model.fixed_shape
    if model.family != PosteriorFamily.GP or location is None or shape is None:
        msg = "GP reference requires the fixed-location/fixed-shape annual-maximum model"
        raise CensoredReferenceError(msg)
    if not requests or len(set(requests)) != len(requests):
        msg = "GP probability reference requires unique nonempty requests"
        raise CensoredReferenceError(msg)
    # Reserve model and output integrand terms before any partition work.
    terms = _reserve(model, controls, len(requests))
    try:
        return _integrate(model, _GP(location, _point(shape)), controls, requests, terms)
    except DecimalException as exc:
        msg = "GP reference arithmetic could not resolve the declared model"
        raise CensoredReferenceError(msg) from exc


def gp_reference_cell_terms(controls: ReferenceControls, row_count: int, output_terms: int) -> int:
    return controls.cells * (1 + 2 * row_count + output_terms)


def _reserve(model: ClassifiedAdditionalPosterior, controls: ReferenceControls, output_terms: int) -> int:
    terms = gp_reference_cell_terms(controls, len(model.series.annual), output_terms)
    if terms > controls.maximum_cell_terms:
        msg = "GP probability reference exceeds declared cell-term budget"
        raise CensoredReferenceError(msg)
    return terms


@dataclass(frozen=True, slots=True)
class _Cell:
    scale: ReferenceBounds
    weighted: ReferenceBounds
    eta: ReferenceBounds


def _cells(
    a: _Arithmetic, model: ClassifiedAdditionalPosterior, gp: _GP, controls: ReferenceControls
) -> Iterator[_Cell]:
    mean = _point(model.prior.means[0])
    sd = a.sqrt(_point(model.prior.covariance[0][0]))
    width = a.div(_ONE, _point(controls.panels_per_unit))
    half = controls.cells // 2
    for i in range(-half, half):
        z = a.mul(ReferenceBounds(Decimal(i), Decimal(i + 1)), width)
        mass = a.mul(a.phi(z), width)
        eta = a.add(mean, a.mul(sd, z))
        scale = a.exp(eta)
        weighted = a.mul(mass, _likelihood(a, gp, model, scale))
        yield _Cell(scale, weighted, eta)


def _accumulate(
    a: _Arithmetic, gp: _GP, cell: _Cell, requests: tuple[GPProbabilityRequest, ...], numerators: list[ReferenceBounds]
) -> None:
    for j, request in enumerate(requests):
        numerators[j] = a.add(numerators[j], a.mul(cell.weighted, gp.probability(a, request, cell.scale)))


def _integrate(
    model: ClassifiedAdditionalPosterior,
    gp: _GP,
    controls: ReferenceControls,
    requests: tuple[GPProbabilityRequest, ...],
    terms: int,
) -> GPProbabilityReference:
    a = _Arithmetic()
    normalizer = _ZERO
    numerators = [_ZERO for _ in requests]
    for cell in _cells(a, model, gp, controls):
        normalizer = a.add(normalizer, cell.weighted)
        _accumulate(a, gp, cell, requests, numerators)
    return _finish(a, gp, controls, normalizer, requests, numerators, terms)


def _finish(
    a: _Arithmetic,
    gp: _GP,
    controls: ReferenceControls,
    normalizer: ReferenceBounds,
    requests: tuple[GPProbabilityRequest, ...],
    numerators: list[ReferenceBounds],
    terms: int,
) -> GPProbabilityReference:
    tail = _probability(a.mul(_point(2), a.sf(_point(controls.extent))))
    omitted = ReferenceBounds(Decimal(0), tail.upper)
    normalizer = _probability(a.add(normalizer, omitted))
    if normalizer.lower <= 0:
        msg = "GP reference has no resolved positive normalizer lower bound"
        raise CensoredReferenceError(msg)
    log_ratio = a.sub(_ZERO, a.ln(_point(normalizer.lower))).upper
    values = tuple(
        GPProbabilityValue(
            request,
            _point(int(request.survival))
            if request.discharge <= gp.location
            else _probability(a.div(a.add(numerator, omitted), normalizer)),
        )
        for request, numerator in zip(requests, numerators, strict=True)
    )
    reason = None if log_ratio <= _point(controls.maximum_log_ratio).lower else "GP ratio ceiling exceeded"
    return GPProbabilityReference(controls, normalizer, tail, log_ratio, reason, terms, _tighten_pairs(a, values))


@dataclass(frozen=True, slots=True)
class PreparedGPInverseReference:
    """Immutable, invocation-local partition; only its evidence enters reports."""

    reference: GPProbabilityReference
    _gp: _GP
    _partition: tuple[_Cell, ...]

    def endpoints(self, lower: float, upper: float, *, survival: bool) -> GPInverseReference:
        if not self._gp.location < lower < upper:
            msg = "predictive inverse window must lie strictly above the fixed GP lower endpoint"
            raise CensoredReferenceError(msg)
        requests = (
            GPProbabilityRequest(discharge=lower, survival=survival),
            GPProbabilityRequest(discharge=upper, survival=survival),
        )
        try:
            a = _Arithmetic()
            numerators = [_ZERO for _ in requests]
            for cell in self._partition:
                _accumulate(a, self._gp, cell, requests, numerators)
            omitted = ReferenceBounds(Decimal(0), self.reference.omitted_mass.upper)
            endpoints = tuple(
                GPInverseEndpoint(
                    request.discharge,
                    _probability(a.div(a.add(numerator, omitted), self.reference.normalizer)),
                )
                for request, numerator in zip(requests, numerators, strict=True)
            )
        except DecimalException as exc:
            msg = "GP inverse endpoint arithmetic could not resolve the declared model"
            raise CensoredReferenceError(msg) from exc
        return GPInverseReference(survival, (endpoints[0], endpoints[1]))

    def indicator_value(self, indicator: GPIndicator) -> GPIndicatorValue:
        if indicator.constant is not None:
            return GPIndicatorValue(indicator, _point(int(indicator.constant)))
        try:
            a = _Arithmetic()
            numerator = _ZERO
            for cell in self._partition:
                numerator = a.add(numerator, a.mul(cell.weighted, indicator.bounds(cell.eta)))
            omitted = ReferenceBounds(Decimal(0), self.reference.omitted_mass.upper)
            value = _probability(a.div(a.add(numerator, omitted), self.reference.normalizer))
        except DecimalException as exc:
            msg = "GP indicator reference arithmetic could not resolve the declared model"
            raise CensoredReferenceError(msg) from exc
        return GPIndicatorValue(indicator, value)

    def design_endpoints(
        self, lower: float, upper: float, probability: float, *, survival: bool
    ) -> GPDesignInverseReference:
        if not self._gp.location < lower < upper or not isfinite(upper):
            msg = "GP design inverse window must lie strictly above the fixed location"
            raise CensoredReferenceError(msg)
        try:
            left = self.indicator_value(_design_indicator(self._gp, lower, probability, survival=survival))
            right = self.indicator_value(_design_indicator(self._gp, upper, probability, survival=survival))
        except DecimalException as exc:
            msg = "GP design indicator threshold is unresolved"
            raise CensoredReferenceError(msg) from exc
        return GPDesignInverseReference(
            survival,
            probability,
            (
                GPIndicatorEndpoint(lower, left.indicator, left.probability),
                GPIndicatorEndpoint(upper, right.indicator, right.probability),
            ),
        )

    def period_mass(
        self, model: ClassifiedAdditionalPosterior, discharge: float, level: float
    ) -> GPPeriodInverseReference:
        try:
            mass = self.indicator_value(_infinity_indicator(model, self._gp, discharge))
        except DecimalException as exc:
            msg = "GP infinity-mass threshold is unresolved"
            raise CensoredReferenceError(msg) from exc
        classification = (
            "constant_one" if discharge <= self._gp.location else classify_gp_period(mass.probability, level)
        )
        return GPPeriodInverseReference(discharge, level > 0.5, mass, classification)

    def period_endpoints(
        self, reference: GPPeriodInverseReference, lower: float, upper: float
    ) -> tuple[GPIndicatorEndpoint, GPIndicatorEndpoint]:
        if reference.classification != "finite" or not 1 < lower < upper or not isfinite(upper):
            msg = "GP finite return-period inverse window must lie strictly above one year"
            raise CensoredReferenceError(msg)
        try:
            left = self.indicator_value(
                _period_indicator(self._gp, reference.discharge, lower, survival=reference.survival)
            )
            right = self.indicator_value(
                _period_indicator(self._gp, reference.discharge, upper, survival=reference.survival)
            )
        except DecimalException as exc:
            msg = "GP return-period indicator threshold is unresolved"
            raise CensoredReferenceError(msg) from exc
        return (
            GPIndicatorEndpoint(lower, left.indicator, left.probability),
            GPIndicatorEndpoint(upper, right.indicator, right.probability),
        )


def prepare_gp_inverse_reference(
    model: ClassifiedAdditionalPosterior,
    controls: ReferenceControls,
    requests: tuple[GPProbabilityRequest, ...],
    *,
    inverse_count: int,
    period_count: int = 0,
) -> PreparedGPInverseReference:
    """Reserve all endpoint work before the first sampler attempt.

    Only the fixed primary invokes each reserved pair, once per inverse.
    The independent audit streams reuse those complete reference intervals.
    """
    location, shape = model.fixed_location, model.fixed_shape
    if model.family != PosteriorFamily.GP or location is None or shape is None:
        msg = "GP reference requires the fixed-location/fixed-shape annual-maximum model"
        raise CensoredReferenceError(msg)
    if (
        type(inverse_count) is not int
        or type(period_count) is not int
        or min(inverse_count, period_count) < 0
        or inverse_count + period_count < 1
        or len(set(requests)) != len(requests)
    ):
        msg = "GP inverse reference requires reserved inverse pairs and unique scalar requests"
        raise CensoredReferenceError(msg)
    terms = _reserve(model, controls, len(requests) + 2 * inverse_count + 3 * period_count)
    gp = _GP(location, _point(shape))
    try:
        a = _Arithmetic()
        partition = tuple(_cells(a, model, gp, controls))
        normalizer = _ZERO
        numerators = [_ZERO for _ in requests]
        for cell in partition:
            normalizer = a.add(normalizer, cell.weighted)
            _accumulate(a, gp, cell, requests, numerators)
        reference = _finish(a, gp, controls, normalizer, requests, numerators, terms)
    except DecimalException as exc:
        msg = "GP reference arithmetic could not resolve the declared model"
        raise CensoredReferenceError(msg) from exc
    return PreparedGPInverseReference(reference, gp, partition)


def _tighten_pairs(a: _Arithmetic, values: tuple[GPProbabilityValue, ...]) -> tuple[GPProbabilityValue, ...]:
    """Intersect independently enclosed complementary posterior expectations."""
    by_request = {value.request: value.bounds for value in values}
    tightened: list[GPProbabilityValue] = []
    for value in values:
        request = value.request
        opposite = by_request.get(GPProbabilityRequest(discharge=request.discharge, survival=not request.survival))
        if opposite is None:
            tightened.append(value)
            continue
        complement = a.sub(_ONE, opposite)
        bounds = ReferenceBounds(
            max(value.bounds.lower, complement.lower),
            min(value.bounds.upper, complement.upper),
        )
        tightened.append(GPProbabilityValue(request, bounds))
    return tuple(tightened)
