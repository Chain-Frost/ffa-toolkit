"""Independent bounded probability references for fixed-location/shape GP annual maxima.

The real-valued model is evaluated on the exact stored binary64 inputs.
No production GP probability or density routine is used.
"""

from collections.abc import Iterator
from dataclasses import dataclass
from decimal import Decimal, DecimalException
from math import isfinite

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
        scale = a.exp(a.add(mean, a.mul(sd, z)))
        weighted = a.mul(mass, _likelihood(a, gp, model, scale))
        yield _Cell(scale, weighted)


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


def prepare_gp_inverse_reference(
    model: ClassifiedAdditionalPosterior,
    controls: ReferenceControls,
    requests: tuple[GPProbabilityRequest, ...],
    *,
    inverse_count: int,
) -> PreparedGPInverseReference:
    """Reserve all endpoint work before the first sampler attempt.

    Only the fixed primary invokes each reserved pair, once per inverse.
    The independent audit streams reuse those complete reference intervals.
    """
    location, shape = model.fixed_location, model.fixed_shape
    if model.family != PosteriorFamily.GP or location is None or shape is None:
        msg = "GP reference requires the fixed-location/fixed-shape annual-maximum model"
        raise CensoredReferenceError(msg)
    if inverse_count < 1 or len(set(requests)) != len(requests):
        msg = "GP inverse reference requires reserved inverse pairs and unique scalar requests"
        raise CensoredReferenceError(msg)
    terms = _reserve(model, controls, len(requests) + 2 * inverse_count)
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
