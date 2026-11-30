"""Directed scalar transforms of the known-scale location reference."""

from decimal import DecimalException
from math import isfinite
from typing import Literal

from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
    _point,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.estimated_scale_transforms import normal_quantile_reference


def fixed_scale_log_design_offset_reference(
    reference_discharge: float, fixed_log_sd: float, non_exceedance: float
) -> ReferenceBounds:
    """Enclose ln(R) + sigma Phi^-1(p) in original coordinates."""
    if not isfinite(reference_discharge) or reference_discharge <= 0 or not isfinite(fixed_log_sd):
        msg = "fixed-scale design reference requires positive discharge and finite log-SD"
        raise CensoredReferenceError(msg)
    a = _Arithmetic()
    try:
        offset = a.ln(_point(reference_discharge))
        score = normal_quantile_reference(non_exceedance)
        return offset if score.lower == score.upper == 0 else a.add(offset, a.mul(a.exp(_point(fixed_log_sd)), score))
    except DecimalException as exc:
        msg = "fixed-scale design offset enclosure unresolved"
        raise CensoredReferenceError(msg) from exc


def fixed_scale_design_moment_reference(
    offset: ReferenceBounds,
    coordinate: ReferenceBounds,
    *,
    kind: Literal["raw_mean", "at_mean", "log_mean"],
) -> ReferenceBounds:
    """Use E(exp(mu)) for the raw mean, E(mu) for the other transforms."""
    a = _Arithmetic()
    try:
        if kind == "raw_mean":
            value = a.mul(a.exp(offset), coordinate)
        elif kind == "at_mean":
            value = a.exp(a.add(offset, coordinate))
        else:
            return a.div(a.add(offset, coordinate), a.ln(_point(10)))
    except DecimalException as exc:
        msg = "fixed-scale design moment enclosure unresolved"
        raise CensoredReferenceError(msg) from exc
    if value.lower <= 0:
        msg = "fixed-scale raw discharge reference not resolved as positive"
        raise CensoredReferenceError(msg)
    return value


def centered_location_mean_reference(mean: ReferenceBounds, center: float) -> ReferenceBounds:
    """Enclose E(mu-c) for the predeclared fixed center c."""
    if not isfinite(center):
        msg = "fixed-scale centered location moment requires a finite center"
        raise CensoredReferenceError(msg)
    try:
        return _Arithmetic().sub(mean, _point(center))
    except DecimalException as exc:
        msg = "fixed-scale centered location mean enclosure unresolved"
        raise CensoredReferenceError(msg) from exc
