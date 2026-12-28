"""Explicit scale changes for discharge, independent of event frequency conventions."""

from collections.abc import Mapping
from decimal import Decimal, InvalidOperation
from math import isfinite
from typing import Literal

from ffa_methods.report_schema import settings_text

DischargeUnit = Literal["m3/s", "L/s"]


def reject_length_unit(label: object) -> None:
    """Reject a length at a discharge input boundary without guessing what it represents."""
    if isinstance(label, str) and label.strip().casefold() in {
        "m",
        "mm",
        "cm",
        "ft",
        "metre",
        "meter",
        "metres",
        "meters",
        "millimetre",
        "millimeter",
        "millimetres",
        "millimeters",
        "foot",
        "feet",
    }:
        msg = "a length unit cannot denote discharge. Declare depth or elevation explicitly where supported."
        raise ValueError(msg)


def metric_discharge_unit(label: str) -> DischargeUnit:
    """Restrict conversion to declared aliases. SI prefixes are case sensitive."""
    name = label.strip()
    if name in {"m3/s", "m³/s", "m^3/s", "cumec", "cumecs"}:
        return "m3/s"
    if name in {"L/s", "l/s"}:
        return "L/s"
    msg = f"Unsupported discharge unit {label!r} for conversion. Declare m3/s or L/s."
    raise ValueError(msg)


def discharge_exponent(source: str, effective: str) -> int:
    """Return the exact base-ten exponent for source to effective discharge."""
    units_per_cubic_metre: dict[DischargeUnit, int] = {"m3/s": 0, "L/s": 3}
    return (
        units_per_cubic_metre[metric_discharge_unit(effective)] - units_per_cubic_metre[metric_discharge_unit(source)]
    )


def shift_discharge(value: Decimal, shift: int) -> Decimal:
    """Apply a power of ten exactly, independent of the active decimal context."""
    try:
        if shift:
            sign, digits, exponent = value.as_tuple()
            if isinstance(exponent, int):
                value = Decimal((sign, digits, exponent + shift))
        binary = float(value)
    except (InvalidOperation, OverflowError) as exc:
        msg = "discharge decimal is not representable"
        raise ValueError(msg) from exc
    if not value.is_finite() or not isfinite(binary) or (value != 0 and binary == 0):
        msg = "discharge decimal is outside the finite representable range"
        raise ValueError(msg)
    return value


def declared_discharge_shift(settings: Mapping[str, object]) -> int:
    """Read explicit discharge units, leaving legacy single-unit declarations untouched."""
    if "source_discharge_unit" not in settings:
        return 0
    source = settings_text(settings["source_discharge_unit"], name="source_discharge_unit")
    effective = settings_text(settings.get("discharge_unit"), name="discharge_unit")
    return discharge_exponent(source, effective)
