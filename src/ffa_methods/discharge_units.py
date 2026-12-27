"""Explicit scale changes for discharge, independent of event frequency conventions."""

from typing import Literal

DischargeUnit = Literal["m3/s", "L/s"]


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
