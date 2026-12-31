"""Declared length conversions at the annual-maxima input boundary."""

from collections.abc import Mapping
from dataclasses import dataclass
from decimal import (
    MAX_EMAX,
    MAX_PREC,
    MIN_EMIN,
    Context,
    Decimal,
    DecimalException,
    Inexact,
    InvalidOperation,
    Overflow,
)
from re import fullmatch
from typing import cast

from ffa_toolkit.discharge_units import metric_exponent, reject_length_unit, shift_discharge
from ffa_toolkit.report_schema import settings_text

DEPTH_FIELDS = frozenset({"quantity", "source_length_unit", "vertical_datum", "reference_elevation"})
_DECIMAL_PATTERN = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"


def _length_unit(value: object, name: str) -> str:
    if value not in ("m", "mm"):
        msg = f"{name} must be m or mm for depth and elevation inputs"
        raise ValueError(msg)
    return cast(str, value)


def _metres(value: Decimal, unit: str) -> Decimal:
    sign, digits, exponent = value.as_tuple()
    if not isinstance(exponent, int):
        msg = "length must be a finite decimal"
        raise TypeError(msg)
    return Decimal((sign, digits, exponent + metric_exponent(unit, "m"))) if unit != "m" else value


def _difference(level: Decimal, reference: Decimal) -> Decimal:
    # Keep cancellation exact before the binary64 check. The magnitude of the
    # two absolute elevations has no bearing on the precision of their difference.
    # A context sized to the input records avoids expanding unbounded exponent
    # gaps. The extra 650 digits span the entire binary64 magnitude range.
    digits = max(len(level.as_tuple().digits), len(reference.as_tuple().digits))
    precision = min(MAX_PREC, digits + 2 * 324 + 2)
    context = Context(prec=precision, Emax=MAX_EMAX, Emin=MIN_EMIN, traps=[Inexact, InvalidOperation, Overflow])
    return context.subtract(level, reference)


@dataclass(frozen=True, slots=True)
class DepthInput:
    """Input representation and fixed reference for canonical depth in metres."""

    source_quantity: str
    source_length_unit: str
    vertical_datum: str | None = None
    reference_value: Decimal | None = None
    reference_unit: str | None = None

    def convert(self, measured: Decimal) -> Decimal:
        try:
            depth = _metres(measured, self.source_length_unit)
            if self.reference_value is not None and self.reference_unit is not None:
                depth = _difference(depth, _metres(self.reference_value, self.reference_unit))
        except (DecimalException, OverflowError) as exc:
            msg = "depth conversion is outside the exact decimal range"
            raise ValueError(msg) from exc
        if depth < 0:
            msg = "negative depth is invalid; check the reference elevation and units"
            raise ValueError(msg)
        try:
            return shift_discharge(depth, 0)
        except ValueError as exc:
            msg = "depth is outside the finite representable range in metres"
            raise ValueError(msg) from exc

    def metadata(self) -> dict[str, str]:
        values = {
            "quantity": "depth",
            "source_quantity": self.source_quantity,
            "source_length_unit": self.source_length_unit,
        }
        if self.vertical_datum is not None:
            values["vertical_datum"] = self.vertical_datum
        if self.reference_value is not None and self.reference_unit is not None:
            values.update(reference_elevation=str(self.reference_value), reference_elevation_unit=self.reference_unit)
        return values


InputConversion = int | DepthInput


def convert_input(value: Decimal, conversion: InputConversion) -> Decimal:
    if isinstance(conversion, DepthInput):
        return conversion.convert(value)
    return shift_discharge(value, conversion)


def read_depth_input(values: Mapping[str, object]) -> DepthInput | None:
    """Read only an explicit quantity declaration; never infer it from units."""
    quantity = values.get("quantity", "discharge")
    if quantity == "discharge":
        reject_length_unit(values.get("discharge_unit"))
        if (DEPTH_FIELDS - {"quantity"}) & values.keys():
            msg = "length units and elevation references require explicit quantity depth or elevation"
            raise ValueError(msg)
        return None
    if quantity not in ("depth", "elevation"):
        msg = "quantity must be discharge, depth or elevation"
        raise ValueError(msg)
    if {"source_discharge_unit", "discharge_unit"} & values.keys():
        msg = "depth and elevation inputs require source_length_unit; discharge units are incompatible"
        raise ValueError(msg)
    unit = _length_unit(values.get("source_length_unit"), "source_length_unit")
    if quantity == "depth":
        if {"reference_elevation", "vertical_datum"} & values.keys():
            msg = "direct depth cannot declare an elevation reference or vertical datum"
            raise ValueError(msg)
        return DepthInput("depth", unit)
    return _elevation_input(values, unit)


def _elevation_input(values: Mapping[str, object], unit: str) -> DepthInput:
    datum = settings_text(values.get("vertical_datum"), name="vertical_datum")
    raw_ref = values.get("reference_elevation")
    if not isinstance(raw_ref, dict):
        msg = "elevation input requires one fixed reference_elevation object"
        raise TypeError(msg)
    reference = cast(dict[str, object], raw_ref)
    if set(reference) != {"value", "unit", "datum"}:
        msg = "reference_elevation requires value, unit and datum"
        raise ValueError(msg)
    if settings_text(reference["datum"], name="reference_elevation.datum") != datum:
        msg = "reference elevation and source elevations must use the same vertical datum"
        raise ValueError(msg)
    reference_unit = _length_unit(reference["unit"], "reference_elevation.unit")
    token = reference["value"]
    if not isinstance(token, str) or fullmatch(_DECIMAL_PATTERN, token) is None:
        msg = "reference_elevation.value must be a decimal string"
        raise ValueError(msg)
    try:
        value = Decimal(token)
    except DecimalException as exc:
        msg = "reference elevation is outside the exact decimal range"
        raise ValueError(msg) from exc
    return DepthInput("elevation", unit, datum, value, reference_unit)


def depth_from_metadata(values: Mapping[str, object]) -> DepthInput | None:
    """Restore the recorded operation for plotting the original CSV snapshot."""
    if values.get("quantity") != "depth":
        return None
    declaration = {"quantity": values.get("source_quantity"), "source_length_unit": values.get("source_length_unit")}
    if declaration["quantity"] == "elevation":
        datum = values.get("vertical_datum")
        declaration.update(
            vertical_datum=datum,
            reference_elevation={
                "value": values.get("reference_elevation"),
                "unit": values.get("reference_elevation_unit"),
                "datum": datum,
            },
        )
    depth = read_depth_input(declaration)
    if depth is None or values.get("discharge_unit") != "m":
        msg = "depth report requires a source quantity and effective metre unit"
        raise ValueError(msg)
    return depth


def require_positive_depth(depth: Decimal) -> None:
    if depth.is_zero():
        msg = "zero depth is a measured value; the installed continuous depth workflows require strictly positive measurements and active bounds"
        raise ValueError(msg)
