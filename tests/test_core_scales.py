"""Bounds of the exact physical scale interface used by FFA."""

from decimal import Decimal, localcontext

import pytest

from ffa_methods.depth_input import DepthInput
from ffa_methods.discharge_units import discharge_exponent, metric_exponent, shift_discharge


def test_preserve_significant_digits_and_cancel_before_binary_conversion() -> None:
    with localcontext() as ctx:
        ctx.prec = 3
        value = Decimal("12345678901234567890.000001")
        scaled = shift_discharge(value, discharge_exponent("l/s", "cumecs"))
        assert scaled == Decimal("12345678901234567.890000001")
        assert shift_discharge(scaled, discharge_exponent("m³/s", "L/s")) == value
        levels = DepthInput("elevation", "mm", "local", Decimal("12345678901234567.89"), "m")
        assert levels.convert(value) == Decimal("0.000000001")


def test_core_registry_does_not_extend_ffa_admission() -> None:
    with pytest.raises(ValueError, match="Unsupported discharge unit"):
        discharge_exponent("liter/second", "m3/s")
    with pytest.raises(ValueError, match="more than a decimal shift"):
        metric_exponent("cfs", "m3/s")
