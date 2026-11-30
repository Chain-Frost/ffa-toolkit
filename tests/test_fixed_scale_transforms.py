"""Independent fixed-scale log-space transform edge cases."""

from decimal import Decimal

import pytest

from ffa_methods.censored_reference import CensoredReferenceError, ReferenceBounds
from ffa_methods.fixed_scale_transforms import (
    centered_location_mean_reference,
    fixed_scale_design_moment_reference,
    fixed_scale_log_design_offset_reference,
)


def test_fixed_log_mean_can_be_negative_without_positive_raw_discharge() -> None:
    zero = ReferenceBounds(Decimal(0), Decimal(0))
    offset = fixed_scale_log_design_offset_reference(0.1, 0.0, 0.5)
    value = fixed_scale_design_moment_reference(offset, zero, kind="log_mean")
    # The stored binary64 0.1 is slightly above mathematical 1/10.
    assert value.upper < Decimal("-0.9999999999999999")
    assert value.lower > Decimal(-1)
    with pytest.raises(CensoredReferenceError, match="not resolved as positive"):
        fixed_scale_design_moment_reference(offset, zero, kind="raw_mean")


def test_centered_location_mean_retains_the_full_interval() -> None:
    mean = ReferenceBounds(Decimal("0.1"), Decimal("0.2"))
    result = centered_location_mean_reference(mean, 0.125)
    assert result == ReferenceBounds(Decimal("-0.025"), Decimal("0.075"))
