"""Independent exact reciprocal, score and strict event checks."""

from dataclasses import replace
from decimal import Decimal, localcontext
from fractions import Fraction
from math import inf, nextafter
from sys import float_info

import pytest

from ffa_methods.censored_reference import CensoredReferenceError, ReferenceBounds
from ffa_methods.estimated_scale_transforms import reciprocal_normal_score_reference
from ffa_methods.return_period_indicators import ReturnPeriodProbabilityRequest, return_period_indicator


@pytest.mark.parametrize(
    ("period", "oracle"),
    [
        (nextafter(1.0, inf), "8.1258906647019068854372402920843421057008790432303272863163348989"),
        (1.5, "0.43072729929545749020594039277022219473820695791936211042313372883"),
        (2.0, "0"),
        (3.0, "-0.43072729929545749020594039277022219473820695791936211042313372883"),
        (100.0, "-2.3263478740408411008856061633469117233518171415320130690656402479"),
        (1e12, "-7.0344838253011319298095150689885130152526253008761565786640720813"),
        (float_info.max, "-37.556283786403276480214378580431232725886690878670191041302068711"),
    ],
)
def test_reciprocal_score_encloses_exact_fraction_and_independent_high_precision_oracle(
    period: float, oracle: str
) -> None:
    # Independent mpmath at 400 decimal digits, exact binary64 input:
    # sqrt(2)*erfinv(2/t-1). mpmath is not a runtime or test dependency.
    reciprocal, score = reciprocal_normal_score_reference(period)
    assert Fraction(reciprocal.lower) <= 1 / Fraction(period) <= Fraction(reciprocal.upper)
    assert score.contains(Decimal(oracle))
    with localcontext() as context:
        context.prec = 6
        assert reciprocal_normal_score_reference(period) == (reciprocal, score)


@pytest.mark.parametrize("period", [0.0, 1.0, inf, -inf, float("nan")])
def test_invalid_period_score_refusal(period: float) -> None:
    with pytest.raises(CensoredReferenceError, match="strictly greater than one"):
        reciprocal_normal_score_reference(period)


def test_period_indicator_inclusive_cdf_and_strict_survival_at_equality() -> None:
    request = ReturnPeriodProbabilityRequest(discharge=2.0, return_period=2.0, survival=False)
    indicator = return_period_indicator(2.0, request)
    # At q=R and t=2 the threshold is exactly zero, even for extreme eta.
    assert indicator.log_discharge_ratio == ReferenceBounds(Decimal(0), Decimal(0))
    assert indicator.score == ReferenceBounds(Decimal(0), Decimal(0))
    assert indicator.sample_values(((-1.0,), (0.0,), (1.0,)), fixed_log_sd=0.0) == (0.0, 1.0, 1.0)
    draws = ((-1.0, 1000.0), (0.0, -1000.0), (1.0, 0.0))
    assert indicator.sample_values(draws, fixed_log_sd=None) == (0.0, 1.0, 1.0)
    survival = return_period_indicator(2.0, replace(request, survival=True))
    assert survival.sample_values(draws, fixed_log_sd=None) == (1.0, 0.0, 0.0)
    unresolved = replace(indicator, log_discharge_ratio=ReferenceBounds(Decimal("-0.1"), Decimal("0.1")))
    with pytest.raises(CensoredReferenceError, match="sampled return period indicator unresolved"):
        unresolved.sample_values(((0.0, 0.0),), fixed_log_sd=None)
    with pytest.raises(CensoredReferenceError, match="finite admitted coordinates"):
        indicator.sample_values(((0.0,),), fixed_log_sd=None)
