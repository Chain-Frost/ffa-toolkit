"""Independent high-precision inverse and lognormal transform references."""

from decimal import Decimal, FloatOperation, localcontext
from math import inf, nan, nextafter

import pytest

from ffa_methods.censored_reference import CensoredReferenceError, ReferenceBounds
from ffa_methods.estimated_scale_transforms import (
    expected_parameter_quantile_reference,
    log10_quantile_mean_reference,
    normal_quantile_reference,
)

# Independent high-precision inversion at the exact stored binary64 probabilities.
# See docs/work/wp06-estimated-scale-transforms.md for calculation and limitations.
_ORACLES = (
    (nextafter(0.0, 1.0), "-38.46740561714434625078436216846152368241683550749384363"),
    (1e-300, "-37.04709629936119923654704250489022234363845372384543532"),
    (1e-50, "-14.93333753478848898065821148085252895835844830774337779"),
    (1e-16, "-8.222082216130435615182014725062712315501980659656618865"),
    (1e-12, "-7.034483825301131932614176004484282849854586150990984727"),
    (1e-6, "-4.753424308822898957338863999953572024552102947235656248"),
    (0.001, "-3.090232306167813535358004576258614768972728132847870049"),
    (0.01, "-2.32634787404084109307509639163303685475220460408144544"),
    (0.1, "-1.281551565544600435334517089681720560879293562839392076"),
    (0.2, "-0.8416212335729141655224906257721661593167035894115437762"),
    (nextafter(0.5, 0.0), "-0.0000000000000001391458212335883461116961703935597983568211209367002495"),
    (0.5, "0"),
    (nextafter(0.5, 1.0), "0.0000000000000002782916424671766922233923407871222907937485230858429793"),
    (0.9, "1.281551565544600593487448288516844671428703984124602529"),
    (0.99, "2.326347874040840767637189236888376811254590120360616473"),
    (0.999, "3.090232306167813277758202332560201571727428806736252272"),
    (1 - 1e-12, "7.034486910047835205692400568554849465713323359169718271"),
    (nextafter(1.0, 0.0), "8.209536151601386855630768778665984941753459203245365168"),
)


@pytest.mark.parametrize(("probability", "oracle"), _ORACLES)
def test_normal_quantile_reference_encloses_independent_value(probability: float, oracle: str) -> None:
    result = normal_quantile_reference(probability)
    assert result.contains(Decimal(oracle))
    if abs(Decimal(oracle)) < 8:
        assert result.upper - result.lower < Decimal("1e-16")


@pytest.mark.parametrize("reference", [1e-300, 1.0, 1e300])
@pytest.mark.parametrize("probability", [0.01, 0.2, 0.5, 0.9, 0.999])
def test_quantile_transforms_enclose_high_precision_rectangle_corners(reference: float, probability: float) -> None:
    z = Decimal(dict(_ORACLES)[probability])
    mu = ReferenceBounds(Decimal("-0.5"), Decimal("0.25"))
    eta = ReferenceBounds(Decimal("-0.2"), Decimal("0.3"))
    sigma = ReferenceBounds(Decimal("0.8"), Decimal("1.4"))
    q = expected_parameter_quantile_reference(reference, probability, mu, eta)
    log_mean = log10_quantile_mean_reference(reference, probability, mu, sigma)
    with localcontext() as context:
        context.prec = 96
        r = Decimal(reference)
        for location in (mu.lower, mu.upper):
            for log_scale in (eta.lower, eta.upper):
                assert q.contains(r * (location + z * log_scale.exp()).exp())
            for scale in (sigma.lower, sigma.upper):
                assert log_mean.contains((r.ln() + location + z * scale) / Decimal(10).ln())


def test_median_reference_avoids_unnecessary_scale_exponentiation() -> None:
    mu = ReferenceBounds(Decimal(0), Decimal(0))
    eta = ReferenceBounds(Decimal("1e100"), Decimal("1e101"))
    reference = 1e300
    result = expected_parameter_quantile_reference(reference, 0.5, mu, eta)
    assert result.contains(Decimal(reference))
    with localcontext() as context:
        context.prec = 7
        context.traps[FloatOperation] = True
        assert result == expected_parameter_quantile_reference(reference, 0.5, mu, eta)
    with pytest.raises(CensoredReferenceError, match="discharge enclosure unresolved"):
        expected_parameter_quantile_reference(reference, 0.9, mu, eta)


@pytest.mark.parametrize("probability", [0.0, 1.0, -0.1, inf, nan])
def test_invalid_normal_probability_refuses(probability: float) -> None:
    with pytest.raises(CensoredReferenceError, match="strictly between"):
        normal_quantile_reference(probability)


def test_invalid_reference_or_mean_scale_refuses() -> None:
    zero = ReferenceBounds(Decimal(0), Decimal(0))
    with pytest.raises(CensoredReferenceError, match="positive and finite"):
        expected_parameter_quantile_reference(0.0, 0.5, zero, zero)
    with pytest.raises(CensoredReferenceError, match="positive scale"):
        log10_quantile_mean_reference(1.0, 0.9, zero, zero)
