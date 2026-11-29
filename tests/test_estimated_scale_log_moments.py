"""Independent enclosure checks for the centered lognormal design moments."""

from decimal import Decimal, FloatOperation, localcontext
from itertools import product

import pytest

from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.estimated_scale_log_moments import CenteredLogMoment, centered_log10_sd_reference


def _bounds(lower: str, upper: str) -> ReferenceBounds:
    return ReferenceBounds(Decimal(lower), Decimal(upper))


@pytest.mark.parametrize("score", [_bounds("-1.3", "-1.2"), _bounds("0", "0"), _bounds("1.2", "1.3")])
@pytest.mark.parametrize("squared", [False, True])
def test_centered_log_cell_encloses_all_corners(score: ReferenceBounds, *, squared: bool) -> None:
    # Reuse the reference interval engine, but compute the expected cell
    # extrema independently in high-precision scalar arithmetic.
    center = _bounds("0.3", "0.3")
    mu = _bounds("-0.5", "0.4")
    sigma = _bounds("0.8", "1.4")
    moment = CenteredLogMoment(center, score, squared)
    interval = moment.integrand(_Arithmetic(), mu, sigma)
    for m, s, z in product((mu.lower, mu.upper), (sigma.lower, sigma.upper), (score.lower, score.upper)):
        residual = m + s * z - center.lower
        assert interval.contains(residual**2 if squared else residual)
    if score.lower == score.upper == 0 and squared:
        assert interval.lower == 0


@pytest.mark.parametrize("score", [_bounds("-1.3", "-1.3"), _bounds("0", "0"), _bounds("1.3", "1.3")])
@pytest.mark.parametrize("squared", [False, True])
def test_omitted_tail_encloses_analytic_correlated_gaussian_moment(score: ReferenceBounds, *, squared: bool) -> None:
    mean = (_bounds("0.08", "0.08"), _bounds("-0.08", "-0.08"))
    var = (_bounds("0.16", "0.16"), _bounds("0.04", "0.04"))
    center = _bounds("0.3", "0.3")
    result = CenteredLogMoment(center, score, squared).omitted_tail(_Arithmetic(), mean, var, _bounds("0", "1"))
    # Taking the entire Gaussian as the omitted region gives a test of
    # the tail bound for both signs and a nonzero cross covariance.
    with localcontext() as ctx:
        ctx.prec = 90
        m, e = mean[0].lower - center.lower, mean[1].lower
        v, w, cov, z = var[0].lower, var[1].lower, Decimal("0.05"), score.lower
        ex = (e + w / 2).exp()
        first = m + z * ex
        second = m * m + v + 2 * z * (m + cov) * ex + z * z * (2 * e + 2 * w).exp()
        assert result.contains(second if squared else first)


def test_sd_reference_preserves_centering_and_nonnegative_variance() -> None:
    for center in (Decimal(0), Decimal("-1.25"), Decimal("3.5")):
        mean = Decimal("0.125") - center
        second = Decimal("0.09") + mean**2
        result = centered_log10_sd_reference(ReferenceBounds(mean, mean), ReferenceBounds(second, second))
        with localcontext() as ctx:
            ctx.prec = 90
            # Independently round the analytical standard deviation.
            truth = Decimal("0.3") / Decimal(10).ln()
            assert result.contains(truth)
    wide = centered_log10_sd_reference(_bounds("-0.2", "0.2"), _bounds("0.01", "0.09"))
    assert wide.lower == 0
    assert wide.upper > 0
    with localcontext() as ctx:
        ctx.prec = 7
        ctx.traps[FloatOperation] = True
        assert wide == centered_log10_sd_reference(_bounds("-0.2", "0.2"), _bounds("0.01", "0.09"))
    with pytest.raises(CensoredReferenceError, match="positive centered log variance"):
        centered_log10_sd_reference(_bounds("2", "2"), _bounds("1", "1"))
    with pytest.raises(CensoredReferenceError, match="nonnegative"):
        centered_log10_sd_reference(_bounds("0", "0"), _bounds("-1", "0.1"))
