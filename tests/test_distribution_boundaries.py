"""Boundary and rare-tail checks for the GP, GEV and LP3 distribution kernels."""

import math
from collections.abc import Callable

import pytest

from ffa_methods.contracts import PosteriorBindingError
from ffa_methods.distributions import GEV, GeneralizedPareto, LogCoordinates, LogPearsonIII
from ffa_methods.estimated_scale_kernel import EstimatedShapeKernel
from ffa_methods.gp_scale_kernel import FixedLocationGPKernel

_RARE_TAIL = 1e-200


def test_gp_exponential_quantiles_at_extreme_probabilities() -> None:
    kernel = FixedLocationGPKernel(GeneralizedPareto(0.0, 0.0, 0.0))
    # Independent exponential inverses: Q(F) = -ln(1-F), Q(S) = -ln(S).
    assert math.isclose(kernel.ppf(_RARE_TAIL), -math.log1p(-_RARE_TAIL), rel_tol=2e-13)
    assert math.isclose(kernel.isf(_RARE_TAIL), -math.log(_RARE_TAIL), rel_tol=2e-13)


def test_gev_extreme_quantiles_preserve_the_tail_and_discharge_sign() -> None:
    heavy_upper_tail = EstimatedShapeKernel(GEV(0.0, 0.0, 0.5))
    gumbel_limit = EstimatedShapeKernel(GEV(0.0, 0.0, 0.0))
    # For xi=1/2 the GEV intensity is (1+q/2)^-2. The lower Gumbel
    # quantile is negative and must retain its sign in discharge units.
    intensity = -math.log1p(-_RARE_TAIL)
    assert math.isclose(heavy_upper_tail.isf(_RARE_TAIL), 2.0 * (1.0 / math.sqrt(intensity) - 1.0), rel_tol=2e-13)
    assert math.isclose(gumbel_limit.ppf(_RARE_TAIL), -math.log(-math.log(_RARE_TAIL)), rel_tol=2e-13)


def test_lp3_extreme_quantiles_follow_opposite_gamma_tails() -> None:
    positive = EstimatedShapeKernel(LogPearsonIII(LogCoordinates(0.0, 0.0), 2.0))
    negative = EstimatedShapeKernel(LogPearsonIII(LogCoordinates(0.0, 0.0), -2.0))
    # For skew +/-2 and unit log SD, log Q = +/-(E-1), E ~ Exponential(1).
    assert math.isclose(positive.isf(_RARE_TAIL), 1.0 / (math.e * _RARE_TAIL), rel_tol=2e-13)
    assert math.isclose(negative.ppf(_RARE_TAIL), math.e * _RARE_TAIL, rel_tol=2e-13)


@pytest.mark.parametrize(
    ("law", "edge", "probability"),
    [
        pytest.param(GEV(0.0, 0.0, 0.25), -4.0, 0.0, id="gev-lower"),
        pytest.param(GEV(0.0, 0.0, -0.25), 4.0, 1.0, id="gev-upper"),
        pytest.param(LogPearsonIII(LogCoordinates(1.0, 0.0), 2.0), 1.0, 0.0, id="lp3-lower"),
        pytest.param(LogPearsonIII(LogCoordinates(-1.0, 0.0), -2.0), 1.0, 1.0, id="lp3-upper"),
    ],
)
def test_gev_and_lp3_distinguish_finite_endpoints_from_unresolved_interior(
    law: GEV | LogPearsonIII, edge: float, probability: float
) -> None:
    kernel = EstimatedShapeKernel(law)
    assert kernel.ppf(probability) == kernel.isf(1.0 - probability) == edge

    interior = math.inf if probability == 0.0 else -math.inf
    for flow in (edge, math.nextafter(edge, -interior)):
        assert kernel.cdf(flow) == probability
        assert kernel.sf(flow) == 1.0 - probability
        assert kernel.logpdf(flow) == -math.inf
    with pytest.raises(PosteriorBindingError, match="interior moving-endpoint"):
        kernel.logpdf(math.nextafter(edge, interior))


def test_gev_log_survival_distinguishes_a_finite_underflowing_tail_from_infinity() -> None:
    law = GEV(0.0, 0.0, 0.0)
    kernel = EstimatedShapeKernel(law)
    assert law.logsf(-math.inf) == 0.0
    assert law.logsf(math.inf) == -math.inf
    # The Gumbel survival at 800 is below binary64 range, with log(S) rounding to -800.
    assert kernel.logsf(800.0) == -800.0
    with pytest.raises(PosteriorBindingError, match="interior family probability"):
        kernel.sf(800.0)
    assert kernel.sf(math.inf) == 0.0


def test_gp_quantiles_distinguish_endpoint_probabilities_from_rounded_interior_results() -> None:
    # The exponential median increment ln(2) is smaller than half a spacing at 1e16.
    lower = FixedLocationGPKernel(GeneralizedPareto(1e16, 0.0, 0.0))
    assert lower.ppf(0.0) == lower.isf(1.0) == 1e16
    with pytest.raises(PosteriorBindingError, match="interior GP quantile is not representable"):
        lower.ppf(0.5)

    # For xi=-1/4, the rare upper quantile is 4 - 4*S**(1/4) and rounds to 4.
    upper = FixedLocationGPKernel(GeneralizedPareto(0.0, 0.0, -0.25))
    assert upper.isf(0.0) == upper.ppf(1.0) == 4.0
    with pytest.raises(PosteriorBindingError, match="quantile does not resolve its requested tail"):
        upper.isf(_RARE_TAIL)


def test_gev_rejects_a_finite_quantile_that_rounds_to_the_wrong_probability() -> None:
    # The Gumbel median adds -ln(ln(2)) < 1 to 1e16, rounding to the location
    # where F=1/e. A finite discharge is insufficient for this inverse.
    kernel = EstimatedShapeKernel(GEV(1e16, 0.0, 0.0))
    with pytest.raises(PosteriorBindingError, match="quantile does not resolve its requested tail"):
        kernel.ppf(0.5)


@pytest.mark.parametrize(
    ("inverse", "endpoint"),
    [
        pytest.param(
            EstimatedShapeKernel(LogPearsonIII(LogCoordinates(0.0, math.log(2.0)), 2.0)).isf,
            math.inf,
            id="positive-skew-overflow",
        ),
        pytest.param(
            EstimatedShapeKernel(LogPearsonIII(LogCoordinates(0.0, math.log(2.0)), -2.0)).ppf,
            0.0,
            id="negative-skew-underflow",
        ),
    ],
)
def test_lp3_refuses_interior_quantiles_outside_binary64_flow_range(
    inverse: Callable[[float], float], endpoint: float
) -> None:
    # Log-flow SD 2 squares the unit-SD quantiles. At 1e-200 the positive-skew
    # upper quantile exceeds the largest float, and the reflected lower one underflows.
    assert inverse(0.0) == endpoint
    with pytest.raises(PosteriorBindingError, match="interior design quantile is not representable"):
        inverse(_RARE_TAIL)
