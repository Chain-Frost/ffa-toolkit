"""Ordinary family coordinates do not invoke the exceptional endpoint enclosure."""

from math import inf, isclose, isfinite, log, nextafter

import pytest

from ffa_methods import estimated_scale_kernel, gp_scale_kernel
from ffa_methods.distributions import GEV, GeneralizedPareto, LogCoordinates, LogPearsonIII
from ffa_methods.estimated_scale_kernel import EstimatedScaleKernel
from ffa_methods.gp_scale_kernel import FixedLocationGPKernel
from ffa_methods.lognormal_posterior import PosteriorBindingError


def test_ordinary_coordinates_use_float64(monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*_args: object, **_kwargs: object) -> None:
        pytest.fail("ordinary coordinates must not invoke the endpoint enclosure")

    monkeypatch.setattr(estimated_scale_kernel, "_transform_bounds", unexpected)
    monkeypatch.setattr(gp_scale_kernel, "_transform_bounds", unexpected)
    for raw in (GEV(2.0, 0.3, -0.2), LogPearsonIII(LogCoordinates(0.2, -0.3, reference_discharge=2.0), 1.0)):
        kernel = EstimatedScaleKernel(raw)
        assert isclose(kernel.logpdf(3.0), raw.logpdf(3.0), rel_tol=1e-12, abs_tol=1e-12)
        assert isclose(kernel.sf(3.0), raw.sf(3.0), rel_tol=1e-12)
    for xi in (-0.2, 0.0, 0.2):
        gp = GeneralizedPareto(1.0, 0.3, xi)
        checked = FixedLocationGPKernel(gp)
        assert isclose(checked.logpdf(2.0), gp.logpdf(2.0), rel_tol=1e-12, abs_tol=1e-12)
        assert isclose(checked.sf(2.0), gp.sf(2.0), rel_tol=1e-12)


def test_lp3_moving_endpoint_accounts_for_log_coordinate_spacing() -> None:
    # Independent 80-digit source-coordinate witness from FFA2-F: z is
    # about 1.999999999999969, inside the upper support at z=2. A rounded
    # log ratio alone gives z=2.0000000000000546 and incorrect exterior zero.
    kernel = EstimatedScaleKernel(LogPearsonIII(LogCoordinates(9.190135930414225, -4.595), -1.0))
    assert isfinite(kernel.logpdf(10000.0))
    assert kernel.sf(10000.0) > 0.0
    assert kernel.logpdf(10000.00000000001) == -inf
    assert kernel.sf(10000.00000000001) == 0.0


def test_lp3_unresolved_tail_cancellation_refuses() -> None:
    # Independent reference z is about -17.56637, not the rounded -22.20446.
    # The lower support is -20. A 5e-18 SD cannot resolve the log ratio.
    kernel = EstimatedScaleKernel(LogPearsonIII(LogCoordinates(nextafter(log(2.0), inf), log(5e-18)), 0.1))
    with pytest.raises(PosteriorBindingError, match="ill-conditioned"):
        kernel.logpdf(2.0)
    with pytest.raises(PosteriorBindingError, match="ill-conditioned"):
        kernel.sf(2.0)


@pytest.mark.parametrize(("eta", "flow"), [(-710.0, 1.0), (-700.0, 1e10)])
def test_negative_gp_overflow_resolves_exterior_support(eta: float, flow: float) -> None:
    kernel = FixedLocationGPKernel(GeneralizedPareto(0.0, eta, -0.25))
    assert kernel.logpdf(flow) == kernel.logsf(flow) == -inf
    assert kernel.sf(flow) == 0.0
    assert kernel.cdf(flow) == 1.0
