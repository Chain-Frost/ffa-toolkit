"""Ordinary family coordinates do not invoke the exceptional endpoint enclosure."""

import pytest

from ffa_methods import estimated_scale_kernel, gp_scale_kernel
from ffa_methods.distributions import GEV, GeneralizedPareto, LogCoordinates, LogPearsonIII
from ffa_methods.estimated_scale_kernel import EstimatedScaleKernel
from ffa_methods.gp_scale_kernel import FixedLocationGPKernel


def test_ordinary_coordinates_use_float64(monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*_args: object, **_kwargs: object) -> None:
        pytest.fail("ordinary coordinates must not invoke the endpoint enclosure")

    monkeypatch.setattr(estimated_scale_kernel, "_transform_bounds", unexpected)
    monkeypatch.setattr(gp_scale_kernel, "_transform_bounds", unexpected)
    for raw in (GEV(2.0, 0.3, -0.2), LogPearsonIII(LogCoordinates(0.2, -0.3, reference_discharge=2.0), 1.0)):
        kernel = EstimatedScaleKernel(raw)
        assert kernel.logpdf(3.0) == pytest.approx(raw.logpdf(3.0), rel=1e-12, abs=1e-12)
        assert kernel.sf(3.0) == pytest.approx(raw.sf(3.0), rel=1e-12)
    for xi in (-0.2, 0.0, 0.2):
        gp = GeneralizedPareto(1.0, 0.3, xi)
        checked = FixedLocationGPKernel(gp)
        assert checked.logpdf(2.0) == pytest.approx(gp.logpdf(2.0), rel=1e-12, abs=1e-12)
        assert checked.sf(2.0) == pytest.approx(gp.sf(2.0), rel=1e-12)
