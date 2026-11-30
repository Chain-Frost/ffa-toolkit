"""Certified lower-precision screening retains the existing 80-digit decisions."""

from fractions import Fraction
from math import inf, log, nextafter
from random import Random
from sys import float_info

import pytest

from ffa_methods import estimated_scale_kernel, gp_scale_kernel
from ffa_methods.distributions import GEV, GeneralizedPareto, LogCoordinates, LogPearsonIII
from ffa_methods.estimated_scale_kernel import (
    EstimatedScaleKernel,
    _certified_coordinate,  # pyright: ignore[reportPrivateUsage]
    _transform_bounds,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.gp_scale_kernel import FixedLocationGPKernel
from ffa_methods.lognormal_posterior import PosteriorBindingError


def test_coarse_transform_contains_reference() -> None:
    rng = Random(8170)  # noqa: S311 - deterministic numerical tests.
    values = (nextafter(0.0, 1.0), nextafter(1.0, 0.0), 1.0, nextafter(1.0, inf), float_info.max)
    log_values = (*values, *(2.0 ** rng.uniform(-1074, 1023) for _ in range(250)))
    exp_values = (0.0, -0.0, -744.0, 709.0, nextafter(0.0, 1.0), *(rng.uniform(-744, 709) for _ in range(250)))
    for logarithm, inputs in ((True, log_values), (False, exp_values)):
        for value in inputs:
            low, high = _transform_bounds(value, logarithm=logarithm, precision=24)
            first, second = _transform_bounds(value, logarithm=logarithm)
            assert low <= first <= second <= high


def test_screen_refuses_ambiguous_support_and_zero() -> None:
    low, high = Fraction(1), Fraction(1) + Fraction(1, 10**24)
    assert _certified_coordinate(low, high, None, lower_endpoint=False) == 1.0
    assert _certified_coordinate(low, high, low, lower_endpoint=True) is None
    assert _certified_coordinate(low, high, high, lower_endpoint=False) is None
    assert _certified_coordinate(low, high, high, lower_endpoint=True) == -inf
    assert _certified_coordinate(low, high, low, lower_endpoint=False) == inf
    assert _certified_coordinate(Fraction(0), Fraction(0), None, lower_endpoint=False) is None


def _result(kernel: EstimatedScaleKernel | FixedLocationGPKernel, q: float) -> tuple[str, str]:
    try:
        value = kernel._standardized(q)  # pyright: ignore[reportPrivateUsage]
    except PosteriorBindingError as exc:
        return type(exc).__name__, str(exc)
    return "success", value.hex()


def test_checked_kernel_coordinates_match_forced_reference(monkeypatch: pytest.MonkeyPatch) -> None:
    rng = Random(8170)  # noqa: S311 - deterministic numerical tests.
    kernels: list[EstimatedScaleKernel | FixedLocationGPKernel] = [
        EstimatedScaleKernel(GEV(0.2, 0.1, -0.4)),
        EstimatedScaleKernel(GEV(1.0, 1e-17, -0.5)),
        EstimatedScaleKernel(LogPearsonIII(LogCoordinates(log(2), log(3e-17)), 1.0)),
        EstimatedScaleKernel(LogPearsonIII(LogCoordinates(2.0, 0.0, reference_discharge=10.0), 1.0)),
        EstimatedScaleKernel(LogPearsonIII(LogCoordinates(0.0, log(1e-16), reference_discharge=10.0), 0.0)),
        FixedLocationGPKernel(GeneralizedPareto(1.0, 0.0, -0.5)),
        FixedLocationGPKernel(GeneralizedPareto(1.0, 0.0, 0.0)),
    ]
    for shape in (-0.5, -1e-5, 0.0, 1e-5, 0.5):
        for eta in (-700.0, -2.0, 0.0, 2.0, 700.0):
            kernels.append(EstimatedScaleKernel(GEV(1.0, eta, shape)))
            kernels.append(EstimatedScaleKernel(LogPearsonIII(LogCoordinates(0.0, eta), shape)))
            kernels.append(FixedLocationGPKernel(GeneralizedPareto(1.0, eta, shape)))
    flows = (
        -inf, -1e300, -0.0, 0.0, nextafter(0.0, 1.0), nextafter(1.0, 0.0), 1.0, nextafter(1.0, inf),
        2.0, 2.962927295189119, nextafter(3.0, 0.0), 3.0, nextafter(3.0, inf), nextafter(10.0, inf),
        float_info.max, inf, float("nan"), *(rng.uniform(-2.0, 50.0) for _ in range(30)),
    )
    observed = [[_result(kernel, q) for q in flows] for kernel in kernels]
    monkeypatch.setattr(estimated_scale_kernel, "_certified_coordinate", lambda *args, **kwargs: None)
    monkeypatch.setattr(gp_scale_kernel, "_certified_coordinate", lambda *args, **kwargs: None)
    expected = [[_result(kernel, q) for q in flows] for kernel in kernels]
    assert observed == expected
