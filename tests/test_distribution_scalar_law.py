"""Exact scalar comparison with the previous frozen SciPy evaluation path."""

from collections.abc import Callable
from math import inf, isnan, nextafter
from typing import cast

import numpy as np
import pytest
from scipy.stats import gamma, genextreme, genpareto, gumbel_r, norm

from ffa_methods.distributions import (
    _ContinuousLaw,  # pyright: ignore[reportPrivateUsage]
    _ScipyDistribution,  # pyright: ignore[reportPrivateUsage]
    _ScipyLaw,  # pyright: ignore[reportPrivateUsage]
)


def _same_float(observed: float, expected: float) -> None:
    if isnan(expected):
        assert isnan(observed)
    else:
        assert float(observed).hex() == float(expected).hex()


@pytest.mark.parametrize(
    ("distribution", "shapes"),
    [
        (norm, ()),
        (gumbel_r, ()),
        *((gamma, (shape,)) for shape in (0.01, 0.5, 1.0, 4.0, 25.0, 1e5, 1e10)),
        *(
            (law, (shape,))
            for law in (genextreme, genpareto)
            for shape in (-1.0, -0.4, -0.15, -1e-12, 0.0, 1e-12, 0.15, 0.4, 1.0)
        ),
    ],
)
@pytest.mark.parametrize(
    ("location", "scale"),
    [(0.0, 1.0), (-100.0, 1e-6), (100.0, 5.0), (1e100, 1e99), (0.0, 1e-300), (0.0, 1e300)],
)
def test_parameterized_scalar_law_matches_frozen(
    distribution: object, shapes: tuple[float, ...], location: float, scale: float
) -> None:
    # A callable protocol is unnecessary in production: only evaluation is
    # required there. These tests intentionally construct the original oracle.
    freeze = cast(Callable[..., _ContinuousLaw], distribution)
    reference = freeze(*shapes, loc=location, scale=scale)
    law = _ScipyLaw(cast(_ScipyDistribution, distribution), shapes, location, scale)
    # Extreme scale/support cases can overflow or underflow in both public
    # SciPy entry points. Compare the actual binary64 values, including NaN.
    with np.errstate(all="ignore"):
        support = reference.support()
        for observed, expected in zip(law.support(), support, strict=True):
            _same_float(observed, expected)
        probabilities = (0.0, nextafter(0.0, 1.0), 1e-300, 1e-30, 1e-12, 0.01, 0.5, 0.99, nextafter(1.0, 0.0), 1.0)
        for p in probabilities:
            _same_float(law.ppf(p), reference.ppf(p))
            _same_float(law.isf(p), reference.isf(p))
        values = [-inf, -1e300, -1000.0, -0.0, 0.0, 1e-300, 1000.0, 1e300, inf, location]
        for edge in support:
            if -inf < edge < inf:
                values.extend((nextafter(edge, -inf), edge, nextafter(edge, inf)))
        for x in values:
            _same_float(law.cdf(x), reference.cdf(x))
            _same_float(law.sf(x), reference.sf(x))
            _same_float(law.logcdf(x), reference.logcdf(x))
            _same_float(law.logsf(x), reference.logsf(x))
            _same_float(law.logpdf(x), reference.logpdf(x))
