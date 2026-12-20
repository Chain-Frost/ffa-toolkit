"""Fast checks only. The multi-seed experiment is an explicit script invocation."""

from math import isclose, log, sqrt

import numpy as np
import pytest
from scipy.stats import genextreme, pearson3

from scripts.assess_tail_precision import Normal, asymptotic, law, summarize


def test_conditional_density_support_and_direct_survival() -> None:
    q = 4.0
    mu = np.array([-2, 0.1, 2.9, 10.0])
    sf, pdf = law("gev", mu, q)
    np.testing.assert_allclose(sf, genextreme.sf(q, -0.2, loc=mu), rtol=1e-12, atol=0)
    np.testing.assert_allclose(pdf, genextreme.pdf(q, -0.2, loc=mu), rtol=1e-12, atol=0)
    sf, pdf = law("lp3", mu, q)
    y = log(q / 2)
    np.testing.assert_allclose(sf, pearson3.sf(y, -1, loc=mu), rtol=1e-12, atol=0)
    np.testing.assert_allclose(pdf, pearson3.pdf(y, -1, loc=mu) / q, rtol=1e-12, atol=0)


def test_second_moment_and_unusable_stream_refusals() -> None:
    with pytest.raises(ValueError, match="second moment"):
        asymptotic("gev", Normal(3, 0.1), 0.001, 18)
    with pytest.raises(ValueError, match="all streams"):
        summarize(np.array([1.0, 2.0]), np.array([1.0, 0.0]), 1.5, 0.1)


def test_aggregation_distinguishes_error_scales() -> None:
    result = summarize(np.array([1.0, 2.0, 3.0]), np.array([1.0, 1.0, 1.0]), 1.0, 0.5)
    assert result["mean_mcse"] == 1
    assert result["sample_sd"] == 1
    assert result["bias"] == 1
    assert result["within_1.96"] == 2
    assert isclose(result["rmse"], sqrt(5 / 3))
