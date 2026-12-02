"""Stable float64 natural-log coordinates for the continuous log-flow kernels."""

import math
import sys


def log_ratio(flow: float, reference: float) -> float:
    """Compute ln(Q/R) without subtracting nearly equal logarithms."""
    if flow == math.inf:
        return math.inf
    ratio = flow / reference
    if 0.5 <= ratio <= 2.0:
        # In this range subtraction of the positive stored floats is exact.
        return math.log1p((flow - reference) / reference)
    if sys.float_info.min <= ratio < math.inf:
        return math.log(ratio)
    # Avoid underflow/overflow of the ratio. Here the logarithms are far apart.
    return math.log(flow) - math.log(reference)


def centered_log_coordinate(flow: float, reference: float, mean: float = 0.0, eta: float = 0.0) -> float:
    """Standardize the log ratio, refusing unresolved central cancellation."""
    if flow == math.inf:
        return math.inf
    scale = math.exp(eta)
    if scale < sys.float_info.min:
        msg = "lognormal standard deviation is below the normal float64 range"
        raise ValueError(msg)
    value = log_ratio(flow, reference)
    residual = value - mean
    # A rounded logarithm can erase the residual when its resolution is
    # material relative to the SD. Do not pretend such central scores are known.
    # The exact identity Q == R has no logarithm rounding uncertainty.
    if flow != reference and abs(residual) <= 8 * scale and math.ulp(value) > 1e-6 * scale:
        msg = "lognormal central coordinate is ill-conditioned at float64 precision"
        raise ValueError(msg)
    return residual / scale


def scaled_discharge(reference: float, mean: float, *, eta: float = 0.0, score: float = 0.0) -> float:
    """Evaluate R exp(mu + sigma*z) without premature exponential overflow/underflow."""
    shift = math.exp(eta) * score if score else 0.0
    exponent = mean + shift
    if exponent > 1500:
        return math.inf
    if exponent < -1500:
        return 0.0
    if score and math.ulp(shift) > 1e-6:
        msg = "lognormal inverse coordinate is ill-conditioned at float64 precision"
        raise ValueError(msg)
    if abs(exponent) <= 700:
        return reference * math.exp(exponent)
    # Split an extreme exponential into normal finite factors. The
    # intermediate products move monotonically towards the final discharge.
    factor = math.exp(exponent / 4)
    return (((reference * factor) * factor) * factor) * factor
