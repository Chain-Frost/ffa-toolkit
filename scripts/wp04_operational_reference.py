"""Independent original reference calculations for the frozen WP04 synthetic audit."""

from dataclasses import dataclass
from math import comb, expm1, fsum, lgamma, log, pi, sqrt
from random import Random

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True, slots=True)
class Proportion:
    events: int
    total: int
    estimate: float | None
    lower: float | None
    upper: float | None


def wilson(events: int, total: int) -> Proportion:
    """Marginal two-sided 95% score interval, undefined for an empty denominator."""
    if not 0 <= events <= total:
        msg = "events must be between zero and total"
        raise ValueError(msg)
    if total == 0:
        return Proportion(events, total, None, None, None)
    p = events / total
    z = 1.959963984540054
    denominator = 1 + z**2 / total
    center = (p + z**2 / (2 * total)) / denominator
    half_width = z * sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denominator
    return Proportion(events, total, p, max(0.0, center - half_width), min(1.0, center + half_width))


def arr_quantile(f: float, shape: float, location: float = 20.0, scale: float = 1.0) -> float:
    """ARR sign convention, independently evaluated with the Gumbel limit."""
    reduced = log(-log(f))
    return location - scale * (expm1(shape * reduced) / shape if shape else reduced)


def synthetic_record(rng: Random, n: int, shape: float) -> tuple[float, ...]:
    return tuple(arr_quantile(max(rng.random(), 2**-53), shape) for _ in range(n))


def regular_record(n: int) -> tuple[float, ...]:
    return tuple(arr_quantile((i - 0.35) / (n + 0.3), 0.0) for i in range(1, n + 1))


def choose(n: int, k: int) -> int:
    return comb(n, k) if 0 <= k <= n else 0


def rank_weight(n: int, h: int, r: int, i: int) -> float:
    """Direct signed ordered-subset rank weights, not production gap weights."""
    return sum(
        (-1) ** j * comb(r - 1, j) * choose(i, h + r - j - 1) * choose(n - 1 - i, j)
        for j in range(r)
    ) / (r * comb(n, h + r))


def rank_moments(record: tuple[float, ...], h: int) -> tuple[float, ...]:
    ordered = sorted(record)
    return tuple(
        fsum(x * rank_weight(len(record), h, r, i) for i, x in enumerate(ordered))
        for r in range(1, 5)
    )


def maximum_mean(shape: float, size: int) -> float:
    """Mean of a maximum via the GEV CDF raised to an integer power."""
    if shape == 0:
        return 0.5772156649015329 + log(size)
    # Series for log Gamma(1+k) near zero avoids cancellation in lgamma(1+k)/k.
    if abs(shape) < 1e-4:
        log_gamma = shape * (
            -0.5772156649015329 + shape * (pi**2 / 12 + shape * (-1.2020569031595942 / 3 + shape * pi**4 / 360))
        )
    else:
        log_gamma = lgamma(1 + shape)
    return -expm1(log_gamma - shape * log(size)) / shape


def population_moments(shape: float, h: int) -> tuple[float, ...]:
    """Independent expansion of the order-statistic CDF into expected maxima."""
    maxima = {m: maximum_mean(shape, m) for m in range(1, h + 5)}

    def expected_order(rank: int, size: int) -> float:
        return fsum(
            comb(size, j) * (-1) ** k * comb(size - j, k) * maxima[j + k]
            for j in range(rank, size + 1)
            for k in range(size - j + 1)
        )

    return tuple(
        fsum((-1) ** j * comb(r - 1, j) * expected_order(h + r - j, h + r) for j in range(r)) / r
        for r in range(1, 5)
    )


@dataclass(frozen=True, slots=True)
class CandidateReference:
    sample_skew: float
    sample_kurtosis: float
    fitted_skew: float
    fitted_kurtosis: float
    point: float


def candidate_reference(record: tuple[float, ...], h: int, shape: float) -> CandidateReference:
    """Evaluate the fit at its reported shape, independently checking skew matching."""
    first, second, third, fourth = rank_moments(record, h)
    u1, u2, u3, u4 = population_moments(shape, h)
    scale = second / u2
    location = first - scale * u1
    return CandidateReference(third / second, fourth / second, u3 / u2, u4 / u2, arr_quantile(0.9, shape, location, scale))


def same_draw_variance(n: int, shape: float, h: int, seed: int) -> float:
    """Same PCG64 draws, independent rank algebra and sample Schur complement."""
    rng = np.random.Generator(np.random.PCG64(seed))
    weights: NDArray[np.float64] = np.asarray(
        [[rank_weight(n, h, r, i) for r in (2, 3, 4)] for i in range(n)], dtype=np.float64
    )
    all_ratios: list[NDArray[np.float64]] = []
    for _ in range(20):
        uniforms = rng.random((10_000, n))
        reduced = np.log(-np.log(np.maximum(uniforms, 2**-53)))
        peaks = -np.expm1(shape * reduced) / shape if shape else -reduced
        peaks.sort(axis=1)
        moments = peaks @ weights
        all_ratios.append(moments[:, 1:] / moments[:, :1])
    covariance = np.cov(np.concatenate(all_ratios), rowvar=False, ddof=1)
    return float(covariance[1, 1] - covariance[0, 1] ** 2 / covariance[0, 0])


def endpoint_reference(draws: list[float], p: float) -> tuple[float, float, float] | None:
    """Type-7 endpoint and exact binomial rank construction for one F (alpha=.0125)."""
    ordered = sorted(draws)
    n = len(ordered)
    cumulative = 0.0
    left, right = None, None
    for k in range(n + 1):
        cumulative += comb(n, k) * p**k * (1 - p) ** (n - k)
        if left is None and cumulative >= 0.0125:
            left = k - 1
        if cumulative >= 0.9875:
            right = k
            break
    if left is None or right is None or left < 0 or right >= n:
        return None
    index = (n - 1) * p
    lower = int(index)
    fraction = index - lower
    point = ordered[lower] * (1 - fraction) + ordered[min(lower + 1, n - 1)] * fraction
    return point, ordered[left], ordered[right]
