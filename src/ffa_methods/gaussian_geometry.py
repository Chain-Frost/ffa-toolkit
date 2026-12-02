"""Shared float64 Gaussian geometry for source-coordinate priors and proposals."""

from collections.abc import Sequence
from dataclasses import dataclass, field
from math import fsum, hypot, inf, isfinite, log, pi, sqrt, ulp
from typing import cast

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import cholesky, eigvalsh, solve_triangular

# Scale-independent admission, not a certified density error bound.
# The condition cap is consistent with the existing curvature control maximum.
_MIN_EIGENVALUE_RATIO = 1e-8
_MAX_INNOVATION_SPACING = 1e-6


@dataclass(frozen=True, slots=True)
class GaussianGeometry:
    """Cache a Cholesky factor of the correlation matrix, not an inverse covariance."""

    deviations: tuple[float, ...]
    lower: NDArray[np.float64] = field(repr=False, compare=False)
    log_normalizer: float
    minimum_eigenvalue: float

    @classmethod
    def from_covariance(cls, covariance: tuple[tuple[float, ...], ...]) -> "GaussianGeometry":
        n = len(covariance)
        if not n or any(len(row) != n or any(not isfinite(value) for value in row) for row in covariance):
            msg = "covariance must be a finite square matrix"
            raise ValueError(msg)
        if any(covariance[i][j] != covariance[j][i] for i in range(n) for j in range(i)):
            msg = "covariance must be exactly symmetric"
            raise ValueError(msg)
        if any(covariance[i][i] <= 0 for i in range(n)):
            msg = "covariance must be positive definite"
            raise ValueError(msg)

        deviations = tuple(sqrt(covariance[i][i]) for i in range(n))
        scales = np.asarray(deviations, dtype=np.float64)
        matrix = np.asarray(covariance, dtype=np.float64)
        # Divide by the smaller scale first to avoid premature loss of a
        # correlation and avoid overflowing or underflowing scale products.
        small = np.minimum(scales[:, None], scales[None, :])
        large = np.maximum(scales[:, None], scales[None, :])
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            correlation = matrix / small / large
        np.fill_diagonal(correlation, 1.0)
        if not np.all(np.isfinite(correlation)) or np.any((matrix != 0) & (correlation == 0)):
            msg = "covariance scale normalization is not numerically resolved"
            raise ValueError(msg)

        try:
            eigenvalues = eigvalsh(correlation, check_finite=False)
            minimum, maximum = float(eigenvalues[0]), float(eigenvalues[-1])
            if not (isfinite(minimum) and isfinite(maximum) and minimum > _MIN_EIGENVALUE_RATIO * maximum):
                msg = "covariance must be positive definite and numerically well-conditioned in correlation coordinates"
                raise ValueError(msg)
            lower = cast(NDArray[np.float64], cholesky(correlation, lower=True, check_finite=False))
        except np.linalg.LinAlgError as exc:
            msg = "covariance must be positive definite with a resolved Cholesky factor"
            raise ValueError(msg) from exc

        normalizer = -0.5 * n * log(2.0 * pi) - fsum(
            log(sd) + log(float(lower[i, i])) for i, sd in enumerate(deviations)
        )
        lower.setflags(write=False)
        return cls(deviations, lower, normalizer, minimum)

    def logpdf(self, means: tuple[float, ...], values: Sequence[float]) -> float:
        """Evaluate the stored vector using the same scaled factor as drawing."""
        standardized: list[float] = []
        for value, mean, sd in zip(values, means, self.deviations, strict=True):
            difference = value - mean
            # An overflowing subtraction can still have a finite scaled residual.
            standardized.append(difference / sd if isfinite(difference) else value / sd - mean / sd)
        if any(not isfinite(value) for value in standardized):
            return -inf
        if len(standardized) == 1:
            radius = abs(standardized[0])
        else:
            whitened = solve_triangular(
                self.lower, np.asarray(standardized, dtype=np.float64), lower=True, check_finite=False
            )
            radius = hypot(*(float(value) for value in whitened))
        # Form Q/2 directly: Q itself need not fit in binary64.
        return self.log_normalizer - (0.5 * radius) * radius

    def check_sampling_resolution(self, magnitudes: tuple[float, ...]) -> None:
        """Screen storage spacing across all coordinates in innovation units."""
        # ||L^-1||_2 = 1/sqrt(lambda_min). Full ULPs rather than half
        # are conservative for rounding a stored coordinate.
        if any(not isfinite(value) for value in magnitudes) or (
            hypot(*(ulp(value) / sd for value, sd in zip(magnitudes, self.deviations, strict=True)))
            > _MAX_INNOVATION_SPACING * sqrt(self.minimum_eigenvalue)
        ):
            msg = "proposal coordinate resolution is inadequate for Gaussian innovations"
            raise ValueError(msg)

    def sampling_limits(self, means: tuple[float, ...]) -> tuple[float, ...]:
        """Check an eight-marginal-SD neighborhood; check larger actual draws too."""
        limits = tuple(abs(mean) + 8.0 * sd for mean, sd in zip(means, self.deviations, strict=True))
        self.check_sampling_resolution(limits)
        return limits

    def draw(self, means: tuple[float, ...], normals: tuple[float, ...]) -> tuple[float, ...]:
        """Transform independent standard Normals without changing the RNG stream."""
        if len(normals) == 1:
            return (means[0] + self.deviations[0] * normals[0],)
        correlated = self.lower @ np.asarray(normals, dtype=np.float64)
        return tuple(
            mean + sd * float(value) for mean, sd, value in zip(means, self.deviations, correlated, strict=True)
        )
