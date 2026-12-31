"""Bounded smooth local-mode and inverse-curvature proposal construction (WP06).

The target and the resulting proposal use the same source coordinates. Coordinate
scales are numerical preconditioners only; no prior, density or Jacobian is changed.
"""

from dataclasses import dataclass, replace
from math import frexp, fsum, isclose, isfinite, ldexp, ulp
from typing import TypeAlias

import numpy as np
import scipy
from numpy.typing import NDArray
from scipy.differentiate import hessian, jacobian
from scipy.linalg import cho_solve, cholesky
from scipy.optimize import minimize

from .importance_sampling import ExplicitNormalProposal, ExplicitPosteriorTarget, SamplingError

Vector: TypeAlias = tuple[float, ...]
Matrix: TypeAlias = tuple[Vector, ...]
Array: TypeAlias = NDArray[np.float64]
PROPOSAL_ALGORITHM = "scipy-bfgs-jacobian-hessian/1"


class ProposalConstructionError(SamplingError):
    """No numerically admitted local Gaussian proposal could be constructed."""


@dataclass(frozen=True, slots=True, kw_only=True)
class CurvatureControls:
    """Explicit scaled SciPy local optimization and differentiation settings."""

    scales: Vector
    initial_step: float
    max_refinements: int
    max_iterations: int
    gradient_tolerance: float
    mode_tolerance: float
    curvature_tolerance: float
    max_condition: float

    def __post_init__(self) -> None:
        if not self.scales or any(not 1e-12 <= value <= 1e12 for value in self.scales):
            msg = "coordinate scales must lie in [1e-12, 1e12]"
            raise ProposalConstructionError(msg)
        if not 1e-6 <= self.initial_step <= 0.1:
            msg = "initial scaled difference step must lie in [1e-6, 0.1]"
            raise ProposalConstructionError(msg)
        if type(self.max_refinements) is not int or not 1 <= self.max_refinements <= 8:
            msg = "difference refinements must be an integer in [1, 8]"
            raise ProposalConstructionError(msg)
        if type(self.max_iterations) is not int or not 1 <= self.max_iterations <= 100:
            msg = "Optimizer iterations must be an integer in [1, 100]"
            raise ProposalConstructionError(msg)
        if not (
            0 < self.gradient_tolerance <= 0.01
            and 0 < self.mode_tolerance <= 0.01
            and 0 < self.curvature_tolerance <= 0.01
            and 1 <= self.max_condition <= 1e8
        ):
            msg = "invalid gradient, mode, curvature or conditioning tolerance"
            raise ProposalConstructionError(msg)


@dataclass(frozen=True, slots=True)
class CurvatureProposalResult:
    """Local numerical result; neither global-mode nor posterior-coverage certification."""

    proposal: ExplicitNormalProposal
    negative_log_hessian: Matrix
    start: Vector
    controls: CurvatureControls
    log_posterior: float
    scaled_gradient_norm: float
    scaled_gradient_error: float
    scaled_curvature_error: float
    scaled_condition: float
    scaled_step: float
    iterations: int
    evaluations: int
    termination: str = "local stationarity and positive resolved curvature"
    gamma: float = 1.0
    algorithm: str = PROPOSAL_ALGORITHM
    scipy_version: str = scipy.__version__


def _norm(matrix: Matrix) -> float:
    return max(fsum(abs(value) for value in row) for row in matrix)


def _max_abs(vector: Vector) -> float:
    return max(abs(value) for value in vector)


@dataclass(slots=True)
class _Objective:
    target: ExplicitPosteriorTarget
    evaluations: int = 0
    spacing: float = 0.0

    def evaluate(self, point: Vector) -> float:
        self.evaluations += 1
        if any(not isfinite(value) for value in point):
            msg = "nonfinite posterior evaluation coordinates"
            raise ProposalConstructionError(msg)
        try:
            likelihood = self.target.log_likelihood(point)
            prior = self.target.log_prior(point)
            value = -fsum((likelihood, prior))
        except (ArithmeticError, ValueError, TypeError) as exc:
            msg = f"posterior density evaluation failed: {exc}"
            raise ProposalConstructionError(msg) from exc
        if not all(isfinite(v) for v in (likelihood, prior, value)):
            msg = "nonfinite posterior density; boundary or invalid target is unsupported"
            raise ProposalConstructionError(msg)
        self.spacing = max(self.spacing, ulp(likelihood), ulp(prior), ulp(value))
        return value


def _source_point(point: Vector, scales: Vector, delta: Vector, *, absolute_tolerance: float) -> Vector:
    """Map a scaled displacement to source coordinates without changing the density."""
    result = tuple(x + scale * d for x, scale, d in zip(point, scales, delta, strict=True))
    for x, y, scale, d in zip(point, result, scales, delta, strict=True):
        if not isfinite(y) or not isclose((y - x) / scale, d, rel_tol=1e-6, abs_tol=absolute_tolerance):
            msg = "coordinate perturbation is not representable at the requested resolution"
            raise ProposalConstructionError(msg)
    return result


def _probe_objective(objective: _Objective, point: Vector, controls: CurvatureControls, delta: Array) -> Array:
    """Adapt scalar posterior callbacks to SciPy's (coordinates, ...)-shaped probes."""
    columns = delta.reshape(len(point), -1)
    # Nested central probes can cancel to a tiny nonzero displacement. Permit
    # rounding only far below the smallest requested stencil scale.
    tolerance = 1e-6 * controls.initial_step / 2 ** (controls.max_refinements + 2)
    values = np.fromiter(
        (
            objective.evaluate(
                _source_point(point, controls.scales, tuple(float(v) for v in column), absolute_tolerance=tolerance)
            )
            for column in columns.T
        ),
        dtype=np.float64,
        count=columns.shape[1],
    )
    return values.reshape(delta.shape[1:])


@dataclass(frozen=True, slots=True)
class _Gradient:
    values: Vector
    error: float
    step: float


def _gradient(objective: _Objective, point: Vector, controls: CurvatureControls) -> _Gradient:
    objective.spacing = 0.0

    def probes(delta: Array) -> Array:
        return _probe_objective(objective, point, controls, delta)

    result = jacobian(
        probes,
        np.zeros(len(point), dtype=np.float64),
        order=4,
        initial_step=controls.initial_step,
        maxiter=controls.max_refinements + 1,
        tolerances={"atol": controls.gradient_tolerance / 8, "rtol": 0.0},
    )
    gradient = np.asarray(result.df, dtype=np.float64)
    error = np.asarray(result.error, dtype=np.float64)
    if not np.all(result.success) or not np.isfinite(gradient).all() or not np.isfinite(error).all():
        msg = "SciPy adaptive differences could not resolve the gradient"
        raise ProposalConstructionError(msg)
    step = controls.initial_step / 2 ** (int(np.max(result.nit)) - 1)
    indicator = float(np.max(error)) + 16 * objective.spacing / step
    if indicator > controls.gradient_tolerance / 4:
        msg = "SciPy adaptive differences could not resolve the gradient"
        raise ProposalConstructionError(msg)
    return _Gradient(tuple(float(v) for v in gradient), indicator, step)


@dataclass(frozen=True, slots=True)
class _Derivatives:
    value: float
    gradient: _Gradient
    hessian: Matrix
    curvature_error: float


def _derivatives(objective: _Objective, point: Vector, controls: CurvatureControls) -> _Derivatives:
    value = objective.evaluate(point)
    gradient = _gradient(objective, point, controls)
    objective.spacing = 0.0
    n = len(point)

    def probes(delta: Array) -> Array:
        return _probe_objective(objective, point, controls, delta)

    # SciPy nests two Jacobians. Halving each initial step keeps the combined
    # probe displacement within the user's requested initial scale.
    step = controls.initial_step / 2
    result = hessian(
        probes,
        np.zeros(n, dtype=np.float64),
        order=4,
        initial_step=step,
        maxiter=controls.max_refinements + 1,
        tolerances={"atol": controls.curvature_tolerance / (100 * n), "rtol": controls.curvature_tolerance / (4 * n)},
    )
    matrix = np.asarray(result.ddf, dtype=np.float64)
    error = np.asarray(result.error, dtype=np.float64)
    if not np.all(result.success) or not np.isfinite(matrix).all() or not np.isfinite(error).all():
        msg = "SciPy adaptive differences could not resolve curvature"
        raise ProposalConstructionError(msg)
    symmetric = (matrix + matrix.T) / 2
    # The Hessian result has no final-step field. Keep a resolution floor at
    # its initial scale, plus asymmetry and SciPy's observed error estimate.
    # These are practical indicators, not certified error bounds.
    indicator = (
        float(np.linalg.norm(error, ord=np.inf))
        + float(np.linalg.norm(matrix - symmetric, ord=np.inf))
        + 32 * n * objective.spacing / step**2
    )
    norm = float(np.linalg.norm(symmetric, ord=np.inf))
    if not isfinite(indicator) or norm <= 0 or indicator > controls.curvature_tolerance * norm:
        msg = "SciPy adaptive differences could not resolve curvature"
        raise ProposalConstructionError(msg)
    return _Derivatives(value, gradient, tuple(tuple(float(v) for v in row) for row in symmetric), indicator)


def _inverse(matrix: Matrix) -> Matrix:
    """Factor the scaled Hessian and solve against the identity using SciPy."""
    n = len(matrix)
    try:
        lower = cholesky(np.asarray(matrix, dtype=np.float64), lower=True)
    except (np.linalg.LinAlgError, ValueError) as exc:
        msg = "negative log-posterior curvature is not positive definite"
        raise ProposalConstructionError(msg) from exc
    try:
        inverse = cho_solve((lower, True), np.eye(n, dtype=np.float64))
    except (np.linalg.LinAlgError, ValueError) as exc:
        msg = "curvature solve is not representable"
        raise ProposalConstructionError(msg) from exc
    if not np.isfinite(inverse).all():
        msg = "curvature solve is not representable"
        raise ProposalConstructionError(msg)
    return tuple(tuple(float(inverse[i, j]) / 2 + float(inverse[j, i]) / 2 for j in range(n)) for i in range(n))


def _checked_inverse(derivatives: _Derivatives, controls: CurvatureControls) -> tuple[Matrix, float]:
    hessian = derivatives.hessian
    inverse = _inverse(hessian)
    inverse_norm = _norm(inverse)
    condition = _norm(hessian) * inverse_norm
    if not isfinite(condition) or condition > controls.max_condition:
        msg = "scaled curvature is ill-conditioned"
        raise ProposalConstructionError(msg)
    if inverse_norm * derivatives.curvature_error >= 0.05:
        msg = "curvature uncertainty is too large to establish positive resolved curvature"
        raise ProposalConstructionError(msg)
    n = len(hessian)
    residual = tuple(
        tuple(fsum(hessian[i][k] * inverse[k][j] for k in range(n)) - float(i == j) for j in range(n)) for i in range(n)
    )
    if _norm(residual) > 1e-7:
        msg = "curvature inverse residual exceeds numerical admission limit"
        raise ProposalConstructionError(msg)
    return inverse, condition


def _stationary(derivatives: _Derivatives, inverse: Matrix, controls: CurvatureControls) -> bool:
    gradient = derivatives.gradient
    displacement = np.asarray(inverse, dtype=np.float64) @ np.asarray(gradient.values, dtype=np.float64)
    return (
        _max_abs(gradient.values) + gradient.error <= controls.gradient_tolerance
        and float(np.max(np.abs(displacement))) + _norm(inverse) * gradient.error <= controls.mode_tolerance
    )


def _source_matrix(matrix: Matrix, scales: Vector, *, covariance: bool) -> Matrix:
    n = len(scales)
    rows: list[list[float]] = [[0.0] * n for _ in scales]
    for i in range(n):
        for j in range(i + 1):
            value = matrix[i][j]
            factor = scales[i] * scales[j]
            converted = value * factor if covariance else value / factor
            if not isfinite(converted) or (value != 0 and converted == 0):
                msg = "source-coordinate curvature or covariance is not representable"
                raise ProposalConstructionError(msg)
            rows[i][j] = rows[j][i] = converted
    return tuple(tuple(row) for row in rows)


def _construct(target: ExplicitPosteriorTarget, start: Vector, controls: CurvatureControls) -> CurvatureProposalResult:
    objective = _Objective(target)
    derivatives = _derivatives(objective, start, controls)
    inverse, condition = _checked_inverse(derivatives, controls)
    point = start
    iterations = 0
    if not _stationary(derivatives, inverse, controls):

        def source_point(scaled: Array) -> Vector:
            return _source_point(
                start, controls.scales, tuple(float(v) for v in scaled), absolute_tolerance=controls.mode_tolerance / 16
            )

        def fun(scaled: Array) -> float:
            return objective.evaluate(source_point(scaled))

        def jac(scaled: Array) -> Array:
            return np.asarray(_gradient(objective, source_point(scaled), controls).values, dtype=np.float64)

        result = minimize(
            fun,
            np.zeros(len(start), dtype=np.float64),
            method="BFGS",
            jac=jac,
            options={
                "maxiter": controls.max_iterations,
                "gtol": min(controls.gradient_tolerance, controls.mode_tolerance / _norm(inverse)) / 2,
                "norm": np.inf,
                "hess_inv0": np.asarray(inverse, dtype=np.float64),
            },
        )
        iterations = int(result.nit)
        if not result.success:
            if iterations >= controls.max_iterations:
                msg = "local SciPy optimizer iteration limit reached without admitted stationarity"
            else:
                msg = f"local SciPy optimizer failed: {result.message}"
            raise ProposalConstructionError(msg)
        point = source_point(np.asarray(result.x, dtype=np.float64))
        # Recompute explicit curvature at the reported mode, never use the
        # optimizer's quasi-Newton inverse approximation as the proposal.
        derivatives = _derivatives(objective, point, controls)
        inverse, condition = _checked_inverse(derivatives, controls)
    if not _stationary(derivatives, inverse, controls):
        msg = "local SciPy optimizer did not attain admitted stationarity"
        raise ProposalConstructionError(msg)
    proposal = ExplicitNormalProposal(
        coordinates=target.coordinates,
        means=point,
        covariance=_source_matrix(inverse, controls.scales, covariance=True),
        source=f"WP06 {PROPOSAL_ALGORITHM}; SciPy {scipy.__version__}; target={target.source}; {start=}; {controls!r}",
    )
    return CurvatureProposalResult(
        proposal=proposal,
        negative_log_hessian=_source_matrix(derivatives.hessian, controls.scales, covariance=False),
        start=start,
        controls=controls,
        log_posterior=-derivatives.value,
        scaled_gradient_norm=_max_abs(derivatives.gradient.values),
        scaled_gradient_error=derivatives.gradient.error,
        scaled_curvature_error=derivatives.curvature_error,
        scaled_condition=condition,
        scaled_step=derivatives.gradient.step,
        iterations=iterations,
        evaluations=objective.evaluations,
    )


def _validate_gamma(gamma: float) -> float:
    try:
        valid = not isinstance(gamma, bool) and isfinite(gamma) and gamma > 0
    except (OverflowError, TypeError) as exc:
        msg = "proposal SD gamma must be a positive finite number"
        raise ProposalConstructionError(msg) from exc
    if not valid:
        msg = "proposal SD gamma must be a positive finite number"
        raise ProposalConstructionError(msg)
    return float(gamma)


def _scaled_covariance(covariance: Matrix, gamma: float) -> Matrix:
    """Scale the admitted source matrix without separately forming gamma squared."""
    if gamma == 1.0:
        return covariance
    fraction, power = frexp(gamma)

    def scale(value: float) -> float:
        if value == 0.0:
            return value
        mantissa, exponent = frexp(value)
        product = mantissa * fraction * fraction
        exponent += 2 * power
        try:
            converted = ldexp(product, exponent)
        except OverflowError as exc:
            msg = "scaled covariance is not representable (overflow)"
            raise ProposalConstructionError(msg) from exc
        if not isfinite(converted) or converted == 0.0:
            msg = "scaled covariance is not representable (overflow or underflow)"
            raise ProposalConstructionError(msg)
        # A nonzero subnormal may still have lost substantial relative precision.
        # Check the mantissa in a normal range so the error test cannot underflow.
        if not isclose(ldexp(converted, -exponent), product, rel_tol=1e-12):
            msg = "scaled covariance loses relative precision"
            raise ProposalConstructionError(msg)
        return converted

    return tuple(tuple(scale(value) for value in row) for row in covariance)


def validate_curvature_inputs(
    target_coordinates: tuple[str, ...],
    starting_point: tuple[tuple[str, float], ...],
    controls: CurvatureControls,
    gamma: float,
) -> tuple[Vector, float]:
    """Check the supplied local proposal settings without evaluating or optimizing a target."""
    gamma = _validate_gamma(gamma)
    coordinates = tuple(name for name, _ in starting_point)
    start = tuple(value for _, value in starting_point)
    if (
        coordinates != target_coordinates
        or not 1 <= len(coordinates) <= 8
        or len(controls.scales) != len(coordinates)
        or any(not name.strip() for name in coordinates)
        or any(not isfinite(value) for value in start)
    ):
        msg = "one to eight finite named start coordinates and matching scales are required in target order"
        raise ProposalConstructionError(msg)
    return start, gamma


def build_curvature_proposal(
    *,
    target: ExplicitPosteriorTarget,
    starting_point: tuple[tuple[str, float], ...],
    controls: CurvatureControls,
    gamma: float = 1.0,
) -> CurvatureProposalResult:
    """Construct a local Gaussian, with explicit SD scaling for newly configured workflows.

    Omission of gamma retains the historical unscaled builder. The scale applies
    only to the admitted source-coordinate covariance, never to the target or
    curvature used by the local optimizer.
    """
    start, gamma = validate_curvature_inputs(target.coordinates, starting_point, controls, gamma)
    try:
        result = _construct(target, start, controls)
        covariance = _scaled_covariance(result.proposal.covariance, gamma)
        try:
            proposal = replace(
                result.proposal,
                covariance=covariance,
                source=f"{result.proposal.source}; proposal SD gamma={gamma!r} (Kuczera 1999, Eq. 17)",
            )
        except SamplingError as exc:
            msg = f"scaled covariance failed proposal admission: {exc}"
            raise ProposalConstructionError(msg) from exc
        return replace(result, proposal=proposal, gamma=gamma)
    except ProposalConstructionError:
        raise
    except (ArithmeticError, SamplingError, ValueError) as exc:
        msg = "proposal construction arithmetic or sampler admission failed"
        raise ProposalConstructionError(msg) from exc
