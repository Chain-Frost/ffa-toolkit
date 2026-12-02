"""Independent defining-law regressions for supplied Gaussian covariance (#121).

The determinant oracle uses cofactor expansion, not production Cholesky or LDL.
All inputs are the exact dyadic values of the stored binary64 entries.
"""

import json
from decimal import Context, Decimal, localcontext
from fractions import Fraction
from math import inf, log, log1p, nextafter, ulp
from pathlib import Path
from sys import float_info
from typing import cast

import pytest

from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.priors import CoordinateTransform, JointGaussianPrior, LegacyPriorMode, PriorEvidenceError
from tests.numeric_assertions import near

Matrix = tuple[tuple[float, ...], ...]
ExactMatrix = tuple[tuple[Fraction, ...], ...]
EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _exact(matrix: Matrix) -> ExactMatrix:
    return tuple(tuple(Fraction(value) for value in row) for row in matrix)


def _determinant(matrix: ExactMatrix) -> Fraction:
    if not matrix:
        return Fraction(1)
    return sum(
        (
            (-1) ** j * value * _determinant(tuple(row[:j] + row[j + 1 :] for row in matrix[1:]))
            for j, value in enumerate(matrix[0])
            if value
        ),
        Fraction(0),
    )


def _leading_minors(matrix: ExactMatrix) -> tuple[Fraction, ...]:
    return tuple(_determinant(tuple(row[:k] for row in matrix[:k])) for k in range(1, len(matrix) + 1))


def _defining_logpdf(matrix: Matrix, means: tuple[float, ...], values: tuple[float, ...]) -> float:
    exact = _exact(matrix)
    determinant = _determinant(exact)
    assert determinant > 0
    residual = tuple(Fraction(value) - Fraction(mean) for value, mean in zip(values, means, strict=True))
    # det([C r; r^T 0]) = -det(C) * r^T C^-1 r, independently of any factor.
    augmented = (
        *(row + (value,) for row, value in zip(exact, residual, strict=True)),
        residual + (Fraction(0),),
    )
    quadratic = -_determinant(augmented) / determinant
    with localcontext(Context(prec=100)):
        pi = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
        log_det = (Decimal(determinant.numerator) / Decimal(determinant.denominator)).ln()
        q = Decimal(quadratic.numerator) / Decimal(quadratic.denominator)
        return float(-(len(matrix) * (2 * pi).ln() + log_det + q) / 2)


def _prior(matrix: Matrix, means: tuple[float, ...] | None = None) -> JointGaussianPrior:
    return JointGaussianPrior(
        coordinates=tuple(f"coordinate_{i}" for i in range(len(matrix))),
        means=means if means is not None else (0.0,) * len(matrix),
        covariance=matrix,
        mode=LegacyPriorMode.SUPPLIED,
        source="synthetic exact covariance fixture",
    )


def _embedded_pair(n: int, i: int, j: int, d: float) -> Matrix:
    rows = [[float(k == m) for m in range(n)] for k in range(n)]
    rows[i][i] = rows[i][j] = rows[j][i] = 2.0
    rows[j][j] = d
    return tuple(tuple(row) for row in rows)


@pytest.mark.parametrize("n", range(3, 9))
@pytest.mark.parametrize("d", [2.0, nextafter(2.0, 0.0)])
def test_embedded_singular_or_indefinite_covariance_is_refused(n: int, d: float) -> None:
    for i, j in ((0, n - 1), (n - 2, n - 1)):
        matrix = _embedded_pair(n, i, j, d)
        minors = _leading_minors(_exact(matrix))
        assert minors[-1] == 2 * Fraction(d) - 4
        assert minors[-1] <= 0
        with pytest.raises(PriorEvidenceError, match="positive definite"):
            _prior(matrix)


@pytest.mark.parametrize(
    "matrix",
    [
        ((1.0, 0.5), (nextafter(0.5, inf), 1.0)),
        ((1.0, 0.0), (ulp(0.0), 1.0)),
        ((1.0, 0.0, 0.0), (0.0, 2.0, 0.5), (0.0, nextafter(0.5, inf), 2.0)),
    ],
)
def test_no_approximate_covariance_symmetry(matrix: Matrix) -> None:
    with pytest.raises(PriorEvidenceError, match="symmetric"):
        _prior(matrix)


@pytest.mark.parametrize("n", range(2, 9))
def test_positive_nearly_dependent_covariance_is_refused(n: int) -> None:
    for i, j in ((0, n - 1), (n - 2, n - 1)):
        matrix = _embedded_pair(n, i, j, nextafter(2.0, inf))
        assert all(minor > 0 for minor in _leading_minors(_exact(matrix)))
        with pytest.raises(PriorEvidenceError, match="well-conditioned"):
            _prior(matrix)


@pytest.mark.parametrize(
    ("matrix", "values"),
    [
        (
            ((2.0**900, 0.5, 0.0), (0.5, 2.0**-900, 0.0), (0.0, 0.0, 2.0)),
            (2.0**450, -(2.0**-450), 1.0),
        ),
        (
            ((1.0, 0.0, 0.0), (0.0, 5 * ulp(0.0), 2 * ulp(0.0)), (0.0, 2 * ulp(0.0), ulp(0.0))),
            (0.0, 0.0, 0.0),
        ),
        (((4.0, 1.0, -0.5), (1.0, 3.0, 0.75), (-0.5, 0.75, 2.0)), (1.0, -0.5, 1.5)),
    ],
)
def test_mixed_scale_and_dense_density(matrix: Matrix, values: tuple[float, ...]) -> None:
    assert all(minor > 0 for minor in _leading_minors(_exact(matrix)))
    prior = _prior(matrix)
    expected = _defining_logpdf(matrix, prior.means, values)
    assert near(prior.logpdf(values), expected, abs_tol=2e-12, rel_tol=2e-14)


@pytest.mark.parametrize(
    ("matrix", "means", "values"),
    [
        (((1.0,),), (0.0,), (1.5e154,)),
        (((float_info.max,),), (-9.5e307,), (9.5e307,)),
        (((1.0, 0.5), (0.5, 1.0)), (0.0, 0.0), (1.5e154, 0.75e154)),
        (((1.0,),), (0.0,), (2e154,)),
    ],
)
def test_final_log_density_not_premature_residual_or_quadratic_overflow(
    matrix: Matrix, means: tuple[float, ...], values: tuple[float, ...]
) -> None:
    prior = _prior(matrix, means)
    expected = _defining_logpdf(matrix, means, values)
    actual = prior.logpdf(values)
    if expected == -inf:
        assert actual == -inf
    else:
        assert near(actual, expected, abs_tol=2e-12, rel_tol=2e-14)


def test_three_coordinate_prior_retains_source_jacobians() -> None:
    matrix = ((4.0, 1.0, -0.5), (1.0, 3.0, 0.75), (-0.5, 0.75, 2.0))
    prior = _prior(matrix, (1.0, 0.25, -0.25))
    raw = (2.0, 0.75, 0.2)
    source = (raw[0], log(raw[1]), log(raw[2]) - log1p(-raw[2]))
    expected = _defining_logpdf(matrix, prior.means, source) - log(raw[1]) - log(raw[2]) - log1p(-raw[2])
    actual = prior.logpdf_in_evaluator_coordinates(
        raw,
        transformations=(
            CoordinateTransform.IDENTITY,
            CoordinateTransform.RAW_POSITIVE_TO_LOG,
            CoordinateTransform.PROBABILITY_TO_LOGIT,
        ),
    )
    assert near(actual, expected, abs_tol=2e-12, rel_tol=2e-14)


def test_density_only_prior_does_not_require_resolvable_sampling_innovations() -> None:
    # Independent U review of #106: a draw loses the first innovation on storage,
    # but the density at this stored vector still has a well-defined exact law.
    # A well-conditioned covariance with the same unresolved mean remains
    # a valid density-only prior. The original ill-conditioned U1 pair
    # is now covered by the separate condition-admission regression.
    matrix = ((2.0, 0.5), (0.5, 2.0))
    means = (3 * 2.0**51, 0.0)
    values = (means[0], 0.3535534011299859)
    prior = _prior(matrix, means)
    expected = _defining_logpdf(matrix, means, values)
    assert near(prior.logpdf(values), expected, abs_tol=2e-12, rel_tol=2e-14)


def test_dense_covariance_permutation_preserves_defining_density() -> None:
    matrix = ((4.0, 1.0, -0.5), (1.0, 3.0, 0.75), (-0.5, 0.75, 2.0))
    means = (1.0, 0.25, -0.25)
    values = (2.0, 0.75, 0.2)
    expected = _defining_logpdf(matrix, means, values)
    for order in ((0, 1, 2), (2, 1, 0), (1, 2, 0)):
        permuted = tuple(tuple(matrix[i][j] for j in order) for i in order)
        prior = _prior(permuted, tuple(means[i] for i in order))
        assert all(minor > 0 for minor in _leading_minors(_exact(permuted)))
        assert near(prior.logpdf(tuple(values[i] for i in order)), expected, abs_tol=2e-12, rel_tol=2e-14)


def test_exact_power_of_two_coordinate_scaling_retains_density_jacobian() -> None:
    matrix = ((4.0, 1.0, -0.5), (1.0, 3.0, 0.75), (-0.5, 0.75, 2.0))
    means = (1.0, 0.25, -0.25)
    values = (2.0, 0.75, 0.5)
    scales = (2.0**450, 2.0**-450, 2.0**100)
    scaled = tuple(tuple(matrix[i][j] * scales[i] * scales[j] for j in range(3)) for i in range(3))
    prior = _prior(scaled, tuple(v * scale for v, scale in zip(means, scales, strict=True)))
    stored = tuple(v * scale for v, scale in zip(values, scales, strict=True))
    assert all(minor > 0 for minor in _leading_minors(_exact(scaled)))
    expected = _defining_logpdf(matrix, means, values) - sum(log(scale) for scale in scales)
    assert near(prior.logpdf(stored), expected, abs_tol=2e-12, rel_tol=2e-14)


def _estimated_settings() -> dict[str, object]:
    return cast(dict[str, object], json.loads((EXAMPLES / "bayesian-estimated-settings.json").read_bytes()))


def test_settings_parser_still_refuses_three_coordinate_covariance() -> None:
    settings = _estimated_settings()
    prior = cast(dict[str, object], settings["prior"])
    prior.update(
        coordinates=["lognormal.mean_loge_flow", "lognormal.loge_sd_loge_flow", "third"],
        means=[0.0, 0.0, 0.0],
        covariance=[[1.0, 0.0, 0.0], [0.0, 2.0, 2.0], [0.0, 2.0, 2.0]],
    )
    with pytest.raises(ValueError, match="coordinates must be an array of at most 2 entries"):
        calculate_from_bytes((EXAMPLES / "bayesian-fixed-ams.csv").read_bytes(), json.dumps(settings).encode())


def test_estimated_lognormal_settings_refuse_approximate_symmetry_before_solving() -> None:
    settings = _estimated_settings()
    prior = cast(dict[str, object], settings["prior"])
    prior["covariance"] = [[0.16, 0.01], [nextafter(0.01, inf), 0.0144]]
    with pytest.raises(PriorEvidenceError, match="symmetric"):
        calculate_from_bytes((EXAMPLES / "bayesian-fixed-ams.csv").read_bytes(), json.dumps(settings).encode())
