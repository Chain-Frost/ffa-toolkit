"""Independent checks for the WP04 operational-audit references and gate summaries."""

from itertools import combinations
from math import comb, fsum, isclose, log
from random import Random

import pytest

from ffa_methods.estimators.gev_lh import fit_gev_lh
from ffa_methods.estimators.parametric_bootstrap import BootstrapSettings
from scripts.wp04_operational_checks import Score, independent_score, prefix_endpoints
from scripts.wp04_operational_reference import (
    candidate_reference,
    endpoint_reference,
    population_moments,
    rank_moments,
    regular_record,
    synthetic_record,
    wilson,
)


def test_wilson_zero_and_empty_denominators() -> None:
    empty = wilson(0, 0)
    assert empty.estimate is empty.lower is empty.upper is None
    zero = wilson(0, 100)
    assert zero.lower is not None
    assert isclose(zero.lower, 0.0, rel_tol=0, abs_tol=1e-15)
    assert zero.upper is not None
    assert isclose(zero.upper, 0.0369934982069857, rel_tol=1e-6)
    lower = wilson(34, 100).lower
    assert lower is not None
    assert isclose(lower, 0.254615, rel_tol=0, abs_tol=1e-6)
    with pytest.raises(ValueError, match="events must"):
        wilson(2, 1)


@pytest.mark.parametrize("h", range(5))
def test_rank_moments_against_exhaustive_subsets(h: int) -> None:
    record = (1.0, 2.0, 3.0, 5.0, 8.0, 13.0, 21.0, 34.0)
    expected = [
        fsum(
            fsum((-1) ** j * comb(r - 1, j) * subset[h + r - j - 1] for j in range(r)) / r
            for subset in combinations(record, h + r)
        )
        / comb(len(record), h + r)
        for r in range(1, 5)
    ]
    assert all(isclose(a, b, rel_tol=0, abs_tol=1e-12) for a, b in zip(rank_moments(record, h), expected, strict=True))


def test_gumbel_population_moments() -> None:
    expected = (0.5772156649015329, log(2), 2 * log(3) - 3 * log(2), 5 * log(4) - 10 * log(3) + 6 * log(2))
    assert all(
        isclose(a, b, rel_tol=0, abs_tol=1e-13) for a, b in zip(population_moments(0.0, 0), expected, strict=True)
    )
    for shape in (-1e-8, 1e-8):
        assert all(
            isclose(a, b, rel_tol=0, abs_tol=1e-7) for a, b in zip(population_moments(shape, 0), expected, strict=True)
        )


@pytest.mark.parametrize("h", range(5))
def test_candidate_reference_at_reported_shape(h: int) -> None:
    record = regular_record(50)
    fit = fit_gev_lh(record, shift=h)
    ref = candidate_reference(record, h, fit.shape)
    assert isclose(ref.sample_skew, ref.fitted_skew, rel_tol=0, abs_tol=1e-9)
    assert isclose(ref.point, fit.quantile(0.9), rel_tol=0, abs_tol=1e-8)


def test_endpoint_gate_order_and_type7() -> None:
    assert endpoint_reference([0.0, 1.0, 2.0, 3.0], 0.1) is None
    draws = [float(i) for i in range(24)]
    endpoint = endpoint_reference(draws, 0.25)
    assert endpoint is not None
    assert endpoint[0] == 5.75
    assert endpoint[1:] == (1.0, 11.0)
    assert prefix_endpoints(draws[:3], BootstrapSettings(4, 42, 0.8, 0.0, 1.0))["status"] == "failure_fraction"
    assert prefix_endpoints(draws[:4], BootstrapSettings(4, 42, 0.8, 0.0, 1.0))["status"] == "endpoint_count"
    assert prefix_endpoints(draws, BootstrapSettings(24, 42, 0.5, 0.25, 0.1))["status"] == "endpoint_precision"
    assert prefix_endpoints(draws, BootstrapSettings(24, 42, 0.5, 0.25, 10.0))["status"] == "completed"


def test_fitted_domain_refusal_retains_all_candidate_shapes() -> None:
    rng = Random(2026120100 + 10 * 30 + 2)  # noqa: S311  # Frozen audit stream.
    values = synthetic_record(rng, 30, 0.3)
    score, rows = independent_score(values, 20261128, 1.96)
    assert score == Score("domain", None)
    assert [row["h"] for row in rows] == list(range(5))
    k3, k4 = rows[3]["shape"], rows[4]["shape"]
    assert isinstance(k3, float)
    assert isclose(k3, 0.6415721295844794, rel_tol=0, abs_tol=1e-10)
    assert isinstance(k4, float)
    assert isclose(k4, 0.7128094235530067, rel_tol=0, abs_tol=1e-10)
