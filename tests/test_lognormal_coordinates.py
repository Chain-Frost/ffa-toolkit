"""Independent issue #96 regression vectors for stable float64 coordinates."""

import math

import pytest

from ffa_methods.distributions import LogCoordinates, Lognormal


@pytest.mark.parametrize(
    ("reference", "flow", "mu", "eta", "cdf", "sf", "logcdf", "logsf", "logpdf"),
    [
        (
            100.0,
            math.nextafter(100.0, math.inf),
            0.0,
            math.log(1e-16),
            0.92235404344992,
            0.07764595655008,
            -0.08082613406779084,
            -2.5555958035046396,
            30.30751081002907,
        ),
        (
            1e100,
            math.nextafter(1e100, math.inf),
            0.0,
            math.log(1e-16),
            0.9739719114339013,
            0.02602808856609874,
            -0.02637281411898662,
            -3.6485789946312477,
            -196.2230675571153,
        ),
        (
            5e-324,
            1e308,
            1453.0,
            0.0,
            0.737703214489652,
            0.262296785510348,
            -0.30421368365301843,
            -1.3382786471964192,
            -710.3175736531448,
        ),
        (1.0, 1.0, 38.0, 0.0, 2.88542835e-316, 1.0, -726.5572160188201, -2.88542835e-316, -722.9189385332047),
    ],
)
def test_direct_tails_and_density(
    reference: float,
    flow: float,
    mu: float,
    eta: float,
    cdf: float,
    sf: float,
    logcdf: float,
    logsf: float,
    logpdf: float,
) -> None:
    law = Lognormal(LogCoordinates(mu, eta, reference_discharge=reference))
    for actual, target in (
        (law.cdf(flow), cdf),
        (law.sf(flow), sf),
        (law.logcdf(flow), logcdf),
        (law.logsf(flow), logsf),
    ):
        if reference == 5e-324:
            # This ratio overflows by hundreds of orders of magnitude. The
            # separate logarithms have spacings of order 1e-13; their rounding
            # propagates through the centered score. This is a practical
            # absolute-error check for this extreme-range fallback only.
            assert math.isclose(actual, target, rel_tol=0.0, abs_tol=4e-13)
        else:
            # Original independent material-defect tolerances, unchanged.
            spacings = 1 if abs(target) < 1e-307 else 8
            assert abs(actual - target) <= spacings * math.ulp(target)
    assert abs(law.logpdf(flow) - logpdf) <= 2 * math.ulp(logpdf)


@pytest.mark.parametrize(
    ("reference", "mu", "expected"),
    [
        (1e100, 0.0, "0x1.249ad2594c37dp+332"),
        (1.0, -745.05, "0x0.0000000000001p-1022"),
        (1e-300, 1000.0, "0x1.158d3878a2f84p+446"),
        (1e300, -1000.0, "0x1.d83e5fa0f1bd0p-447"),
        (5e-324, 1450.0, "0x1.e04e460d5f564p+1017"),
        (1e308, -1450.0, "0x0.0000000000026p-1022"),
    ],
)
def test_median_scales_in_discharge_units(reference: float, mu: float, expected: str) -> None:
    law = Lognormal(LogCoordinates(mu, 0.0, reference_discharge=reference))
    target = float.fromhex(expected)
    assert law.ppf(0.5) == law.isf(0.5)
    if mu == 0 or target < 1e-307:
        # Preserve the material reference-identity and subnormal regressions.
        assert law.ppf(0.5) == target
    else:
        # Extreme exponential scaling uses four finite products; permit their
        # ordinary rounding, not a relative tolerance hundreds of ULPs wide.
        assert abs(law.ppf(0.5) - target) <= 4 * math.ulp(target)


def test_ill_conditioned_inverse_is_refused() -> None:
    # The retained independent answer is 0x1.f3c833173b67cp+1; rounded
    # float64 scores cannot resolve that cancellation. Do not return a guess.
    kernel = Lognormal(LogCoordinates(-1.281551565544605e16, math.log(1e16), reference_discharge=2.5))
    with pytest.raises(ValueError, match="inverse coordinate is ill-conditioned"):
        kernel.ppf(0.9)
    with pytest.raises(ValueError, match="inverse coordinate is ill-conditioned"):
        kernel.isf(1 - 0.9)


def test_ill_conditioned_forward_centering_is_refused() -> None:
    # The retained independent CDF is 0.5916939757887646, not 0.5.
    kernel = Lognormal(LogCoordinates(math.log(2.0), math.log(1e-16)))
    with pytest.raises(ValueError, match="central coordinate is ill-conditioned"):
        kernel.cdf(2.0)


def test_subnormal_standard_deviation_is_refused() -> None:
    # Distinct from a representable subnormal discharge at ordinary SD.
    with pytest.raises(ValueError, match="standard deviation is below the normal float64 range"):
        Lognormal(LogCoordinates(5e-324, -745.05))


@pytest.mark.parametrize("base", [math.e, 10.0, 4.0])
def test_unchanged_reference_preserves_exact_source_coordinates(base: float) -> None:
    # The non-e base can otherwise round the source mean during the natural-log round-trip.
    coordinates = LogCoordinates(float.fromhex("0x1.8000000000002p+0"), -0.2, base=base, reference_discharge=7.0)
    assert coordinates.with_reference(7.0) is coordinates


@pytest.mark.parametrize("reference", [0.0, -1.0, math.inf, math.nan])
def test_reference_conversion_still_rejects_invalid_reference(reference: float) -> None:
    coordinates = LogCoordinates(1.5, -0.2, base=4.0, reference_discharge=7.0)
    with pytest.raises(ValueError, match="reference_discharge must be finite and positive"):
        coordinates.with_reference(reference)
