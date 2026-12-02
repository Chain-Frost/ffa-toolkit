"""Independent fixed-location GP endpoint references, frozen before production changes."""

from math import inf, isclose, nextafter, ulp

import pytest

from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind, ObservationSeries
from ffa_methods.distributions import GeneralizedPareto
from ffa_methods.gp_scale_kernel import FixedLocationGPKernel
from ffa_methods.likelihood import log_likelihood
from ffa_methods.lognormal_posterior import PosteriorBindingError


@pytest.mark.parametrize(
    ("location", "eta", "xi", "flow", "logsf", "logpdf", "sf"),
    [
        (
            0.0,
            0.0,
            -0.1,
            float.fromhex("0x1.3ffffffffffdfp+3"),
            -327.7980419860622230663463194139147027097425,
            -295.0182377874559989400670192726729472861253,
            4.35631410948454756661915200632731668409958e-143,
        ),
        (
            0.0,
            0.0,
            -0.9,
            float.fromhex("0x1.1c71c71c71c51p+0"),
            -36.29226301683891174408363075614747337090023,
            -3.629226301683890368558242734682645154346616,
            1.731691144264438859758607914978463719019147e-16,
        ),
        (
            1.25,
            float.fromhex("0x1.d5240f0e0e078p-1"),
            -0.2,
            float.fromhex("0x1.b7fffffffffc0p+3"),
            -161.6630441719449179695922071983235558663201,
            -130.2467260694300876874489079536767630648892,
            6.174929285035318516130481842991442818568776e-71,
        ),
        (
            0.0,
            0.0,
            -0.01,
            float.fromhex("0x1.8ffffffffffd8p+6"),
            -3280.472986894517662429240959851090335472928,
            -3247.668257025572485122062929931738261184994,
            None,
        ),
    ],
)
def test_endpoint_log_enclosure_and_direct_tail(
    location: float,
    eta: float,
    xi: float,
    flow: float,
    logsf: float,
    logpdf: float,
    sf: float | None,
) -> None:
    # Frozen 180-digit defining-law calculation using exact stored binary64
    # inputs (docs/work/wp06-gp-endpoint-tail.md). No SciPy oracle.
    kernel = FixedLocationGPKernel(GeneralizedPareto(location, eta, xi))
    assert kernel.logsf(flow) == logsf
    assert kernel.logpdf(flow) == logpdf
    if sf is None:
        with pytest.raises(PosteriorBindingError, match="probability"):
            kernel.sf(flow)
    else:
        assert isclose(kernel.sf(flow), sf, rel_tol=2e-13)
        # For the second case the difference between ln(1-S) and -S is
        # itself < 1e-16 relative; both tiny tails must remain nonzero.
        assert isclose(kernel.logcdf(flow), -sf, rel_tol=2e-13)
        assert kernel.logcdf(flow) < 0


def test_preserve_endpoint_guard_and_exact_support() -> None:
    kernel = FixedLocationGPKernel(GeneralizedPareto(0.0, 0.0, -0.25))
    edge = 4.0
    spacing = ulp(nextafter(edge, 0.0))
    for count in (1, 31, 32):
        with pytest.raises(PosteriorBindingError, match="endpoint"):
            kernel.logsf(edge - count * spacing)
    flow = edge - 33 * spacing
    assert kernel.logsf(flow) == -132.9611720328424846546244544895828124141292
    assert isclose(kernel.sf(flow), 1.801758911459073006464354391289789726446541e-58, rel_tol=2e-13)
    for exterior in (edge, nextafter(edge, inf), inf):
        assert kernel.logsf(exterior) == kernel.logpdf(exterior) == -inf
        assert kernel.sf(exterior) == 0.0
        assert kernel.cdf(exterior) == 1.0
    assert kernel.sf(0.0) == kernel.sf(-1.0) == 1.0
    assert kernel.logpdf(0.0) == 0.0
    assert kernel.logpdf(-1.0) == -inf
    with pytest.raises(PosteriorBindingError, match="NaN"):
        kernel.logsf(float("nan"))


@pytest.mark.parametrize(
    ("flow", "sf"),
    [
        (nextafter(1.0, 0.0), 0.2500000000000000555111512312578301026694944),
        (1.0, 0.25),
        (nextafter(1.0, inf), 0.2499999999999998889776975374843582835884773),
    ],
)
def test_conditioning_split(flow: float, sf: float) -> None:
    kernel = FixedLocationGPKernel(GeneralizedPareto(0.0, 0.0, -0.5))
    assert isclose(kernel.sf(flow), sf, rel_tol=2e-15)


@pytest.mark.parametrize("xi", [-(2.0**-1022), 0.0, 2.0**-1022])
def test_near_zero_shape_and_subnormal_standardization(xi: float) -> None:
    kernel = FixedLocationGPKernel(GeneralizedPareto(0.0, 0.0, xi))
    assert kernel.logsf(5.0) == -5.0
    assert isclose(kernel.sf(5.0), 0.006737946999085467096636048423148424, rel_tol=2e-15)
    smallest = nextafter(0.0, 1.0)
    assert kernel.logsf(smallest) == -smallest
    assert kernel.cdf(smallest) == smallest
    unresolved = FixedLocationGPKernel(GeneralizedPareto(0.0, 1.0, xi))
    with pytest.raises(PosteriorBindingError, match="standardized"):
        unresolved.logsf(smallest)


@pytest.mark.parametrize(
    ("xi", "sf", "logpdf"),
    [
        (0.2, 0.02448519270213934888002306961438143689626791, -5.367914800250418819873903019744061145386251),
        (0.0, 0.004086771438464067924291245219497240494250595, -6.416290731874154878829735606229684002508978),
    ],
)
def test_noncancelling_scale_and_location(xi: float, sf: float, logpdf: float) -> None:
    eta = float.fromhex("0x1.d5240f0e0e078p-1")
    kernel = FixedLocationGPKernel(GeneralizedPareto(1.25, eta, xi))
    assert isclose(kernel.sf(15.0), sf, rel_tol=2e-15)
    assert isclose(kernel.logpdf(15.0), logpdf, abs_tol=2e-15, rel_tol=0)
    assert kernel.logpdf(1.25) == -eta


def test_endpoint_exact_and_censored_likelihood() -> None:
    kernel = FixedLocationGPKernel(GeneralizedPareto(0.0, 0.0, -0.1))
    lower = float.fromhex("0x1.3ffffffffffbfp+3")
    upper = float.fromhex("0x1.3ffffffffffdfp+3")
    exposure = ExposureKind.SYSTEMATIC
    series = ObservationSeries(
        annual=(
            AnnualObservation(year=2000, kind=ObservationKind.EXACT, exposure=exposure, value=upper),
            AnnualObservation(year=2001, kind=ObservationKind.LEFT_CENSORED, exposure=exposure, upper_bound=upper),
            AnnualObservation(year=2002, kind=ObservationKind.RIGHT_CENSORED, exposure=exposure, lower_bound=lower),
            AnnualObservation(
                year=2003,
                kind=ObservationKind.INTERVAL_CENSORED,
                exposure=exposure,
                lower_bound=lower,
                upper_bound=upper,
            ),
        ),
        discharge_unit="m3/s",
        year_definition="synthetic calendar year",
    )
    result = log_likelihood(kernel, series)
    reference = (
        -295.0182377874559989400670192726729472861253,
        -4.356314109484547566619152006327316684097278e-143,
        -320.9722895697167579739983947435445131099876,
        -320.9733756181710388048248811347458222374755,
    )
    for term, expected in zip(result.terms, reference, strict=True):
        assert isclose(term.log_value, expected, rel_tol=2e-13, abs_tol=0.0)
    assert isclose(result.log_value, -936.9639029753437957188902951509632826335883, rel_tol=0, abs_tol=4e-13)
