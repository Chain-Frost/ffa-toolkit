"""Independent finite-box and omitted-tail checks for estimated-scale references."""

from dataclasses import replace
from decimal import Decimal, FloatOperation, localcontext
from math import exp, inf

import pytest

from ffa_methods.censored_reference import CensoredReferenceError, CensorEvent, ReferenceBounds
from ffa_methods.estimated_inverse_reference import (
    estimated_scale_design_reference,
    estimated_scale_predictive_reference,
)
from ffa_methods.estimated_scale_design import EstimatedDesignIndicator
from ffa_methods.estimated_scale_log_moments import centered_log10_sd_reference
from ffa_methods.estimated_scale_reference import (
    EstimatedScaleControls,
    EstimatedScaleInputs,
    EstimatedScaleKind,
    EstimatedScaleReference,
    EstimatedScaleRequest,
    estimated_scale_reference,
    reciprocal_probability_reference,
)
from ffa_methods.return_period_reference import estimated_scale_return_period_reference


def _controls(level: int = 0, extent: int = 4) -> EstimatedScaleControls:
    return EstimatedScaleControls(extent=extent, dyadic_level=level, maximum_cells=2000, maximum_cell_terms=50000)


def _mixed() -> EstimatedScaleInputs:
    return EstimatedScaleInputs(
        prior_mean=(0.0, 0.0),
        prior_covariance=((0.16, 0.02), (0.02, 0.0144)),
        reference_discharge=1.0,
        exact_flows=(exp(-0.4), exp(0.5)),
        censor_events=(
            CensorEvent(upper=exp(-0.2)),
            CensorEvent(lower=exp(0.1)),
            CensorEvent(lower=exp(-0.5), upper=exp(0.5)),
        ),
    )


def _requests() -> tuple[EstimatedScaleRequest, ...]:
    return (
        EstimatedScaleRequest(kind=EstimatedScaleKind.MEAN_MU),
        EstimatedScaleRequest(kind=EstimatedScaleKind.MEAN_ETA),
        EstimatedScaleRequest(kind=EstimatedScaleKind.EXP_MU),
        EstimatedScaleRequest(kind=EstimatedScaleKind.EXP_ETA),
        EstimatedScaleRequest(kind=EstimatedScaleKind.CENTERED_SECOND_MU, argument=0.0),
        EstimatedScaleRequest(kind=EstimatedScaleKind.CENTERED_SECOND_ETA, argument=0.0),
        EstimatedScaleRequest(kind=EstimatedScaleKind.EXPECTED_F, argument=exp(0.35)),
        EstimatedScaleRequest(kind=EstimatedScaleKind.EXPECTED_AEP, argument=exp(0.35)),
        EstimatedScaleRequest(kind=EstimatedScaleKind.MU_CDF, argument=0.0),
        EstimatedScaleRequest(kind=EstimatedScaleKind.MU_SF, argument=0.0),
    )


def _check(result: EstimatedScaleReference, expected: tuple[float, ...]) -> None:
    for item, reference in zip(result.values, expected, strict=True):
        assert item.bounds is not None, item.reason
        assert item.bounds.contains(Decimal(reference)), (item, reference)


def test_correlated_mixed_reference_and_refinement() -> None:
    # Independent Gauss-Legendre calculation in conditional Gaussian coordinates,
    # integrating both sides of the mu=0 indicator separately. See the method note.
    expected = (
        -0.00827612383713244,
        -0.0222234418867801,
        1.03928232666411,
        0.984394213479628,
        0.0928259626422699,
        0.0134669252021155,
        0.640717343006427,
        0.359282656993573,
        0.516776416243289,
        0.483223583756711,
    )
    inputs = _mixed()
    requests = _requests()
    coarse = estimated_scale_reference(inputs, _controls(), requests)
    fine = estimated_scale_reference(inputs, _controls(2), requests)
    assert coarse.normalizer.contains(Decimal("0.0455818189049154"))
    assert fine.normalizer.contains(Decimal("0.0455818189049154"))
    _check(coarse, expected)
    _check(fine, expected)
    assert coarse.normalizer.lower < fine.normalizer.lower < fine.normalizer.upper < coarse.normalizer.upper
    for c, f in zip(coarse.values, fine.values, strict=True):
        assert c.bounds is not None
        assert f.bounds is not None
        assert c.bounds.lower <= f.bounds.lower <= f.bounds.upper <= c.bounds.upper
    with localcontext() as ctx:
        ctx.prec = 100
        assert fine.tilted_mean[0].contains(-Decimal(inputs.prior_covariance[0][1]) * 2)
        assert fine.tilted_mean[1].contains(-Decimal(inputs.prior_covariance[1][1]) * 2)
    # Independent binary64 cell-range calculation in the method note:
    # the old ratio interval was approximately [0.1944, 0.6646], while
    # using both integrals gives approximately [0.2266, 0.5180].
    aep = fine.values[7].bounds
    cdf = fine.values[6].bounds
    assert aep is not None
    assert cdf is not None
    assert Decimal("0.22") < aep.lower <= aep.upper < Decimal("0.53")
    assert aep.lower + cdf.lower <= 1 <= aep.upper + cdf.upper
    assert fine.reserved_cell_terms == 20696 <= fine.controls.maximum_cell_terms
    # A budget that covers the former single-numerator reservation cannot
    # silently admit the added complementary integrands.
    with pytest.raises(CensoredReferenceError, match="cell-term budget"):
        estimated_scale_reference(inputs, replace(_controls(2), maximum_cell_terms=16600), requests)


def test_reflection_and_untruncated_tails() -> None:
    inputs = replace(
        _mixed(),
        prior_covariance=((0.16, 0.0), (0.0, 0.0144)),
        exact_flows=(),
        censor_events=(CensorEvent(upper=1.0), CensorEvent(lower=1.0)),
    )
    requests = (
        EstimatedScaleRequest(kind=EstimatedScaleKind.MEAN_MU),
        EstimatedScaleRequest(kind=EstimatedScaleKind.EXPECTED_F, argument=1.0),
        EstimatedScaleRequest(kind=EstimatedScaleKind.EXPECTED_AEP, argument=1.0),
        EstimatedScaleRequest(kind=EstimatedScaleKind.MU_CDF, argument=0.0),
        EstimatedScaleRequest(kind=EstimatedScaleKind.MU_SF, argument=0.0),
    )
    # The posterior is symmetric in mu at every eta; the exact values apply
    # to the full target, not only the finite box.
    result = estimated_scale_reference(inputs, _controls(1, extent=1), requests)
    assert result.omitted_mass.upper > Decimal("0.5")
    _check(result, (0.0, 0.5, 0.5, 0.5, 0.5))
    with localcontext() as ctx:
        ctx.prec = 7
        ctx.traps[FloatOperation] = True
        assert result == estimated_scale_reference(inputs, _controls(1, extent=1), requests)


def test_resource_and_invalid_covariance_refusal() -> None:
    inputs = _mixed()
    controls = _controls()
    with pytest.raises(CensoredReferenceError, match="cell budget"):
        replace(controls, maximum_cells=controls.cells - 1)
    with pytest.raises(CensoredReferenceError, match="cell-term budget"):
        estimated_scale_reference(inputs, replace(controls, maximum_cell_terms=1), _requests())
    with pytest.raises(CensoredReferenceError, match="duplicate"):
        estimated_scale_reference(inputs, controls, (_requests()[0],) * 2)
    with pytest.raises(CensoredReferenceError, match="positive-definite"):
        replace(inputs, prior_covariance=((1.0, 1.0), (1.0, 1.0)))
    with pytest.raises(CensoredReferenceError, match="positive-definite"):
        replace(inputs, prior_covariance=((1.0, 0.1), (0.2, 1.0)))
    with pytest.raises(CensoredReferenceError, match="invalid estimated-scale"):
        EstimatedScaleRequest(kind=EstimatedScaleKind.EXPECTED_AEP, argument=0.0)


def test_exact_only_unit_rescaling_and_rare_aep() -> None:
    inputs = replace(_mixed(), censor_events=())
    request = EstimatedScaleRequest(kind=EstimatedScaleKind.EXPECTED_AEP, argument=exp(4.0))
    result = estimated_scale_reference(inputs, _controls(1), (request,))
    scaled = replace(inputs, reference_discharge=2.0, exact_flows=tuple(2 * q for q in inputs.exact_flows))
    assert request.argument is not None
    scaled_result = estimated_scale_reference(scaled, _controls(1), (replace(request, argument=2 * request.argument),))
    assert result.normalizer.lower > 0
    assert result.values[0].bounds is not None
    assert scaled_result.values[0].bounds is not None
    assert result.values[0].bounds.lower > 0
    assert result.values[0].bounds.lower <= scaled_result.values[0].bounds.upper
    assert scaled_result.values[0].bounds.lower <= result.values[0].bounds.upper


def test_reciprocal_probability_reference_uses_entire_positive_interval() -> None:
    reference = reciprocal_probability_reference(ReferenceBounds(Decimal("0.2"), Decimal("0.4")))
    assert reference.contains(Decimal("2.5"))
    assert reference.contains(Decimal(5))
    assert reference.lower < reference.upper
    with pytest.raises(CensoredReferenceError, match="positive expected-probability"):
        reciprocal_probability_reference(ReferenceBounds(Decimal(0), Decimal("0.1")))


def test_centered_log_moments_against_independent_correlated_quadrature() -> None:
    # Independent tensor Gauss-Legendre integration with a correlated
    # tilted prior and all three censor types. See the method note.
    cases = (
        (0.2, -0.75, "-0.08676319610789612", "0.09070527330793815", "0.1252526827993452"),
        (0.5, 0.0, "-0.008276123837132741", "0.0928259626422732", "0.13226920854279844"),
        (0.9, 1.25, "0.003275821560730456", "0.14191413683699272", "0.16359902868092452"),
    )
    requests = tuple(
        EstimatedScaleRequest(kind=kind, argument=center, non_exceedance=p)
        for p, center, *_ in cases
        for kind in (EstimatedScaleKind.CENTERED_LOG_MEAN, EstimatedScaleKind.CENTERED_LOG_SECOND)
    )
    controls = EstimatedScaleControls(extent=6, dyadic_level=2, maximum_cells=2304, maximum_cell_terms=28635)
    result = estimated_scale_reference(_mixed(), controls, requests)
    assert result.normalizer.contains(Decimal("0.04558181890491387"))
    assert result.reserved_cell_terms == 28635
    for i, (_, _, first, second, sd) in enumerate(cases):
        a, b = (item.bounds for item in result.values[2 * i : 2 * i + 2])
        assert a is not None
        assert b is not None
        assert a.contains(Decimal(first))
        assert b.contains(Decimal(second))
        assert centered_log10_sd_reference(a, b).contains(Decimal(sd))
    with pytest.raises(CensoredReferenceError, match="cell-term budget"):
        estimated_scale_reference(_mixed(), replace(controls, maximum_cell_terms=28634), requests)


def test_centered_log_reference_request_validation() -> None:
    kind = EstimatedScaleKind.CENTERED_LOG_SECOND
    for center, probability in ((None, 0.9), (0.0, None), (inf, 0.9), (0.0, 1.0), (0.0, 0.0)):
        with pytest.raises(CensoredReferenceError, match="centered log moment requires"):
            EstimatedScaleRequest(kind=kind, argument=center, non_exceedance=probability)
    with pytest.raises(CensoredReferenceError, match="only centered log moments"):
        EstimatedScaleRequest(kind=EstimatedScaleKind.MEAN_MU, non_exceedance=0.9)


def test_finite_lower_design_mean_reference_and_full_tail() -> None:
    # Independent prior-coordinate tensor Gauss-Legendre integration
    # at orders 64,96,128,192, including the exact and three censor factors.
    cases = ((0.001, 0.05084409295314997), (0.2, 0.4515097088512131), (0.5, 1.0392823266641158))
    requests = tuple(
        EstimatedScaleRequest(kind=EstimatedScaleKind.LOWER_DESIGN_MEAN, non_exceedance=p) for p, _ in cases
    )
    controls = EstimatedScaleControls(extent=6, dyadic_level=1, maximum_cells=576, maximum_cell_terms=10000)
    result = estimated_scale_reference(_mixed(), controls, requests)
    _check(result, tuple(q for _, q in cases))
    assert result.omitted_mass.upper > 0
    assert all(item.bounds is not None and item.bounds.lower > 0 for item in result.values)
    # Exercise unit conversion without changing the likelihood's log ratios.
    inputs = _mixed()
    scaled = replace(
        inputs,
        reference_discharge=2.0,
        exact_flows=tuple(2 * q for q in inputs.exact_flows),
        censor_events=tuple(
            CensorEvent(
                lower=None if event.lower is None else 2 * event.lower,
                upper=None if event.upper is None else 2 * event.upper,
            )
            for event in inputs.censor_events
        ),
    )
    converted = estimated_scale_reference(scaled, controls, requests)
    _check(converted, tuple(2 * q for _, q in cases))
    # The omitted box must not be treated as truncated posterior support.
    small = estimated_scale_reference(inputs, replace(controls, extent=2), (requests[0],))
    _check(small, (cases[0][1],))


@pytest.mark.parametrize("probability", [None, 0.0, 0.5000000000000001, 0.9, 1.0, inf])
def test_lower_design_mean_reference_rejects_undefined_scope(probability: float | None) -> None:
    with pytest.raises(CensoredReferenceError, match="finite lower design mean"):
        EstimatedScaleRequest(kind=EstimatedScaleKind.LOWER_DESIGN_MEAN, non_exceedance=probability)


def test_estimated_predictive_endpoints_against_correlated_reference() -> None:
    # Full prior-coordinate independent Gauss-Hermite integration, orders
    # 64/96/128/192, of both exact densities and all three censor factors.
    cases = (
        (0.2, 0.5, False, "0.05886303835176779", "0.2530213632534273"),
        (15.0, 50.0, True, "0.005881582098064003", "0.00024224856168963385"),
    )
    controls = EstimatedScaleControls(extent=6, dyadic_level=1, maximum_cells=576, maximum_cell_terms=6000)
    for lower, upper, survival, low, high in cases:
        result = estimated_scale_predictive_reference(_mixed(), controls, lower=lower, upper=upper, survival=survival)
        assert result.survival == survival
        assert result.evidence.omitted_mass.upper > 0
        assert result.evidence.normalizer.contains(Decimal("0.04558181890491387"))
        assert tuple(endpoint.discharge for endpoint in result.endpoints) == (lower, upper)
        for endpoint, expected in zip(result.endpoints, (low, high), strict=True):
            assert endpoint.location_threshold is None
            assert endpoint.probability is not None
            assert endpoint.probability.contains(Decimal(expected))
            assert endpoint.probability.lower > 0


@pytest.mark.parametrize(("lower", "upper"), [(0.0, 1.0), (1.0, 1.0), (2.0, 1.0), (1.0, inf)])
def test_estimated_predictive_invalid_endpoint_refusal(lower: float, upper: float) -> None:
    with pytest.raises(CensoredReferenceError, match="positive ordered endpoints"):
        estimated_scale_predictive_reference(_mixed(), _controls(), lower=lower, upper=upper, survival=True)


def test_estimated_design_endpoints_against_correlated_reference() -> None:
    # Independent conditional-prior mu quadrature, eta Gauss-Hermite.
    cases = (
        (0.1, 0.2, 0.5, False, "0.12266472752432336", "0.9768067876593839"),
        (0.9, 3.0, 5.0, True, "0.6489579098151508", "0.17053471690268207"),
        (0.5, 0.8, 1.2, False, "0.2419300257522817", "0.7377667779824156"),
    )
    controls = EstimatedScaleControls(extent=6, dyadic_level=1, maximum_cells=576, maximum_cell_terms=7000)
    for p, lower, upper, survival, low, high in cases:
        result = estimated_scale_design_reference(
            _mixed(), controls, lower=lower, upper=upper, survival=survival, design_non_exceedance=p
        )
        assert result.design_non_exceedance == p
        assert result.survival == survival
        assert result.evidence.omitted_mass.upper > 0
        assert result.evidence.normalizer.contains(Decimal("0.04558181890491387"))
        assert tuple(endpoint.discharge for endpoint in result.endpoints) == (lower, upper)
        for endpoint, expected in zip(result.endpoints, (low, high), strict=True):
            assert endpoint.indicator.survival == survival
            assert endpoint.probability is not None
            assert endpoint.probability.contains(Decimal(expected))


def test_estimated_design_indicator_unresolved_draw_and_direct_survival() -> None:
    indicator = EstimatedDesignIndicator(
        score=ReferenceBounds(Decimal(1), Decimal(1)),
        log_threshold=ReferenceBounds(Decimal("0.9"), Decimal("1.1")),
        survival=False,
    )
    assert indicator.sample_values(((-2.0, 0.0), (2.0, 0.0))) == (1.0, 0.0)
    assert replace(indicator, survival=True).sample_values(((-2.0, 0.0), (2.0, 0.0))) == (0.0, 1.0)
    with pytest.raises(CensoredReferenceError, match="sampled design indicator unresolved"):
        indicator.sample_values(((0.0, 0.0),))
    with pytest.raises(CensoredReferenceError, match="finite two-coordinate draws"):
        indicator.sample_values(((0.0,),))
    # At exactly p=.5 the scale term is identically zero, including extreme eta.
    median = replace(indicator, score=ReferenceBounds(Decimal(0), Decimal(0)))
    assert median.sample_values(((0.0, 1000.0), (2.0, -1000.0))) == (1.0, 0.0)


@pytest.mark.parametrize(("q", "p"), [(0.0, 0.5), (1.0, 1.0), (inf, 0.9), (1.0, None)])
def test_estimated_design_reference_identity_refusal(q: float, p: float | None) -> None:
    with pytest.raises(CensoredReferenceError, match="design endpoint requires"):
        EstimatedScaleRequest(kind=EstimatedScaleKind.DESIGN_CDF, argument=q, non_exceedance=p)


def test_correlated_return_period_reference_contains_independent_probabilities() -> None:
    # Independent eta-first split-location Gauss-Legendre integration
    # at orders 64/96/128/192, with both exact densities and all censor factors.
    cases = (
        (2.0, 4.0, False, "0.012549736931297557", "0.445316111275312"),
        (5.0, 100.0, True, "0.3660658995394131", "0.000022975312459378334"),
    )
    controls = EstimatedScaleControls(extent=6, dyadic_level=1, maximum_cells=576, maximum_cell_terms=7000)
    for lower, upper, survival, low, high in cases:
        reference = estimated_scale_return_period_reference(
            _mixed(), controls, discharge=2.0, lower=lower, upper=upper, survival=survival
        )
        assert reference.survival == survival
        assert reference.discharge == 2.0
        assert reference.evidence.normalizer.contains(Decimal("0.04558181890491387"))
        assert tuple(endpoint.return_period for endpoint in reference.endpoints) == (lower, upper)
        for endpoint, oracle in zip(reference.endpoints, (low, high), strict=True):
            assert endpoint.probability is not None
            assert endpoint.probability.contains(Decimal(oracle))
            assert endpoint.indicator.request.survival == survival


@pytest.mark.parametrize(("lower", "upper"), [(1.0, 2.0), (2.0, 2.0), (3.0, 2.0), (2.0, inf)])
def test_return_period_endpoint_support_refusal(lower: float, upper: float) -> None:
    with pytest.raises(CensoredReferenceError, match="strictly greater than one"):
        estimated_scale_return_period_reference(
            _mixed(), _controls(), discharge=2.0, lower=lower, upper=upper, survival=False
        )
