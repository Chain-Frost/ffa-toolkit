"""Independent zero-threshold law and actual importance-posterior regressions."""

from dataclasses import replace
from hashlib import sha256
from math import exp, inf, isclose, log, log1p, nextafter
from statistics import NormalDist
from typing import Literal

import pytest

from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind, ObservationSeries, ParameterCoordinate
from ffa_methods.distributions import LogCoordinates, Lognormal, LogPearsonIII
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_methods.lognormal_posterior import MEAN_COORDINATE, PosteriorBindingError
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.zero_threshold_posterior import (
    LOGIT_COORDINATE,
    THRESHOLD_CLASSIFICATION,
    ClassifiedZeroThresholdPosterior,
    ZeroThresholdKernel,
    execute_zero_threshold_posterior,
)


def _row(year: int, kind: ObservationKind, value: float | None = None) -> AnnualObservation:
    return AnnualObservation(year=year, kind=kind, exposure=ExposureKind.SYSTEMATIC, value=value)


def _model(
    family: Literal["lognormal", "lp3"] = "lognormal", skew: float = 0.0, *, fixed_probability: float | None = None
) -> ClassifiedZeroThresholdPosterior:
    mean = MEAN_COORDINATE if family == "lognormal" else ParameterCoordinate.LP3_MEAN_LOGE_FLOW.value
    coordinates = (mean, LOGIT_COORDINATE) if fixed_probability is None else (mean,)
    prior = JointGaussianPrior(
        coordinates=coordinates,
        means=(0.0, 0.0) if fixed_probability is None else (0.0,),
        covariance=((1.0, 0.0), (0.0, 1.0)) if fixed_probability is None else ((1.0,),),
        source="independent synthetic Gaussian",
        mode=LegacyPriorMode.SUPPLIED,
    )
    return ClassifiedZeroThresholdPosterior(
        family=family,
        series=ObservationSeries(
            discharge_unit="m3/s",
            year_definition="calendar year",
            zero_threshold=0.0,
            annual=(
                _row(2000, ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD, 0.0),
                _row(2001, ObservationKind.EXACT, exp(-1.0)),
                _row(2002, ObservationKind.EXACT, 1.0),
                _row(2003, ObservationKind.EXACT, exp(1.0)),
                _row(2004, ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD),
                _row(2005, ObservationKind.MISSING),
                _row(2006, ObservationKind.EXCLUDED, 0.0),
            ),
        ),
        source="synthetic explicitly classified annual record",
        source_sha256=sha256(b"threshold regression source").hexdigest(),
        source_classification=THRESHOLD_CLASSIFICATION,
        reference_discharge=1.0,
        fixed_log_sd=0.0,
        fixed_skew=skew,
        fixed_probability=fixed_probability,
        prior=prior,
    )


def _assert_close(actual: float, expected: float, tolerance: float = 1e-12) -> None:
    assert isclose(actual, expected, rel_tol=0.0, abs_tol=tolerance)


def test_lognormal_threshold_probability_and_generalized_inverse() -> None:
    model = _model(fixed_probability=0.25)
    k = model.kernel((0.0,))
    assert k.cdf(-1.0) == 0.0
    assert k.sf(-1.0) == 1.0
    assert k.logcdf(-1.0) == -inf
    assert k.logsf(-1.0) == 0.0
    assert k.cdf(0.0) == 0.25
    assert k.sf(0.0) == 0.75
    assert k.logpdf(0.0) == -inf  # continuous density, not the point mass
    _assert_close(k.logcdf(0.0), log(0.25))
    _assert_close(k.logsf(0.0), log(0.75))
    _assert_close(k.cdf(1.0), 0.625)
    _assert_close(k.sf(1.0), 0.375)
    _assert_close(k.logpdf(1.0), log(0.75 * NormalDist().pdf(0.0)))
    assert k.ppf(0.25) == 0.0
    assert k.ppf(0.2) == 0.0
    assert k.isf(0.75) == 0.0
    assert k.isf(0.8) == 0.0
    assert k.ppf(nextafter(0.25, 1.0)) > 0.0
    assert k.isf(nextafter(0.75, 0.0)) > 0.0
    _assert_close(k.ppf(0.625), 1.0)
    _assert_close(k.isf(0.375), 1.0)
    for a in (1e-8, 0.01, 0.1, 0.5, 0.749):
        _assert_close(k.sf(k.isf(a)), a)
    with pytest.raises(PosteriorBindingError, match="NaN"):
        k.cdf(float("nan"))


@pytest.mark.parametrize("skew", [1.0, -1.0])
def test_lp3_threshold_support_and_erlang_reference(skew: float) -> None:
    model = _model("lp3", skew, fixed_probability=0.25)
    k = model.kernel((0.0,))
    # At |g|=1 the standardized log flow is +/- (Gamma(4, 0.5)-2).
    def base_sf(q: float) -> float:
        x = 2.0 * (skew * log(q) + 2.0)
        if x <= 0.0:
            return 1.0 if skew > 0.0 else 0.0
        s = exp(-x) * (1.0 + x + x**2 / 2.0 + x**3 / 6.0)
        return s if skew > 0.0 else 1.0 - s

    for q in (exp(-3.0), 1.0, exp(3.0)):
        _assert_close(k.sf(q), 0.75 * base_sf(q))
        _assert_close(k.cdf(q), 1.0 - 0.75 * base_sf(q))
    assert k.isf(0.75) == 0.0
    assert k.isf(0.76) == 0.0
    for a in (1e-6, 0.01, 0.1, 0.5, 0.749):
        _assert_close(base_sf(k.isf(a)), a / 0.75)
    assert model.log_likelihood((10.0 if skew > 0.0 else -10.0,)) == -inf


def test_logit_keeps_rare_complement_and_log_probability() -> None:
    base = Lognormal(LogCoordinates(0.0, 0.0))
    k = ZeroThresholdKernel(base=base, logit_probability=50.0)
    assert k.atom_probability == 1.0  # only the rounded probability is one
    _assert_close(k.logsf(0.0), -50.0)
    assert k.sf(0.0) > 0.0
    _assert_close(k.isf(0.5 * k.positive_probability), 1.0)
    k = ZeroThresholdKernel(base=base, logit_probability=-1000.0)
    assert k.cdf(0.0) == 0.0  # underflow, not an assertion of no atom
    assert k.logcdf(0.0) == -1000.0
    assert k.logsf(0.0) == 0.0
    _assert_close(k.ppf(0.5), 1.0)


def test_likelihood_exposure_and_correlated_prior() -> None:
    model = _model()
    assert model.threshold_count == 2
    assert model.positive_count == 3
    assert len(model.series.annual) == 7
    z = log(0.25 / 0.75)
    mu = 0.2
    ll = sum(log(NormalDist(mu, 1.0).pdf(y)) - y for y in (-1.0, 0.0, 1.0))
    _assert_close(model.log_likelihood((mu, z)), ll + 2 * log(0.25) + 3 * log(0.75))
    fixed = _model(fixed_probability=0.25)
    _assert_close(fixed.log_likelihood((mu,)), model.log_likelihood((mu, z)))
    # The prior is supplied in free source coordinates. Retain off-diagonal
    # covariance rather than treating the threshold probability independently.
    correlated = replace(model, prior=replace(model.prior, covariance=((1.0, 0.5), (0.5, 1.0))))
    expected = -log(2.0 * 3.141592653589793) - 0.5 * log(0.75) - (mu**2 - mu * z + z**2) / 1.5
    _assert_close(correlated.target().log_prior((mu, z)), expected)
    assert correlated.target().log_likelihood((mu, z)) == model.log_likelihood((mu, z))
    assert model.source_sha256 in model.target().source


def test_unit_reference_rescaling_preserves_probability_and_density_measure() -> None:
    model = _model("lp3", -1.0)
    factor = 1000.0
    rows = tuple(
        replace(row, value=None if row.value is None else row.value * factor) for row in model.series.annual
    )
    scaled = replace(model, reference_discharge=factor, series=replace(model.series, annual=rows, discharge_unit="L/s"))
    values = (0.0, -0.5)
    _assert_close(scaled.log_likelihood(values), model.log_likelihood(values) - 3 * log(factor))
    _assert_close(scaled.kernel(values).sf(factor), model.kernel(values).sf(1.0))
    assert isclose(scaled.kernel(values).isf(0.1), factor * model.kernel(values).isf(0.1), rel_tol=1e-12)


def test_refuse_unadmitted_observations_and_modes() -> None:
    model = _model()
    for row in (
        _row(2008, ObservationKind.EXACT, 0.0),
        _row(2008, ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD, 1.0),
        _row(2008, ObservationKind.MISSING, 0.0),
        replace(_row(2008, ObservationKind.EXACT, 1.0), source_flag="0"),
        replace(_row(2008, ObservationKind.EXACT, 1.0), exposure=ExposureKind.HISTORICAL),
        AnnualObservation(
            year=2008, kind=ObservationKind.LEFT_CENSORED, exposure=ExposureKind.SYSTEMATIC, upper_bound=1.0
        ),
        _row(2001, ObservationKind.EXACT, 1.0),
    ):
        with pytest.raises(PosteriorBindingError):
            replace(model, series=replace(model.series, annual=(*model.series.annual, row)))
    for rows in (
        tuple(row for row in model.series.annual if row.kind == ObservationKind.EXACT),
        tuple(row for row in model.series.annual if row.kind != ObservationKind.EXACT),
    ):
        with pytest.raises(PosteriorBindingError, match="require positive exact"):
            replace(model, series=replace(model.series, annual=rows))
    with pytest.raises(PosteriorBindingError, match="q0=0"):
        replace(model, series=replace(model.series, zero_threshold=0.1))
    with pytest.raises(PosteriorBindingError, match="supplied Gaussian"):
        replace(model, prior=replace(model.prior, coordinates=tuple(reversed(model.coordinates))))
    with pytest.raises(PosteriorBindingError, match="strictly interior"):
        replace(_model(fixed_probability=0.25), fixed_probability=1.0)
    with pytest.raises(PosteriorBindingError, match="near-normal"):
        _model("lp3", 1e-6)
    with pytest.raises(PosteriorBindingError, match="fixed"):
        _model("lp3", 2.0)


@pytest.mark.parametrize(
    ("family", "skew", "mean", "expected_aep", "predictive", "at_expected"),
    [
        ("lognormal", 0.0, 0.0, 0.2764371311037364, 2.772350317919988, 2.5071695361455504),
        ("lp3", 1.0, -0.0404568493011228, 0.24017170842157046, 2.4166147018124664, 2.258257729561356),
        ("lp3", -1.0, 0.0404568493011228, 0.31270255378590245, 2.71744356882767, 2.571871284174684),
    ],
)
def test_executed_posterior_matches_independent_references(
    family: Literal["lognormal", "lp3"],
    skew: float,
    mean: float,
    expected_aep: float,
    predictive: float,
    at_expected: float,
) -> None:
    # Analytic/quadrature references, not outputs from the Toolkit sampler.
    # See docs/work/issue-63-threshold-flat-prior-spec.md, section 3.
    model = _model(family, skew)
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=(0.0, -0.25),
        covariance=((0.8, 0.0), (0.0, 1.0)),
        source="explicit broad synthetic proposal",
    )
    controls = ExplicitSamplingControls(
        draw_count=1600, random_seed=87, minimum_effective_size=500.0, maximum_single_weight=0.01
    )
    run = execute_zero_threshold_posterior(model, proposal=proposal, sampling=controls)
    # The predeclared absolute tolerances cover sampling variability, not
    # hydrological uncertainty or precision certification.
    _assert_close(run.sampling.moments.parameters[0].mean, mean, 0.08)
    _assert_close(run.sampling.moments.parameters[1].mean, -0.23562868896263556, 0.08)
    _assert_close(run.expected_threshold_probability, 0.4471257377925272, 0.03)
    _assert_close(run.probability(1.0, interval_mass=0.9).expected_aep, expected_aep, 0.04)
    _assert_close(run.probability(0.0, interval_mass=0.9).expected_aep, 1.0 - run.expected_threshold_probability)
    design = run.design(0.9, interval_mass=0.9)
    _assert_close(design.predictive_quantile, predictive, 0.3)
    _assert_close(design.at_expected_parameters, at_expected, 0.3)
    assert design.mean_of_quantiles is not None
    assert design.mean_log10_quantile is None
    assert design.standard_deviation_log10_quantile is None
    assert design.log_undefined_reason is not None
    frequent = run.design(0.2, interval_mass=0.9)
    assert frequent.predictive_quantile == 0.0
    assert frequent.at_expected_parameters == 0.0
    assert frequent.median_of_quantiles == 0.0
    assert frequent.nonpositive_quantile_weight > 0.5
    assert run.sampling.particles.provenance.input_sha256 == model.source_sha256


def test_fixed_probability_report_boundary_and_log_moments() -> None:
    model = _model(fixed_probability=0.25)
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates, means=(0.0,), covariance=((0.5,),), source="synthetic proposal"
    )
    controls = ExplicitSamplingControls(
        draw_count=500, random_seed=87, minimum_effective_size=200.0, maximum_single_weight=0.02
    )
    run = execute_zero_threshold_posterior(model, proposal=proposal, sampling=controls)
    _assert_close(run.expected_threshold_probability, 0.25)
    at_atom = run.design(0.25, interval_mass=0.9)
    assert at_atom.at_expected_parameters == 0.0
    assert at_atom.predictive_quantile == 0.0
    assert at_atom.probability_limits == (0.0, 0.0)
    assert at_atom.mean_log10_quantile is None
    positive = run.design(0.625, interval_mass=0.9)
    assert positive.at_expected_parameters > 0.0
    assert positive.mean_log10_quantile is not None
    assert positive.log_undefined_reason is None
