"""Independent counted/historical likelihood and actual posterior regression."""

from dataclasses import replace
from hashlib import sha256
from math import exp, fsum, isclose, log, sqrt
from statistics import NormalDist

import pytest

from ffa_methods.bayesian_outputs import probability_outputs
from ffa_methods.contracts import AnnualObservation, CensorGroup, ExposureKind, ObservationKind, ObservationSeries
from ffa_methods.exposure_posterior import (
    EXPOSURE_CLASSIFICATION,
    ClassifiedExposureLognormalPosterior,
    ClassifiedLognormalExposure,
    execute_exposure_lognormal_posterior,
)
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_methods.likelihood import HistoricalPeriod, LikelihoodEvidenceError, exposure_intervals
from ffa_methods.lognormal_posterior import LOG_SD_COORDINATE, MEAN_COORDINATE, PosteriorBindingError
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode

REFERENCE = 2.0


def _flow(value: float) -> float:
    return REFERENCE * exp(value)


def _row(
    year: int,
    kind: ObservationKind,
    *,
    value: float | None = None,
    lower: float | None = None,
    upper: float | None = None,
) -> AnnualObservation:
    return AnnualObservation(
        year=year,
        kind=kind,
        exposure=ExposureKind.SYSTEMATIC,
        value=value,
        lower_bound=lower,
        upper_bound=upper,
    )


def _model() -> ClassifiedExposureLognormalPosterior:
    evidence = ClassifiedLognormalExposure(
        series=ObservationSeries(
            discharge_unit="m3/s",
            year_definition="calendar year",
            annual=(
                _row(2000, ObservationKind.EXACT, value=_flow(0.2)),
                _row(2001, ObservationKind.LEFT_CENSORED, upper=_flow(-0.1)),
                _row(2002, ObservationKind.RIGHT_CENSORED, lower=_flow(0.4)),
                _row(2003, ObservationKind.INTERVAL_CENSORED, lower=_flow(-0.6), upper=_flow(0.6)),
                _row(2004, ObservationKind.MISSING),
                _row(2005, ObservationKind.EXCLUDED, value=0.0),
            ),
            groups=(
                CensorGroup(
                    threshold=_flow(0.1),
                    exposure=ExposureKind.SYSTEMATIC,
                    count_at_or_below=2,
                    count_above=1,
                    start_year=1990,
                    end_year=1992,
                    source_record="synthetic grouped record",
                ),
            ),
        ),
        historical_periods=(
            HistoricalPeriod(
                start_year=1980,
                end_year=1983,
                threshold=_flow(0.2),
                known_exceedances=((1981, _flow(0.9)),),
                unmeasured_exceedances=1,
                source_record="synthetic historical record",
            ),
        ),
        source="caller-classified synthetic mixed exposure",
        source_sha256=sha256(b"synthetic mixed-exposure fixture identity").hexdigest(),
        source_classification=EXPOSURE_CLASSIFICATION,
    )
    return ClassifiedExposureLognormalPosterior(
        evidence=evidence,
        reference_discharge=REFERENCE,
        fixed_log_sd=0.0,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE,),
            means=(0.0,),
            covariance=((0.64,),),
            source="synthetic supplied mean prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def _reference_likelihood(mu: float, eta: float = 0.0) -> float:
    """Direct probability products, including both exchangeable multiplicities."""
    law = NormalDist(mu, exp(eta))
    group_f = law.cdf(0.1)
    history_f = law.cdf(0.2)
    return (
        law.pdf(0.2)
        / _flow(0.2)
        * law.cdf(-0.1)
        * (1 - law.cdf(0.4))
        * (law.cdf(0.6) - law.cdf(-0.6))
        * 3
        * (1 - group_f)
        * group_f**2
        * law.pdf(0.9)
        / _flow(0.9)
        * 3
        * (1 - history_f)
        * history_f**2
    )


@pytest.mark.parametrize("mu", [-0.8, 0.0, 0.7])
def test_mixed_exposure_likelihood_and_term_ledger(mu: float) -> None:
    model = _model()
    evaluated = model.evaluate((mu,))
    assert isclose(exp(evaluated.log_value), _reference_likelihood(mu), rel_tol=1e-12)
    assert model.log_likelihood((mu,)) == evaluated.log_value
    assert len(evaluated.terms) == 8
    assert tuple(term.source for term in evaluated.terms[-2:]) == ("group:0", "historical:0")
    assert tuple(term.included for term in evaluated.terms[4:6]) == (False, False)
    assert model.evidence.source_sha256 in model.target().source


def test_counted_and_labelled_likelihood_differ_only_by_multiplicity() -> None:
    model = _model()
    e = model.evidence
    threshold = e.series.groups[0].threshold
    labelled = replace(
        e,
        series=replace(
            e.series,
            groups=(),
            annual=(
                *e.series.annual,
                _row(1990, ObservationKind.RIGHT_CENSORED, lower=threshold),
                _row(1991, ObservationKind.LEFT_CENSORED, upper=threshold),
                _row(1992, ObservationKind.LEFT_CENSORED, upper=threshold),
            ),
        ),
    )
    other = replace(model, evidence=labelled)
    for mu in (-0.8, 0.0, 0.7):
        assert isclose(model.log_likelihood((mu,)) - other.log_likelihood((mu,)), log(3), abs_tol=1e-12)


def test_overlap_and_incomplete_counts_refuse_before_sampling() -> None:
    e = _model().evidence
    with pytest.raises(LikelihoodEvidenceError, match="overlapping"):
        replace(
            e,
            historical_periods=(
                replace(e.historical_periods[0], start_year=1990, end_year=2000, known_exceedances=()),
            ),
        )
    with pytest.raises(LikelihoodEvidenceError, match="full exposure"):
        replace(e, series=replace(e.series, groups=(replace(e.series.groups[0], count_above=0),)))
    with pytest.raises(PosteriorBindingError, match="integer"):
        replace(e, series=replace(e.series, groups=(replace(e.series.groups[0], count_above=True),)))


def test_unidentified_source_and_nonpositive_threshold_refuse() -> None:
    e = _model().evidence
    with pytest.raises(PosteriorBindingError, match="source"):
        replace(e, source_classification="native")
    with pytest.raises(PosteriorBindingError, match="source"):
        replace(e, historical_periods=(replace(e.historical_periods[0], source_record=None),))
    with pytest.raises(PosteriorBindingError, match="threshold"):
        replace(e, series=replace(e.series, groups=(replace(e.series.groups[0], threshold=0.0),)))
    with pytest.raises(PosteriorBindingError, match="zero-threshold"):
        replace(e, series=replace(e.series, zero_threshold=0.0))


def test_actual_sampler_matches_independent_quadrature() -> None:
    model = _model()
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=model.prior.means,
        covariance=model.prior.covariance,
        source="explicit synthetic prior proposal",
    )
    settings_sha = sha256(b"synthetic explicit fixed-seed settings").hexdigest()
    result = execute_exposure_lognormal_posterior(
        model,
        proposal=proposal,
        sampling=ExplicitSamplingControls(
            draw_count=1600, random_seed=87, minimum_effective_size=100.0, maximum_single_weight=0.01
        ),
        settings_sha256=settings_sha,
    )
    # Independent NormalDist midpoint reference: 4,001 and 8,001 cells on
    # [-8, 8] agree at displayed precision. SNIS variance coefficients use
    # direct integration of p^2/g * (f - E[f])^2, not sampled ESS.
    expected = (0.02597781982472154, 0.10555798102873892, 0.3260325528612922)
    coefficients = (0.10401010947851708, 0.016362896620311405, 0.012768316777415916)
    particles = result.particles
    second = fsum(w * x[0] ** 2 for w, x in zip(particles.weights, particles.draws, strict=True))
    output = probability_outputs(particles, _flow(0.5), model.kernel, interval_mass=0.9)
    observed = (result.moments.parameters[0].mean, second, output.expected_aep)
    for actual, target, coefficient in zip(observed, expected, coefficients, strict=True):
        assert isclose(actual, target, rel_tol=0.0, abs_tol=6 * sqrt(coefficient / 1600))
    assert particles.provenance.input_sha256 == model.evidence.source_sha256
    assert particles.provenance.settings_sha256 == settings_sha
    assert result.moments.effective_sample_size > 100


def _estimated_model() -> ClassifiedExposureLognormalPosterior:
    return replace(
        _model(),
        fixed_log_sd=None,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE),
            means=(0.0, 0.0),
            covariance=((0.64, 0.096), (0.096, 0.16)),
            source="synthetic correlated supplied prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


@pytest.mark.parametrize(("mu", "eta"), [(-0.8, -0.3), (0.0, 0.0), (0.7, 0.4)])
def test_estimated_scale_mixed_likelihood(mu: float, eta: float) -> None:
    model = _estimated_model()
    evaluated = model.evaluate((mu, eta))
    assert isclose(exp(evaluated.log_value), _reference_likelihood(mu, eta), rel_tol=1e-12)
    assert tuple(term.included for term in evaluated.terms[4:6]) == (False, False)


def test_estimated_scale_refuses_wrong_coordinate_order_and_shape() -> None:
    model = _estimated_model()
    with pytest.raises(PosteriorBindingError, match="ordered free"):
        replace(model, prior=_model().prior)
    with pytest.raises(PosteriorBindingError, match="ordered free"):
        replace(model, prior=replace(model.prior, coordinates=tuple(reversed(model.coordinates))))
    with pytest.raises(PosteriorBindingError, match="match the free coordinates"):
        model.kernel((0.0,))
    with pytest.raises(PosteriorBindingError, match="match the free coordinates"):
        model.kernel((0.0, float("nan")))
    with pytest.raises(ValueError, match="scale"):
        model.kernel((0.0, 1000.0))


def test_estimated_scale_actual_sampler_and_normalizer() -> None:
    model = _estimated_model()
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=model.prior.means,
        covariance=model.prior.covariance,
        source="explicit synthetic correlated prior proposal",
    )
    count = 3200
    result = execute_exposure_lognormal_posterior(
        model,
        proposal=proposal,
        sampling=ExplicitSamplingControls(
            draw_count=count, random_seed=87, minimum_effective_size=100.0, maximum_single_weight=0.01
        ),
    )
    particles = result.particles
    # Independent 2D midpoint references in whitened coordinates on [-9, 9]^2;
    # 201/401/801 cells per axis. See installed-classified-exposure.md.
    normalizer = (
        fsum(
            exp(a + b - c)
            for a, b, c in zip(particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True)
        )
        / count
    )
    assert isclose(normalizer, 3.7024646506764644e-5, rel_tol=6 * sqrt(1.3096249546258896 / count))
    raw_moments = tuple(
        fsum(w * x[i] * x[j] for w, x in zip(particles.weights, particles.draws, strict=True))
        for i, j in ((0, 0), (1, 1), (0, 1))
    )
    aep = probability_outputs(particles, _flow(0.5), model.kernel, interval_mass=0.9).expected_aep
    observed = (*(p.mean for p in result.moments.parameters), *raw_moments, aep)
    expected = (
        0.04500190789633006,
        -0.07122114917487074,
        0.10453829137566424,
        0.1065423040084098,
        -0.007737368368444098,
        0.3162600861855383,
    )
    coefficients = (
        0.10854485799483884,
        0.20455485314330457,
        0.021472773414086745,
        0.04387691981991664,
        0.010477108450015708,
        0.018581515924789318,
    )
    for actual, target, coefficient in zip(observed, expected, coefficients, strict=True):
        assert isclose(actual, target, rel_tol=0, abs_tol=6 * sqrt(coefficient / count))
    assert particles.provenance.method_version == model.method_version
    assert particles.provenance.input_sha256 == model.evidence.source_sha256


def _independent_estimated_reference(cells: int) -> tuple[float, tuple[float, ...], tuple[float, ...], float]:
    """Reconstruct the reference without any Toolkit probability or density evaluation."""
    normal = NormalDist()
    step = 18 / cells
    grid = tuple(-9 + (index + 0.5) * step for index in range(cells))
    nodes = tuple((point, normal.pdf(point) * step) for point in grid)
    rows: list[tuple[float, float, tuple[float, ...]]] = []
    for u, wu in nodes:
        for v, wv in nodes:
            mu = 0.8 * u
            eta = 0.12 * u + sqrt(0.16 - 0.12**2) * v
            likelihood = _reference_likelihood(mu, eta)
            aep = NormalDist(-mu, exp(eta)).cdf(-0.5)
            rows.append((wu * wv, likelihood, (mu, eta, mu**2, eta**2, mu * eta, aep)))
    z = fsum(w * likelihood for w, likelihood, _ in rows)
    moments = tuple(fsum(w * likelihood * g[i] for w, likelihood, g in rows) / z for i in range(6))
    coefficients = tuple(
        fsum(w * (likelihood / z) ** 2 * (g[i] - moment) ** 2 for w, likelihood, g in rows)
        for i, moment in enumerate(moments)
    )
    variance = fsum(w * (likelihood / z - 1) ** 2 for w, likelihood, _ in rows)
    return z, moments, coefficients, variance


def test_estimated_scale_independent_reference_reconstruction() -> None:
    coarse = _independent_estimated_reference(201)
    refined = _independent_estimated_reference(401)
    assert isclose(coarse[0], refined[0], rel_tol=1e-10)
    assert isclose(refined[0], 3.7024646506764644e-5, rel_tol=1e-10)
    for left, right in ((coarse[1], refined[1]), (coarse[2], refined[2])):
        for actual, target in zip(left, right, strict=True):
            assert isclose(actual, target, rel_tol=0, abs_tol=1e-10)
    assert isclose(coarse[3], refined[3], rel_tol=0, abs_tol=1e-10)
    assert isclose(refined[3], 1.3096249546258896, rel_tol=0, abs_tol=1e-10)


def test_exposure_target_reuses_preparation(monkeypatch: pytest.MonkeyPatch) -> None:
    calls = 0

    def checked_intervals(
        series: ObservationSeries, historical_periods: tuple[HistoricalPeriod, ...] = ()
    ) -> tuple[tuple[int, int], ...]:
        nonlocal calls
        calls += 1
        return exposure_intervals(series, historical_periods)

    monkeypatch.setattr("ffa_methods.likelihood.exposure_intervals", checked_intervals)
    model = _model()
    assert calls == 1
    parameters = ((-0.8,), (0.0,), (0.7,))
    expected = tuple(model.evaluate(values).log_value for values in parameters)

    def unexpected(*_args: object, **_kwargs: object) -> None:
        pytest.fail("sampled likelihood must reuse the bound prepared data without reporting allocation")

    monkeypatch.setattr("ffa_methods.likelihood.exposure_intervals", unexpected)
    monkeypatch.setattr("ffa_methods.likelihood.lgamma", unexpected)
    monkeypatch.setattr("ffa_methods.likelihood.LikelihoodTerm", unexpected)
    target = model.target()
    assert tuple(target.log_likelihood(values) for values in parameters) == expected
