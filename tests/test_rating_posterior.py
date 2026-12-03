"""Actual shared-rating target and sampler checks against independent Normal mathematics."""

from dataclasses import replace
from math import exp, fsum, log, sqrt
from statistics import NormalDist

import pytest

from ffa_methods.contracts import (
    AnnualObservation,
    CensorGroup,
    EvidenceStatus,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
)
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls, SamplingError
from ffa_methods.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    ClassifiedLognormalPosterior,
    PosteriorBindingError,
)
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.rating_errors import JointRatingScenario, RatingEvidenceError
from ffa_methods.rating_posterior import (
    MEASUREMENT_LAW,
    RatingEpochMembership,
    SharedRatingLognormalPosterior,
    execute_shared_rating_lognormal_posterior,
)
from tests.numeric_assertions import near

LOG_VALUES = (0.2, 0.8, -0.1)
SCENARIOS = (
    JointRatingScenario(weight=0.35, log_error_by_epoch=(("A", -0.35), ("B", 0.1))),
    JointRatingScenario(weight=0.65, log_error_by_epoch=(("A", 0.45), ("B", -0.3))),
)
MEMBERSHIP = (
    RatingEpochMembership(identifier="A", source_record="synthetic:survey-A", years=(2001, 2002)),
    RatingEpochMembership(identifier="B", source_record="synthetic:survey-B", years=(2003,)),
)
REFERENCE_MEAN = 0.1509702135081402
REFERENCE_VARIANCE = 0.11562358293767656
MEAN_SNIS_VARIANCE = 0.11054749222806147
VARIANCE_SNIS_VARIANCE = 0.01900095696714141


def _model(*, scale: float = 1.0) -> SharedRatingLognormalPosterior:
    annual = ClassifiedLognormalPosterior(
        series=ObservationSeries(
            discharge_unit="m3/s" if scale == 1 else "L/s",
            year_definition="calendar year",
            annual=tuple(
                AnnualObservation(
                    year=2001 + i, kind=ObservationKind.EXACT, exposure=ExposureKind.SYSTEMATIC, value=scale * exp(y)
                )
                for i, y in enumerate(LOG_VALUES)
            ),
        ),
        source="synthetic:three-annual-maxima",
        source_sha256="a" * 64,
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=scale,
        fixed_log_sd=log(0.6),
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE,),
            means=(0.1,),
            covariance=((0.64,),),
            source="synthetic:explicit Gaussian prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )
    return SharedRatingLognormalPosterior(
        annual_model=annual,
        measurement_law=MEASUREMENT_LAW,
        membership=MEMBERSHIP,
        scenario_source="synthetic:two correlated vectors",
        scenario_sha256="b" * 64,
        scenario_ids=("scenario-1", "scenario-2"),
        scenarios=SCENARIOS,
    )


def _proposal() -> ExplicitNormalProposal:
    return ExplicitNormalProposal(
        coordinates=(MEAN_COORDINATE,), means=(0.1,), covariance=((0.64,),), source="synthetic:prior proposal"
    )


def _controls() -> ExplicitSamplingControls:
    return ExplicitSamplingControls(
        draw_count=4000, random_seed=87, minimum_effective_size=1000, maximum_single_weight=0.002
    )


def _densities(mean: float, offsets: tuple[float, ...]) -> tuple[float, ...]:
    # Density in measured Q: Normal density in ln(y), divided by y.
    return tuple(NormalDist(mean + b, 0.6).pdf(y) / exp(y) for y, b in zip(LOG_VALUES, offsets, strict=True))


def test_whole_record_correlated_marginal_and_single_scenario_jacobian() -> None:
    model = _model()
    theta = (0.3,)
    d1 = _densities(theta[0], (-0.35, -0.35, 0.1))
    d2 = _densities(theta[0], (0.45, 0.45, -0.3))
    joint = 0.35 * d1[0] * d1[1] * d1[2] + 0.65 * d2[0] * d2[1] * d2[2]
    separate_epochs = (0.35 * d1[0] * d1[1] + 0.65 * d2[0] * d2[1]) * (0.35 * d1[2] + 0.65 * d2[2])
    separate_rows = 1.0
    for first, second in zip(d1, d2, strict=True):
        separate_rows *= 0.35 * first + 0.65 * second
    assert near(exp(model.log_likelihood(theta)), joint, rel_tol=2e-13, abs_tol=0.0)
    assert abs(joint - separate_epochs) > 1e-4
    assert abs(joint - separate_rows) > 1e-4
    single = replace(model, scenarios=(replace(SCENARIOS[0], weight=1.0),), scenario_ids=("single",))
    assert near(exp(single.log_likelihood(theta)), d1[0] * d1[1] * d1[2], rel_tol=2e-13, abs_tol=0.0)


def test_no_error_and_unit_invariance() -> None:
    model = _model()
    zero = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    identity = replace(model, scenarios=(zero,), scenario_ids=("zero",))
    for mean in (-0.6, 0.3, 1.4):
        theta = (mean,)
        expected = model.annual_model.log_likelihood(theta)
        assert near(identity.log_likelihood(theta), expected, abs_tol=1e-13, rel_tol=0.0)
        converted = _model(scale=1000.0)
        expected_log = model.log_likelihood(theta) - 3 * log(1000)
        assert near(converted.log_likelihood(theta), expected_log, abs_tol=1e-12, rel_tol=0.0)
        expected_flow = 1000 * model.kernel(theta).isf(0.01)
        assert near(converted.kernel(theta).isf(0.01), expected_flow, rel_tol=1e-13, abs_tol=0.0)


def test_censor_probabilities_transform_without_density_jacobian() -> None:
    model = _model()
    rows = (
        AnnualObservation(
            year=2001, kind=ObservationKind.LEFT_CENSORED, exposure=ExposureKind.SYSTEMATIC, upper_bound=exp(0.4)
        ),
        AnnualObservation(
            year=2002, kind=ObservationKind.RIGHT_CENSORED, exposure=ExposureKind.SYSTEMATIC, lower_bound=exp(0.7)
        ),
        AnnualObservation(
            year=2003,
            kind=ObservationKind.INTERVAL_CENSORED,
            exposure=ExposureKind.SYSTEMATIC,
            lower_bound=exp(-0.2),
            upper_bound=exp(0.5),
        ),
    )
    annual = replace(model.annual_model, series=replace(model.annual_model.series, annual=rows))
    censored = replace(model, annual_model=annual)
    mean = 0.3
    total = 0.0
    for w, a, b in ((0.35, -0.35, 0.1), (0.65, 0.45, -0.3)):
        na = NormalDist(mean + a, 0.6)
        nb = NormalDist(mean + b, 0.6)
        total += w * na.cdf(0.4) * (1 - na.cdf(0.7)) * (nb.cdf(0.5) - nb.cdf(-0.2))
    assert near(exp(censored.log_likelihood((mean,))), total, rel_tol=2e-13, abs_tol=0.0)


def test_actual_importance_posterior_matches_independent_gaussian_mixture() -> None:
    model = _model()
    run = execute_shared_rating_lognormal_posterior(
        model, proposal=_proposal(), sampling=_controls(), settings_sha256="c" * 64
    )
    # Six asymptotic reference SEs at the predeclared draw count; not a
    # production precision certificate. Reference derivation in WP05 notes.
    assert abs(run.moments.parameters[0].mean - REFERENCE_MEAN) <= 6 * sqrt(MEAN_SNIS_VARIANCE / 4000)
    assert abs(run.moments.covariance[0][0] - REFERENCE_VARIANCE) <= 6 * sqrt(VARIANCE_SNIS_VARIANCE / 4000)
    assert run.particles.provenance.input_sha256 == "a" * 64
    assert run.particles.provenance.settings_sha256 == "c" * 64
    assert run.particles.provenance.evidence_status == EvidenceStatus.OBSERVED_ARTIFACT
    assert len(run.particles.draws) == 4000
    assert run.moments.effective_sample_size >= 1000
    assert run.moments.largest_weight <= 0.002


@pytest.mark.parametrize("years", [(2001,), (2001, 2002, 2003), (2001, 2002, 2004)])
def test_unresolved_or_overlapping_membership_refused(years: tuple[int, ...]) -> None:
    with pytest.raises(PosteriorBindingError, match="partition"):
        replace(_model(), membership=(replace(MEMBERSHIP[0], years=years), MEMBERSHIP[1]))


def test_duplicate_membership_source_and_bad_scenario_provenance_refused() -> None:
    model = _model()
    with pytest.raises(PosteriorBindingError, match="source records"):
        replace(model, membership=(MEMBERSHIP[0], replace(MEMBERSHIP[1], source_record=MEMBERSHIP[0].source_record)))
    with pytest.raises(PosteriorBindingError, match="scenario identities"):
        replace(model, scenario_ids=("same", "same"))
    with pytest.raises(PosteriorBindingError, match="SHA-256"):
        replace(model, scenario_sha256="not a digest")
    with pytest.raises(PosteriorBindingError, match="measurement law"):
        replace(model, measurement_law="native anchored multiplier")


@pytest.mark.parametrize(
    "scenario",
    [
        JointRatingScenario(weight=0.9, log_error_by_epoch=(("A", 0.0), ("B", 0.0))),
        JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0),)),
        JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("A", 0.0), ("B", 0.0))),
        JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", float("nan")), ("B", 0.0))),
        JointRatingScenario(weight=0.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0))),
    ],
)
def test_invalid_joint_vectors_refused_at_binding(scenario: JointRatingScenario) -> None:
    with pytest.raises(RatingEvidenceError):
        replace(_model(), scenarios=(scenario,), scenario_ids=("bad",))


@pytest.mark.parametrize("offset", [-1000.0, 1000.0])
def test_unrepresentable_transform_refused_before_sampling(offset: float) -> None:
    scenario = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", offset), ("B", 0.0)))
    with pytest.raises(PosteriorBindingError, match="floating point range"):
        replace(_model(), scenarios=(scenario,), scenario_ids=("bad",))


def test_unsupported_exposure_and_proposal_refused() -> None:
    model = _model()
    annual = model.annual_model
    historical = replace(annual.series.annual[0], exposure=ExposureKind.HISTORICAL)
    with pytest.raises(PosteriorBindingError, match="systematic"):
        replace(annual, series=replace(annual.series, annual=(historical, *annual.series.annual[1:])))
    proposal = replace(_proposal(), coordinates=(LOG_SD_COORDINATE,))
    with pytest.raises(SamplingError, match="source-coordinate names and order must match exactly"):
        execute_shared_rating_lognormal_posterior(model, proposal=proposal, sampling=_controls())


def test_missing_rows_remain_in_membership_but_not_likelihood() -> None:
    model = _model()
    rows = model.annual_model.series.annual
    missing = replace(rows[1], kind=ObservationKind.MISSING, value=None)
    annual = replace(model.annual_model, series=replace(model.annual_model.series, annual=(rows[0], missing, rows[2])))
    bound = replace(model, annual_model=annual)
    d1 = _densities(0.3, (-0.35, -0.35, 0.1))
    d2 = _densities(0.3, (0.45, 0.45, -0.3))
    expected = 0.35 * d1[0] * d1[2] + 0.65 * d2[0] * d2[2]
    assert near(exp(bound.log_likelihood((0.3,))), expected, rel_tol=2e-13, abs_tol=0.0)
    with pytest.raises(PosteriorBindingError, match="partition"):
        replace(bound, membership=(replace(MEMBERSHIP[0], years=(2001,)), MEMBERSHIP[1]))


def test_grouped_zero_threshold_and_native_flags_are_not_admitted() -> None:
    annual = _model().annual_model
    group = CensorGroup(
        threshold=1.0,
        exposure=ExposureKind.HISTORICAL,
        count_at_or_below=1,
        count_above=0,
        start_year=2000,
        end_year=2000,
        source_record="synthetic:group",
    )
    with pytest.raises(PosteriorBindingError, match="grouped or zero-threshold"):
        replace(annual, series=replace(annual.series, groups=(group,)))
    with pytest.raises(PosteriorBindingError, match="grouped or zero-threshold"):
        replace(annual, series=replace(annual.series, zero_threshold=0.1))
    flagged = replace(annual.series.annual[0], source_flag="unknown")
    with pytest.raises(PosteriorBindingError, match="native flags"):
        replace(annual, series=replace(annual.series, annual=(flagged, *annual.series.annual[1:])))


def _estimated_model(*, scale: float = 1.0, mixed: bool = False) -> SharedRatingLognormalPosterior:
    model = _model(scale=scale)
    annual = model.annual_model
    prior = replace(
        annual.prior,
        coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE),
        means=(0.1, log(0.6)),
        covariance=((0.64, 0.04), (0.04, 0.1225)),
    )
    rows = annual.series.annual
    if mixed:
        rows = (
            rows[0],
            replace(rows[1], kind=ObservationKind.RIGHT_CENSORED, value=None, lower_bound=scale * exp(0.7)),
            replace(
                rows[2],
                kind=ObservationKind.INTERVAL_CENSORED,
                value=None,
                lower_bound=scale * exp(-0.2),
                upper_bound=scale * exp(0.5),
            ),
        )
    return replace(
        model,
        annual_model=replace(annual, series=replace(annual.series, annual=rows), fixed_log_sd=None, prior=prior),
    )


@pytest.mark.parametrize("mixed", [False, True])
def test_estimated_scale_joint_conditional_and_unit_limits(mixed: bool) -> None:
    model = _estimated_model(mixed=mixed)
    converted = _estimated_model(scale=1000, mixed=mixed)
    theta = (0.3, log(0.8))

    def conditional(a: float, b: float) -> float:
        na = NormalDist(theta[0] + a, 0.8)
        nb = NormalDist(theta[0] + b, 0.8)
        first = na.pdf(0.2) / exp(0.2)
        if mixed:
            return first * (1 - na.cdf(0.7)) * (nb.cdf(0.5) - nb.cdf(-0.2))
        return first * na.pdf(0.8) / exp(0.8) * nb.pdf(-0.1) / exp(-0.1)

    expected = 0.35 * conditional(-0.35, 0.1) + 0.65 * conditional(0.45, -0.3)
    assert near(exp(model.log_likelihood(theta)), expected, rel_tol=2e-13, abs_tol=0.0)
    single = replace(model, scenarios=(replace(SCENARIOS[0], weight=1.0),), scenario_ids=("single",))
    assert near(exp(single.log_likelihood(theta)), conditional(-0.35, 0.1), rel_tol=2e-13, abs_tol=0.0)
    zero = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    identity = replace(model, scenarios=(zero,), scenario_ids=("zero",))
    assert near(identity.log_likelihood(theta), model.annual_model.log_likelihood(theta), abs_tol=1e-13)
    expected_log = model.log_likelihood(theta) - (1 if mixed else 3) * log(1000)
    assert near(converted.log_likelihood(theta), expected_log, abs_tol=1e-12, rel_tol=0.0)
    assert near(converted.kernel(theta).isf(0.01), 1000 * model.kernel(theta).isf(0.01), rel_tol=1e-13)
    # Changing the reference, not the physical unit, shifts only the log mean.
    # Translate the supplied prior consistently; measured density and true-flow
    # output must remain invariant with no additional parameter Jacobian.
    shift = log(10.0)
    annual = model.annual_model
    prior = replace(annual.prior, means=(annual.prior.means[0] - shift, annual.prior.means[1]))
    reanchored = replace(model, annual_model=replace(annual, reference_discharge=10.0, prior=prior))
    shifted = (theta[0] - shift, theta[1])
    assert near(reanchored.log_likelihood(shifted), model.log_likelihood(theta), abs_tol=1e-12, rel_tol=0.0)
    assert near(reanchored.target().log_prior(shifted), model.target().log_prior(theta), abs_tol=1e-12, rel_tol=0.0)
    assert near(reanchored.kernel(shifted).isf(0.01), model.kernel(theta).isf(0.01), rel_tol=1e-13, abs_tol=0.0)


@pytest.mark.parametrize("mixed", [False, True])
def test_estimated_scale_actual_sampler_and_normalizer(mixed: bool) -> None:
    model = _estimated_model(mixed=mixed)
    prior = model.annual_model.prior
    proposal = ExplicitNormalProposal(
        coordinates=prior.coordinates, means=prior.means, covariance=prior.covariance, source="synthetic:prior proposal"
    )
    controls = replace(_controls(), maximum_single_weight=0.004)
    run = execute_shared_rating_lognormal_posterior(model, proposal=proposal, sampling=controls)
    # Independent two-coordinate Gauss-Legendre reference, measured-flow density.
    # Six reference SEs, not a production precision certificate.
    if mixed:
        z, ess_fraction = 0.02387331173721428, 0.5551988911030626
        means = (0.3358658441802027, -0.503706007845218)
        coefficients = (0.14175513770507114, 0.15204114350725634)
        covariance = (0.14417709328383632, 0.01820968420912196, 0.09708690177007082)
        covariance_coefficients = (0.0377007298782848, 0.013178757347101736, 0.025011685675538728)
    else:
        z, ess_fraction = 0.027676319960121203, 0.4000086079991695
        means = (0.14076754259213914, -0.6347486447335592)
        coefficients = (0.10536886046384272, 0.2741856402285541)
        covariance = (0.10365975965441479, 0.011317702192904847, 0.0997066360864789)
        covariance_coefficients = (0.02306958038892522, 0.008932912552476316, 0.04953838083052767)
    particles = run.particles
    normalizer = (
        fsum(
            exp(a + b - c)
            for a, b, c in zip(particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True)
        )
        / controls.draw_count
    )
    assert abs(normalizer - z) <= 6 * z * sqrt((1 / ess_fraction - 1) / controls.draw_count)
    for parameter, expected, coefficient in zip(run.moments.parameters, means, coefficients, strict=True):
        assert abs(parameter.mean - expected) <= 6 * sqrt(coefficient / controls.draw_count)
    actual_covariance = (run.moments.covariance[0][0], run.moments.covariance[0][1], run.moments.covariance[1][1])
    for actual, expected, coefficient in zip(actual_covariance, covariance, covariance_coefficients, strict=True):
        assert abs(actual - expected) <= 6 * sqrt(coefficient / controls.draw_count)
    assert particles.coordinates == (MEAN_COORDINATE, LOG_SD_COORDINATE)
    assert particles.provenance.method_version == "explicit-shared-rating-lognormal-posterior/2"
    assert run.moments.effective_sample_size >= controls.minimum_effective_size
    assert run.moments.largest_weight <= controls.maximum_single_weight


@pytest.mark.parametrize("identity", [False, True])
def test_estimated_scale_actual_single_scenario_and_identity_posteriors(identity: bool) -> None:
    model = _estimated_model()
    scenario = (
        JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
        if identity
        else replace(SCENARIOS[0], weight=1.0)
    )
    model = replace(model, scenarios=(scenario,), scenario_ids=("single",))
    prior = model.annual_model.prior
    proposal = ExplicitNormalProposal(
        coordinates=prior.coordinates, means=prior.means, covariance=prior.covariance, source="synthetic:prior proposal"
    )
    controls = replace(_controls(), maximum_single_weight=0.004)
    run = execute_shared_rating_lognormal_posterior(model, proposal=proposal, sampling=controls)
    if identity:
        z, ess_fraction = 0.022754733191069396, 0.43124186815069504
        means = (0.27230939104161694, -0.5712878688556523)
        coefficients = (0.10528527930672166, 0.17362422805857708)
        covariance = (0.10011376810715965, 0.0005953234027032683, 0.08627417941226008)
        covariance_coefficients = (0.02016519957194323, 0.0074423959832505965, 0.022902324193850587)
    else:
        z, ess_fraction = 0.009521055126390173, 0.4611624951740037
        means = (0.43441701061550064, -0.44248106045005026)
        coefficients = (0.1398607420596488, 0.11950221024935809)
        covariance = (0.12122234544827043, -0.0029167965360910528, 0.0738196685338873)
        covariance_coefficients = (0.029980410592801477, 0.008808309844441652, 0.013532550229544426)
    particles = run.particles
    normalizer = (
        fsum(
            exp(a + b - c)
            for a, b, c in zip(particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True)
        )
        / controls.draw_count
    )
    assert abs(normalizer - z) <= 6 * z * sqrt((1 / ess_fraction - 1) / controls.draw_count)
    for parameter, expected, coefficient in zip(run.moments.parameters, means, coefficients, strict=True):
        assert abs(parameter.mean - expected) <= 6 * sqrt(coefficient / controls.draw_count)
    actual_covariance = (run.moments.covariance[0][0], run.moments.covariance[0][1], run.moments.covariance[1][1])
    for actual, expected, coefficient in zip(actual_covariance, covariance, covariance_coefficients, strict=True):
        assert abs(actual - expected) <= 6 * sqrt(coefficient / controls.draw_count)


@pytest.mark.parametrize("estimated", [False, True])
def test_microscopic_rating_transform_refused(estimated: bool) -> None:
    # #10: Q = R = 100, mu = 0, SD = 1e-16, b = 5e-17.
    # The rounded physical transform is the identity, despite a half-SD shift.
    model = _estimated_model(scale=100.0) if estimated else _model(scale=100.0)
    annual = model.annual_model
    rows = tuple(replace(row, value=100.0) for row in annual.series.annual)
    annual = replace(annual, series=replace(annual.series, annual=rows))
    scenario = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 5e-17), ("B", 0.0)))
    assert 100.0 * exp(-5e-17) == 100.0
    if estimated:
        model = replace(model, annual_model=annual, scenarios=(scenario,), scenario_ids=("small-offset",))
        with pytest.raises(PosteriorBindingError, match="rating transformation is unresolved"):
            model.log_likelihood((0.0, log(1e-16)))
    else:
        annual = replace(annual, fixed_log_sd=log(1e-16))
        with pytest.raises(PosteriorBindingError, match="rating transformation is unresolved"):
            replace(model, annual_model=annual, scenarios=(scenario,), scenario_ids=("small-offset",))
        zero = replace(scenario, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
        identity = replace(model, annual_model=annual, scenarios=(zero,), scenario_ids=("zero",))
        assert near(identity.log_likelihood((0.0,)), annual.log_likelihood((0.0,)), abs_tol=1e-13)


def test_small_flow_with_ordinary_scale_retains_measured_density() -> None:
    model = _model(scale=1e-4)
    mean = 0.3
    d1 = _densities(mean, (-0.35, -0.35, 0.1))
    d2 = _densities(mean, (0.45, 0.45, -0.3))
    expected = (0.35 * d1[0] * d1[1] * d1[2] + 0.65 * d2[0] * d2[1] * d2[2]) / 1e-12
    assert near(exp(model.log_likelihood((mean,))), expected, rel_tol=2e-13, abs_tol=0.0)
