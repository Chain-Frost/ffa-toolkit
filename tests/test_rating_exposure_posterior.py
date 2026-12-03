"""Independent mixed-exposure shared-rating likelihood and sampler references."""

from dataclasses import replace
from math import exp, fsum, log, sqrt
from statistics import NormalDist

import pytest

from ffa_methods.contracts import AnnualObservation, CensorGroup, ExposureKind, ObservationKind, ObservationSeries
from ffa_methods.exposure_posterior import (
    EXPOSURE_CLASSIFICATION,
    ClassifiedExposureLognormalPosterior,
    ClassifiedLognormalExposure,
)
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_methods.likelihood import HistoricalPeriod
from ffa_methods.lognormal_posterior import LOG_SD_COORDINATE, MEAN_COORDINATE, PosteriorBindingError
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.rating_errors import JointRatingScenario, RatingEvidenceError
from ffa_methods.rating_posterior import (
    EXPOSURE_METHOD_VERSION,
    MEASURED_THRESHOLD_FRAME,
    MEASUREMENT_LAW,
    ExposureRatingEpochMembership,
    SharedRatingExposureLognormalPosterior,
    execute_shared_rating_exposure_lognormal_posterior,
)
from tests.numeric_assertions import near

SCENARIOS = (
    JointRatingScenario(weight=0.35, log_error_by_epoch=(("A", -0.35), ("B", 0.1))),
    JointRatingScenario(weight=0.65, log_error_by_epoch=(("A", 0.45), ("B", -0.3))),
)


def _model(*, scale: float = 1.0) -> SharedRatingExposureLognormalPosterior:
    evidence = ClassifiedLognormalExposure(
        series=ObservationSeries(
            discharge_unit="m3/s" if scale == 1.0 else "L/s",
            year_definition="calendar year",
            annual=(
                AnnualObservation(
                    year=2001, kind=ObservationKind.EXACT, exposure=ExposureKind.SYSTEMATIC, value=scale * exp(0.2)
                ),
                AnnualObservation(
                    year=2002,
                    kind=ObservationKind.RIGHT_CENSORED,
                    exposure=ExposureKind.SYSTEMATIC,
                    lower_bound=scale * exp(0.7),
                ),
                AnnualObservation(year=2003, kind=ObservationKind.MISSING, exposure=ExposureKind.SYSTEMATIC),
            ),
            groups=(
                CensorGroup(
                    threshold=scale * exp(0.1),
                    exposure=ExposureKind.HISTORICAL,
                    count_at_or_below=1,
                    count_above=1,
                    start_year=1998,
                    end_year=1999,
                    source_record="synthetic:count",
                ),
            ),
        ),
        historical_periods=(
            HistoricalPeriod(
                start_year=1995,
                end_year=1997,
                threshold=scale * exp(0.25),
                known_exceedances=((1995, scale * exp(0.8)),),
                unmeasured_exceedances=1,
                source_record="synthetic:history",
            ),
        ),
        source="synthetic:disjoint mixed measured exposure",
        source_sha256="a" * 64,
        source_classification=EXPOSURE_CLASSIFICATION,
    )
    exposure_model = ClassifiedExposureLognormalPosterior(
        evidence=evidence,
        reference_discharge=scale,
        fixed_log_sd=log(0.6),
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE,),
            means=(0.1,),
            covariance=((0.64,),),
            source="synthetic:Gaussian prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )
    return SharedRatingExposureLognormalPosterior(
        exposure_model=exposure_model,
        measurement_law=MEASUREMENT_LAW,
        threshold_frame=MEASURED_THRESHOLD_FRAME,
        membership=(
            ExposureRatingEpochMembership(
                identifier="A",
                source_record="synthetic:survey-A",
                annual_years=(2001, 2002, 2003),
                period_source_records=("synthetic:history",),
            ),
            ExposureRatingEpochMembership(
                identifier="B",
                source_record="synthetic:survey-B",
                annual_years=(),
                period_source_records=("synthetic:count",),
            ),
        ),
        scenario_source="synthetic:two correlated vectors",
        scenario_sha256="b" * 64,
        scenario_ids=("first", "second"),
        scenarios=SCENARIOS,
    )


def _conditional(mean: float, a: float, b: float) -> tuple[float, float]:
    na = NormalDist(mean + a, 0.6)
    nb = NormalDist(mean + b, 0.6)
    fa, fb = na.cdf(0.25), nb.cdf(0.1)
    # Known-year measured density occurs only once. One unknown exceedance
    # and one nonexceedance in the remaining two years have multiplicity two.
    epoch_a = na.pdf(0.2) / exp(0.2) * (1 - na.cdf(0.7)) * na.pdf(0.8) / exp(0.8) * 2 * fa * (1 - fa)
    epoch_b = 2 * fb * (1 - fb)
    return epoch_a, epoch_b


def test_combined_counts_and_known_year_density_are_conditional_on_whole_scenario() -> None:
    model = _model()
    mean = 0.3
    a1, b1 = _conditional(mean, -0.35, 0.1)
    a2, b2 = _conditional(mean, 0.45, -0.3)
    expected = 0.35 * a1 * b1 + 0.65 * a2 * b2
    assert near(exp(model.log_likelihood((mean,))), expected, rel_tol=2e-13)
    assert abs(expected - (0.35 * a1 + 0.65 * a2) * (0.35 * b1 + 0.65 * b2)) > 1e-5
    single = replace(model, scenarios=(replace(SCENARIOS[0], weight=1.0),), scenario_ids=("single",))
    assert near(exp(single.log_likelihood((mean,))), a1 * b1, rel_tol=2e-13)
    zero = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    identity = replace(model, scenarios=(zero,), scenario_ids=("identity",))
    assert near(identity.log_likelihood((mean,)), model.exposure_model.log_likelihood((mean,)), abs_tol=1e-13)
    converted = _model(scale=1000.0)
    assert near(converted.log_likelihood((mean,)), model.log_likelihood((mean,)) - 2 * log(1000), abs_tol=1e-12)
    assert near(converted.kernel((mean,)).isf(0.01), 1000 * model.kernel((mean,)).isf(0.01), rel_tol=1e-13)
    # A new reference shifts the mean, but does not rescale measured thresholds.
    shift = log(10.0)
    exposure = model.exposure_model
    prior = replace(exposure.prior, means=(exposure.prior.means[0] - shift,))
    reanchored = replace(model, exposure_model=replace(exposure, reference_discharge=10.0, prior=prior))
    shifted = (mean - shift,)
    assert near(reanchored.log_likelihood(shifted), model.log_likelihood((mean,)), abs_tol=1e-12, rel_tol=0.0)
    assert near(reanchored.target().log_prior(shifted), model.target().log_prior((mean,)), abs_tol=1e-12, rel_tol=0.0)
    assert near(reanchored.kernel(shifted).isf(0.01), model.kernel((mean,)).isf(0.01), rel_tol=1e-13, abs_tol=0.0)


def test_actual_combined_posterior_and_normalizer() -> None:
    model = _model()
    proposal = ExplicitNormalProposal(
        coordinates=(MEAN_COORDINATE,), means=(0.1,), covariance=((0.64,),), source="synthetic:prior proposal"
    )
    controls = ExplicitSamplingControls(
        draw_count=4000, random_seed=87, minimum_effective_size=1000, maximum_single_weight=0.002
    )
    run = execute_shared_rating_exposure_lognormal_posterior(
        model, proposal=proposal, sampling=controls, settings_sha256="c" * 64
    )
    z = fsum(exp(v) for v in run.particles.log_likelihood) / controls.draw_count
    assert abs(z - 0.0022812559036971556) <= 6 * sqrt(5.44697876879614e-6 / controls.draw_count)
    assert abs(run.moments.parameters[0].mean - 0.24614045587506636) <= 6 * sqrt(0.09191224988889826 / 4000)
    assert run.particles.provenance.method_version == EXPOSURE_METHOD_VERSION
    assert run.particles.provenance.input_sha256 == "a" * 64
    assert run.particles.provenance.settings_sha256 == "c" * 64
    assert run.moments.effective_sample_size >= controls.minimum_effective_size


def test_period_membership_and_threshold_frame_fail_closed() -> None:
    model = _model()
    first, second = model.membership
    with pytest.raises(PosteriorBindingError, match="threshold frame"):
        replace(model, threshold_frame="true_discharge")
    with pytest.raises(PosteriorBindingError, match="complete period source identity"):
        replace(model, membership=(replace(first, period_source_records=()), second))
    with pytest.raises(PosteriorBindingError, match="complete period source identity"):
        replace(model, membership=(first, replace(second, period_source_records=("synthetic:history",))))
    with pytest.raises(PosteriorBindingError, match="partition every source year"):
        replace(model, membership=(replace(first, annual_years=(2001, 2002)), second))
    with pytest.raises(RatingEvidenceError, match="name every epoch"):
        replace(
            model,
            scenarios=(JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0),)),),
            scenario_ids=("bad",),
        )
    with pytest.raises(PosteriorBindingError, match="floating point range"):
        replace(
            model,
            scenarios=(JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 1000.0))),),
            scenario_ids=("bad",),
        )


def test_combined_microscopic_rating_scale_refused() -> None:
    model = _model()
    exposure = replace(model.exposure_model, fixed_log_sd=log(1e-16))
    with pytest.raises(PosteriorBindingError, match="rating transformation is unresolved"):
        replace(model, exposure_model=exposure)


def test_estimated_scale_combined_binding_stays_refused() -> None:
    model = _model()
    prior = replace(
        model.exposure_model.prior,
        coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE),
        means=(0.1, log(0.6)),
        covariance=((0.64, 0.04), (0.04, 0.1225)),
    )
    exposure = replace(model.exposure_model, fixed_log_sd=None, prior=prior)
    with pytest.raises(PosteriorBindingError, match="requires fixed log-flow SD"):
        replace(model, exposure_model=exposure)
