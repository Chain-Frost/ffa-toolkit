"""Independent mixed-exposure shared-rating likelihood and sampler references."""

import json
from dataclasses import replace
from hashlib import sha256
from math import exp, fsum, log, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import cast

import pytest

from ffa_methods.bayesian_outputs import probability_outputs, quantile_outputs
from ffa_methods.cli import main
from ffa_methods.contracts import AnnualObservation, CensorGroup, ExposureKind, ObservationKind, ObservationSeries
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.exposure_posterior import (
    EXPOSURE_CLASSIFICATION,
    ClassifiedExposureLognormalPosterior,
    ClassifiedLognormalExposure,
    execute_exposure_lognormal_posterior,
)
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls, IndependentSamplingResult
from ffa_methods.likelihood import HistoricalPeriod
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
    ESTIMATED_EXPOSURE_METHOD_VERSION,
    EXPOSURE_METHOD_VERSION,
    MEASURED_THRESHOLD_FRAME,
    MEASUREMENT_LAW,
    ExposureRatingEpochMembership,
    RatingEpochMembership,
    SharedRatingExposureLognormalPosterior,
    SharedRatingLognormalPosterior,
    execute_shared_rating_exposure_lognormal_posterior,
    execute_shared_rating_lognormal_posterior,
)
from ffa_methods.reporting import write_report_bundle
from ffa_methods.wp06_report_bridge import wp06_output_analysis_result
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


def _conditional(mean: float, a: float, b: float, sd: float = 0.6) -> tuple[float, float]:
    na = NormalDist(mean + a, sd)
    nb = NormalDist(mean + b, sd)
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


def _estimated_model(*, scale: float = 1.0) -> SharedRatingExposureLognormalPosterior:
    model = _model(scale=scale)
    prior = replace(
        model.exposure_model.prior,
        coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE),
        means=(0.1, log(0.6)),
        covariance=((0.64, 0.04), (0.04, 0.1225)),
    )
    exposure = replace(model.exposure_model, fixed_log_sd=None, prior=prior)
    return replace(model, exposure_model=exposure)


def test_estimated_combined_conditional_and_transforms() -> None:
    model = _estimated_model()
    theta = (0.3, log(0.8))
    a1, b1 = _conditional(theta[0], -0.35, 0.1, exp(theta[1]))
    a2, b2 = _conditional(theta[0], 0.45, -0.3, exp(theta[1]))
    expected = 0.35 * a1 * b1 + 0.65 * a2 * b2
    assert near(exp(model.log_likelihood(theta)), expected, rel_tol=2e-13, abs_tol=0.0)
    assert abs(expected - (0.35 * a1 + 0.65 * a2) * (0.35 * b1 + 0.65 * b2)) > 1e-5
    single = replace(model, scenarios=(replace(SCENARIOS[0], weight=1.0),), scenario_ids=("single",))
    assert near(exp(single.log_likelihood(theta)), a1 * b1, rel_tol=2e-13, abs_tol=0.0)
    converted = _estimated_model(scale=1000.0)
    assert near(converted.log_likelihood(theta), model.log_likelihood(theta) - 2 * log(1000), abs_tol=1e-12)
    assert near(converted.kernel(theta).isf(0.01), 1000 * model.kernel(theta).isf(0.01), rel_tol=1e-13)
    exposure = model.exposure_model
    shift = log(10.0)
    prior = replace(exposure.prior, means=(exposure.prior.means[0] - shift, exposure.prior.means[1]))
    shifted = (theta[0] - shift, theta[1])
    reanchored = replace(model, exposure_model=replace(exposure, reference_discharge=10.0, prior=prior))
    assert near(reanchored.log_likelihood(shifted), model.log_likelihood(theta), abs_tol=1e-12, rel_tol=0.0)
    assert near(reanchored.target().log_prior(shifted), model.target().log_prior(theta), abs_tol=1e-12, rel_tol=0.0)
    assert near(reanchored.kernel(shifted).isf(0.01), model.kernel(theta).isf(0.01), rel_tol=1e-13)
    with pytest.raises(PosteriorBindingError, match="rating transformation is unresolved"):
        model.log_likelihood((0.3, log(1e-16)))


def _estimated_proposal(model: SharedRatingExposureLognormalPosterior) -> ExplicitNormalProposal:
    prior = model.exposure_model.prior
    return ExplicitNormalProposal(
        coordinates=prior.coordinates, means=prior.means, covariance=prior.covariance, source="synthetic:prior proposal"
    )


@pytest.mark.parametrize("seed", [51, 87])
def test_estimated_combined_posterior_reference(seed: int) -> None:
    model = _estimated_model()
    controls = ExplicitSamplingControls(
        draw_count=4000, random_seed=seed, minimum_effective_size=1000, maximum_single_weight=0.002
    )
    run = execute_shared_rating_exposure_lognormal_posterior(
        model, proposal=_estimated_proposal(model), sampling=controls
    )
    particles = run.particles
    normalizer = (
        fsum(
            exp(a + b - c)
            for a, b, c in zip(particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True)
        )
        / controls.draw_count
    )
    # Independent tensor Gauss-Legendre quadrature; six reference SNIS SEs.
    assert abs(normalizer - 0.0020190839590615356) <= 6 * sqrt(4.48392911018823e-6 / 4000)
    means = (0.2615201191458079, -0.4434661012795895)
    coefficients = (0.11703784493137864, 0.1611788124966457)
    for parameter, expected, coefficient in zip(run.moments.parameters, means, coefficients, strict=True):
        assert abs(parameter.mean - expected) <= 6 * sqrt(coefficient / 4000)
    actual = (run.moments.covariance[0][0], run.moments.covariance[0][1], run.moments.covariance[1][1])
    expected_covariance = (0.10604619554181072, 0.016919193652589534, 0.09082561445765441)
    covariance_coefficients = (0.024192473806496414, 0.010553904352459953, 0.024097577287199363)
    for value, expected, coefficient in zip(actual, expected_covariance, covariance_coefficients, strict=True):
        assert abs(value - expected) <= 6 * sqrt(coefficient / 4000)
    assert particles.coordinates == (MEAN_COORDINATE, LOG_SD_COORDINATE)
    assert particles.provenance.method_version == ESTIMATED_EXPOSURE_METHOD_VERSION
    probability = probability_outputs(particles, 2.0, model.kernel, interval_mass=0.8)
    assert abs(probability.expected_aep - 0.2630742651750567) <= 6 * sqrt(0.03696216741801216 / 4000)
    upper = quantile_outputs(particles, 0.9, model.kernel, interval_mass=0.8, mean_undefined_reason="divergent")
    assert 3.191921183544964 <= upper.predictive_quantile <= 3.591009636825832


def test_estimated_combined_posterior_limits() -> None:
    model = _estimated_model()
    proposal = _estimated_proposal(model)
    controls = ExplicitSamplingControls(
        draw_count=400, random_seed=87, minimum_effective_size=20, maximum_single_weight=0.1
    )
    zero = JointRatingScenario(weight=1.0, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    identity = replace(model, scenarios=(zero,), scenario_ids=("identity",))
    rated = execute_shared_rating_exposure_lognormal_posterior(identity, proposal=proposal, sampling=controls)
    plain = execute_exposure_lognormal_posterior(model.exposure_model, proposal=proposal, sampling=controls)
    _assert_same_posterior(rated, plain)

    exposure = model.exposure_model
    series = replace(exposure.evidence.series, groups=())
    annual = ClassifiedLognormalPosterior(
        series=series,
        source=exposure.evidence.source,
        source_sha256=exposure.evidence.source_sha256,
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=exposure.reference_discharge,
        fixed_log_sd=None,
        prior=exposure.prior,
    )
    combined = replace(
        model,
        exposure_model=replace(exposure, evidence=replace(exposure.evidence, series=series, historical_periods=())),
        membership=(
            replace(model.membership[0], annual_years=(2001, 2003), period_source_records=()),
            replace(model.membership[1], annual_years=(2002,), period_source_records=()),
        ),
    )
    systematic = SharedRatingLognormalPosterior(
        annual_model=annual,
        measurement_law=combined.measurement_law,
        membership=tuple(
            RatingEpochMembership(identifier=item.identifier, source_record=item.source_record, years=item.annual_years)
            for item in combined.membership
        ),
        scenario_source=combined.scenario_source,
        scenario_sha256=combined.scenario_sha256,
        scenario_ids=combined.scenario_ids,
        scenarios=combined.scenarios,
    )
    rated = execute_shared_rating_exposure_lognormal_posterior(combined, proposal=proposal, sampling=controls)
    plain = execute_shared_rating_lognormal_posterior(systematic, proposal=proposal, sampling=controls)
    _assert_same_posterior(rated, plain)


def _assert_same_posterior(a: IndependentSamplingResult, b: IndependentSamplingResult) -> None:
    assert a.particles.draws == b.particles.draws
    assert a.particles.log_prior == b.particles.log_prior
    assert a.particles.log_proposal == b.particles.log_proposal
    for x, y in zip(a.particles.log_likelihood, b.particles.log_likelihood, strict=True):
        assert near(x, y, abs_tol=1e-12, rel_tol=1e-12)
    for x, y in zip(a.particles.weights, b.particles.weights, strict=True):
        assert near(x, y, abs_tol=1e-14, rel_tol=1e-12)


EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _combined_example(*, estimated: bool = False) -> tuple[bytes, bytes]:
    config = (
        "classified-exposure-shared-rating-estimated-settings.json"
        if estimated
        else "classified-exposure-shared-rating-settings.json"
    )
    return (EXAMPLES / "classified-exposure-shared-rating.json").read_bytes(), (EXAMPLES / config).read_bytes()


def _json_object(raw: bytes) -> dict[str, object]:
    return cast(dict[str, object], json.loads(raw))


def _encode(value: object) -> bytes:
    return json.dumps(value, allow_nan=False).encode()


def test_combined_cli_binding_matches_internal_reference(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    raw, config = _combined_example()
    captured: list[IndependentSamplingResult] = []

    def capture(
        model: SharedRatingExposureLognormalPosterior,
        *,
        proposal: ExplicitNormalProposal,
        sampling: ExplicitSamplingControls,
        settings_sha256: str | None = None,
    ) -> IndependentSamplingResult:
        # Execute the existing real sampler; retain its likelihood values for the
        # original prior-proposal normalizer comparison, not a mocked inference.
        run = execute_shared_rating_exposure_lognormal_posterior(
            model, proposal=proposal, sampling=sampling, settings_sha256=settings_sha256
        )
        captured.append(run)
        return run

    monkeypatch.setattr("ffa_methods.bayesian_workflow.execute_shared_rating_exposure_lognormal_posterior", capture)
    result, settings = calculate_from_bytes(raw, config)
    assert len(captured) == 1
    run = captured[0]
    z = fsum(exp(v) for v in run.particles.log_likelihood) / 4000
    assert abs(z - 0.0022812559036971556) <= 6 * sqrt(5.44697876879614e-6 / 4000)
    assert abs(result.parameters[0].mean - 0.24614045587506636) <= 6 * sqrt(0.09191224988889826 / 4000)

    # Same frozen source/seed/prior/proposal through the pre-existing internal binding.
    model = _model()
    proposal = ExplicitNormalProposal(
        coordinates=(MEAN_COORDINATE,), means=(0.1,), covariance=((0.64,),), source="synthetic:prior proposal"
    )
    expected = execute_shared_rating_exposure_lognormal_posterior(model, proposal=proposal, sampling=run.controls)
    reference = wp06_output_analysis_result(
        provenance=expected.particles.provenance,
        parameters=expected.moments.parameters,
        discharge_unit="m3/s",
        quantiles=(quantile_outputs(expected.particles, 0.9, model.kernel, interval_mass=0.8),),
        probabilities=(probability_outputs(expected.particles, 2, model.kernel, interval_mass=0.8),),
    )
    assert near(result.parameters[0].mean, reference.parameters[0].mean, rel_tol=1e-12)
    for actual, wanted in zip(result.values, reference.values, strict=True):
        assert replace(actual, value=wanted.value) == wanted
        assert near(actual.value, wanted.value, rel_tol=1e-12)

    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    assert result.provenance.settings_sha256 == sha256(config).hexdigest()
    assert result.provenance.method_version == EXPOSURE_METHOD_VERSION
    assert result.precision_audit is None
    assert settings["declared_year_count"] == 8
    assert settings["informative_year_count"] == 7
    counts = _json_object(cast(str, settings["source_observation_counts"]).encode())
    assert counts["exact"] == 2
    assert counts["right_censored"] == 1
    assert counts["missing"] == 1
    assert counts["excluded"] == 0
    assert settings["counted_years_at_or_below"] == 2
    assert settings["counted_years_above"] == 2
    assert settings["epoch_count"] == 2
    assert settings["scenario_count"] == 2
    rating = cast(dict[str, object], _json_object(config)["rating"])
    canonical = json.dumps(rating, allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
    assert settings["rating_settings_sha256"] == sha256(canonical.encode()).hexdigest()
    assert settings["rating"] == canonical
    assert settings["observation_frame"] == MEASURED_THRESHOLD_FRAME
    assert settings["threshold_frame"] == MEASURED_THRESHOLD_FRAME
    assert settings["prediction_quantity"] == "true_discharge"
    assert "likelihood_ledger_at_posterior_mean_coordinate" not in settings
    assert near(
        cast(float, settings["joint_marginal_log_likelihood_at_posterior_mean"]),
        model.log_likelihood((result.parameters[0].mean,)),
        rel_tol=1e-12,
    )

    # Plot capability belongs to the source, not this rated likelihood.
    settings["single_threshold_plot_admitted"] = True
    refused = tmp_path / "plot"
    with pytest.raises(ValueError, match="frequency reports are not supported"):
        write_report_bundle(result, refused, settings=settings, source_inputs=(raw, config), frequency_report=True)
    assert not refused.exists()


@pytest.mark.parametrize("estimated", [False, True])
def test_combined_cli_source_snapshots_replay_and_plot_refusal(tmp_path: Path, estimated: bool) -> None:
    raw, config = _combined_example(estimated=estimated)
    source, settings = tmp_path / "source.json", tmp_path / "settings.json"
    source.write_bytes(raw)
    settings.write_bytes(config)
    first, replay = tmp_path / "first", tmp_path / "replay"
    args = ["fit", "--ams", str(source), "--settings", str(settings)]
    assert main([*args, "--output", str(first)]) == 0
    assert (first / "source-exposure.json").read_bytes() == raw
    assert (first / "source-settings.json").read_bytes() == config
    assert {item.name for item in first.iterdir()} == {
        "results.json",
        "results.csv",
        "report.txt",
        "source-exposure.json",
        "source-settings.json",
    }
    assert (
        main(
            [
                "fit",
                "--ams",
                str(first / "source-exposure.json"),
                "--settings",
                str(first / "source-settings.json"),
                "--output",
                str(replay),
            ]
        )
        == 0
    )
    for item in first.iterdir():
        assert item.read_bytes() == (replay / item.name).read_bytes()
    report = (first / "report.txt").read_text(encoding="utf-8")
    if estimated:
        assert "UNDEFINED posterior mean quantile" in report
        assert "All positive raw predictive discharge moments diverge" in report
    assert "true discharge" in report
    assert "measured discharge frame" in report
    assert "ffa fit --ams source-exposure.json --settings source-settings.json --output replay-report" in report
    refused = tmp_path / "plot"
    with pytest.raises(SystemExit) as exc:
        main([*args, "--output", str(refused), "--frequency-report"])
    assert exc.value.code == 2
    assert not refused.exists()


def test_combined_advisory_uses_measured_exact_peaks_not_counts_or_bounds() -> None:
    raw, config = _combined_example()
    source, settings = _json_object(raw), _json_object(config)
    annual = cast(list[dict[str, object]], source["annual"])
    annual.append(
        {
            "id": "annual-2004",
            "year": 2004,
            "kind": "excluded",
            "value": "0.01",
            "lower": None,
            "upper": None,
            "reason": "synthetic analyst exclusion",
        }
    )
    raw = _encode(source)
    settings["source_sha256"] = sha256(raw).hexdigest()
    settings["low_discharge_warning_threshold"] = 2.3
    rating = cast(dict[str, object], settings["rating"])
    epochs = cast(list[dict[str, object]], rating["epochs"])
    epochs[0]["annual_years"] = [2001, 2002, 2003, 2004]
    result, reported = calculate_from_bytes(raw, _encode(settings))
    assert reported["declared_year_count"] == 9
    assert reported["informative_year_count"] == 7
    counts = _json_object(cast(str, reported["source_observation_counts"]).encode())
    assert counts["excluded"] == 1
    warning = next(w for w in result.warnings if "exact annual observations below" in w)
    assert "2 exact annual observations below 2.3 m3/s" in warning
    assert "year 2001, year 1995" in warning
    assert "year 2004" not in warning
    assert "year 2002" not in warning
    assert abs(result.parameters[0].mean - 0.24614045587506636) <= 6 * sqrt(0.09191224988889826 / 4000)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("fixed_log_sd", None),
        ("source_format", "year_ams_csv"),
        ("precision", {"mode": "fixed_budget"}),
        ("source_sha256", "0" * 64),
        ("estimator", "shared_rating_lognormal_bayesian"),
        ("prior", {"mode": "regional"}),
    ],
)
def test_combined_invalid_settings_leave_no_output(tmp_path: Path, field: str, value: object) -> None:
    raw, config = _combined_example()
    settings = _json_object(config)
    settings[field] = value
    _refuse_combined(tmp_path, raw, _encode(settings))


def _refuse_combined(tmp_path: Path, raw: bytes, config: bytes) -> None:
    source, settings, output = tmp_path / "source.json", tmp_path / "settings.json", tmp_path / "refused"
    source.write_bytes(raw)
    settings.write_bytes(config)
    with pytest.raises(SystemExit) as exc:
        main(["fit", "--ams", str(source), "--settings", str(settings), "--output", str(output)])
    assert exc.value.code == 2
    assert not output.exists()


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("measurement_law", "independent"),
        ("threshold_frame", "true_discharge"),
        (
            "scenarios",
            [
                {
                    "identifier": "only",
                    "weight": 0.5,
                    "offsets": [{"epoch": "A", "log_error": 0.0}, {"epoch": "B", "log_error": 0.0}],
                }
            ],
        ),
        (
            "scenarios",
            [
                {
                    "identifier": "only",
                    "weight": 0.0,
                    "offsets": [{"epoch": "A", "log_error": 0.0}, {"epoch": "B", "log_error": 0.0}],
                }
            ],
        ),
        ("scenarios", [{"identifier": "only", "weight": 1.0, "offsets": [{"epoch": "A", "log_error": 0.0}]}]),
    ],
)
def test_combined_invalid_rating_law_or_scenario_refused(tmp_path: Path, field: str, value: object) -> None:
    raw, config = _combined_example()
    settings = _json_object(config)
    rating = cast(dict[str, object], settings["rating"])
    rating[field] = value
    _refuse_combined(tmp_path, raw, _encode(settings))


@pytest.mark.parametrize(
    ("index", "field", "value"),
    [
        (0, "annual_years", [2001, 2002]),
        (0, "annual_years", [2001, 2002, 2003, 2003]),
        (1, "annual_years", [2001]),
        (1, "annual_years", [1998]),
        (0, "period_source_records", []),
        (0, "period_source_records", ["synthetic:history", "synthetic:count"]),
        (0, "period_source_records", ["synthetic:history", "synthetic:history"]),
        (1, "period_source_records", ["unknown-period"]),
        (1, "identifier", "A"),
        (1, "source_record", "synthetic:survey-A"),
    ],
)
def test_combined_membership_must_partition_annual_years_and_whole_periods(
    tmp_path: Path, index: int, field: str, value: object
) -> None:
    raw, config = _combined_example()
    settings = _json_object(config)
    rating = cast(dict[str, object], settings["rating"])
    epochs = cast(list[dict[str, object]], rating["epochs"])
    epochs[index][field] = value
    _refuse_combined(tmp_path, raw, _encode(settings))


def test_combined_tampered_source_refused(tmp_path: Path) -> None:
    raw, config = _combined_example()
    _refuse_combined(tmp_path, raw + b" ", config)


def test_combined_overlapping_source_period_refused(tmp_path: Path) -> None:
    raw, config = _combined_example()
    source, settings = _json_object(raw), _json_object(config)
    groups = cast(list[dict[str, object]], source["groups"])
    groups[0]["start_year"] = 1997
    groups[0]["end_year"] = 1998
    changed = _encode(source)
    settings["source_sha256"] = sha256(changed).hexdigest()
    _refuse_combined(tmp_path, changed, _encode(settings))



def test_estimated_combined_report_coordinates_and_moments() -> None:
    raw, config = _combined_example(estimated=True)
    result, settings = calculate_from_bytes(raw, config)
    assert result.provenance.method_version == ESTIMATED_EXPOSURE_METHOD_VERSION
    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    assert result.provenance.settings_sha256 == sha256(config).hexdigest()
    assert settings["fixed_log_sd"] is None
    assert settings["declared_year_count"] == 8
    assert settings["informative_year_count"] == 7
    assert settings["counted_years_at_or_below"] == 2
    assert settings["counted_years_above"] == 2
    assert settings["prediction_quantity"] == "true_discharge"
    assert settings["precision_status"] == "not_assessed"
    rating = _json_object(config)["rating"]
    canonical = json.dumps(rating, allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
    assert settings["rating"] == canonical
    assert settings["rating_settings_sha256"] == sha256(canonical.encode()).hexdigest()
    theta = tuple(parameter.mean for parameter in result.parameters)
    assert json.loads(cast(str, settings["joint_marginal_likelihood_coordinate"])) == list(theta)
    assert json.loads(cast(str, settings["joint_marginal_likelihood_coordinate_names"])) == [
        MEAN_COORDINATE,
        LOG_SD_COORDINATE,
    ]
    assert near(
        cast(float, settings["joint_marginal_log_likelihood_at_posterior_mean"]),
        _estimated_model().log_likelihood(theta),
        rel_tol=1e-12,
    )
    assert result.undefined_quantile_means_at == (0.9,)
    assert result.precision_audit is None
    mean_levels = tuple(
        point.input_probability for point in result.values if point.meaning.value == "posterior_mean_quantile"
    )
    assert mean_levels == (0.2, 0.5)
    aep = next(
        point.value for point in result.values if point.meaning.value == "expected_annual_exceedance_probability"
    )
    assert abs(aep - 0.2630742651750567) <= 6 * sqrt(0.03696216741801216 / 4000)


@pytest.mark.parametrize("field", ["prior", "proposal", "rating"])
def test_estimated_combined_incomplete_settings_refused(tmp_path: Path, field: str) -> None:
    raw, config = _combined_example(estimated=True)
    settings = _json_object(config)
    if field == "rating":
        rating = cast(dict[str, object], settings["rating"])
        epochs = cast(list[dict[str, object]], rating["epochs"])
        epochs[0]["period_source_records"] = []
    else:
        value = cast(dict[str, object], settings[field])
        value["coordinates"] = [MEAN_COORDINATE, LOG_SD_COORDINATE]
        value["covariance"] = [[0.64, 0.5], [0.5, 0.1225]]
    _refuse_combined(tmp_path, raw, _encode(settings))
