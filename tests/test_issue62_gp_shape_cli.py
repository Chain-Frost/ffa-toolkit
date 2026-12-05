"""Binding and replay regressions for existing GP estimated-shape posteriors.

These tests compare the installed-workflow contract to direct model execution;
the independent mathematical oracle remains in test_issue62_gp_bounded_shape.
"""

import json
from hashlib import sha256
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.bayesian_outputs import ProbabilityOutputs, probability_outputs, quantile_outputs
from ffa_methods.cli import main
from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind, ObservationSeries
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.importance_sampling import ExplicitSamplingControls
from ffa_methods.lognormal_posterior import SOURCE_CLASSIFICATION
from ffa_methods.reporting import report_document
from ffa_methods.shape_posterior import (
    GP_FIXED_LOCATION_LATENT,
    GP_FREE_LOCATION_LATENT,
    BoundedShapePrior,
    ClassifiedFixedLocationGPShapePosterior,
    ClassifiedFreeLocationGPShapePosterior,
    execute_shape_posterior,
)
from ffa_methods.wp06_report_bridge import wp06_output_analysis_result

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
PRIOR_SOURCE = "original illustrative correlated Gaussian latent prior; not a native default"
SAMPLING = ExplicitSamplingControls(
    draw_count=1600, random_seed=87, minimum_effective_size=200, maximum_single_weight=0.04
)
Model = ClassifiedFixedLocationGPShapePosterior | ClassifiedFreeLocationGPShapePosterior


def _example(free: bool) -> tuple[bytes, bytes]:
    location = "free" if free else "fixed"
    stem = f"bayesian-gp-{location}-location-estimated-shape"
    return (EXAMPLES / f"{stem}-ams.csv").read_bytes(), (EXAMPLES / f"{stem}-settings.json").read_bytes()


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


def _direct_model(free: bool, raw: bytes) -> Model:
    tied = (_row(2000, ObservationKind.EXACT, value=3.2), _row(2001, ObservationKind.EXACT, value=3.2))
    if free:
        rows = (
            *tied,
            _row(2002, ObservationKind.LEFT_CENSORED, upper=3.8),
            _row(2003, ObservationKind.RIGHT_CENSORED, lower=2.8),
            _row(2004, ObservationKind.INTERVAL_CENSORED, lower=2.7, upper=4.1),
            _row(2005, ObservationKind.MISSING),
            _row(2006, ObservationKind.EXCLUDED, value=0.5),
        )
        return ClassifiedFreeLocationGPShapePosterior(
            family=PosteriorFamily.GP,
            series=ObservationSeries(discharge_unit="m3/s", year_definition="synthetic calendar year", annual=rows),
            source="synthetic classified annual maxima for free-location estimated-shape GP",
            source_sha256=sha256(raw).hexdigest(),
            source_classification=SOURCE_CLASSIFICATION,
            reference_discharge=None,
            prior=BoundedShapePrior(
                coordinates=GP_FREE_LOCATION_LATENT,
                means=(1.0296194171811581, 0.6931471805599453, -0.7),
                lower_factor=((0.16, 0.0, 0.0), (0.03, 0.16, 0.0), (0.1, -0.2, 0.8)),
                bounds=(-0.4, 1.2),
                source=PRIOR_SOURCE,
            ),
        )
    rows = (*tied, _row(2002, ObservationKind.EXACT, value=3.8), _row(2003, ObservationKind.EXACT, value=4.1))
    return ClassifiedFixedLocationGPShapePosterior(
        family=PosteriorFamily.GP,
        series=ObservationSeries(discharge_unit="m3/s", year_definition="synthetic calendar year", annual=rows),
        source="synthetic exact annual maxima for fixed-location estimated-shape GP",
        source_sha256=sha256(raw).hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=None,
        fixed_location=2.0,
        prior=BoundedShapePrior(
            coordinates=GP_FIXED_LOCATION_LATENT,
            means=(0.6931471805599453, 0.4),
            lower_factor=((0.16, 0.0), (0.1, 0.8)),
            bounds=(-0.4, 0.6),
            source=PRIOR_SOURCE,
        ),
    )


@pytest.mark.parametrize("free", [False, True])
def test_estimated_shape_gp_binding_and_replay(free: bool, tmp_path: Path) -> None:
    raw, settings = _example(free)
    model = _direct_model(free, raw)
    direct = execute_shape_posterior(model, gamma=1.0, sampling=SAMPLING, settings_sha256=sha256(settings).hexdigest())
    design = quantile_outputs(direct.particles, 0.9, model.kernel, interval_mass=0.9, direct_upper_tail=True)
    interior = probability_outputs(direct.particles, 4.0, model.kernel, interval_mass=0.9)
    probabilities = (
        (interior,)
        if free
        else (
            ProbabilityOutputs(
                discharge=2.0,
                expected_non_exceedance=0.0,
                expected_aep=1.0,
                return_period=1.0,
                return_period_limits=(1.0, 1.0),
                interval_mass=0.9,
                zero_survival_weight=0.0,
            ),
            interior,
        )
    )
    expected = wp06_output_analysis_result(
        provenance=direct.particles.provenance,
        parameters=direct.moments.parameters,
        discharge_unit="m3/s",
        quantiles=(design,),
        probabilities=probabilities,
    )
    result, effective = calculate_from_bytes(raw, settings)
    assert result.provenance == expected.provenance
    assert result.parameters == expected.parameters
    assert result.parameters[-1].coordinate == "gp.shape_xi"
    assert result.values == expected.values
    assert result.undefined_quantile_means_at == ()
    assert model.predictive_moment_exists(1) == (not free)
    assert not model.predictive_moment_exists(2)
    if free:
        assert any("raw posterior predictive mean and variance diverge" in w for w in result.warnings)
    else:
        assert any("raw posterior predictive variance diverges" in w for w in result.warnings)
    assert design.mean_of_quantiles is not None
    assert design.mean_log10_quantile is not None
    assert effective["fixed_location"] == (None if free else 2.0)
    assert effective["precision_status"] == "not_assessed"
    assert effective["low_discharge_warning_threshold_source"] == "explicit"
    advisory = next(w for w in result.warnings if "exact annual observations below" in w)
    assert "2 exact annual observations" in advisory
    assert "year 2000, year 2001" in advisory
    assert "year 2006" not in advisory

    document = report_document(result, settings=effective)
    assert document["method_qualification"] == "not_established_by_formatter"
    assert document["legacy_comparison_status"] == "not_established_by_formatter"
    assert all(row["precision_state"] == "not_assessed" for row in cast(list[dict[str, object]], document["results"]))
    ams, config = tmp_path / "ams.csv", tmp_path / "settings.json"
    ams.write_bytes(raw)
    config.write_bytes(settings)
    args = ["fit", "--ams", str(ams), "--settings", str(config), "--output"]
    first, second = tmp_path / "first", tmp_path / "second"
    assert main([*args, str(first)]) == 0
    assert main([*args, str(second)]) == 0
    assert json.loads((first / "results.json").read_text(encoding="utf-8")) == document
    assert (first / "source-ams.csv").read_bytes() == raw
    assert (first / "source-settings.json").read_bytes() == settings
    assert {p.name for p in first.iterdir()} == {
        "results.json",
        "results.csv",
        "report.txt",
        "source-ams.csv",
        "source-settings.json",
    }
    for path in first.iterdir():
        assert path.read_bytes() == (second / path.name).read_bytes()

    refused = tmp_path / "refused"
    with pytest.raises(SystemExit) as exc:
        main([*args, str(refused), "--frequency-report"])
    assert exc.value.code == 2
    assert not refused.exists()


@pytest.mark.parametrize("free", [False, True])
@pytest.mark.parametrize(
    "override",
    [
        {"fixed_shape": 0.2},
        {"reference_discharge": 1.0},
        {"precision": {"mode": "fixed_budget"}},
        {"proposal": {"law": "scaled_prior_innovations", "gamma": 0.7}},
        {"source_format": "historical_grouped_csv"},
        {"estimator": "gev_bayesian"},
        {"estimator": "lp3_bayesian"},
        {"estimator": "gp_free_location_annual_maxima_bayesian"},
        {"fixed_log_sd": 0.2},
        {"fixed_location": True},
        {"fixed_location": -1.0},
    ],
)
def test_gp_shape_rejects_unadmitted_fields(free: bool, override: dict[str, object]) -> None:
    raw, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    config.update(override)
    with pytest.raises((ValueError, TypeError)):
        calculate_from_bytes(raw, json.dumps(config).encode())


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_requires_its_explicit_schema_and_location(free: bool) -> None:
    raw, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    del config["fixed_location"]
    with pytest.raises(ValueError, match=r"missing=.*fixed_location"):
        calculate_from_bytes(raw, json.dumps(config).encode())

    config["schema_version"] = "ffa-bounded-shape-bayesian/1"
    with pytest.raises(ValueError, match="expected gev_bayesian or lp3_bayesian"):
        calculate_from_bytes(raw, json.dumps(config).encode())


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_rejects_raw_predictive_moment_requests(free: bool) -> None:
    raw, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    outputs = cast(dict[str, object], config["outputs"])
    outputs["predictive_raw_moment_orders"] = [1, 2]
    with pytest.raises(ValueError, match=r"unknown=.*predictive_raw_moment_orders"):
        calculate_from_bytes(raw, json.dumps(config).encode())


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_rejects_prior_and_location_errors(free: bool) -> None:
    raw, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    prior = cast(dict[str, object], config["prior"])
    for override in (
        {"source": ""},
        {"shape_bounds": [-1, 0.6]},
        {"shape_bounds": [0.6, -0.4]},
        {"coordinates": ["gp.logit_shape_fraction", "gp.log_scale"]},
        {"lower_factor": [[0, 0], [0, 1]]},
    ):
        with pytest.raises((ValueError, TypeError)):
            calculate_from_bytes(raw, json.dumps({**config, "prior": {**prior, **override}}).encode())
    with pytest.raises((ValueError, TypeError)):
        calculate_from_bytes(raw, json.dumps({**config, "fixed_location": 2.0 if free else None}).encode())
    if not free:
        with pytest.raises(ValueError, match="strictly above"):
            calculate_from_bytes(raw, json.dumps({**config, "fixed_location": 3.2}).encode())


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_also_admits_other_systematic_source_format(free: bool) -> None:
    _, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    raw, _ = _example(not free)
    config["source_format"] = "year_ams_csv" if free else "classified_systematic_csv"
    result, _ = calculate_from_bytes(raw, json.dumps(config).encode())
    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    assert result.parameters[-1].coordinate == "gp.shape_xi"
    assert result.values


def test_fixed_location_shape_rejects_censor_upper_endpoint() -> None:
    raw, _ = _example(True)
    _, settings = _example(False)
    config = cast(dict[str, object], json.loads(settings))
    config["source_format"] = "classified_systematic_csv"
    bad = raw.replace(b"left_censored,,,3.8", b"left_censored,,,2.0")
    with pytest.raises(ValueError, match="positive mass above"):
        calculate_from_bytes(bad, json.dumps(config).encode())
