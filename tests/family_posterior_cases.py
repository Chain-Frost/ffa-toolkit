"""Synthetic classified GEV/LP3 records shared by the posterior regression cases."""

import csv
import json
from dataclasses import asdict
from hashlib import sha256
from io import StringIO
from math import exp

from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind, ObservationSeries, ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.family_posterior import (
    GEV_LOCATION,
    LP3_MEAN,
    ClassifiedEstimatedScalePosterior,
    ClassifiedFixedFamilyPosterior,
    PosteriorFamily,
)
from ffa_methods.importance_proposal import CurvatureControls
from ffa_methods.importance_sampling import IndependentSamplingResult
from ffa_methods.lognormal_posterior import SOURCE_CLASSIFICATION
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode


def synthetic_flow(family: PosteriorFamily, value: float) -> float:
    return 3.0 + value if family == PosteriorFamily.GEV else 2.0 * exp(value)


def annual_row(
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


def synthetic_model(family: PosteriorFamily, shape: float) -> ClassifiedFixedFamilyPosterior:
    q, upper, lower, low, high = (synthetic_flow(family, x) for x in (0.2, 0.8, -0.2, -0.3, 1.1))
    rows = (
        annual_row(2000, ObservationKind.EXACT, value=q),
        annual_row(2001, ObservationKind.LEFT_CENSORED, upper=upper),
        annual_row(2002, ObservationKind.RIGHT_CENSORED, lower=lower),
        annual_row(2003, ObservationKind.INTERVAL_CENSORED, lower=low, upper=high),
        annual_row(2004, ObservationKind.MISSING),
        annual_row(2005, ObservationKind.EXCLUDED, value=0.0),
    )
    is_gev = family == PosteriorFamily.GEV
    return ClassifiedFixedFamilyPosterior(
        family=family,
        series=ObservationSeries(discharge_unit="m3/s", annual=rows, year_definition="calendar year"),
        source="synthetic classified annual maxima",
        source_sha256=sha256(b"synthetic classified records").hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        fixed_log_scale=0.0,
        fixed_shape=shape,
        reference_discharge=None if is_gev else 2.0,
        prior=JointGaussianPrior(
            coordinates=(GEV_LOCATION if is_gev else LP3_MEAN,),
            means=(3.0 if is_gev else 0.0,),
            covariance=((0.0625,),),
            source="synthetic supplied location prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def assert_installed_reference_identity(
    model: ClassifiedFixedFamilyPosterior | ClassifiedEstimatedScalePosterior,
    run: IndependentSamplingResult,
    curvature: CurvatureControls,
    expected_aep: float,
) -> None:
    """Replay the independently checked posterior through the classified installed schema."""
    stream = StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("Year", "Kind", "Value", "Lower", "Upper"))
    for row in model.series.annual:
        writer.writerow((row.year, row.kind.value, row.value, row.lower_bound, row.upper_bound))
    data = stream.getvalue().encode("utf-8")
    config: dict[str, object] = {
        "schema_version": "ffa-fixed-shape-bayesian/1",
        "estimator": f"{model.family.value}_bayesian",
        "source_format": "classified_systematic_csv",
        "source": model.source,
        "source_classification": model.source_classification,
        "discharge_unit": model.series.discharge_unit,
        "year_definition": model.series.year_definition,
        "reference_discharge": model.reference_discharge,
        "fixed_shape": model.fixed_shape,
        "fixed_log_scale": model.fixed_log_scale if isinstance(model, ClassifiedFixedFamilyPosterior) else None,
        "prior": {
            "mode": "supplied",
            "source": model.prior.source,
            "coordinates": model.prior.coordinates,
            "means": model.prior.means,
            "covariance": model.prior.covariance,
        },
        "proposal": {**asdict(curvature), "start": model.prior.means, "gamma": 1.5},
        "sampling": {"rng": "python_random_gauss", **asdict(run.controls)},
        "outputs": {
            "non_exceedance_probabilities": [],
            "discharges": [synthetic_flow(model.family, 1.0)],
            "interval_mass": 0.9,
        },
        "precision": {"mode": "not_assessed"},
    }
    raw = json.dumps(config).encode("utf-8")
    result, settings = calculate_from_bytes(data, raw)
    assert result.provenance.input_sha256 == sha256(data).hexdigest()
    assert result.provenance.settings_sha256 == sha256(raw).hexdigest()
    assert result.provenance.method_version == model.version
    assert result.parameters == run.moments.parameters
    aep = next(p.value for p in result.values if p.meaning == ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY)
    assert aep == expected_aep
    diagnostics = {d.name: d.value for d in result.diagnostics}
    for i, name in enumerate(model.coordinates):
        for j in range(i, len(model.coordinates)):
            assert diagnostics[f"covariance_{name}_{model.coordinates[j]}"] == run.moments.covariance[i][j]
    assert settings["precision_status"] == "not_assessed"
    assert settings["prior"] == json.dumps(config["prior"], allow_nan=False, sort_keys=True, separators=(",", ":"))
    counts = {kind.value: sum(row.kind == kind for row in model.series.annual) for kind in ObservationKind}
    assert settings["observation_counts"] == json.dumps(counts, sort_keys=True, separators=(",", ":"))
