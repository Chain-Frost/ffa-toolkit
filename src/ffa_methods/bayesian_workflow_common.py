"""Shared Bayesian preparation types and report metadata."""

from collections.abc import Callable
from dataclasses import dataclass
from math import isfinite

from ffa_methods import report_schema
from ffa_methods.bayesian_outputs import ImportanceParticles, PosteriorMoments
from ffa_methods.contracts import AnalysisResult, ObservationKind, ObservationSeries, RunDiagnostic
from ffa_methods.depth_input import InputConversion
from ffa_methods.exposure_inputs import ExposureSource
from ffa_methods.family_posterior import ClassifiedFamilySource
from ffa_methods.importance_proposal import CurvatureProposalResult
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_methods.likelihood import LikelihoodResult
from ffa_methods.priors import JointGaussianPrior
from ffa_methods.report_schema import compact_json as _json
from ffa_methods.report_schema import settings_text as _text

FitResult = tuple[AnalysisResult, dict[str, object]]


@dataclass(frozen=True, slots=True)
class BayesianRequest:
    """Source, parsed settings and requested plot checks used in preparation."""

    data: bytes
    values: dict[str, object]
    frequency_report: bool
    shift: InputConversion = 0
    warning_threshold: float | None = None


@dataclass(frozen=True, slots=True)
class FitContext:
    """Original settings digest and advisory threshold used only in execution."""

    settings_sha256: str
    warning_threshold: float | None
    depth: bool = False


@dataclass(frozen=True, slots=True)
class PreparedFit:
    """Validated counts and the inference entry point bound to the prepared inputs."""

    counts: tuple[int, int]
    execute: Callable[[FitContext], FitResult]


def mean_diagnostics(coordinates: tuple[str, ...], errors: tuple[float, ...]) -> tuple[RunDiagnostic, ...]:
    return tuple(
        RunDiagnostic(name=f"approximate_parameter_mean_mcse_{coordinate}", value=mcse, unit="source coordinate")
        for coordinate, mcse in zip(coordinates, errors, strict=True)
    )


def family_metadata(model: ClassifiedFamilySource, values: dict[str, object]) -> dict[str, object]:
    return {
        "estimator": _text(values["estimator"], name="estimator"),
        "source": model.source,
        "source_format": _text(values["source_format"], name="source format"),
        "source_classification": model.source_classification,
        "year_definition": model.series.year_definition,
        "discharge_unit": model.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
    }


def prior_metadata(prior: JointGaussianPrior) -> dict[str, object]:
    return {
        "prior_source": prior.source,
        "prior_coordinates": _json(prior.coordinates),
        "prior_means": _json(prior.means),
        "prior_covariance": _json(prior.covariance),
    }


def sampling_metadata(sampling: ExplicitSamplingControls) -> dict[str, object]:
    return {
        "sampling_draw_count": sampling.draw_count,
        "sampling_seed": sampling.random_seed,
        "minimum_effective_size": sampling.minimum_effective_size,
        "maximum_single_weight": sampling.maximum_single_weight,
    }


def curvature_metadata(construction: CurvatureProposalResult) -> dict[str, object]:
    return {
        "proposal_algorithm": construction.algorithm,
        "proposal_scipy_version": construction.scipy_version,
        "proposal_means": _json(construction.proposal.means),
        "proposal_covariance": _json(construction.proposal.covariance),
    }


def proposal_metadata(proposal: ExplicitNormalProposal) -> dict[str, object]:
    return {
        "proposal_source": proposal.source,
        "proposal_means": _json(proposal.means),
        "proposal_covariance": _json(proposal.covariance),
    }


def weight_diagnostics(moments: PosteriorMoments) -> tuple[RunDiagnostic, ...]:
    return (
        RunDiagnostic(name="importance_effective_sample_size", value=moments.effective_sample_size, unit="count"),
        RunDiagnostic(name="importance_largest_weight", value=moments.largest_weight, unit="fraction"),
    )


def sampling_diagnostics(moments: PosteriorMoments, draw_count: int) -> tuple[RunDiagnostic, ...]:
    return (
        RunDiagnostic(name="importance_draw_count", value=float(draw_count), unit="count"),
        *weight_diagnostics(moments),
        RunDiagnostic(name="importance_zero_weight_count", value=float(moments.zero_weight_count), unit="count"),
    )


def covariance_diagnostics(moments: PosteriorMoments, coordinates: tuple[str, ...]) -> tuple[RunDiagnostic, ...]:
    return tuple(
        RunDiagnostic(
            name=f"covariance_{name}_{coordinates[j]}",
            value=moments.covariance[i][j],
            unit="product of named coordinate units",
        )
        for i, name in enumerate(coordinates)
        for j in range(i, len(coordinates))
    )


def replay_command(schema: object) -> str:
    return (
        f"ffa fit --ams {report_schema.source_filename(schema)} --settings source-settings.json --output replay-report"
    )


def replay_settings(particles: ImportanceParticles, schema: object) -> dict[str, str]:
    return {
        "random_stream": particles.random_stream_description,
        "source_ams_file": report_schema.source_filename(schema),
        "source_settings_file": "source-settings.json",
    }


def record_counts(series: ObservationSeries, exposure: ExposureSource | None = None) -> tuple[int, int]:
    if exposure is not None:
        return (exposure.declared_year_count, exposure.informative_year_count)
    skipped = (ObservationKind.MISSING, ObservationKind.EXCLUDED)
    return (len(series.annual), sum(row.kind not in skipped for row in series.annual))


def exposure_ledger(source: ExposureSource, evaluation: LikelihoodResult) -> list[dict[str, object]]:
    return [
        {
            "source_id": identity,
            "term": term.source,
            "included": term.included,
            "log_value": term.log_value if isfinite(term.log_value) else str(term.log_value),
        }
        for identity, term in zip(source.term_identities, evaluation.terms, strict=True)
    ]


MCSE_NOTE = (
    "Approximate Monte Carlo standard errors measure numerical sampling variability for expected AEP "
    "and posterior predictive discharge in each result's units. Other outputs remain unassessed. "
    "These single-run estimates can miss rare contributions. They provide no accuracy guarantee, "
    "hydrological uncertainty interval or native qualification."
)
