"""Shared synthetic inputs for posterior tests, independent of reference calculations."""

from ffa_methods.contracts import AnnualObservation, EvidenceStatus, ExposureKind, ObservationKind, RunProvenance
from ffa_methods.lognormal_posterior import ClassifiedLognormalPosterior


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


def reference_provenance(model: ClassifiedLognormalPosterior) -> RunProvenance:
    return RunProvenance(
        compatibility_profile="independent synthetic model",
        method_id="importance-sampling-reference",
        method_version="test",
        package_version="test",
        evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
        input_sha256=model.source_sha256,
    )
