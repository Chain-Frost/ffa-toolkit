"""Explicit independent annual-maximum lognormal target binding (WP06).

No legacy project flags, default priors or unverified zero/rating laws are
interpreted. The binding is an internal component for later CLI integration.
"""

from dataclasses import dataclass, field
from hashlib import sha256
from math import isfinite
from re import fullmatch

from ffa_methods import __version__
from ffa_methods.compatibility import LEGACY_FLIKE_PROFILE
from ffa_methods.contracts import (
    DistributionKernel,
    EvidenceStatus,
    ObservationKind,
    ObservationSeries,
    PosteriorBindingError,
    RunProvenance,
)
from ffa_methods.depth_input import InputConversion
from ffa_methods.distributions import LogCoordinates, Lognormal
from ffa_methods.importance_proposal import CurvatureControls, CurvatureProposalResult, build_curvature_proposal
from ffa_methods.importance_sampling import (
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    independent_importance_sample,
)
from ffa_methods.likelihood import PreparedLikelihood, prepare_likelihood
from ffa_methods.likelihood_integration import (
    _as_shared_kernel,  # pyright: ignore[reportPrivateUsage]  # existing internal bridge
)
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.regional_prior import RegionalPriorEvidence
from ffa_methods.systematic_input import exact_annual_series, validate_systematic_row

MEAN_COORDINATE = "lognormal.mean_loge_flow"
LOG_SD_COORDINATE = "lognormal.loge_sd_loge_flow"
METHOD_VERSION = "explicit-lognormal-posterior/1"
SOURCE_CLASSIFICATION = "caller_asserted_classified_systematic_annual_maxima"


def validate_lognormal_prior(
    prior: JointGaussianPrior,
    regional_evidence: RegionalPriorEvidence | None,
    *,
    reference_discharge: float,
    discharge_unit: str,
    coordinates: tuple[str, ...],
) -> None:
    """Require the supplied coordinates or exactly the source-translated regional law."""
    if regional_evidence is None:
        if prior.mode != LegacyPriorMode.SUPPLIED or prior.coordinates != coordinates:
            msg = "a supplied Gaussian prior must use the exact ordered free lognormal coordinates"
            raise PosteriorBindingError(msg)
    elif prior != regional_evidence.lognormal_prior(
        reference_discharge=reference_discharge,
        discharge_unit=discharge_unit,
        coordinates=coordinates,
    ):
        msg = "regional evidence and the effective joint prior must match"
        raise PosteriorBindingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedLognormalPosterior:
    """One explicit model, likelihood and prior in the same named log coordinates.

    Reference discharge is in series.discharge_unit. A numeric fixed_log_sd
    is the natural log of a known SD of ln(Q/reference); None estimates it.
    The supplied Gaussian prior is in the free parameter coordinates only.
    """

    series: ObservationSeries
    source: str
    source_sha256: str
    source_classification: str
    reference_discharge: float
    fixed_log_sd: float | None
    prior: JointGaussianPrior
    regional_evidence: RegionalPriorEvidence | None = None
    prepared_likelihood: PreparedLikelihood = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        self._validate_source()
        if not isfinite(self.reference_discharge) or self.reference_discharge <= 0:
            msg = "reference discharge must be finite and strictly positive"
            raise PosteriorBindingError(msg)
        if self.fixed_log_sd is not None:
            LogCoordinates(0.0, self.fixed_log_sd, reference_discharge=self.reference_discharge)
        validate_lognormal_prior(
            self.prior,
            self.regional_evidence,
            reference_discharge=self.reference_discharge,
            discharge_unit=self.series.discharge_unit,
            coordinates=self.coordinates,
        )

    def _validate_source(self) -> None:
        if (
            self.source_classification != SOURCE_CLASSIFICATION
            or not self.source.strip()
            or fullmatch(r"[0-9a-f]{64}", self.source_sha256) is None
            or not self.series.year_definition
            or not self.series.year_definition.strip()
        ):
            msg = "explicit source, SHA-256, classification and year definition are required"
            raise PosteriorBindingError(msg)
        if self.series.source_file_version not in (None, "year-ams-csv/1"):
            msg = "native project source classifications are not admitted"
            raise PosteriorBindingError(msg)
        if self.series.groups or self.series.zero_threshold is not None:
            msg = "grouped or zero-threshold likelihood is not admitted by this binding"
            raise PosteriorBindingError(msg)
        for row in self.series.annual:
            validate_systematic_row(row, lognormal=True)
        if not any(row.kind not in (ObservationKind.MISSING, ObservationKind.EXCLUDED) for row in self.series.annual):
            msg = "posterior binding requires at least one included observation"
            raise PosteriorBindingError(msg)
        object.__setattr__(self, "prepared_likelihood", prepare_likelihood(self.series))

    @property
    def coordinates(self) -> tuple[str, ...]:
        if self.fixed_log_sd is not None:
            return (MEAN_COORDINATE,)
        return (MEAN_COORDINATE, LOG_SD_COORDINATE)

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        """Same coordinate mapping for likelihood evaluation and every output."""
        if len(values) != len(self.coordinates) or any(not isfinite(value) for value in values):
            msg = "lognormal parameter vector must be finite and match the free coordinates"
            raise PosteriorBindingError(msg)
        log_sd = values[1] if self.fixed_log_sd is None else self.fixed_log_sd
        return _as_shared_kernel(
            Lognormal(LogCoordinates(values[0], log_sd, reference_discharge=self.reference_discharge))
        )

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        return self.prepared_likelihood.log_value(self.kernel(values))

    def target(self) -> ExplicitPosteriorTarget:
        """Return the existing sampler's target; no extra parameter Jacobian."""
        return ExplicitPosteriorTarget(
            coordinates=self.coordinates,
            log_likelihood=self.log_likelihood,
            log_prior=self.prior.logpdf,
            source=(
                f"{METHOD_VERSION}; {self.source}; sha256={self.source_sha256}; "
                f"unit={self.series.discharge_unit}; reference={self.reference_discharge}; "
                f"year_definition={self.series.year_definition}; {self.source_classification}; "
                f"fixed_log_sd={self.fixed_log_sd}; {self.prior.mode.value} prior={self.prior.source}"
            ),
        )


def bind_exact_lognormal_csv(
    data: bytes,
    *,
    source: str,
    discharge_unit: str,
    year_definition: str,
    source_classification: str,
    reference_discharge: float,
    fixed_log_sd: float | None,
    prior: JointGaussianPrior,
    regional_evidence: RegionalPriorEvidence | None = None,
    shift: InputConversion = 0,
) -> ClassifiedLognormalPosterior:
    """Bind a complete positive annual-maximum CSV to an explicit lognormal model.

    Parameters
    ----------
    data : bytes
        Original Year,AMS CSV bytes for parsing and provenance hashing.
    source : str
        Analyst's source identifier.
    discharge_unit : str
        Effective physical unit after any conversion.
    year_definition : str
        Annual sampling period and year labelling.
    source_classification : str
        Explicit classification of the annual observations.
    reference_discharge : float
        Positive reference in the effective unit.
    fixed_log_sd : float or None
        Natural logarithm of the fixed log-flow standard deviation, or None
        when it is estimated.
    prior : JointGaussianPrior
        Gaussian density in the free source coordinates.
    regional_evidence : RegionalPriorEvidence or None, optional
        Provenance and coordinate translation for a supplied regional prior.
    shift : InputConversion, optional
        Source-to-model conversion applied when parsing the CSV.

    Returns
    -------
    ClassifiedLognormalPosterior
        Validated model with its source digest and prepared likelihood.

    Raises
    ------
    ValueError
        If the CSV or model is invalid, including zero or missing peaks or
        a prior inconsistent with the free coordinates.

    Notes
    -----
    The normal variable is ln(Q/reference_discharge), with mean mu and
    standard deviation exp(eta). The joint prior uses (mu, eta) when
    estimating scale and mu alone at fixed scale. The density for an exact
    discharge contains the 1/Q Jacobian. The prior already lives in the
    source coordinates, so the target adds no parameter Jacobian.

    References
    ----------
    ARR Book 3, chapter 2, sections 2.5 and 2.6.3; method register entry
    ``censored-historical-likelihood``.

    Examples
    --------
    In the bundled `bayesian-fixed-settings.json`, fixed_log_sd is zero,
    so the SD of ln(Q/reference_discharge) is one.
    """
    return ClassifiedLognormalPosterior(
        series=exact_annual_series(data, discharge_unit, year_definition, shift=shift),
        source=source,
        source_sha256=sha256(data).hexdigest(),
        source_classification=source_classification,
        reference_discharge=reference_discharge,
        fixed_log_sd=fixed_log_sd,
        prior=prior,
        regional_evidence=regional_evidence,
    )


@dataclass(frozen=True, slots=True)
class ExecutedLognormalPosterior:
    """Source binding, proposal evidence and actual weighted sampling result."""

    model: ClassifiedLognormalPosterior
    construction: CurvatureProposalResult
    sampling: IndependentSamplingResult


def execute_lognormal_posterior(
    model: ClassifiedLognormalPosterior,
    *,
    starting_point: tuple[tuple[str, float], ...],
    curvature: CurvatureControls,
    sampling: ExplicitSamplingControls,
) -> ExecutedLognormalPosterior:
    """Run an explicit lognormal posterior fit with a local curvature proposal.

    Parameters
    ----------
    model : ClassifiedLognormalPosterior
        Prepared observation likelihood and same-coordinate Gaussian prior.
    starting_point : tuple of (str, float)
        Named initial coordinates in the model's order.
    curvature : CurvatureControls
        Numerical controls for the mode and curvature calculation.
    sampling : ExplicitSamplingControls
        Seed, fixed budget and proposal-quality gates.

    Returns
    -------
    ExecutedLognormalPosterior
        Model, proposal construction evidence and weighted posterior draws.

    Raises
    ------
    ValueError
        If the proposal cannot be constructed or sampling fails its gates.

    Notes
    -----
    This helper uses unit proposal expansion and retains declared source
    coordinates. Posterior sample diagnostics cannot establish finite
    population moments or qualify a native Flike run.

    References
    ----------
    ARR Book 3, chapter 2, section 2.5; method register entry
    ``importance-sampling-reference``.
    """
    target = model.target()
    construction = build_curvature_proposal(target=target, starting_point=starting_point, controls=curvature, gamma=1.0)
    result = independent_importance_sample(
        proposal=construction.proposal,
        target=target,
        controls=sampling,
        provenance=RunProvenance(
            compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
            method_id="importance-sampling-reference",
            method_version=METHOD_VERSION,
            package_version=__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=model.source_sha256,
        ),
    )
    return ExecutedLognormalPosterior(model, construction, result)
