"""Independent ARR Book 3 (2019), equations 3.2.21-22, at q0=0.

This binding is deliberately separate from native project parsing and the
continuous-only classified likelihood. No Flike default or native flag is
interpreted. Positive-threshold fitting is a separate admission.
"""

from dataclasses import dataclass, field, replace
from math import exp, fsum, inf, isfinite, isnan, log, log1p
from re import fullmatch
from typing import Literal

import numpy as np
from scipy.special import log_expit

from ffa_methods import __version__
from ffa_methods.bayesian_outputs import (
    ProbabilityOutputs,
    QuantileOutputs,
    probability_outputs,
    quantile_outputs,
    weighted_probability_mean,
)
from ffa_methods.compatibility import LEGACY_FLIKE_PROFILE
from ffa_methods.contracts import (
    AnnualObservation,
    EvidenceStatus,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
    ParameterCoordinate,
    RunProvenance,
)
from ffa_methods.distributions import LogCoordinates, Lognormal, LogPearsonIII
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    independent_importance_sample,
)
from ffa_methods.likelihood import PreparedLikelihood, prepare_likelihood
from ffa_methods.likelihood_integration import (
    _as_shared_kernel,  # pyright: ignore[reportPrivateUsage]  # existing internal bridge
)
from ffa_methods.lognormal_posterior import MEAN_COORDINATE, PosteriorBindingError
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode

METHOD_VERSION = "explicit-arr-zero-threshold-posterior/1"
THRESHOLD_CLASSIFICATION = "caller_asserted_zero_threshold_systematic_annual_maxima"
LOGIT_COORDINATE = ParameterCoordinate.ZERO_THRESHOLD_LOGIT_PROBABILITY.value


def _probability(value: float) -> None:
    if not isfinite(value) or not 0.0 <= value <= 1.0:
        msg = "probability must be finite and in [0, 1]"
        raise PosteriorBindingError(msg)


def _check_point(discharge: float) -> None:
    if isnan(discharge):
        msg = "discharge must not be NaN"
        raise PosteriorBindingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class ZeroThresholdKernel:
    """Probability mass at zero plus the untruncated positive LN/LP3 law.

    logpdf is the continuous density, NOT the mass at zero. The target
    separately accounts for labelled threshold years using log_atom.
    Keep both tails in log coordinates; expit(z) may round to one.
    """

    base: Lognormal | LogPearsonIII
    fixed_probability: float | None = None
    logit_probability: float | None = None
    log_atom: float = field(init=False)
    log_positive: float = field(init=False)
    atom_probability: float = field(init=False)
    positive_probability: float = field(init=False)

    def __post_init__(self) -> None:
        p, z = self.fixed_probability, self.logit_probability
        if (p is None) == (z is None):
            msg = "specify exactly one fixed threshold probability or fitted logit"
            raise PosteriorBindingError(msg)
        if p is not None:
            if not isfinite(p) or not 0.0 < p < 1.0:
                msg = "fixed threshold probability must be strictly interior"
                raise PosteriorBindingError(msg)
            log_atom, log_positive = log(p), log1p(-p)
            positive = 1.0 - p
        else:
            if z is None or not isfinite(z):
                msg = "threshold logit must be finite"
                raise PosteriorBindingError(msg)
            log_atom, log_positive = float(log_expit(z)), float(log_expit(-z))
            p, positive = exp(log_atom), exp(log_positive)
        object.__setattr__(self, "log_atom", log_atom)
        object.__setattr__(self, "log_positive", log_positive)
        object.__setattr__(self, "atom_probability", p)
        object.__setattr__(self, "positive_probability", positive)

    def logpdf(self, discharge: float) -> float:
        _check_point(discharge)
        return -inf if discharge <= 0.0 else self.log_positive + self.base.logpdf(discharge)

    def logcdf(self, discharge: float) -> float:
        _check_point(discharge)
        if discharge < 0.0:
            return -inf
        if discharge == 0.0:
            return self.log_atom
        base_log_cdf = self.base.logcdf(discharge)
        if isnan(base_log_cdf) or base_log_cdf > 0.0:
            msg = "base kernel returned an invalid log CDF"
            raise PosteriorBindingError(msg)
        # Normalization is exact mathematically; clamp only rounding above log(1).
        return min(0.0, float(np.logaddexp(self.log_atom, self.log_positive + base_log_cdf)))

    def logsf(self, discharge: float) -> float:
        _check_point(discharge)
        if discharge < 0.0:
            return 0.0
        return self.log_positive if discharge == 0.0 else self.log_positive + self.base.logsf(discharge)

    def cdf(self, discharge: float) -> float:
        if discharge == 0.0:
            return self.atom_probability
        return exp(self.logcdf(discharge))

    def sf(self, discharge: float) -> float:
        if discharge == 0.0:
            return self.positive_probability
        return exp(self.logsf(discharge))

    def ppf(self, non_exceedance_probability: float) -> float:
        _probability(non_exceedance_probability)
        p = non_exceedance_probability
        if p == 1.0:
            return self.base.isf(0.0)
        if p <= self.atom_probability:
            return 0.0
        # Use the conditional lower tail close to the atom, rather than
        # subtract a conditional survival probability rounded to one.
        if p - self.atom_probability <= 0.5 * self.positive_probability:
            value = self.base.ppf((p - self.atom_probability) / self.positive_probability)
        else:
            value = self.base.isf((1.0 - p) / self.positive_probability)
        return self._positive_quantile(value)

    def isf(self, survival_probability: float) -> float:
        _probability(survival_probability)
        a = survival_probability
        if a == 0.0:
            return self.base.isf(0.0)
        if a >= self.positive_probability:
            return 0.0
        if a > 0.5 * self.positive_probability:
            value = self.base.ppf((self.positive_probability - a) / self.positive_probability)
        else:
            value = self.base.isf(a / self.positive_probability)
        return self._positive_quantile(value)

    @staticmethod
    def _positive_quantile(value: float) -> float:
        if not isfinite(value) or value <= 0.0:
            msg = "positive conditional design discharge is not representable"
            raise PosteriorBindingError(msg)
        return value


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedZeroThresholdPosterior:
    """Fixed log-SD and fixed LN/LP3 skew; explicit zero-category membership."""

    family: Literal["lognormal", "lp3"]
    series: ObservationSeries
    source: str
    source_sha256: str
    source_classification: str
    reference_discharge: float
    fixed_log_sd: float
    fixed_skew: float
    fixed_probability: float | None
    prior: JointGaussianPrior
    threshold_count: int = field(init=False)
    positive_count: int = field(init=False)
    _positive_likelihood: PreparedLikelihood = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if (
            self.source_classification != THRESHOLD_CLASSIFICATION
            or not self.source.strip()
            or fullmatch(r"[0-9a-f]{64}", self.source_sha256) is None
            or not self.series.year_definition
            or not self.series.year_definition.strip()
            or self.series.source_file_version not in (None, "ffa-classified-threshold-annual/1")
            or self.series.groups
            or self.series.zero_threshold != 0.0
        ):
            msg = "explicit q0=0, classified systematic source, year definition and hash are required; no native/groups"
            raise PosteriorBindingError(msg)
        if self.family == "lognormal":
            if self.fixed_skew != 0.0:
                msg = "lognormal skew must be zero in log-flow coordinates"
                raise PosteriorBindingError(msg)
        elif (
            self.family != "lp3"
            or not isfinite(self.fixed_skew)
            or (abs(self.fixed_skew) >= 2.0 or 0.0 < abs(self.fixed_skew) < 1.6e-5)
        ):
            msg = "LP3 requires fixed |log-flow skew| < 2 outside the nonzero near-normal band"
            raise PosteriorBindingError(msg)
        _ = self._base(0.0)
        if self.fixed_probability is not None and (
            not isfinite(self.fixed_probability) or not 0.0 < self.fixed_probability < 1.0
        ):
            msg = "fixed threshold probability must be strictly interior"
            raise PosteriorBindingError(msg)
        if self.prior.mode != LegacyPriorMode.SUPPLIED or self.prior.coordinates != self.coordinates:
            msg = "supplied Gaussian prior must match the named free threshold-family coordinates"
            raise PosteriorBindingError(msg)
        self._prepare_rows()

    def _prepare_rows(self) -> None:
        years: set[int] = set()
        positive_rows: list[AnnualObservation] = []
        threshold_count = 0
        for row in self.series.annual:
            if (
                row.year in years
                or row.exposure != ExposureKind.SYSTEMATIC
                or row.source_flag is not None
                or row.lower_bound is not None
                or row.upper_bound is not None
            ):
                msg = "duplicate years, non-systematic exposure, native flags and censor bounds are unsupported"
                raise PosteriorBindingError(msg)
            years.add(row.year)
            if row.kind == ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD and row.value in (None, 0.0):
                threshold_count += 1
            elif row.kind == ObservationKind.EXACT and row.value is not None and row.value > 0.0:
                positive_rows.append(row)
            elif row.kind == ObservationKind.EXCLUDED or (row.kind == ObservationKind.MISSING and row.value is None):
                continue
            else:
                msg = "require explicit zero-category or exact positive rows; no recoding of zeros, censor or missing"
                raise PosteriorBindingError(msg)
        if not positive_rows or (self.fixed_probability is None and threshold_count == 0):
            msg = "require positive exact years and, for fitted logit, at least one threshold-category year"
            raise PosteriorBindingError(msg)
        object.__setattr__(self, "threshold_count", threshold_count)
        object.__setattr__(self, "positive_count", len(positive_rows))
        # Reuse the continuous prepared likelihood only on the disjoint exact
        # positive subset. Original classified rows, including omissions, stay
        # intact in self.series; threshold counts are evaluated separately.
        prepared = prepare_likelihood(
            ObservationSeries(
                discharge_unit=self.series.discharge_unit,
                annual=tuple(positive_rows),
                year_definition=self.series.year_definition,
            )
        )
        object.__setattr__(self, "_positive_likelihood", prepared)

    @property
    def coordinates(self) -> tuple[str, ...]:
        mean = MEAN_COORDINATE if self.family == "lognormal" else ParameterCoordinate.LP3_MEAN_LOGE_FLOW.value
        return (mean, LOGIT_COORDINATE) if self.fixed_probability is None else (mean,)

    def _base(self, mean: float) -> Lognormal | LogPearsonIII:
        coordinates = LogCoordinates(mean, self.fixed_log_sd, reference_discharge=self.reference_discharge)
        return Lognormal(coordinates) if self.family == "lognormal" else LogPearsonIII(coordinates, self.fixed_skew)

    def kernel(self, values: tuple[float, ...]) -> ZeroThresholdKernel:
        if len(values) != len(self.coordinates) or any(not isfinite(value) for value in values):
            msg = "parameter vector must match the finite free threshold-family coordinates"
            raise PosteriorBindingError(msg)
        return ZeroThresholdKernel(
            base=self._base(values[0]),
            fixed_probability=self.fixed_probability,
            logit_probability=values[1] if self.fixed_probability is None else None,
        )

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        kernel = self.kernel(values)
        return fsum(
            (
                self._positive_likelihood.log_value(_as_shared_kernel(kernel.base)),
                self.threshold_count * kernel.log_atom,
                self.positive_count * kernel.log_positive,
            )
        )

    def target(self) -> ExplicitPosteriorTarget:
        return ExplicitPosteriorTarget(
            coordinates=self.coordinates,
            log_likelihood=self.log_likelihood,
            log_prior=self.prior.logpdf,
            source=(
                f"{METHOD_VERSION}; {self.source}; sha256={self.source_sha256}; "
                f"{self.source_classification}; unit={self.series.discharge_unit}; "
                f"reference={self.reference_discharge}; year_definition={self.series.year_definition}; "
                f"q0=0; n0={self.threshold_count}; n1={self.positive_count}; "
                f"fixed_log_sd={self.fixed_log_sd}; fixed_skew={self.fixed_skew}; "
                f"fixed_probability={self.fixed_probability}; supplied prior={self.prior.source}"
            ),
        )


@dataclass(frozen=True, slots=True)
class ExecutedZeroThresholdPosterior:
    model: ClassifiedZeroThresholdPosterior
    sampling: IndependentSamplingResult

    @property
    def expected_threshold_probability(self) -> float:
        if self.model.fixed_probability is not None:
            return self.model.fixed_probability
        particles = self.sampling.particles
        probabilities = tuple(self.model.kernel(draw).atom_probability for draw in particles.draws)
        return weighted_probability_mean(particles.weights, probabilities)

    def design(self, non_exceedance: float, *, interval_mass: float) -> QuantileOutputs:
        # Analytical divergence is not established from the presence/absence
        # of zero-valued particles in a finite importance sample.
        fixed = self.model.fixed_probability
        reason = (
            "unconditional log design moments undefined for a posterior with positive zero-quantile probability"
            if fixed is None or non_exceedance <= fixed
            else None
        )
        if not 0.0 < non_exceedance < 1.0 or not 0.0 < interval_mass < 1.0:
            msg = "design and interval probabilities must be strictly interior"
            raise PosteriorBindingError(msg)
        if fixed is not None and non_exceedance <= fixed:
            # Every conditional quantile and the predictive inverse are exactly
            # zero. Do not let accumulated weight roundoff shift the crossing
            # away from the atom at F=p0.
            ess = self.sampling.moments.effective_sample_size
            return QuantileOutputs(
                non_exceedance=non_exceedance,
                at_expected_parameters=0.0,
                mean_of_quantiles=0.0,
                median_of_quantiles=0.0,
                predictive_quantile=0.0,
                probability_limits=(0.0, 0.0),
                mean_log10_quantile=None,
                standard_deviation_log10_quantile=None,
                nonpositive_quantile_weight=1.0,
                interval_mass=interval_mass,
                lower_limit_effective_size=ess,
                upper_limit_effective_size=ess,
                log_undefined_reason=reason,
            )
        output = quantile_outputs(
            self.sampling.particles,
            non_exceedance,
            self.model.kernel,
            interval_mass=interval_mass,
            log_undefined_reason=reason,
            direct_upper_tail=True,
        )
        # The predictive jump is known from the expected mass independently
        # of any continuous inverse. Retain the exact boundary result.
        if non_exceedance <= self.expected_threshold_probability:
            return replace(output, predictive_quantile=0.0)
        return output

    def probability(self, discharge: float, *, interval_mass: float) -> ProbabilityOutputs:
        return probability_outputs(self.sampling.particles, discharge, self.model.kernel, interval_mass=interval_mass)


def execute_zero_threshold_posterior(
    model: ClassifiedZeroThresholdPosterior,
    *,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> ExecutedZeroThresholdPosterior:
    """Execute the existing explicit importance sampler, never a native fit."""
    result = independent_importance_sample(
        proposal=proposal,
        target=model.target(),
        controls=sampling,
        provenance=RunProvenance(
            compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
            method_id="legacy-zero-threshold",
            method_version=METHOD_VERSION,
            package_version=__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=model.source_sha256,
            settings_sha256=settings_sha256,
        ),
    )
    return ExecutedZeroThresholdPosterior(model, result)
