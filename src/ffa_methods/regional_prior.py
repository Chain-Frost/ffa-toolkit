"""Explicit evidence for an independently supplied regional Gaussian prior."""

from dataclasses import dataclass, replace
from math import isfinite, log, log1p

from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode, PriorEvidenceError

REGIONAL_LOGNORMAL_SCHEMA = "ffa-regional-lognormal-bayesian/1"
DISJOINT_GAUGES_POLICY = "disjoint_training_gauges_only"


@dataclass(frozen=True, slots=True, kw_only=True)
class RegionalPriorEvidence:
    """Caller-asserted training provenance, not an estimator of regional priors.

    Gauge identifiers are canonical, case-sensitive identifiers in one caller-declared
    namespace. Membership must be complete; this first law refuses any overlap.
    """

    prior: JointGaussianPrior
    reference_discharge: float
    discharge_unit: str
    analysed_gauge: str
    training_gauges: tuple[str, ...]
    gauge_id_namespace: str
    training_source: str
    overlap_policy: str

    def __post_init__(self) -> None:
        if self.prior.mode != LegacyPriorMode.REGIONAL or self.prior.site_in_regional_estimate is not False:
            msg = "regional prior requires an explicit assertion of no analysed-gauge contribution"
            raise PriorEvidenceError(msg)
        if self.overlap_policy != DISJOINT_GAUGES_POLICY:
            msg = "only disjoint training gauges are admitted; overlapping evidence is unsupported"
            raise PriorEvidenceError(msg)
        if not isfinite(self.reference_discharge) or self.reference_discharge <= 0:
            msg = "regional reference discharge must be finite and positive"
            raise PriorEvidenceError(msg)
        identities = (self.analysed_gauge, self.gauge_id_namespace, *self.training_gauges)
        if any(not name or name != name.strip() for name in identities):
            msg = "regional gauge identifiers and namespace must be nonempty canonical strings"
            raise PriorEvidenceError(msg)
        if not self.training_source.strip():
            msg = "regional training data provenance must be explicit"
            raise PriorEvidenceError(msg)
        if not self.training_gauges or len(set(self.training_gauges)) != len(self.training_gauges):
            msg = "regional training gauge identities must be nonempty and unique"
            raise PriorEvidenceError(msg)
        if self.analysed_gauge in self.training_gauges:
            msg = "analysed gauge occurs in the regional training gauges; overlapping evidence is unsupported"
            raise PriorEvidenceError(msg)
        if not self.discharge_unit or self.discharge_unit != self.discharge_unit.strip():
            msg = "regional discharge unit must be an explicit canonical unit"
            raise PriorEvidenceError(msg)
        covariance = self.prior.covariance
        if any(covariance[i][j] != covariance[j][i] for i in range(len(covariance)) for j in range(i)):
            msg = "regional covariance must be exactly symmetric"
            raise PriorEvidenceError(msg)

    def lognormal_prior(
        self, *, reference_discharge: float, discharge_unit: str, coordinates: tuple[str, ...]
    ) -> JointGaussianPrior:
        """Translate the full bivariate lognormal law to the model reference.

        If Y=ln(Q/r), changing r adds ln(r_source/r_target) to its mean.
        Log-SD and covariance are unchanged; the translation has unit Jacobian.
        """
        expected = ("lognormal.mean_loge_flow", "lognormal.loge_sd_loge_flow")
        if coordinates != expected or self.prior.coordinates != expected:
            msg = "regional prior requires exact ordered estimated-scale lognormal coordinates"
            raise PriorEvidenceError(msg)
        if discharge_unit != self.discharge_unit:
            msg = "regional prior and annual observations must have identical discharge units"
            raise PriorEvidenceError(msg)
        if not isfinite(reference_discharge) or reference_discharge <= 0:
            msg = "model reference discharge must be finite and positive"
            raise PriorEvidenceError(msg)
        mean, log_sd = self.prior.means
        # Nearby references must not lose their shift by subtracting large, rounded logarithms.
        relative = (self.reference_discharge - reference_discharge) / reference_discharge
        shift = (
            log1p(relative)
            if -0.5 <= relative <= 0.5
            else log(self.reference_discharge) - log(reference_discharge)
        )
        return replace(self.prior, means=(mean + shift, log_sd))
