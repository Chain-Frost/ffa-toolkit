"""Explicit evidence for an independently supplied regional Gaussian prior."""

from dataclasses import dataclass, replace
from math import isfinite

from ffa_methods.lognormal_coordinates import log_ratio
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode, PriorEvidenceError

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

    def lognormal_prior(
        self, *, reference_discharge: float, discharge_unit: str, coordinates: tuple[str, ...]
    ) -> JointGaussianPrior:
        """Translate a supplied location or joint lognormal prior to the model reference.

        If Y=ln(Q/r), changing r adds ln(r_source/r_target) to its mean.
        Leave the covariance and any log-SD coordinate unchanged. The Jacobian is one.
        """
        location = ("lognormal.mean_loge_flow",)
        joint = (*location, "lognormal.loge_sd_loge_flow")
        if coordinates not in (location, joint) or self.prior.coordinates != coordinates:
            msg = (
                "regional prior requires exact ordered estimated-scale lognormal coordinates for a joint fit "
                "or a location-only prior for fixed log-SD"
            )
            raise PriorEvidenceError(msg)
        if discharge_unit != self.discharge_unit:
            msg = "regional prior and annual observations must have identical discharge units"
            raise PriorEvidenceError(msg)
        if not isfinite(reference_discharge) or reference_discharge <= 0:
            msg = "model reference discharge must be finite and positive"
            raise PriorEvidenceError(msg)
        shift = log_ratio(self.reference_discharge, reference_discharge)
        return replace(self.prior, means=(self.prior.means[0] + shift, *self.prior.means[1:]))
