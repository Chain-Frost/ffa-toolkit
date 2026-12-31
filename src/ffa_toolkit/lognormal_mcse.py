"""Single-run numerical standard errors for admitted predictive outputs."""

from dataclasses import replace
from math import exp, fsum, hypot, isclose, isfinite, log

import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import logsumexp

from ffa_toolkit.bayesian_outputs import ImportanceParticles
from ffa_toolkit.contracts import AnalysisResult, DistributionKernel, ObservationKind, ResultMeaning, ResultPoint
from ffa_toolkit.exposure_posterior import ClassifiedExposureLognormalPosterior
from ffa_toolkit.family_posterior import ClassifiedEstimatedScalePosterior, ClassifiedFixedFamilyPosterior
from ffa_toolkit.importance_sampling import ExplicitNormalProposal
from ffa_toolkit.lognormal_posterior import ClassifiedLognormalPosterior

MCSE_MODE = "approximate_mcse"
_Model = (
    ClassifiedLognormalPosterior
    | ClassifiedExposureLognormalPosterior
    | ClassifiedEstimatedScalePosterior
    | ClassifiedFixedFamilyPosterior
)


def check_mcse_proposal(model: _Model, proposal: ExplicitNormalProposal) -> None:
    """Check a sufficient second-moment condition for bounded CDF/SF integrands."""
    # All censor factors are bounded by one. For known scale include the
    # Gaussian curvature contributed by exact log flows in the upper envelope.
    envelope = np.asarray(model.prior.covariance)
    if isinstance(model, ClassifiedLognormalPosterior) and model.fixed_log_sd is not None:
        count = sum(row.kind == ObservationKind.EXACT for row in model.series.annual)
        if count:
            log_precision = float(np.logaddexp(-log(envelope[0, 0]), log(count) - 2 * model.fixed_log_sd))
            envelope = np.array([[exp(-log_precision)]])
    try:
        minimum = float(eigvalsh(np.asarray(proposal.covariance), envelope)[0])
    except np.linalg.LinAlgError as exc:
        msg = "approximate MCSE requires a numerically resolved Gaussian envelope"
        raise ValueError(msg) from exc
    if not isfinite(minimum) or minimum <= 0.5 or isclose(minimum, 0.5, rel_tol=1e-12):
        msg = "approximate MCSE cannot establish the importance weight second moment for this proposal"
        raise ValueError(msg)


def _tail_error(
    kernels: tuple[DistributionKernel, ...], weights: tuple[float, ...], q: float, *, survival: bool
) -> tuple[float, float]:
    """Ratio-estimator delta method, Owen (9.9), with normalized iid proposal weights."""
    values = tuple(k.sf(q) if survival else k.cdf(q) for k in kernels)
    if not all(0 <= value <= 1 for value in values):
        msg = "approximate MCSE requires valid component probabilities"
        raise ValueError(msg)
    mean = fsum(w * h for w, h in zip(weights, values, strict=True))
    if not 0 < mean < 1:
        msg = "approximate MCSE unavailable for a saturated mixture probability"
        raise ValueError(msg)
    terms = tuple(w * (h - mean) for w, h in zip(weights, values, strict=True))
    if any(t == 0 and h != mean for t, h in zip(terms, values, strict=True)) or not min(terms) < 0 < max(terms):
        msg = "approximate MCSE requires resolved residuals on both sides of the estimate"
        raise ValueError(msg)
    return mean, hypot(*terms)


def _estimate(point: ResultPoint, kernels: tuple[DistributionKernel, ...], weights: tuple[float, ...]) -> ResultPoint:
    if point.meaning == ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY:
        if point.input_discharge is None:
            msg = "expected AEP MCSE requires an input discharge"
            raise ValueError(msg)
        if not 0 < point.value < 1:
            msg = "approximate MCSE unavailable for a saturated mixture probability"
            raise ValueError(msg)
        # When expected AEP is near one, the centered CDF residuals are
        # algebraically opposite and retain more significant digits.
        _, error = _tail_error(kernels, weights, point.input_discharge, survival=point.value <= 0.5)
    elif point.meaning == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE:
        p = point.input_probability
        if p is None:
            msg = "predictive MCSE requires a non-exceedance probability"
            raise ValueError(msg)
        q = point.value
        mean, tail_error = _tail_error(kernels, weights, q, survival=p > 0.5)
        if not isclose(mean, min(p, 1 - p), rel_tol=2e-11):
            msg = "approximate MCSE unavailable for an unresolved predictive inverse"
            raise ValueError(msg)
        # The derivative is the predictive mixture density in discharge units.
        log_density = float(logsumexp([k.logpdf(q) for k in kernels], b=np.asarray(weights)))
        try:
            error = exp(log(tail_error) - log_density)
        except OverflowError as exc:
            msg = "approximate predictive MCSE exceeds the representable discharge range"
            raise ValueError(msg) from exc
    else:
        return point
    if not isfinite(error) or error <= 0:
        msg = "approximate MCSE is not representable"
        raise ValueError(msg)
    return replace(point, approximate_mcse=error)


def with_predictive_mcse(
    result: AnalysisResult,
    model: _Model,
    particles: ImportanceParticles,
) -> AnalysisResult:
    """Reuse the fit's actual draws and normalized weights without resampling."""
    active = tuple(
        (draw, w)
        for draw, w, ll in zip(particles.draws, particles.weights, particles.log_likelihood, strict=True)
        if ll != -float("inf")
    )
    if any(w <= 0 for _, w in active) or (
        isinstance(model, (ClassifiedLognormalPosterior, ClassifiedExposureLognormalPosterior))
        and min(particles.weights) <= 0
    ):
        msg = "approximate MCSE unavailable for unresolved importance weights"
        raise ValueError(msg)
    kernels = tuple(model.kernel(draw) for draw, _ in active)
    weights = tuple(w for _, w in active)
    return replace(result, values=tuple(_estimate(point, kernels, weights) for point in result.values))
