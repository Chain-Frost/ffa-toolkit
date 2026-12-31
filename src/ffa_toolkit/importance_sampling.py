"""WP06: explicit independent Gaussian-proposal importance sampling.

ARR Book 3 (2019 v4.2), section 2.6.3.6, describes a Normal proposal
around an estimated posterior mode. This module implements *only* the
importance-draw/weight stage from a fully caller-supplied proposal. It does
not choose a mode, Hessian, prior, vendor setting or proposal default.
"""

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from math import hypot, isfinite, sqrt
from random import Random
from sys import version
from typing import ClassVar, Protocol, TypeAlias

from .bayesian_outputs import ImportanceParticles, PosteriorMoments, require_weight_adequacy
from .contracts import EvidenceStatus, RunProvenance
from .gaussian_geometry import GaussianGeometry

LogDensity: TypeAlias = Callable[[tuple[float, ...]], float]


class SamplingError(ValueError):
    """Invalid explicit sampling configuration or an unrepresentable result."""


def _scaled_euclidean_norm(components: Iterable[float]) -> float:
    """A two-pass-free scaled L2 norm, without premature residual-square underflow."""
    scale = 0.0
    sum_squares = 1.0
    for component in components:
        magnitude = abs(component)
        if not isfinite(magnitude):
            msg = "weighted residual is not finite"
            raise SamplingError(msg)
        if magnitude == 0.0:
            continue
        if scale < magnitude:
            sum_squares = 1.0 + sum_squares * (scale / magnitude) ** 2
            scale = magnitude
        else:
            sum_squares += (magnitude / scale) ** 2
    return scale * sqrt(sum_squares)


class IndependentProposal(Protocol):
    @property
    def coordinates(self) -> tuple[str, ...]: ...
    @property
    def source(self) -> str: ...

    algorithm: ClassVar[str]

    def draw(self, rng: Random) -> tuple[float, ...]: ...
    def logpdf(self, values: tuple[float, ...]) -> float: ...


@dataclass(frozen=True, slots=True, kw_only=True)
class ExplicitNormalProposal:
    """Full multivariate Normal density in named original/source coordinates.

    All locations and covariance entries must be supplied. No optimization,
    covariance shrinkage, prior substitution or independence assumption is
    introduced. Covariance is an SPD matrix, not a vector of variances.
    """

    algorithm: ClassVar[str] = "independent multivariate-normal self-normalized importance sampling"
    coordinates: tuple[str, ...]
    means: tuple[float, ...]
    covariance: tuple[tuple[float, ...], ...]
    source: str
    _geometry: GaussianGeometry = field(init=False, repr=False, compare=False)
    _sampling_limits: tuple[float, ...] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        n = len(self.coordinates)
        if (
            not n
            or len(self.means) != n
            or len(self.covariance) != n
            or len(set(self.coordinates)) != n
            or any(not item.strip() for item in self.coordinates)
            or not self.source.strip()
            or any(not isfinite(mean) for mean in self.means)
            or any(len(row) != n or any(not isfinite(v) for v in row) for row in self.covariance)
        ):
            msg = "proposal requires source, unique coordinates, finite means and full finite covariance"
            raise SamplingError(msg)
        try:
            geometry = GaussianGeometry.from_covariance(self.covariance)
            limits = geometry.sampling_limits(self.means)
        except ValueError as exc:
            raise SamplingError(str(exc)) from exc
        object.__setattr__(self, "_geometry", geometry)
        object.__setattr__(self, "_sampling_limits", limits)

    def draw(self, rng: Random) -> tuple[float, ...]:
        """Return one actual random vector with the explicitly specified covariance."""
        normals = tuple(rng.gauss(0.0, 1.0) for _ in self.coordinates)
        sampled = self._geometry.draw(self.means, normals)
        if any(not isfinite(value) for value in sampled):
            msg = "proposal draw is not finite"
            raise SamplingError(msg)
        if any(abs(value) > limit for value, limit in zip(sampled, self._sampling_limits, strict=True)):
            try:
                self._geometry.check_sampling_resolution(sampled)
            except ValueError as exc:
                raise SamplingError(str(exc)) from exc
        return sampled

    def logpdf(self, values: Sequence[float]) -> float:
        """Multivariate Normal log density of the *stored* generated vector."""
        if len(values) != len(self.coordinates) or any(not isfinite(v) for v in values):
            msg = "proposal log density requires a finite vector in the named coordinates"
            raise SamplingError(msg)
        value = self._geometry.logpdf(self.means, values)
        if not isfinite(value):
            msg = "proposal log density is not finite"
            raise SamplingError(msg)
        return value


@dataclass(frozen=True, slots=True, kw_only=True)
class ExplicitPosteriorTarget:
    """Likelihood and prior densities in *exactly* the proposal coordinates.

    Caller must supply the fully specified mathematical data/parameter binding
    and any required Jacobians before evaluation. A callback exception stops
    the run; negative infinity is a valid out-of-support contribution.
    """

    coordinates: tuple[str, ...]
    log_likelihood: LogDensity
    log_prior: LogDensity
    source: str

    def __post_init__(self) -> None:
        if not self.coordinates or len(set(self.coordinates)) != len(self.coordinates) or not self.source.strip():
            msg = "posterior target needs ordered unique coordinates and evidence source"
            raise SamplingError(msg)
        if not callable(self.log_likelihood) or not callable(self.log_prior):
            msg = "posterior target requires explicit likelihood and prior functions"
            raise SamplingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class ExplicitSamplingControls:
    """All numerical quality decisions are caller-supplied, never vendor defaults."""

    draw_count: int
    random_seed: int
    minimum_effective_size: float
    maximum_single_weight: float

    def __post_init__(self) -> None:
        if type(self.draw_count) is not int or not 2 <= self.draw_count <= 1_000_000:
            msg = "draw count must be an integer from 2 to 1,000,000"
            raise SamplingError(msg)
        if type(self.random_seed) is not int or not 0 <= self.random_seed < 2**64:
            msg = "random seed must be a nonnegative integer smaller than 2**64"
            raise SamplingError(msg)
        if not isfinite(self.minimum_effective_size) or not 0 < self.minimum_effective_size <= self.draw_count:
            msg = "minimum ESS must be finite, positive and no larger than draw count"
            raise SamplingError(msg)
        if not isfinite(self.maximum_single_weight) or not 1 / self.draw_count <= self.maximum_single_weight <= 1:
            msg = "maximum single weight must be finite and feasible for draw count"
            raise SamplingError(msg)


@dataclass(frozen=True, slots=True)
class IndependentSamplingResult:
    """Executed and quality-gated particles; MCSE is approximate, not an interval."""

    particles: ImportanceParticles
    moments: PosteriorMoments
    controls: ExplicitSamplingControls
    approximate_mean_mcse: tuple[float, ...]
    algorithm: str = "independent multivariate-normal self-normalized importance sampling"


def independent_importance_sample(
    *,
    proposal: IndependentProposal,
    target: ExplicitPosteriorTarget,
    controls: ExplicitSamplingControls,
    provenance: RunProvenance,
) -> IndependentSamplingResult:
    """Draw independent proposal particles and evaluate posterior weights.

    Parameters
    ----------
    proposal : IndependentProposal
        Sampling law and log density in the target's ordered source coordinates.
    target : ExplicitPosteriorTarget
        Log likelihood and prior density in those same coordinates.
    controls : ExplicitSamplingControls
        Seed, fixed draw count and caller-supplied proposal-quality gates.
    provenance : RunProvenance
        Method, software and source identity for this independent calculation.

    Returns
    -------
    IndependentSamplingResult
        Weighted particles, density terms and numerical diagnostics.

    Raises
    ------
    SamplingError
        If coordinates disagree, native qualification is asserted, density
        evaluation fails, or the sample does not satisfy the numerical gates.

    Notes
    -----
    The unnormalised weight is L(data | theta) * prior(theta) / proposal(theta).
    The proposal must cover the relevant posterior support. Normalised weights
    estimate posterior expectations by a weighted sum. Global effective
    sample size and maximum weight screen proposal quality. Neither measures
    precision of an individual tail estimate. Monte Carlo error describes
    integration variability conditional on the model, not flood uncertainty.

    References
    ----------
    ARR Book 3, chapter 2, section 2.5; method register entry
    ``importance-sampling-reference``.

    Examples
    --------
    The bundled `bayesian-fixed-settings.json` and `bayesian-fixed-ams.csv`
    define a seeded lognormal example with a one-coordinate Gaussian prior.
    """
    if proposal.coordinates != target.coordinates:
        msg = "target/proposal source-coordinate names and order must match exactly"
        raise SamplingError(msg)
    if provenance.evidence_status == EvidenceStatus.QUALIFIED_REFERENCE:
        msg = "this independent mathematical sampler cannot assert native qualification"
        raise SamplingError(msg)
    rng = Random(controls.random_seed)  # noqa: S311 - reproducible statistical, not security, randomness
    draws: list[tuple[float, ...]] = []
    likelihoods: list[float] = []
    priors: list[float] = []
    proposals: list[float] = []
    for index in range(controls.draw_count):
        theta = proposal.draw(rng)
        try:
            log_proposal = proposal.logpdf(theta)
            log_likelihood = target.log_likelihood(theta)
            log_prior = target.log_prior(theta)
        except (ArithmeticError, ValueError, OverflowError) as exc:
            msg = f"importance draw {index} density evaluation failed: {exc}"
            raise SamplingError(msg) from exc
        if any(v != v or v == float("inf") for v in (log_likelihood, log_prior)):
            msg = f"importance draw {index} has invalid target log density"
            raise SamplingError(msg)
        draws.append(theta)
        likelihoods.append(log_likelihood)
        priors.append(log_prior)
        proposals.append(log_proposal)
    stream = (
        f"local random.Random(seed={controls.random_seed}).gauss; CPython {version.split()[0]}; "
        "independent draws, no hidden optimizer; not native Flike RNG"
    )
    try:
        particles = ImportanceParticles(
            coordinates=proposal.coordinates,
            draws=tuple(draws),
            log_likelihood=tuple(likelihoods),
            log_prior=tuple(priors),
            log_proposal=tuple(proposals),
            proposal_description=proposal.source,
            random_stream_description=stream,
            provenance=provenance,
        )
        moments = require_weight_adequacy(
            particles,
            minimum_effective_size=controls.minimum_effective_size,
            maximum_single_weight=controls.maximum_single_weight,
        )
    except ValueError as exc:
        msg = "independent importance run fails weight adequacy or representability"
        raise SamplingError(msg) from exc
    mcse = tuple(
        _scaled_euclidean_norm(
            weight * (draw[i] - moment.mean) for weight, draw in zip(particles.weights, particles.draws, strict=True)
        )
        for i, moment in enumerate(moments.parameters)
    )
    if any(not isfinite(value) for value in mcse):
        msg = "approximate posterior-mean Monte Carlo error is not representable"
        raise SamplingError(msg)
    return IndependentSamplingResult(
        particles=particles,
        moments=moments,
        controls=controls,
        approximate_mean_mcse=mcse,
        algorithm=proposal.algorithm,
    )


def standardized_independent_replication_difference(
    first: IndependentSamplingResult, second: IndependentSamplingResult
) -> tuple[float, ...]:
    """Diagnostic |mu1-mu2|/sqrt(MCSE1^2+MCSE2^2) for independent seeds.

    A caller must inspect these diagnostics and choose a scientifically
    justified tolerance. This is *not* an automatic convergence certificate.
    """
    if first.particles.coordinates != second.particles.coordinates:
        msg = "replicates have different parameter coordinates"
        raise SamplingError(msg)
    if first.controls.random_seed == second.controls.random_seed:
        msg = "independent replicate comparison requires distinct seeds"
        raise SamplingError(msg)
    result: list[float] = []
    for a, b, se_a, se_b in zip(
        first.moments.parameters,
        second.moments.parameters,
        first.approximate_mean_mcse,
        second.approximate_mean_mcse,
        strict=True,
    ):
        denominator = hypot(se_a, se_b)
        delta = abs(a.mean - b.mean)
        score = delta / denominator if denominator else (0.0 if delta == 0.0 else float("inf"))
        result.append(score)
    return tuple(result)
