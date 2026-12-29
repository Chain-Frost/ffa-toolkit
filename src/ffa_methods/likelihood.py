"""Auditable continuous-data likelihood pieces for the legacy Flike workstream.

These equations have independent mathematical tests. They are not yet qualified
against Flike 5.0.306.0, nor do they infer the program's zero/censor defaults.
"""

from dataclasses import dataclass
from itertools import pairwise
from math import exp, expm1, fsum, isfinite, isnan, lgamma, log

import numpy as np
from scipy.special import logsumexp

from ffa_methods.contracts import (
    AnnualObservation,
    CensorGroup,
    DistributionKernel,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
)


class LikelihoodEvidenceError(ValueError):
    """Available records do not define a unique, supported likelihood."""


@dataclass(frozen=True, slots=True, kw_only=True)
class HistoricalPeriod:
    """A complete detection period, with year-labelled magnitudes and unmeasured exceedances.

    An above-threshold flood with a known *year* contributes its unconditional
    density, not an additional independent binomial event. The remaining
    unmeasured exceedances are exchangeable among the remaining years.
    """

    start_year: int
    end_year: int
    threshold: float
    known_exceedances: tuple[tuple[int, float], ...] = ()
    unmeasured_exceedances: int = 0
    source_record: str | None = None

    def __post_init__(self) -> None:
        """Reject impossible counts, coverage and known events."""
        n = self.end_year - self.start_year + 1
        if self.start_year <= 0 or n <= 0 or not isfinite(self.threshold):
            msg = "historical period must have valid years and finite threshold"
            raise LikelihoodEvidenceError(msg)
        if self.unmeasured_exceedances < 0 or self.unmeasured_exceedances + len(self.known_exceedances) > n:
            msg = "historical exceedance counts exceed observation opportunities"
            raise LikelihoodEvidenceError(msg)
        years: set[int] = set()
        for year, flow in self.known_exceedances:
            if year in years or year < self.start_year or year > self.end_year:
                msg = "historical exceedance years must be unique and within the period"
                raise LikelihoodEvidenceError(msg)
            if not isfinite(flow) or flow <= self.threshold:
                msg = "known historical exceedances must be finite and above threshold"
                raise LikelihoodEvidenceError(msg)
            years.add(year)


@dataclass(frozen=True, slots=True, kw_only=True)
class MarkedObservations:
    """Measured marks and exposure, independent of a reporting probability model."""

    source_record: str
    start_year: int
    end_year: int
    threshold: float
    dated: tuple[tuple[int, float], ...]
    undated: tuple[float, ...]
    count_only: int

    def __post_init__(self) -> None:
        """Keep every undated peak eligible for every remaining year, exactly once."""
        years = (self.start_year, self.end_year, *(year for year, _ in self.dated))
        if not self.source_record.strip() or self.source_record != self.source_record.strip():
            msg = "marked historical exposure requires a nonblank, trimmed source identifier"
            raise LikelihoodEvidenceError(msg)
        if any(type(value) is not int for value in (*years, self.count_only)):
            msg = "marked historical years and count must be integers"
            raise LikelihoodEvidenceError(msg)
        if self.start_year <= 0 or self.end_year < self.start_year or self.count_only < 0:
            msg = "invalid marked historical period or count"
            raise LikelihoodEvidenceError(msg)
        if not isfinite(self.threshold) or isinstance(self.threshold, bool) or self.threshold <= 0:
            msg = "marked historical threshold must be positive and finite"
            raise LikelihoodEvidenceError(msg)
        dated_years = {year for year, _ in self.dated}
        if len(dated_years) != len(self.dated) or any(not self.start_year <= y <= self.end_year for y in dated_years):
            msg = "dated peak years must be unique and in the marked period"
            raise LikelihoodEvidenceError(msg)
        if sum(self.mark_counts) > self.end_year - self.start_year + 1:
            msg = "marked exceedance totals exceed historical exposure"
            raise LikelihoodEvidenceError(msg)
        self._validate_measurements()

    @property
    def mark_counts(self) -> tuple[int, int, int]:
        """Numbers of dated, undated and count-only exceedances."""
        return len(self.dated), len(self.undated), self.count_only

    @property
    def flows(self) -> tuple[float, ...]:
        """All exact magnitudes without assigning missing dates."""
        return (*(flow for _, flow in self.dated), *self.undated)

    def _validate_measurements(self) -> None:
        flows = self.flows
        if any(isinstance(q, bool) or not isfinite(q) or q <= self.threshold for q in flows):
            msg = "exact marked flows must be finite and strictly above threshold"
            raise LikelihoodEvidenceError(msg)
        if len(set(flows)) != len(flows) or any(a >= b for a, b in pairwise(self.undated)):
            msg = "exact marked flows must be distinct and undated flows in increasing order"
            raise LikelihoodEvidenceError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class MarkedHistoricalPeriod(MarkedObservations):
    """Complete iid exposure with independent reporting marks above one threshold.

    Each exceedance is reported as dated exact, undated exact or count-only,
    in that probability order. Undated exact flows are order statistics.
    This is an internal observation law, never a default for incomplete data.
    """

    reporting_probabilities: tuple[float, float, float]

    def __post_init__(self) -> None:
        MarkedObservations.__post_init__(self)
        self._validate_probabilities()

    def _validate_probabilities(self) -> None:
        probabilities = self.reporting_probabilities
        if len(probabilities) != 3:
            msg = "expected three reporting probabilities for dated, undated and count-only observations"
            raise LikelihoodEvidenceError(msg)
        if any(isinstance(p, bool) or not 0 <= p <= 1 for p in probabilities) or fsum(probabilities) != 1:
            msg = "reporting probabilities must lie in [0, 1] and sum to one"
            raise LikelihoodEvidenceError(msg)
        if any(p == 0 and count for p, count in zip(probabilities, self.mark_counts, strict=True)):
            msg = "observed exceedance has zero reporting probability"
            raise LikelihoodEvidenceError(msg)


@dataclass(frozen=True, slots=True)
class LikelihoodTerm:
    """One independently inspectable density/probability contribution."""

    source: str
    log_value: float
    included: bool = True


@dataclass(frozen=True, slots=True)
class LikelihoodResult:
    """Joint log likelihood with all skipped observations shown explicitly."""

    log_value: float
    terms: tuple[LikelihoodTerm, ...]


def _log_difference(log_larger: float, log_smaller: float) -> float:
    """log(exp(a)-exp(b)), including exact zero probability."""
    if log_larger < log_smaller:
        msg = "invalid probability ordering returned by distribution kernel"
        raise ValueError(msg)
    if log_larger == log_smaller:
        return float("-inf")
    return log_larger + log(-expm1(log_smaller - log_larger))


def _coalesced_interval_from_density(kernel: DistributionKernel, lower: float, upper: float) -> float:
    """Recover a narrow probability by integrating the continuous density.

    This fallback is only used when *both* log-CDF and log-survival differences
    have rounded to zero. Composite midpoint estimates at successively doubled
    resolutions must agree twice at log-probability precision; unresolved or
    non-integrable densities fail closed instead of inventing a zero probability.
    """
    width = upper - lower
    if not isfinite(width):
        msg = "interval width cannot be represented for density integration"
        raise LikelihoodEvidenceError(msg)

    previous: float | None = None
    stable_steps = 0
    for bins in (8, 16, 32, 64, 128, 256, 512, 1024):
        logs: list[float] = []
        for index in range(bins):
            point = lower + width * ((index + 0.5) / bins)
            value = kernel.logpdf(point)
            if isnan(value) or value == float("inf"):
                msg = "invalid log density during narrow-interval integration"
                raise ValueError(msg)
            if isfinite(value):
                logs.append(value)
        if not logs:
            previous = None
            stable_steps = 0
            continue

        peak = max(logs)
        log_mass = log(width) - log(bins) + peak + log(fsum(exp(value - peak) for value in logs))
        if previous is not None and abs(log_mass - previous) <= 2e-14:
            stable_steps += 1
            if stable_steps == 2:
                return log_mass
        else:
            stable_steps = 0
        previous = log_mass

    msg = "interval mass is unresolved: rounded tails and density integration did not converge"
    raise LikelihoodEvidenceError(msg)


def _interval_log_probability(kernel: DistributionKernel, lower: float, upper: float) -> float:
    """Use stable tail subtraction, then a checked density integral if needed."""
    if lower >= upper:
        return float("-inf")
    left_cdf = kernel.logcdf(lower)
    right_cdf = kernel.logcdf(upper)
    left_sf = kernel.logsf(lower)
    right_sf = kernel.logsf(upper)
    if any(isnan(value) or value > 0.0 for value in (left_cdf, right_cdf, left_sf, right_sf)):
        msg = "invalid log tail probability returned by distribution kernel"
        raise ValueError(msg)
    if right_cdf < left_cdf or left_sf < right_sf:
        msg = "invalid probability ordering returned by distribution kernel"
        raise ValueError(msg)

    cdf_resolvable = right_cdf > left_cdf
    sf_resolvable = left_sf > right_sf
    if cdf_resolvable and (not sf_resolvable or right_cdf <= left_sf):
        return _log_difference(right_cdf, left_cdf)
    if sf_resolvable:
        return _log_difference(left_sf, right_sf)
    if cdf_resolvable:
        return _log_difference(right_cdf, left_cdf)
    if left_cdf == float("-inf") or left_sf == float("-inf"):
        return float("-inf")
    return _coalesced_interval_from_density(kernel, lower, upper)


def _log_power(log_probability: float, count: int) -> float:
    """Treat probability raised to zero as one even at support endpoints."""
    return 0.0 if count == 0 else count * log_probability


def _log_choose(n: int, k: int) -> float:
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


@dataclass(frozen=True, slots=True)
class PreparedPooledCount:
    """A measured count pooled across known, disjoint exposure strata."""

    threshold: float
    # Keep the original two-epoch evaluation order for replay.
    allocations: tuple[tuple[int, int, int, int, float], ...]
    strata: tuple[tuple[tuple[int, int, float], ...], ...] = ()
    target: int = 0

    @classmethod
    def prepare(cls, group: CensorGroup, n1: int, n2: int, *others: int) -> "PreparedPooledCount":
        k = group.count_above
        below = group.count_at_or_below
        sizes = (n1, n2, *others)
        if (
            any(type(n) is not int or n < 1 for n in sizes)
            or type(k) is not int
            or type(below) is not int
            or min(k, below) < 0
            or k + below != sum(sizes)
        ):
            msg = "nonempty strata must account for the complete pooled count"
            raise LikelihoodEvidenceError(msg)
        if others:
            # Index the polynomial by the less frequent outcome to limit memory.
            target = min(k, below)
            strata = tuple(
                tuple(
                    (j, n - j, _log_choose(n, j)) if k <= below else (n - j, j, _log_choose(n, j))
                    for j in range(min(target, n) + 1)
                )
                for n in sizes
            )
            return cls(group.threshold, (), strata, target)
        return cls(
            group.threshold,
            tuple(
                (j, n1 - j, k - j, n2 - k + j, _log_choose(n1, j) + _log_choose(n2, k - j))
                for j in range(max(0, k - n2), min(k, n1) + 1)
            ),
        )

    def log_value(self, *kernels: DistributionKernel) -> float:
        """Sum allocations in log space, including binomial multiplicities."""
        if self.strata:
            # Multiplying the conditional count polynomials in probability space
            # can underflow even when the requested log likelihood is finite.
            coefficients = np.zeros(1, dtype=np.float64)
            for kernel, stratum in zip(kernels, self.strata, strict=True):
                sf, cdf = kernel.logsf(self.threshold), kernel.logcdf(self.threshold)
                size = min(len(coefficients) + len(stratum) - 1, self.target + 1)
                updated = np.full(size, -np.inf, dtype=np.float64)
                for j, (above, below, log_choose) in enumerate(stratum):
                    term = log_choose + _log_power(sf, above) + _log_power(cdf, below)
                    part = updated[j : j + len(coefficients)]
                    np.logaddexp(part, coefficients[: len(part)] + term, out=part)
                coefficients = updated
            return float(coefficients[self.target])
        first, second = kernels
        s1, f1 = first.logsf(self.threshold), first.logcdf(self.threshold)
        s2, f2 = second.logsf(self.threshold), second.logcdf(self.threshold)
        terms = np.fromiter(
            (
                multiplicity + _log_power(s1, a) + _log_power(f1, b) + _log_power(s2, c) + _log_power(f2, d)
                for a, b, c, d, multiplicity in self.allocations
            ),
            dtype=np.float64,
            count=len(self.allocations),
        )
        return float(logsumexp(terms))


def exposure_intervals(
    series: ObservationSeries, historical_periods: tuple[HistoricalPeriod | MarkedObservations, ...] = ()
) -> tuple[tuple[int, int], ...]:
    """Check disjoint exposure without materialising large historical year sets."""
    intervals = [(row.year, row.year) for row in series.annual]
    for group in series.groups:
        if (
            group.start_year is None
            or group.end_year is None
            or group.start_year <= 0
            or group.end_year < group.start_year
        ):
            msg = "grouped thresholds require a complete positive year interval"
            raise LikelihoodEvidenceError(msg)
        if group.count_above is None or group.count_at_or_below is None:
            msg = "both grouped counts are required to identify exposure"
            raise LikelihoodEvidenceError(msg)
        if group.count_above + group.count_at_or_below != group.end_year - group.start_year + 1:
            msg = "grouped counts do not equal the stated full exposure"
            raise LikelihoodEvidenceError(msg)
        intervals.append((group.start_year, group.end_year))
    intervals.extend((period.start_year, period.end_year) for period in historical_periods)
    intervals.sort()
    if any(current[0] <= preceding[1] for preceding, current in pairwise(intervals)):
        msg = "overlapping annual, grouped or historical exposure"
        raise LikelihoodEvidenceError(msg)
    return tuple(intervals)


@dataclass(frozen=True, slots=True)
class _PreparedAnnual:
    """Validated observation, with its fixed ledger identity retained."""

    source: str
    kind: ObservationKind
    first: float = 0.0
    second: float = 0.0

    @property
    def included(self) -> bool:
        return self.kind not in (ObservationKind.MISSING, ObservationKind.EXCLUDED)

    def log_value(self, kernel: DistributionKernel) -> float:
        if self.kind == ObservationKind.EXACT:
            return kernel.logpdf(self.first)
        if self.kind == ObservationKind.LEFT_CENSORED:
            return kernel.logcdf(self.first)
        if self.kind == ObservationKind.RIGHT_CENSORED:
            return kernel.logsf(self.first)
        if self.kind == ObservationKind.INTERVAL_CENSORED:
            return _interval_log_probability(kernel, self.first, self.second)
        if not self.included:
            return 0.0
        msg = f"unsupported observation kind {self.kind}"
        raise LikelihoodEvidenceError(msg)


@dataclass(frozen=True, slots=True)
class _PreparedCount:
    """One complete count or historical period; constants are data-only."""

    source: str
    threshold: float
    count_above: int
    count_below: int
    log_multiplicity: float
    known_flows: tuple[float, ...] = ()
    included: bool = True

    def log_value(self, kernel: DistributionKernel) -> float:
        exact = fsum(kernel.logpdf(flow) for flow in self.known_flows) if self.known_flows else 0.0
        return (
            exact
            + self.log_multiplicity
            + _log_power(kernel.logsf(self.threshold), self.count_above)
            + _log_power(kernel.logcdf(self.threshold), self.count_below)
        )


@dataclass(frozen=True, slots=True)
class PreparedLikelihood:
    """Immutable classified likelihood data, prepared before fitting.

    Retain exposure and ledger order; only distribution-dependent values are
    evaluated at each parameter vector. Construct through prepare_likelihood.
    """

    intervals: tuple[tuple[int, int], ...]
    _terms: tuple[_PreparedAnnual | _PreparedCount, ...]

    def _values(self, kernel: DistributionKernel) -> list[float]:
        values = [term.log_value(kernel) for term in self._terms]
        if any(isnan(value) or value == float("inf") for value in values):
            msg = "distribution kernel returned invalid likelihood values"
            raise ValueError(msg)
        return values

    def log_value(self, kernel: DistributionKernel) -> float:
        """Numerical likelihood only, without constructing a reporting ledger."""
        return fsum(self._values(kernel))

    def evaluate(self, kernel: DistributionKernel) -> LikelihoodResult:
        """The same contributions, with the complete explanatory ledger."""
        values = self._values(kernel)
        terms = tuple(
            LikelihoodTerm(term.source, value, included=term.included)
            for term, value in zip(self._terms, values, strict=True)
        )
        return LikelihoodResult(fsum(values), terms)


def _prepare_annual(row: AnnualObservation) -> _PreparedAnnual:
    name = f"annual:{row.year}:{row.kind.value}"
    if row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
        return _PreparedAnnual(name, row.kind)
    if row.exposure == ExposureKind.UNRESOLVED:
        msg = f"unresolved exposure for {name}"
        raise LikelihoodEvidenceError(msg)
    if row.kind == ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD:
        msg = "legacy zero-threshold mass/likelihood is not established (WP07)"
        raise LikelihoodEvidenceError(msg)
    first: float | None
    second: float | None = 0.0
    if row.kind == ObservationKind.EXACT:
        first = row.value
    elif row.kind == ObservationKind.LEFT_CENSORED:
        first = row.upper_bound
    elif row.kind == ObservationKind.RIGHT_CENSORED:
        first = row.lower_bound
    elif row.kind == ObservationKind.INTERVAL_CENSORED:
        first, second = row.lower_bound, row.upper_bound
    else:
        msg = f"unsupported observation kind {row.kind}"
        raise LikelihoodEvidenceError(msg)
    if first is None or second is None:
        msg = f"observation is missing its required value or bound: {name}"
        raise LikelihoodEvidenceError(msg)
    return _PreparedAnnual(name, row.kind, first, second)


def _prepare_group(group: CensorGroup, index: int) -> _PreparedCount:
    if group.exposure == ExposureKind.UNRESOLVED:
        msg = "grouped exposure classification is unresolved"
        raise LikelihoodEvidenceError(msg)
    if group.count_above is None or group.count_at_or_below is None:
        msg = "grouped counts are incomplete"
        raise LikelihoodEvidenceError(msg)
    return _PreparedCount(
        f"group:{index}",
        group.threshold,
        group.count_above,
        group.count_at_or_below,
        _log_choose(group.count_above + group.count_at_or_below, group.count_above),
    )


def _prepare_historical(period: HistoricalPeriod, index: int) -> _PreparedCount:
    n_remain = period.end_year - period.start_year + 1 - len(period.known_exceedances)
    return _PreparedCount(
        f"historical:{index}",
        period.threshold,
        period.unmeasured_exceedances,
        n_remain - period.unmeasured_exceedances,
        _log_choose(n_remain, period.unmeasured_exceedances),
        tuple(flow for _, flow in period.known_exceedances),
    )


def _prepare_marked(period: MarkedHistoricalPeriod) -> _PreparedCount:
    r, m, k = period.mark_counts
    remaining = period.end_year - period.start_year + 1 - r
    below = remaining - m - k
    # Inject the m sorted peaks into distinct years, then choose the k count-only years.
    assignments = lgamma(remaining + 1) - lgamma(k + 1) - lgamma(below + 1)
    marks = fsum(
        count * log(p) for count, p in zip(period.mark_counts, period.reporting_probabilities, strict=True) if count
    )
    return _PreparedCount(
        f"marked:{period.source_record}", period.threshold, k, below, assignments + marks, period.flows
    )


def prepare_likelihood(
    series: ObservationSeries,
    *,
    historical_periods: tuple[HistoricalPeriod, ...] = (),
    marked_periods: tuple[MarkedHistoricalPeriod, ...] = (),
) -> PreparedLikelihood:
    """Prepare disjoint annual and historical evidence for repeated evaluation.

    Parameters
    ----------
    series : ObservationSeries
        Classified annual rows and counted groups, in the model's discharge unit.
    historical_periods : tuple of HistoricalPeriod, optional
        Complete detection periods with known-year measured exceedances and
        exhaustive counts for the other years.
    marked_periods : tuple of MarkedHistoricalPeriod, optional
        Complete periods with an explicit independent reporting law for dated,
        undated and count-only exceedances.

    Returns
    -------
    PreparedLikelihood
        Validated exposure intervals and fixed likelihood terms.

    Raises
    ------
    LikelihoodEvidenceError
        If exposure overlaps, classification is inconsistent, an annual row
        uses ``AT_OR_BELOW_ZERO_THRESHOLD``, or marked exposure is paired
        with a zero-threshold model.

    Notes
    -----
    For conditionally independent continuous annual peaks with CDF F and
    density f, exact observations contribute f(q), left-censored values
    contribute F(U), right-censored values contribute 1 - F(L), and interval
    censoring contributes F(U) - F(L). Missing and excluded years retain
    their declared year membership and contribute no likelihood term.
    Counted strata retain their multiplicities. The probability mass at a
    zero threshold is unspecified, so an annual zero-threshold classification
    cannot be treated as ordinary left censoring.
    Historical measured peaks contribute densities and are removed from
    the remaining-year count. Marked histories require complete detection
    above the declared threshold and reporting probabilities independent of
    peak size.

    References
    ----------
    ARR Book 3, chapter 2, sections 2.6.3.1-2.6.3.4; method register entry
    ``censored-historical-likelihood``.

    Examples
    --------
    The bundled synthetic `classified-exposure.json` has five measured
    peaks and five known non-exceedances at 10 m³/s. Its companion
    `classified-exposure-settings.json` exercises the same prepared terms.
    """
    intervals = exposure_intervals(series, (*historical_periods, *marked_periods))
    if marked_periods:
        names = {period.source_record for period in marked_periods}
        if len(names) != len(marked_periods) or any(period.source_record in names for period in historical_periods):
            msg = "duplicate marked historical source identifier"
            raise LikelihoodEvidenceError(msg)
        if series.zero_threshold is not None:
            msg = "marked historical likelihood requires a continuous model without a zero threshold"
            raise LikelihoodEvidenceError(msg)
    terms = (
        *(_prepare_annual(row) for row in series.annual),
        *(_prepare_group(group, i) for i, group in enumerate(series.groups)),
        *(_prepare_historical(period, i) for i, period in enumerate(historical_periods)),
        *(_prepare_marked(period) for period in marked_periods),
    )
    return PreparedLikelihood(intervals, terms)


def log_likelihood(
    kernel: DistributionKernel,
    series: ObservationSeries,
    *,
    historical_periods: tuple[HistoricalPeriod, ...] = (),
) -> LikelihoodResult:
    """Evaluate classified evidence once and retain its likelihood ledger.

    Parameters
    ----------
    kernel : DistributionKernel
        Conditional annual-maximum distribution in the same unit as the data.
    series : ObservationSeries
        Classified annual rows and counted groups to evaluate.
    historical_periods : tuple of HistoricalPeriod, optional
        Disjoint complete detection periods with measured peaks assigned to years.

    Returns
    -------
    LikelihoodResult
        Sum of log contributions, individual terms and skipped source rows.

    Raises
    ------
    LikelihoodEvidenceError
        If evidence is inconsistent, includes an annual zero-threshold
        classification or has unresolved exposure.
    ValueError
        If a kernel returns invalid or misordered interval probabilities,
        or a log contribution is NaN or positive infinity.

    Notes
    -----
    Use `prepare_likelihood` for repeated parameter evaluations or data
    with independent reporting marks. A zero probability gives a negative
    infinite log contribution; missing and excluded rows supply no density.

    References
    ----------
    ARR Book 3, chapter 2, sections 2.6.3.1-2.6.3.4; method register entry
    ``censored-historical-likelihood``.
    """
    return prepare_likelihood(series, historical_periods=historical_periods).evaluate(kernel)
