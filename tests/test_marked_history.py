"""Independent checks of an explicitly marked historical observation law."""

from dataclasses import replace
from itertools import permutations
from math import exp, factorial, fsum, inf, log
from typing import cast

import pytest
from scipy.integrate import quad

from ffa_methods.contracts import AnnualObservation, CensorGroup, ExposureKind, ObservationKind, ObservationSeries
from ffa_methods.likelihood import HistoricalPeriod, LikelihoodEvidenceError, MarkedHistoricalPeriod, prepare_likelihood
from tests.analytic_kernels import ExponentialKernel
from tests.numeric_assertions import near

_EMPTY = ObservationSeries(discharge_unit="m3/s", annual=())
_PERIOD = MarkedHistoricalPeriod(
    source_record="ledger-1",
    start_year=1900,
    end_year=1904,
    threshold=1.0,
    dated=((1903, 2.0),),
    undated=(1.5, 3.0),
    count_only=1,
    reporting_probabilities=(0.25, 0.5, 0.25),
)


def test_sum_over_explicit_calendars_including_skipped_year() -> None:
    row = AnnualObservation(year=1905, kind=ObservationKind.MISSING, exposure=ExposureKind.SYSTEMATIC)
    model = prepare_likelihood(replace(_EMPTY, annual=(row,)), marked_periods=(_PERIOD,))
    # 1903 is fixed. In every remaining year one of four different outcomes is observed.
    annual_weights = (0.5 * exp(-1.5), 0.5 * exp(-3), 0.25 * exp(-1), 1 - exp(-1))
    expected = 0.25 * exp(-2) * fsum(a * b * c * d for a, b, c, d in permutations(annual_weights))
    result = model.evaluate(ExponentialKernel())
    assert model.intervals == ((1900, 1904), (1905, 1905))
    assert not result.terms[0].included
    assert result.terms[1].source == "marked:ledger-1"
    assert result.log_value == model.log_value(ExponentialKernel()) == result.terms[1].log_value
    assert near(exp(result.log_value), expected, rel_tol=1e-13, abs_tol=0)


class _RateKernel(ExponentialKernel):
    """Only log-density and log tails are used in this quadrature."""

    def __init__(self, rate: float) -> None:
        self.rate = rate

    def logpdf(self, discharge: float) -> float:
        return log(self.rate) - self.rate * discharge

    def logcdf(self, discharge: float) -> float:
        return super().logcdf(self.rate * discharge)

    def logsf(self, discharge: float) -> float:
        return -self.rate * discharge


def test_full_multiplicity_and_posterior_mean_by_gamma_integrals() -> None:
    model = prepare_likelihood(_EMPTY, marked_periods=(_PERIOD,))

    def density(rate: float) -> float:
        # Unit exponential prior for the rate.
        return exp(model.log_value(_RateKernel(rate)) - rate)

    mass = quad(density, 0, inf, epsabs=1e-16)[0]
    first = quad(lambda rate: rate * density(rate), 0, inf, epsabs=1e-16)[0]
    # Exponent 2+1.5+3 (measured) + 1 (unmeasured) + 1 (prior).
    # The one non-exceedance subtracts an integral with exponent increased by 1.
    expected = 24 / 64 * factorial(3) * (8.5**-4 - 9.5**-4)
    expected_first = 24 / 64 * factorial(4) * (8.5**-5 - 9.5**-5)
    assert near(mass, expected, rel_tol=1e-11, abs_tol=0)
    assert near(first / mass, expected_first / expected, rel_tol=1e-11, abs_tol=0)


def test_sorted_undated_peaks_integrate_to_count_probability() -> None:
    period = replace(_PERIOD, dated=(), count_only=0, reporting_probabilities=(0, 1, 0))

    # Exactly two above threshold. Integrate over the ordered pair via nested quadrature.
    def integrate_second(first: float) -> float:
        def integrand(second: float) -> float:
            model = prepare_likelihood(_EMPTY, marked_periods=(replace(period, undated=(first, second)),))
            return exp(model.log_value(ExponentialKernel()))

        return quad(integrand, first, inf, epsabs=1e-13)[0]

    mass = quad(integrate_second, 1, inf, epsabs=1e-12)[0]
    assert near(mass, 10 * exp(-2) * (1 - exp(-1)) ** 3, rel_tol=1e-10, abs_tol=0)


def test_count_only_limit_matches_existing_period() -> None:
    period = replace(_PERIOD, dated=(), undated=(), count_only=2, reporting_probabilities=(0, 0, 1))
    original = HistoricalPeriod(start_year=1900, end_year=1904, threshold=1, unmeasured_exceedances=2)
    result = prepare_likelihood(_EMPTY, marked_periods=(period,)).log_value(ExponentialKernel())
    assert near(result, prepare_likelihood(_EMPTY, historical_periods=(original,)).log_value(ExponentialKernel()))


@pytest.mark.parametrize("flows", [(1.0,), (inf,), (1.5, 1.5), (3, 1.5), (2,), (3, 4, 5, 6)])
def test_invalid_peaks(flows: tuple[float, ...]) -> None:
    with pytest.raises(LikelihoodEvidenceError):
        replace(_PERIOD, undated=flows)


@pytest.mark.parametrize("probabilities", [(0.5, 0.5, 0), (0.2, 0.3, 0.4), (-0.1, 0.4, 0.7), (0, 1, 0)])
def test_invalid_or_impossible_marks(probabilities: tuple[float, float, float]) -> None:
    with pytest.raises(LikelihoodEvidenceError, match="reporting"):
        replace(_PERIOD, reporting_probabilities=probabilities)


@pytest.mark.parametrize("probabilities", [(0.5, 0.5), (0.25, 0.25, 0.25, 0.25)])
def test_wrong_number_of_mark_probabilities(probabilities: tuple[float, ...]) -> None:
    # Simulate a caller crossing the typed boundary with a wrong-length tuple.
    with pytest.raises(LikelihoodEvidenceError, match="three reporting probabilities"):
        replace(_PERIOD, reporting_probabilities=cast(tuple[float, float, float], probabilities))


def test_invalid_period_or_labels() -> None:
    with pytest.raises(LikelihoodEvidenceError, match="unique"):
        replace(_PERIOD, dated=((1900, 1.1), (1900, 1.2)))
    with pytest.raises(LikelihoodEvidenceError, match="unique"):
        replace(_PERIOD, dated=((1899, 1.1),))
    with pytest.raises(LikelihoodEvidenceError, match="threshold"):
        replace(_PERIOD, threshold=0)
    with pytest.raises(LikelihoodEvidenceError, match="integers"):
        replace(_PERIOD, count_only=True)
    with pytest.raises(LikelihoodEvidenceError, match="zero threshold"):
        prepare_likelihood(replace(_EMPTY, zero_threshold=0), marked_periods=(_PERIOD,))


def test_overlaps_and_reused_source_identifiers() -> None:
    row = AnnualObservation(year=1904, kind=ObservationKind.EXCLUDED, exposure=ExposureKind.SYSTEMATIC)
    group = CensorGroup(
        threshold=1,
        exposure=ExposureKind.HISTORICAL,
        start_year=1899,
        end_year=1900,
        count_above=1,
        count_at_or_below=1,
    )
    original = HistoricalPeriod(start_year=1900, end_year=1904, threshold=1)
    for series in (replace(_EMPTY, annual=(row,)), replace(_EMPTY, groups=(group,))):
        with pytest.raises(LikelihoodEvidenceError, match="overlapping"):
            prepare_likelihood(series, marked_periods=(_PERIOD,))
    with pytest.raises(LikelihoodEvidenceError, match="overlapping"):
        prepare_likelihood(_EMPTY, historical_periods=(original,), marked_periods=(_PERIOD,))
    with pytest.raises(LikelihoodEvidenceError, match="overlapping"):
        prepare_likelihood(_EMPTY, marked_periods=(_PERIOD, replace(_PERIOD, source_record="ledger-2")))
    with pytest.raises(LikelihoodEvidenceError, match="duplicate"):
        prepare_likelihood(_EMPTY, marked_periods=(_PERIOD, replace(_PERIOD, start_year=1910, end_year=1914, dated=())))
