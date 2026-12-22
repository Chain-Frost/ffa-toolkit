"""Common admission of complete, exact systematic annual maxima."""

from dataclasses import dataclass
from decimal import Decimal
from math import isfinite

from ffa_methods.legacy.models import ObservationKind
from ffa_methods.legacy.project import parse_ams_csv

EXACT_ASSERTION = "caller_asserted_complete_exact_positive_annual_maxima"


@dataclass(frozen=True, slots=True)
class ExactMaximum:
    """Preserve the recorded precision for ranking and the checked binary64 value for fitting."""

    source_index: int
    year: int
    recorded: Decimal
    discharge: float


def exact_maxima(data: bytes, *, for_plot: bool = False) -> tuple[ExactMaximum, ...]:
    """Keep source order and use the same admission conditions for plots and fits."""
    rows: list[ExactMaximum] = []
    for index, record in enumerate(parse_ams_csv(data), start=1):
        if record.kind != ObservationKind.EXACT or record.value is None or record.value <= 0:
            msg = (
                "frequency report requires exact positive systematic annual maxima"
                if for_plot
                else f"year {record.year} is {record.kind}; only complete exact strictly positive maxima are supported"
            )
            raise ValueError(msg)
        try:
            flow = float(record.value)
        except (OverflowError, ValueError) as exc:
            msg = f"year {record.year} has a discharge not representable as binary64"
            raise ValueError(msg) from exc
        if not isfinite(flow) or flow <= 0:
            msg = (
                "frequency report requires finite positive systematic annual maxima"
                if for_plot
                else f"year {record.year} has a nonfinite/underflowed flow"
            )
            raise ValueError(msg)
        rows.append(ExactMaximum(index, record.year, record.value, flow))
    # The CSV parser rejects duplicate years and empty files.
    years = [row.year for row in rows]
    if max(years) - min(years) + 1 != len(years):
        msg = (
            "frequency report requires consecutive systematic years; missing exposure is not inferred"
            if for_plot
            else "complete annual maxima require consecutive systematic years; declare missing years in a classified workflow"
        )
        raise ValueError(msg)
    return tuple(rows)
