"""Parse and validate declared systematic annual maxima without fitting a model."""

import csv
from collections.abc import Sequence
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from io import StringIO
from math import isfinite
from re import fullmatch

from ffa_methods.contracts import (
    AnnualObservation,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
    PosteriorBindingError,
)
from ffa_methods.depth_input import DepthInput, InputConversion, convert_input, require_positive_depth
from ffa_methods.discharge_units import shift_discharge
from ffa_methods.legacy.models import ObservationKind as LegacyObservationKind
from ffa_methods.legacy.project import parse_ams_csv
from ffa_methods.report_schema import PlotEligibilityError

EXACT_ASSERTION = "caller_asserted_complete_exact_positive_annual_maxima"


@dataclass(frozen=True, slots=True)
class ExactMaximum:
    """Preserve the recorded precision for ranking and the checked binary64 value for fitting."""

    source_index: int
    year: int
    recorded: Decimal
    discharge: float


def exact_maxima(data: bytes, *, shift: InputConversion = 0, for_plot: bool = False) -> tuple[ExactMaximum, ...]:
    """Keep source order and use the same admission conditions for plots and fits."""
    rows: list[ExactMaximum] = []
    depth = shift if isinstance(shift, DepthInput) else None
    records = parse_ams_csv(data, convert=depth.convert) if depth else parse_ams_csv(data)
    for index, record in enumerate(records, start=1):
        if depth and record.value is not None:
            require_positive_depth(record.value)
        if record.kind != LegacyObservationKind.EXACT or record.value is None or record.value <= 0:
            msg = (
                "frequency report requires exact positive systematic annual maxima"
                if for_plot
                else f"year {record.year} is {record.kind}; only complete exact strictly positive maxima are supported"
            )
            raise ValueError(msg)
        try:
            recorded = shift_discharge(record.value, shift) if isinstance(shift, int) and shift else record.value
            flow = positive_exact_discharge(recorded)
        except ValueError as exc:
            msg = (
                "frequency report requires finite positive systematic annual maxima"
                if for_plot
                else f"year {record.year} has a nonfinite/underflowed flow"
            )
            raise ValueError(msg) from exc
        rows.append(ExactMaximum(index, record.year, recorded, flow))
    # The CSV parser rejects duplicate years and empty files.
    require_consecutive_years([row.year for row in rows], for_plot=for_plot)
    return tuple(rows)


def require_consecutive_years(years: Sequence[int], *, for_plot: bool) -> None:
    """Check gaps in an admitted series whose year labels are already unique."""
    if max(years) - min(years) + 1 != len(years):
        if for_plot:
            msg = "frequency report requires consecutive systematic years; missing exposure is not inferred"
            raise PlotEligibilityError(msg)
        msg = "complete annual maxima require consecutive systematic years; declare missing years in a classified workflow"
        raise ValueError(msg)


def validate_discharge_unit(unit: str, *, message: str = "discharge_unit must name a physical flow unit") -> None:
    """Compare reserved labels without changing the spelling of physical units."""
    if (
        not unit.strip()
        or unit.strip().casefold() in {"years", "probability", "aep", "ey", "ari", "%", "percent", "dimensionless"}
        or any(ord(c) < 32 or ord(c) == 127 for c in unit)
    ):
        raise PosteriorBindingError(message)


def positive_exact_discharge(recorded: Decimal) -> float:
    """Convert a recorded peak, refusing overflow and loss of a nonzero value."""
    try:
        value = float(recorded)
    except (OverflowError, ValueError) as exc:
        msg = "discharge is not representable as a positive finite binary64 value"
        raise ValueError(msg) from exc
    if not isfinite(value) or value <= 0:
        msg = "discharge is not representable as a positive finite binary64 value"
        raise ValueError(msg)
    return value


def exact_annual_series(
    data: bytes, discharge_unit: str, year_definition: str, *, shift: InputConversion = 0
) -> ObservationSeries:
    """Bind an exact CSV series without inferring exposure for unlisted years."""
    rows: list[AnnualObservation] = []
    depth = shift if isinstance(shift, DepthInput) else None
    records = parse_ams_csv(data, convert=depth.convert) if depth else parse_ams_csv(data)
    for record in records:
        if depth and record.value is not None:
            require_positive_depth(record.value)
        if record.kind != LegacyObservationKind.EXACT or record.value is None:
            msg = f"year {record.year}: the exact CSV path requires strictly positive annual maxima"
            raise PosteriorBindingError(msg)
        try:
            value = positive_exact_discharge(
                shift_discharge(record.value, shift) if isinstance(shift, int) and shift else record.value
            )
        except ValueError as exc:
            msg = f"year {record.year}: {exc}"
            raise PosteriorBindingError(msg) from exc
        rows.append(
            AnnualObservation(
                year=record.year, kind=ObservationKind.EXACT, exposure=ExposureKind.SYSTEMATIC, value=value
            )
        )
    return ObservationSeries(
        discharge_unit=discharge_unit,
        annual=tuple(rows),
        source_file_version="year-ams-csv/1",
        year_definition=year_definition,
    )


def _validate_censor(row: AnnualObservation, label: str) -> None:
    lower, upper = row.lower_bound, row.upper_bound
    if row.kind == ObservationKind.LEFT_CENSORED:
        valid = lower is None and upper is not None and upper > 0
    elif row.kind == ObservationKind.RIGHT_CENSORED:
        valid = upper is None and lower is not None and lower > 0
    elif row.kind == ObservationKind.INTERVAL_CENSORED:
        valid = lower is not None and upper is not None and 0 < lower < upper
    else:
        valid = False
    if not valid:
        msg = f"unsupported observation or nonpositive/invalid {label} censor bounds"
        raise PosteriorBindingError(msg)
    if row.value is not None and (
        row.value <= 0 or (lower is not None and row.value < lower) or (upper is not None and row.value > upper)
    ):
        msg = "retained censored measurement conflicts with the stated positive interval"
        raise PosteriorBindingError(msg)


def validate_systematic_row(
    row: AnnualObservation, *, lognormal: bool = False, allow_threshold_category: bool = False
) -> None:
    """Validate continuous annual rows and, for inspection, declared threshold categories."""
    if row.exposure != ExposureKind.SYSTEMATIC or row.source_flag is not None:
        msg = "only explicitly classified systematic annual observations without native flags are admitted"
        raise PosteriorBindingError(msg)
    if row.kind == ObservationKind.EXACT:
        if row.value is None or row.value <= 0 or row.lower_bound is not None or row.upper_bound is not None:
            maxima = "lognormal maxima" if lognormal else "annual maxima"
            msg = f"exact {maxima} must be strictly positive with no censor bounds"
            raise PosteriorBindingError(msg)
    elif row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
        if row.lower_bound is not None or row.upper_bound is not None:
            msg = "missing and excluded rows cannot carry active censor bounds"
            raise PosteriorBindingError(msg)
        if row.kind == ObservationKind.MISSING and row.value is not None:
            msg = "missing observations cannot carry a recorded value"
            raise PosteriorBindingError(msg)
    elif allow_threshold_category and row.kind == ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD:
        if row.lower_bound is not None or row.upper_bound is not None:
            msg = "threshold categories cannot carry censor bounds"
            raise PosteriorBindingError(msg)
    else:
        _validate_censor(row, "lognormal" if lognormal else "continuous")


def _csv_flow(
    token: str, *, shift: InputConversion, retained_excluded: bool = False, allow_zero: bool = False
) -> float | None:
    if token == "":
        return None
    if fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", token) is None:
        msg = "classified CSV flow must be a decimal number or an explicitly empty cell"
        raise ValueError(msg)
    try:
        if isinstance(shift, DepthInput):
            depth = convert_input(Decimal(token), shift)
            if not retained_excluded:
                require_positive_depth(depth)
            return float(depth)
        value = float(shift_discharge(Decimal(token), shift)) if shift else float(token)
    except InvalidOperation as exc:
        msg = "classified CSV discharge is not representable"
        raise ValueError(msg) from exc
    if (
        (retained_excluded or allow_zero)
        and value == 0
        and any(c in "123456789" for c in token.lower().partition("e")[0])
    ):
        msg = (
            "nonzero retained excluded flow underflows binary64"
            if retained_excluded
            else "threshold flow underflows binary64"
        )
        raise ValueError(msg)
    if not isfinite(value) or (not retained_excluded and (value < 0 or (value == 0 and not allow_zero))):
        msg = "classified CSV nonempty flow and bound cells must be strictly positive finite binary64 values"
        raise ValueError(msg)
    return value


def parse_classified_rows(
    data: bytes, *, shift: InputConversion = 0, retain_excluded_value: bool = False, allow_threshold_zero: bool = False
) -> tuple[AnnualObservation, ...]:
    """Strict explicit per-year classifications; never interpret native flags."""
    if b"\x00" in data:
        msg = "classified CSV contains NUL bytes"
        raise ValueError(msg)
    reader = csv.reader(StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
    rows: list[AnnualObservation] = []
    try:
        if next(reader, None) != ["Year", "Kind", "Value", "Lower", "Upper"]:
            msg = "expected exact classified CSV header Year,Kind,Value,Lower,Upper"
            raise ValueError(msg)
        for columns in reader:
            if len(columns) != 5 or fullmatch(r"[1-9][0-9]*", columns[0]) is None:
                msg = "classified CSV row needs five columns and a positive integer year"
                raise ValueError(msg)
            year, kind, value, lower, upper = columns
            rows.append(
                AnnualObservation(
                    year=int(year),
                    kind=ObservationKind(kind),
                    exposure=ExposureKind.SYSTEMATIC,
                    value=_csv_flow(
                        value,
                        shift=shift,
                        retained_excluded=(retain_excluded_value or isinstance(shift, DepthInput))
                        and kind == ObservationKind.EXCLUDED,
                        allow_zero=allow_threshold_zero and kind == ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD,
                    ),
                    lower_bound=_csv_flow(lower, shift=shift),
                    upper_bound=_csv_flow(upper, shift=shift),
                )
            )
    except csv.Error as exc:
        msg = f"malformed classified CSV: {exc}"
        raise ValueError(msg) from exc
    return tuple(rows)
