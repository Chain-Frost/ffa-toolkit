"""Advisory-only review of observed and reported positive discharge magnitudes."""

from collections.abc import Iterable, Iterator
from dataclasses import replace
from math import isfinite

from ffa_toolkit.contracts import MODELLED_DISCHARGE_MEANINGS, AnalysisResult, AnnualObservation, ObservationKind

WARNING_PREFIX = "Low-discharge advisory:"
THRESHOLD_SETTING = "low_discharge_warning_threshold"
# Physical equivalent of 0.001 cubic metres per second in each recognized unit.
_CFS_THRESHOLD = 0.001 / 0.3048**3
_DEFAULT_THRESHOLDS = {
    "m3/s": 0.001,
    "cumec": 0.001,
    "cumecs": 0.001,
    "l/s": 1.0,
    "ft3/s": _CFS_THRESHOLD,
    "cfs": _CFS_THRESHOLD,
}
_MAX_IDENTITIES = 8


def pop_warning_threshold(settings: dict[str, object]) -> float | None:
    """Consume only the optional advisory key before strict mathematical schema validation."""
    if THRESHOLD_SETTING not in settings:
        return None
    raw = settings.pop(THRESHOLD_SETTING)
    if isinstance(raw, bool) or not isinstance(raw, (int, float)):
        msg = f"{THRESHOLD_SETTING} must be a positive finite number in the declared discharge units"
        raise TypeError(msg)
    try:
        value = float(raw)
    except OverflowError as exc:
        msg = f"{THRESHOLD_SETTING} must be a positive finite number in the declared discharge units"
        raise ValueError(msg) from exc
    if not isfinite(value) or value <= 0:
        msg = f"{THRESHOLD_SETTING} must be a positive finite number in the declared discharge units"
        raise ValueError(msg)
    return value


def default_warning_threshold(unit: str) -> float | None:
    """Convert only recognized physical units; do not infer unknown user units."""
    name = unit.strip().replace("³", "3").replace("^3", "3").replace(" ", "")
    # Preserve the distinction between mega- and millilitres.
    if name in {"ML/d", "ML/day"}:
        return 0.0864
    return _DEFAULT_THRESHOLDS.get(name.lower())


def exact_annual_discharges(rows: Iterable[AnnualObservation]) -> Iterator[tuple[int, float]]:
    """Use only measured, exact annual peaks; censor bounds and counts are not observations."""
    for row in rows:
        if row.kind == ObservationKind.EXACT and row.value is not None:
            yield row.year, row.value


def _summary(entries: Iterable[tuple[str, float]], *, threshold: float, unit: str, label: str) -> str | None:
    affected = [(identity, value) for identity, value in entries if 0 < value < threshold]
    if not affected:
        return None
    minimum = min(value for _, value in affected)
    identities = ", ".join(identity for identity, _ in affected[:_MAX_IDENTITIES])
    if len(affected) > _MAX_IDENTITIES:
        identities += f", and {len(affected) - _MAX_IDENTITIES} more"
    return (
        f"{WARNING_PREFIX} {len(affected)} {label} below {threshold:.12g} {unit}; "
        f"minimum {minimum:.12g} {unit}; affected: {identities}. "
        "Review measurement resolution and physical relevance. Values are retained unchanged."
    )


def apply_discharge_advisories(
    result: AnalysisResult,
    settings: dict[str, object],
    observations: Iterable[tuple[int | str, float]],
    *,
    threshold: float | None = None,
    depth: bool = False,
) -> tuple[AnalysisResult, dict[str, object]]:
    """Record an effective advisory threshold and aggregate warnings after a fit."""
    if depth or settings.get("quantity") == "depth":
        return result, settings
    unit = str(settings["discharge_unit"])
    effective = default_warning_threshold(unit) if threshold is None else threshold
    settings[THRESHOLD_SETTING] = effective
    settings["low_discharge_warning_threshold_source"] = (
        "explicit" if threshold is not None else "default_0.001_m3_s" if effective is not None else "not_assessed"
    )
    if effective is None:
        warning = (
            f"{WARNING_PREFIX} threshold not assessed for unrecognized discharge unit {unit!r}; "
            f"specify {THRESHOLD_SETTING} in that unit to enable the review."
        )
        return replace(result, warnings=(*result.warnings, warning)), settings

    observed = _summary(
        ((f"year {year}" if isinstance(year, int) else f"undated {year}", value) for year, value in observations),
        threshold=effective,
        unit=unit,
        label="exact annual observations",
    )
    calculated = _summary(
        (
            (f"result row {index} ({point.meaning.value})", point.value)
            for index, point in enumerate(result.values, start=1)
            if point.meaning in MODELLED_DISCHARGE_MEANINGS and point.unit == unit
        ),
        threshold=effective,
        unit=unit,
        label="calculated discharge results",
    )
    warnings = tuple(warning for warning in (observed, calculated) if warning is not None)
    return replace(result, warnings=(*result.warnings, *warnings)), settings
