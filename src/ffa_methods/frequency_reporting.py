"""Static frequency presentation of already computed, admitted fits."""

import csv
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from decimal import Decimal
from html import escape
from io import StringIO
from itertools import pairwise
from math import ceil, isfinite, log10
from typing import Self, cast

from ffa_methods.contracts import AnalysisResult, ProbabilityKind, ResultMeaning
from ffa_methods.depth_input import depth_from_metadata
from ffa_methods.discharge_units import declared_discharge_shift
from ffa_methods.exposure_inputs import EXPOSURE_SETTINGS_SCHEMA, ExposureSource, parse_exposure_source
from ffa_methods.frequency_layout import html_header, svg_header, validate_svg_discharge_unit
from ffa_methods.frequency_quantiles import (
    ADDITIONAL_PLOT_SCHEMA,
    ANALYTIC_LIMIT,
    BAYESIAN_PLOT_SCHEMA,
    BAYESIAN_SERIES,
    BOOTSTRAP_LIMIT,
    BOUNDED_SHAPE_SCHEMA,
    DETERMINISTIC_SCHEMAS,
    FIXED_SHAPE_PLOT_SCHEMA,
    POSTERIOR_LIMIT,
    SELECTED_SCHEMA,
    QuantilePlotRow,
    bayesian_quantile_rows,
    deterministic_probabilities,
    deterministic_quantile_rows,
)
from ffa_methods.legacy.models import ObservationKind
from ffa_methods.report_schema import (
    ADDITIONAL_EXPOSURE_SCHEMA,
    BAYESIAN_PLOT_SCHEMAS,
    EXPOSURE_FAMILY_SCHEMA,
    FIXED_LOCATION_SHAPE_SCHEMA,
    FIXED_SCALE_SHAPE_SCHEMA,
    FLAT_LOGNORMAL_SCHEMA,
    GP_SHAPE_SCHEMA,
    REGIONAL_EXPOSURE_SCHEMA,
    REGIONAL_LOGNORMAL_SCHEMA,
    SCALE_ONLY_SCHEMA,
    PlotEligibilityError,
    workflow_for,
)
from ffa_methods.systematic_input import EXACT_ASSERTION, exact_maxima
from ffa_methods.threshold_positions import CensorRankBounds, ThresholdPosition

_SOURCE = "ARR Book 3 v4.2, Chapter 2, section 2.6.2, eq. (3.2.36), printed pp. 35-36"
_LIMITS = (
    "Observed ranks are plotting positions, not fitted probabilities. Fitted markers are the requested "
    "deterministic quantiles; connecting segments are visual guides, not additional calculations. "
    "No uncertainty intervals are calculated. Native compatibility and engineering adoption are not established."
)
_LEFT, _RIGHT, _TOP, _BOTTOM = 110, 960, 55, 445


@dataclass(frozen=True, slots=True)
class PlotPoint:
    series: str
    discharge: float
    aep: float
    non_exceedance: float
    year: int | None = None
    rank: int | None = None
    source_index: int | None = None


def _observed_points(raw_ams: bytes, settings: Mapping[str, object]) -> tuple[PlotPoint, ...]:
    conversion = depth_from_metadata(settings) or declared_discharge_shift(settings)
    rows = exact_maxima(raw_ams, shift=conversion, for_plot=True)
    n = len(rows)
    ranked = sorted(rows, key=lambda row: (row.recorded.copy_negate(), row.year))
    points: list[PlotPoint] = []
    for rank, row in enumerate(ranked, start=1):
        aep = (rank - 0.4) / (n + 0.2)
        points.append(PlotPoint("observed", row.discharge, aep, 1.0 - aep, row.year, rank, row.source_index))
    return tuple(points)


def validate_frequency_schema(schema: object) -> None:
    """Reject unsupported measurement frames and thresholds before fitting or writing."""
    refusal = workflow_for(schema).plot_refusal
    if refusal:
        raise PlotEligibilityError(refusal)


def _fitted_points(result: AnalysisResult, unit: str) -> tuple[PlotPoint, ...]:
    """Preserve every requested deterministic result exactly; reject other estimands."""
    points: list[PlotPoint] = []
    previous = 0.0
    for point in result.values:
        f = point.input_probability
        if (
            point.meaning != ResultMeaning.DETERMINISTIC_FITTED_QUANTILE
            or point.input_probability_kind != ProbabilityKind.NON_EXCEEDANCE
            or point.unit != unit
            or f is None
            or not previous < f < 1.0
            or not isfinite(point.value)
        ):
            msg = "frequency report supports only ordered, finite deterministic fitted quantiles in the source unit"
            raise ValueError(msg)
        points.append(PlotPoint("fitted", point.value, 1.0 - f, f))
        previous = f
    if not points:
        msg = "frequency report requires fitted quantiles"
        raise PlotEligibilityError(msg)
    return tuple(points)


@dataclass(frozen=True, slots=True)
class PlotScale:
    decades: int
    magnitude: float
    low: float
    high: float

    @classmethod
    def from_points(cls, points: tuple[PlotPoint, ...]) -> Self:
        decades = max(1, ceil(-log10(min(point.aep for point in points))))
        magnitude = max(abs(point.discharge) for point in points)
        minimum = min(point.discharge for point in points)
        low = min(0.0, minimum / magnitude)
        high = max(point.discharge / magnitude for point in points)
        return cls(decades, magnitude, low, high)

    def xy(self, point: PlotPoint) -> tuple[float, float]:
        x = _LEFT + (_RIGHT - _LEFT) * (-log10(point.aep) / self.decades)
        y = _BOTTOM - (_BOTTOM - _TOP) * ((point.discharge / self.magnitude - self.low) / (self.high - self.low))
        return x, y


def _axis_svg(scale: PlotScale, unit: str, quantity: str) -> list[str]:
    lines: list[str] = []
    step = 1 if scale.decades <= 8 else 2
    # Leave room for the final label when a two-decade step ends one decade early.
    decades = [decade for decade in range(0, scale.decades, step) if scale.decades - decade >= step]
    for decade in (*decades, scale.decades):
        x = _LEFT + (_RIGHT - _LEFT) * decade / scale.decades
        lines.append(f'<path d="M{x} {_TOP} V{_BOTTOM}" stroke="#d5dbe2"/>')
        exponent = 2 - decade
        label = f"{10.0**exponent:g}" if exponent >= -3 else f"1e{exponent}"
        lines.append(f'<text x="{x}" y="469" text-anchor="middle">{label}%</text>')
    # For short log ranges, label the engineering-relevant intermediate AEPs.
    # Avoid crowding labels when the requested tail spans many decades.
    if scale.decades <= 3:
        for decade in range(scale.decades):
            for multiplier in (5, 2):
                aep = multiplier * 10.0 ** (-decade - 1)
                x = _LEFT + (_RIGHT - _LEFT) * (-log10(aep) / scale.decades)
                lines.append(f'<path d="M{x} {_TOP} V{_BOTTOM}" stroke="#edf0f3"/>')
                lines.append(f'<text x="{x}" y="469" text-anchor="middle">{100 * aep:g}%</text>')
    for index in range(6):
        fraction = index / 5
        y = _BOTTOM - (_BOTTOM - _TOP) * fraction
        normalized = (1.0 - fraction) * scale.low + fraction * scale.high
        # Tick labels are real-valued interpolations. Avoid underflow between
        # subnormal inputs and retain readable scientific notation at large scales.
        value = Decimal(normalized) * Decimal(scale.magnitude)
        label = f"{value:.5g}" if value else "0"
        if value and (abs(value) < Decimal("0.001") or abs(value) >= Decimal("1e6")):
            label = f"{value:.4e}"
        lines.append(f'<path d="M{_LEFT} {y} H{_RIGHT}" stroke="#d5dbe2"/>')
        lines.append(f'<text x="100" y="{y + 4}" text-anchor="end">{label}</text>')
    lines.extend(
        (
            f'<path d="M{_LEFT} {_TOP} V{_BOTTOM} H{_RIGHT}" fill="none" stroke="#202c39"/>',
            '<text x="535" y="500" text-anchor="middle">Annual exceedance probability (AEP, log scale)</text>',
            f'<text x="17" y="250" text-anchor="middle" transform="rotate(-90 17 250)">{quantity.capitalize()} ({escape(unit)})</text>',
        )
    )
    return lines


def _support_notice(result: AnalysisResult) -> str:
    support = result.fitted_gev_support
    details = "See analysis report for support and other warnings."
    if support is not None:
        details = f"GEV support: {len(support.outside)} outside; {len(support.at_endpoint)} at endpoint. {details}"
    if any(point.value < 0 for point in result.values):
        details = f"Negative mathematical quantiles are nonphysical. {details}"
    return details


def _additional_fit_label(settings: Mapping[str, object]) -> str:
    if settings["estimator"] in ("gumbel_bayesian", "classified_exposure_gumbel_bayesian"):
        return "Gumbel Bayesian fit, estimated location and log-scale"
    if settings["estimator"] == "gp_free_location_annual_maxima_bayesian":
        return (
            "GP Bayesian annual maxima (not POT), estimated log-location and log-scale, "
            f"fixed EVT xi={settings['fixed_shape']}"
        )
    return (
        f"GP Bayesian annual maxima (not POT), fixed location={settings['fixed_location']}, "
        f"EVT xi={settings['fixed_shape']}"
    )


def _lognormal_fit_label(settings: Mapping[str, object]) -> str:
    fixed = settings["fixed_log_sd"]
    if settings["schema_version"] == FLAT_LOGNORMAL_SCHEMA:
        prior = "flat in location and log SD" if fixed is None else f"flat in location, fixed log SD={fixed}"
        return f"Analytic lognormal Bayesian fit, prior {prior}"
    if settings["schema_version"] == REGIONAL_LOGNORMAL_SCHEMA:
        scale = "estimated log SD" if fixed is None else f"fixed log SD={fixed}"
        return f"Lognormal Bayesian fit, supplied regional prior, {scale}"
    scale = "estimated log SD" if fixed is None else f"fixed log SD = {fixed}"
    if settings["schema_version"] == REGIONAL_EXPOSURE_SCHEMA:
        return f"Classified exposure lognormal Bayesian fit, supplied regional prior, {scale}"
    if settings["schema_version"] == EXPOSURE_SETTINGS_SCHEMA:
        return f"Classified exposure lognormal Bayesian fit, {scale}"
    return f"Lognormal Bayesian fit, {scale}"


def _constrained_label(settings: Mapping[str, object]) -> str:
    gev = settings["estimator"] == "gev_bayesian"
    family, location, scale = ("GEV", "location", "log-scale") if gev else ("LP3", "mean ln(Q/r)", "ln SD[ln(Q/r)]")
    fixed: list[str] = []
    if settings["fixed_location"] is not None:
        fixed.append(f"{location}={settings['fixed_location']}")
    if "fixed_log_scale" in settings:
        fixed.append(f"{scale}={settings['fixed_log_scale']}")
    if not gev:
        fixed.append(f"r={settings['reference_discharge']} {settings['discharge_unit']}")
    return f"{family} Bayesian fit, bounded {'shape' if gev else 'skew'}, fixed " + ", ".join(fixed)


def _bayesian_fit_label(settings: Mapping[str, object]) -> str:
    if settings["schema_version"] in (
        BAYESIAN_PLOT_SCHEMA,
        FLAT_LOGNORMAL_SCHEMA,
        REGIONAL_LOGNORMAL_SCHEMA,
        REGIONAL_EXPOSURE_SCHEMA,
        EXPOSURE_SETTINGS_SCHEMA,
    ):
        return _lognormal_fit_label(settings)
    if settings["schema_version"] == EXPOSURE_FAMILY_SCHEMA:
        gev = settings["estimator"] == "classified_exposure_gev_bayesian"
        family, shape = ("GEV", "EVT xi") if gev else ("Log-Pearson III", "log-flow skew")
        record = "Systematic" if settings.get("systematic_censor_rank_plot_admitted") is True else "Historical"
        return f"{record} {family} Bayesian fit, fixed {shape}={settings['fixed_shape']}, estimated log-scale"
    if settings["schema_version"] == SCALE_ONLY_SCHEMA:
        gev = settings["estimator"] == "gev_bayesian"
        family = "GEV" if gev else "Log-Pearson III"
        location = "location" if gev else "log-flow mean"
        shape = "EVT xi" if gev else "log-flow skew"
        return (
            f"{family} Bayesian fit, fixed {location}={settings['fixed_location']}, "
            f"fixed {shape}={settings['fixed_shape']}, estimated log-scale"
        )
    if settings["schema_version"] in (FIXED_LOCATION_SHAPE_SCHEMA, FIXED_SCALE_SHAPE_SCHEMA):
        return _constrained_label(settings)
    if settings["schema_version"] == BOUNDED_SHAPE_SCHEMA:
        return (
            "GEV Bayesian fit, estimated bounded shape"
            if settings["estimator"] == "gev_bayesian"
            else "Log-Pearson III Bayesian fit, estimated bounded skew"
        )
    if settings["schema_version"] == FIXED_SHAPE_PLOT_SCHEMA:
        gev = settings["estimator"] == "gev_bayesian"
        family = "GEV" if gev else "Log-Pearson III"
        shape = "EVT xi" if gev else "log-flow skew"
        fixed = settings["fixed_log_scale"]
        scale = "estimated log-scale" if fixed is None else f"fixed log-scale={fixed}"
        return f"{family} Bayesian fit, fixed {shape}={settings['fixed_shape']}, {scale}"
    if settings["schema_version"] == GP_SHAPE_SCHEMA:
        location = settings["fixed_location"]
        location_label = (
            "estimated log-location" if location is None else f"fixed location={location} {settings['discharge_unit']}"
        )
        return f"GP annual maxima (not POT), {location_label}, estimated log-scale and bounded EVT xi"
    if settings["schema_version"] in (ADDITIONAL_PLOT_SCHEMA, ADDITIONAL_EXPOSURE_SCHEMA):
        return _additional_fit_label(settings)
    msg = "unsupported Bayesian frequency fit label"
    raise ValueError(msg)


def _fit_label(settings: Mapping[str, object]) -> str:
    if settings["schema_version"] in BAYESIAN_PLOT_SCHEMAS:
        label = _bayesian_fit_label(settings)
        if settings.get("quantity") == "depth":
            return label.replace("log-flow", "log-depth").replace("ln(Q/r)", "ln(depth/r)")
        return label
    if settings["schema_version"] == SELECTED_SCHEMA:
        return f"GEV, selected H={settings['lh_shift']} (provisional)"
    if settings["schema_version"] == "ffa-gev-fixed-h/1":
        return f"GEV, fixed H={settings['lh_shift']}"
    if settings["estimator"] == "gp_lmoments":
        return f"Generalized Pareto, ordinary L-moments, {settings['gp_location_mode']} location"
    families = {"gumbel_lmoments": "Gumbel", "lognormal_lmoments": "Lognormal", "lp3_lmoments": "Log-Pearson III"}
    return f"{families[str(settings['estimator'])]}, ordinary L-moments"


def _svg(
    points: tuple[PlotPoint, ...], scale: PlotScale, unit: str, notice: str, fit_label: str, *, quantity: str
) -> str:
    lines = [
        *svg_header(
            heading="Annual maximum flood frequency", summary=f"{_LIMITS} {notice}", fit_label=fit_label, height=580
        ),
        *_axis_svg(scale, unit, quantity),
    ]
    fitted = [scale.xy(point) for point in points if point.series == "fitted"]
    if len(fitted) > 1:
        coords = " ".join(f"{x},{y}" for x, y in fitted)
        lines.append(f'<polyline points="{coords}" fill="none" stroke="#1767a0" stroke-width="2"/>')
    symbol = "Depth" if quantity == "depth" else "Q"
    for point in points:
        x, y = scale.xy(point)
        # Open fitted markers leave coincident observed points visible.
        style = (
            'r="4" fill="#202c39"'
            if point.series == "observed"
            else 'r="5.5" fill="none" stroke="#1767a0" stroke-width="1.7"'
        )
        identity = (
            f"Observed year {point.year}, rank {point.rank}, source record {point.source_index}"
            if point.series == "observed"
            else "Requested fitted quantile"
        )
        label = f"{identity}, F={point.non_exceedance!r}, AEP={point.aep!r}, {symbol}={point.discharge!r} {unit}"
        lines.append(
            f'<circle data-series="{point.series}" cx="{x}" cy="{y}" {style}><title>{escape(label)}</title></circle>'
        )
    lines.extend(
        (
            '<circle cx="120" cy="522" r="4" fill="#202c39"/>',
            '<text x="132" y="526">Observed Cunnane positions</text>',
            '<circle cx="370" cy="522" r="5.5" fill="none" stroke="#1767a0" stroke-width="1.7"/>',
            '<text x="382" y="526">Requested fitted quantiles (segments are guides)</text>',
            '<text x="110" y="545">No intervals; independent mathematical fit, not native-qualified.</text>',
            f'<text x="110" y="563" font-size="11">{escape(notice)}</text>',
            "</g></svg>",
        )
    )
    return "\n".join(lines) + "\n"


def _coordinate_csv(points: tuple[PlotPoint, ...], scale: PlotScale, unit: str, quantity: str) -> str:
    stream = StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        ("series", "source_index", "year", "descending_rank", "F", "AEP", quantity, "unit", "svg_x", "svg_y")
    )
    for point in points:
        writer.writerow(
            (
                point.series,
                point.source_index,
                point.year,
                point.rank,
                point.non_exceedance,
                point.aep,
                point.discharge,
                unit,
                *scale.xy(point),
            )
        )
    return stream.getvalue()


def _systematic_table(observed: tuple[PlotPoint, ...], unit: str, quantity: str) -> str:
    symbol = "Depth" if quantity == "depth" else "Q"
    rows = "".join(
        f"<tr><td>{point.source_index}</td><td>{point.year}</td><td>{point.rank}</td>"
        f"<td>{point.discharge!r}</td><td>{point.non_exceedance!r}</td><td>{point.aep!r}</td></tr>"
        for point in sorted(observed, key=lambda point: point.source_index or 0)
    )
    return (
        f"<table><thead><tr><th>Source record</th><th>Year</th><th>Rank</th><th>{symbol} ({escape(unit)})</th>"
        f"<th>F</th><th>AEP</th></tr></thead><tbody>{rows}</tbody></table>"
    )


def _html_report(
    svg: str, points: tuple[PlotPoint, ...], report_text: str, unit: str, year_definition: str, quantity: str
) -> str:
    symbol = "Depth" if quantity == "depth" else "Q"
    observed = tuple(point for point in points if point.series == "observed")
    fitted_rows = "".join(
        f"<tr><td>{point.non_exceedance!r}</td><td>{point.aep!r}</td><td>{point.discharge!r}</td></tr>"
        for point in points
        if point.series == "fitted"
    )
    return (
        html_header(heading="Flood frequency analysis", summary=_LIMITS, svg=svg, quantile_table=False)
        + f"<p>Plotting basis: {escape(_SOURCE)}. Cunnane AEP = (rank - 0.4)/(n + 0.2); F = 1 - AEP. "
        f"Equal {quantity}s receive consecutive ranks ordered by ascending year (presentation decision). "
        f"The horizontal axis shows AEP in percent. Tables show F and AEP as fractions. {quantity.capitalize()} is linear and signed.</p>"
        "<h2>Requested deterministic design quantiles</h2>"
        f"<table><thead><tr><th>F</th><th>AEP</th><th>{symbol} ({escape(unit)})</th></tr></thead>"
        f"<tbody>{fitted_rows}</tbody></table>"
        f"<h2>Systematic record and exposure</h2><p>{len(observed)} consecutive supplied years; "
        f"year definition: {escape(year_definition)}. The source classification and units are caller assertions. "
        "No historical, censored, missing, excluded or zero observations are admitted to this report.</p>"
        + _systematic_table(observed, unit, quantity)
        + "<h2>Calculated results, assumptions, diagnostics and warnings</h2>"
        f"<pre>{escape(report_text)}</pre>"
        "<h2>Plot reference and replay</h2><p>Cunnane, C. (1978), Unbiased plotting positions — A review, "
        "Journal of Hydrology 37, 205-222, doi:10.1016/0022-1694(78)90017-3. "
        "ARR: Commonwealth of Australia (Geoscience Australia), 2019. "
        "Replay from this directory using the byte-exact snapshots and the same package and dependency versions.</p>"
        "<p><code>ffa fit --ams source-ams.csv --settings source-settings.json --output replay "
        "--frequency-report</code></p><p>"
        "frequency-coordinates.csv preserves the plotted coordinates. "
        "See also the offline command ffa explain frequency-plots --format markdown.</p></main></html>\n"
    )


# The deterministic point-only renderer and its coordinate CSV remain unchanged.
_QUANTILE_STYLES: dict[ResultMeaning, tuple[str, str, str, float]] = {
    ResultMeaning.DETERMINISTIC_FITTED_QUANTILE: ("Deterministic fitted quantile", "#1767a0", "", 5.5),
    ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS: ("At expected parameters", "#1767a0", "", 5.5),
    ResultMeaning.POSTERIOR_MEAN_QUANTILE: ("Mean of posterior quantiles", "#a34f05", "7 4", 7.5),
    ResultMeaning.POSTERIOR_MEDIAN_QUANTILE: ("Median of posterior quantiles", "#7552a0", "2 3", 9.0),
    ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE: ("Posterior predictive quantile", "#16725f", "9 3 2 3", 11.0),
}
_QUANTILE_TABLE_LABELS = {
    **{meaning: style[0] for meaning, style in _QUANTILE_STYLES.items()},
    POSTERIOR_LIMIT: "Pointwise posterior quantile limit",
    ANALYTIC_LIMIT: "Pointwise analytic posterior quantile limit",
    BOOTSTRAP_LIMIT: "Parametric bootstrap sampling limit",
}
_BAYESIAN_LIMITS = (
    "Posterior quantile probability intervals are pointwise in F and describe parameter-induced uncertainty. "
    "They are not predictive intervals, simultaneous bands or Monte Carlo error bounds. "
    "The numerical precision state belongs to each reported estimate; unaudited outputs remain unassessed."
)


def _model_plot_point(row: QuantilePlotRow) -> PlotPoint:
    return PlotPoint(row.point.meaning.value, row.point.value, row.aep, row.f)


def _quantile_marker(row: QuantilePlotRow, scale: PlotScale, quantity: str) -> str:
    x, y = scale.xy(_model_plot_point(row))
    if row.point.meaning in (POSTERIOR_LIMIT, ANALYTIC_LIMIT, BOOTSTRAP_LIMIT):
        color, radius = "#64748b", 3.0
        interval = {
            POSTERIOR_LIMIT: "Posterior quantile",
            ANALYTIC_LIMIT: "Analytic posterior quantile",
            BOOTSTRAP_LIMIT: "Parametric bootstrap sampling",
        }[row.point.meaning]
        label = f"{interval} interval {row.point.probability_limit_side}, mass={row.point.confidence_level!r}"
    else:
        label, color, _, radius = _QUANTILE_STYLES[row.point.meaning]
    symbol = "Depth" if quantity == "depth" else "Q"
    title = f"{label}, F={row.f!r}, AEP={row.aep!r}, {symbol}={row.point.value!r} {row.point.unit}"
    if row.precision_state:
        title += f"; numerical precision={row.precision_state}"
    return (
        f'<circle data-result-row="{row.index}" data-series="{row.point.meaning.value}" '
        f'cx="{x}" cy="{y}" r="{radius}" fill="none" stroke="{color}" stroke-width="1.7">'
        f"<title>{escape(title)}</title></circle>"
    )


def _quantile_segments(rows: tuple[QuantilePlotRow, ...], scale: PlotScale) -> list[str]:
    """Only join adjacent requested probabilities; never bridge an omitted mean."""
    lines: list[str] = []
    probabilities = sorted({row.f for row in rows})
    for meaning, (_, color, dash, _) in _QUANTILE_STYLES.items():
        by_f = {row.f: row for row in rows if row.point.meaning == meaning}
        for left, right in pairwise(probabilities):
            if left in by_f and right in by_f:
                x1, y1 = scale.xy(_model_plot_point(by_f[left]))
                x2, y2 = scale.xy(_model_plot_point(by_f[right]))
                lines.append(
                    f'<path data-series="{meaning.value}" d="M{x1} {y1} L{x2} {y2}" '
                    f'fill="none" stroke="{color}" stroke-width="1.7" stroke-dasharray="{dash}"/>'
                )
    return lines


def _interval_bars(rows: tuple[QuantilePlotRow, ...], scale: PlotScale) -> list[str]:
    lowers = {row.f: row for row in rows if row.point.probability_limit_side == "lower"}
    uppers = {row.f: row for row in rows if row.point.probability_limit_side == "upper"}
    lines: list[str] = []
    for f, lower in lowers.items():
        x, low_y = scale.xy(_model_plot_point(lower))
        _, high_y = scale.xy(_model_plot_point(uppers[f]))
        kind = "parametric_bootstrap" if lower.point.meaning == BOOTSTRAP_LIMIT else "posterior_quantile"
        lines.append(
            f'<path data-interval="{kind}" d="M{x - 5} {low_y} H{x + 5} '
            f'M{x} {low_y} V{high_y} M{x - 5} {high_y} H{x + 5}" '
            'fill="none" stroke="#64748b" stroke-width="1.5"/>'
        )
    return lines


def _bayesian_legend(
    rows: tuple[QuantilePlotRow, ...], observed_label: str, *, censor_bounds: bool, quantity: str
) -> list[str]:
    limit = next(row.point for row in rows if row.point.meaning in (POSTERIOR_LIMIT, ANALYTIC_LIMIT))
    mass = limit.confidence_level
    lines = [
        '<circle cx="120" cy="522" r="4" fill="#202c39"/>',
        f'<text x="138" y="526">{observed_label}</text>',
        '<path d="M115 536 V552 M110 536 H120 M110 552 H120" stroke="#64748b" fill="none"/>',
        f'<text x="138" y="548">Pointwise posterior quantile interval (mass={mass})</text>',
    ]
    explanation = "Intervals are pointwise; not predictive intervals, simultaneous bands or MC error."
    if limit.meaning == ANALYTIC_LIMIT:
        explanation = f"Analytic limits. {limit.probability_limit_construction}."
    for index, meaning in enumerate(BAYESIAN_SERIES):
        label, color, dash, radius = _QUANTILE_STYLES[meaning]
        y = 522 + 22 * index
        if any(row.point.meaning == meaning for row in rows):
            lines.extend(
                (
                    f'<path d="M505 {y} H555" stroke="{color}" stroke-dasharray="{dash}" fill="none"/>',
                    f'<circle cx="530" cy="{y}" r="{radius}" stroke="{color}" fill="none"/>',
                    f'<text x="570" y="{y + 4}">{label}</text>',
                )
            )
    if any(row.point.value < 0 for row in rows):
        y = 604 if censor_bounds else 579
        lines.append(f'<text x="110" y="{y}">Negative model {quantity}s are nonphysical.</text>')
    requested = {row.f for row in rows}
    mean_probabilities = {row.f for row in rows if row.point.meaning == ResultMeaning.POSTERIOR_MEAN_QUANTILE}
    if mean_probabilities == requested:
        note = "Posterior mean quantiles are defined at every requested probability."
    elif mean_probabilities:
        note = "Undefined posterior means are omitted; no substitute is plotted."
    else:
        note = "Posterior mean quantiles are undefined at the requested probabilities; no substitute is plotted."
    precision = (
        "All plotted numerical precision states are unassessed; see full report."
        if all(row.precision_state == "not_assessed" for row in rows)
        else "Numerical precision states are specific to each result; see full report."
    )
    lines.extend(
        (
            '<text x="110" y="620">Only requested quantiles; segments are visual guides. Not native-qualified.</text>',
            f'<text x="110" y="642">{escape(explanation)}</text>',
            f'<text x="110" y="664" font-size="12">{escape(note)}</text>',
            f'<text x="110" y="686" font-size="12">{escape(precision)}</text>',
        )
    )
    return lines


@dataclass(frozen=True, slots=True)
class QuantilePlotDescription:
    heading: str
    summary: str
    explanation: str
    legend: tuple[str, ...]


def _deterministic_description(
    result: AnalysisResult, settings: Mapping[str, object], rows: tuple[QuantilePlotRow, ...]
) -> QuantilePlotDescription:
    selected = settings.get("schema_version") == SELECTED_SCHEMA
    fit_label = (
        f"Selected H={settings['lh_shift']} (provisional calibration)" if selected else "Deterministic point fit"
    )
    mass = next((row.point.confidence_level for row in rows if row.point.meaning == BOOTSTRAP_LIMIT), None)
    legend = [
        '<circle cx="120" cy="522" r="4" fill="#202c39"/>',
        '<text x="138" y="526">Observed Cunnane positions</text>',
        '<circle cx="505" cy="522" r="5.5" fill="none" stroke="#1767a0" stroke-width="1.7"/>',
        '<text x="520" y="526">Requested fitted quantile</text>',
        f'<text x="110" y="620">{escape(fit_label)}. Not native-qualified; segments are visual guides.</text>',
    ]
    summary = "No uncertainty intervals were requested. Only the selected point fit is displayed."
    if mass is not None:
        summary = (
            "Pointwise parametric-bootstrap percentile sampling intervals, conditional on successful refits. "
            "They are not posterior or predictive intervals, simultaneous bands or endpoint Monte Carlo brackets."
        )
        legend.extend(
            (
                '<path d="M115 536 V552 M110 536 H120 M110 552 H120" stroke="#64748b" fill="none"/>',
                f'<text x="138" y="548">Pointwise bootstrap sampling interval (mass={mass})</text>',
                '<text x="110" y="642">Conditional on successful refits. Not posterior uncertainty or MC error.</text>',
                '<text x="110" y="664">Endpoint Monte Carlo diagnostics and refit attempt ledger: see report.</text>',
            )
        )
    if mass is None:
        legend.append('<text x="110" y="642">No uncertainty intervals were requested.</text>')
    legend.append(f'<text x="110" y="686" font-size="12">{escape(_support_notice(result))}</text>')
    explanation = (
        f"{fit_label}. {summary} The numerical report preserves all candidate diagnostics and, "
        "when requested, the complete bootstrap attempt ledger and endpoint Monte Carlo brackets. "
        "Blank per-result precision state means no Bayesian per-row audit field is supplied."
    )
    return QuantilePlotDescription("Annual maximum flood frequency", summary, explanation, tuple(legend))


def _bayesian_description(
    rows: tuple[QuantilePlotRow, ...], observed_label: str, *, censor_bounds: bool = False, quantity: str = "discharge"
) -> QuantilePlotDescription:
    analytic = any(row.point.meaning == ANALYTIC_LIMIT for row in rows)
    summary = (
        "The analytic equal-tail intervals describe parameter uncertainty in each design quantile separately. "
        "They provide neither simultaneous coverage nor prediction intervals for future floods. "
        "Numerical precision remains unassessed."
        if analytic
        else _BAYESIAN_LIMITS
    )
    estimands = "central" if analytic else "four central"
    variable = "depth" if quantity == "depth" else "flow"
    return QuantilePlotDescription(
        "Bayesian annual maximum flood frequency",
        summary,
        (
            f"The {estimands} estimands are different quantities. The posterior predictive quantile inverts "
            f"the averaged CDF; it is not the mean or median of component quantiles. Probability-at-{variable} and "
            "return-period rows remain in the numerical report, not the quantile plot. "
            "Missing or undefined outputs are not reconstructed."
        ),
        tuple(_bayesian_legend(rows, observed_label, censor_bounds=censor_bounds, quantity=quantity)),
    )


def _quantile_svg(
    observed: tuple[PlotPoint, ...],
    rows: tuple[QuantilePlotRow, ...],
    scale: PlotScale,
    unit: str,
    description: QuantilePlotDescription,
    fit_label: str,
    *,
    quantity: str,
    stratified: bool = False,
    rank_shapes: tuple[str, ...] = (),
) -> str:
    lines = [
        *svg_header(heading=description.heading, summary=description.summary, fit_label=fit_label, height=705),
        *_axis_svg(scale, unit, quantity),
        *rank_shapes,
        *_interval_bars(rows, scale),
        *_quantile_segments(rows, scale),
    ]
    symbol = "Depth" if quantity == "depth" else "Q"
    for point in observed:
        x, y = scale.xy(point)
        rank_label = "stratum rank" if stratified else "rank"
        title = (
            f"Observed year {point.year}, {rank_label} {point.rank}, "
            f"F={point.non_exceedance!r}, {symbol}={point.discharge!r} {unit}"
        )
        lines.append(
            f'<circle data-series="observed" cx="{x}" cy="{y}" r="4" fill="#202c39">'
            f"<title>{escape(title)}</title></circle>"
        )
    lines.extend(_quantile_marker(row, scale, quantity) for row in rows)
    lines.extend(description.legend)
    lines.append("</g></svg>")
    return "\n".join(lines) + "\n"


def _quantile_csv(
    observed: tuple[PlotPoint, ...],
    rows: tuple[QuantilePlotRow, ...],
    scale: PlotScale,
    unit: str,
    *,
    quantity: str,
    stratified: bool = False,
) -> str:
    stream = StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        (
            "series",
            "source_index",
            "year",
            "stratum_rank" if stratified else "descending_rank",
            "F",
            "AEP",
            quantity,
            "unit",
            "svg_x",
            "svg_y",
            "result_row",
            "meaning",
            "reported_probability_level",
            "probability_limit_side",
            "probability_limit_construction",
            "precision_state",
        )
    )
    for point in observed:
        writer.writerow(
            (
                point.series,
                point.source_index,
                point.year,
                point.rank,
                point.non_exceedance,
                point.aep,
                point.discharge,
                unit,
                *scale.xy(point),
                "",
                "",
                "",
                "",
                "",
                "",
            )
        )
    for row in rows:
        point = row.point
        writer.writerow(
            (
                point.meaning.value,
                "",
                "",
                "",
                row.f,
                row.aep,
                point.value,
                unit,
                *scale.xy(_model_plot_point(row)),
                row.index,
                point.meaning.value,
                point.confidence_level,
                point.probability_limit_side,
                point.probability_limit_construction,
                row.precision_state,
            )
        )
    return stream.getvalue()


def _quantile_html(
    svg: str,
    observed: tuple[PlotPoint, ...],
    rows: tuple[QuantilePlotRow, ...],
    unit: str,
    year_definition: str,
    report_text: str,
    description: QuantilePlotDescription,
    *,
    quantity: str,
    exposure: ExposureSource | None = None,
) -> str:
    symbol = "Depth" if quantity == "depth" else "Q"

    def cell(value: object) -> str:
        return f"<td>{escape('' if value is None else str(value))}</td>"

    if exposure is None:
        exposure_section = (
            f"<h2>Systematic record and exposure</h2><p>{len(observed)} consecutive exact positive supplied annual maxima; "
            f"year definition: {escape(year_definition)}. {escape(_SOURCE)}. "
            "Cunnane AEP=(rank-0.4)/(n+0.2); rank at original decimal precision, ascending year for ties. "
            "Units and classification are caller assertions. No censored or historical exposure is inferred.</p>"
            '<div class="quantile-table">' + _systematic_table(observed, unit, quantity) + "</div>"
        )
        replay_source = "source-ams.csv"
    else:
        exposure_section = (
            _censor_rank_html(exposure, unit, year_definition)
            if exposure.censor_rank_bounds
            else _exposure_html(exposure, unit, year_definition)
        )
        replay_source = "source-exposure.json"
    replay_inputs = (
        "settings and source snapshots"
        if any(row.point.meaning == ANALYTIC_LIMIT for row in rows)
        else "settings, seed and source snapshots"
    )
    model_rows = "".join(
        "<tr>"
        + "".join(
            cell(v)
            for v in (
                row.index,
                _QUANTILE_TABLE_LABELS[row.point.meaning],
                row.f,
                row.aep,
                row.point.value,
                row.point.confidence_level,
                row.point.probability_limit_side,
                row.point.probability_limit_construction,
                row.precision_state,
            )
        )
        + "</tr>"
        for row in rows
    )
    return (
        html_header(heading=description.heading, summary=description.summary, svg=svg, quantile_table=True)
        + f"<p>{escape(description.explanation)}</p>"
        "<h2>Requested quantiles and pointwise limits</h2><p>Result row is the one-based data row of results.csv "
        "(excluding its header), or the corresponding results.json entry. F and AEP are fractions.</p>"
        '<div class="quantile-table"><table><thead><tr><th>Result row</th><th>Meaning</th><th>F</th><th>AEP</th>'
        f"<th>{symbol} ({escape(unit)})</th><th>Interval mass</th><th>Side</th><th>Construction</th>"
        f"<th>Numerical precision</th></tr></thead><tbody>{model_rows}</tbody></table></div>"
        f"{exposure_section}"
        "<h2>Calculated results, diagnostics and warnings</h2>"
        f"<pre>{escape(report_text)}</pre><h2>Replay and references</h2>"
        f"<p>Use the same package and dependency versions, {replay_inputs}. "
        "Cunnane (1978), DOI 10.1016/0022-1694(78)90017-3; ARR 2019, Commonwealth of Australia (Geoscience Australia). "
        "See ffa explain quantile-estimands and ffa explain frequency-plots.</p>"
        f"<p><code>ffa fit --ams {replay_source} --settings source-settings.json --output replay --frequency-report</code></p>"
        "</main></html>\n"
    )


def _admitted_positions(source: ExposureSource) -> tuple[ThresholdPosition, ...]:
    if source.positions is None:
        msg = "frequency report requires an explicitly admitted threshold exposure declaration"
        raise ValueError(msg)
    return source.positions


def _source_indices(source: ExposureSource) -> dict[str, int]:
    return {row.identity: index for index, row in enumerate(source.observations, start=1)}


def _exposure_points(source: ExposureSource) -> tuple[PlotPoint, ...]:
    indices = _source_indices(source)
    points: list[PlotPoint] = []
    for position in _admitted_positions(source):
        if position.aep_max is not None:
            continue
        observation = position.observation
        if observation.value is None:
            msg = "threshold position must retain a measured source discharge"
            raise ValueError(msg)
        points.append(
            PlotPoint(
                "observed",
                float(observation.value),
                float(position.aep),
                float(1 - position.aep),
                observation.year,
                position.stratum_rank,
                indices[observation.source],
            )
        )
    return tuple(points)


def _magnitude_columns(effective_unit: str | None, quantity: str) -> tuple[str, ...]:
    return (f"effective_decimal_{quantity}", "unit") if effective_unit else ("original_decimal_discharge",)


def _exposure_positions_csv(source: ExposureSource) -> str:
    quantity = "depth" if source.depth_input else "discharge"
    effective_unit = (
        source.evidence.series.discharge_unit if source.source_discharge_unit or source.depth_input else None
    )
    stream = StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        (
            "source_index",
            "source_id",
            "year",
            *_magnitude_columns(effective_unit, quantity),
            "stratum",
            "stratum_rank",
            "AEP_numerator",
            "AEP_denominator",
        )
    )
    indices = _source_indices(source)
    for position in _admitted_positions(source):
        if position.aep_max is not None:
            continue
        observation = position.observation
        writer.writerow(
            (
                indices[observation.source],
                observation.source,
                observation.year,
                str(observation.value),
                *((effective_unit,) if effective_unit else ()),
                position.stratum,
                position.stratum_rank,
                position.aep.numerator,
                position.aep.denominator,
            )
        )
    return stream.getvalue()


def _historical_bounds(source: ExposureSource) -> tuple[tuple[ThresholdPosition, PlotPoint, PlotPoint], ...]:
    bounds: list[tuple[ThresholdPosition, PlotPoint, PlotPoint]] = []
    for position in _admitted_positions(source):
        if position.aep_max is None:
            continue
        q = position.observation.value
        if q is None:
            msg = "rank bounds require measured peaks"
            raise ValueError(msg)
        bounds.append((position, _rank_point(q, float(position.aep)), _rank_point(q, float(position.aep_max))))
    return tuple(bounds)


def _historical_ranges(
    bounds: tuple[tuple[ThresholdPosition, PlotPoint, PlotPoint], ...],
    scale: PlotScale,
    *,
    effective_unit: str | None,
    quantity: str,
    multiple_thresholds: bool,
) -> tuple[tuple[str, ...], str]:
    stream = StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        (
            "source_id",
            "year",
            *_magnitude_columns(effective_unit, quantity),
            *(("stratum",) if multiple_thresholds else ()),
            "rank_min",
            "rank_max",
            "AEP_min",
            "AEP_max",
            "svg_x_at_AEP_min",
            "svg_x_at_AEP_max",
            "svg_y",
        )
    )
    shapes: list[str] = []
    symbol = "Depth" if quantity == "depth" else "Q"
    for position, start, end in bounds:
        row = position.observation
        x1, y = scale.xy(start)
        x2, _ = scale.xy(end)
        writer.writerow(
            (
                row.source,
                row.year,
                row.value,
                *((effective_unit,) if effective_unit else ()),
                *((position.stratum,) if multiple_thresholds else ()),
                position.stratum_rank,
                position.rank_max,
                position.aep,
                position.aep_max,
                x1,
                x2,
                y,
            )
        )
        shapes.append(
            f'<path data-series="historical-rank-bound" d="M{x1} {y} H{x2} M{x1} {y - 4} v8 M{x2} {y - 4} v8" '
            f'stroke="#202c39" stroke-width="2" fill="none"><title>Year {row.year}, {symbol}={row.value}, '
            f"ranks {position.stratum_rank} to {position.rank_max}, AEP {position.aep} to {position.aep_max}</title></path>"
        )
    return tuple(shapes), stream.getvalue()


def _risk_table(source: ExposureSource) -> str:
    def years(items: frozenset[int]) -> str:
        return ", ".join(map(str, sorted(items))) or "none"

    has_counts = any(risk.count_only_exceedances for risk in source.risk_sets)
    event_columns = (
        "<th>Measured new exceedance years</th><th>New count-only exceedances</th>"
        if has_counts
        else "<th>New exceedance years</th>"
    )
    rows = "".join(
        f"<tr><td>{risk.threshold}</td><td>{years(risk.eligible)}</td><td>{years(risk.higher)}</td>"
        f"<td>{len(risk.eligible - risk.higher)}</td><td>{years(risk.exceedances)}</td>"
        + (f"<td>{risk.count_only_exceedances}</td>" if has_counts else "")
        + f"<td>{risk.cumulative_aep}</td></tr>"
        for risk in source.risk_sets
    )
    return (
        '<h3>Historical threshold risk sets</h3><table><thead><tr><th style="white-space:nowrap">Threshold</th>'
        "<th>Eligible years</th>"
        "<th>Higher floods in eligible years</th><th>Conditional denominator</th>"
        f"{event_columns}<th>Threshold AEP</th></tr></thead><tbody>{rows}</tbody></table>"
    )


def _exposure_html(source: ExposureSource, unit: str, year_definition: str) -> str:
    quantity = "depth" if source.depth_input else "discharge"
    symbol = "Depth" if source.depth_input else "Q"
    positions = _admitted_positions(source)
    indices = _source_indices(source)
    rows = "".join(
        "<tr>"
        + "".join(
            f"<td>{escape(str(value))}</td>"
            for value in (
                indices[p.observation.source],
                p.observation.source,
                p.observation.year,
                p.observation.value,
                p.stratum,
                p.stratum_rank if p.rank_max is None else f"{p.stratum_rank} to {p.rank_max}",
                p.aep if p.aep_max is None else f"{p.aep} to {p.aep_max}",
            )
        )
        + "</tr>"
        for p in positions
    )
    count = sum(group.above for group in source.memberships)
    count_note = ""
    if count:
        if source.risk_sets:
            top = source.risk_sets[0]
            threshold = top.threshold
            measured = len(top.exceedances)
            context = "Highest threshold"
            count_effect = "All count-only floods belong to the highest band and are outside the lower risk sets. "
        else:
            threshold = source.memberships[0].threshold
            measured = sum(p.above_threshold for p in positions)
            context = "Threshold"
            count_effect = ""
        count_note = (
            f"{context} {threshold} {escape(unit)}. Above it, {measured} measured and {count} count-only "
            f"peaks give an exceedance fraction of {measured + count}/{source.declared_year_count}. "
            f"{count_effect}Horizontal bars span the discrete plotting positions allowed by the count-only floods. "
            f"These ranges describe rank uncertainty. No date or {quantity} is assigned to a count. "
            "See historical-rank-bounds.csv for ranges and exposure-positions.csv for determined positions. "
        )
    variant = "multiple-threshold" if source.risk_sets else "single-threshold"
    citation = (
        "Bulletin 17C, Appendix 5, equations 5-2 to 5-5"
        if source.risk_sets
        else "Stedinger, Vogel and Foufoula-Georgiou (1993), section 18.6.3, equations 18.6.11-12"
    )
    display = "measured peaks shown as points or ranges" if count else "measured peak markers"
    return (
        f"<h2>Classified {variant} exposure</h2><p>{source.declared_year_count} declared years; "
        f"{len(positions)} {display}. {count_note}Year definition: {escape(year_definition)}. "
        "Unmeasured non-exceedance years contribute exposure but no fabricated markers. "
        f"{citation}; "
        "within-stratum Cunnane positions. Source classification is caller-declared. "
        "Ranks use original decimal precision; exact-rational AEP fractions are recorded below "
        "and in the associated CSV files. The original period and group membership is in source-exposure.json.</p>"
        f"<table><thead><tr><th>Source index</th><th>Source ID</th><th>Year</th><th>{symbol} ({escape(unit)})</th>"
        f"<th>Stratum</th><th>Stratum rank</th><th>Exact AEP</th></tr></thead><tbody>{rows}</tbody></table>"
        + (_risk_table(source) if source.risk_sets else "")
    )


def _rank_point(discharge: Decimal, aep: float) -> PlotPoint:
    return PlotPoint("rank_bound", float(discharge), aep, 1 - aep)


def _rank_anchors(bounds: CensorRankBounds) -> tuple[PlotPoint, ...]:
    anchor = bounds.discharge_lower if bounds.discharge_lower is not None else bounds.discharge_upper
    if anchor is None:
        msg = "a rank envelope requires a finite discharge endpoint"
        raise ValueError(msg)
    points = (
        _rank_point(anchor, float(bounds.aep_min)),
        _rank_point(anchor, float(bounds.aep_max)),
    )
    if bounds.discharge_lower is not None and bounds.discharge_upper is not None:
        return (*points, _rank_point(bounds.discharge_upper, float(bounds.aep_min)))
    return points


@dataclass(frozen=True, slots=True)
class RankGeometry:
    x_at_aep_min: float
    x_at_aep_max: float
    y_lower: float | None
    y_upper: float | None

    @classmethod
    def from_bounds(cls, bounds: CensorRankBounds, scale: PlotScale) -> Self:
        anchors = _rank_anchors(bounds)
        x_min, y = scale.xy(anchors[0])
        x_max, _ = scale.xy(anchors[1])
        if bounds.discharge_lower is None:
            return cls(x_min, x_max, None, y)
        y_upper = scale.xy(anchors[2])[1] if len(anchors) == 3 else None
        return cls(x_min, x_max, y, y_upper)

    def svg(self, bounds: CensorRankBounds) -> str:
        x0, x1, y0, y1 = self.x_at_aep_min, self.x_at_aep_max, self.y_lower, self.y_upper
        lower = "unspecified" if y0 is None else str(bounds.discharge_lower)
        if bounds.observation.kind == ObservationKind.LEFT_CENSORED and bounds.discharge_lower is not None:
            lower = f"{bounds.discharge_lower} (display limit)"
        title = (
            f"Year {bounds.observation.year}, {bounds.observation.kind.value}: "
            f"rank {bounds.rank_min} to {bounds.rank_max}; Q lower {lower}, "
            f"upper {bounds.discharge_upper if bounds.discharge_upper is not None else 'unbounded'}"
        )
        if y0 is not None and y1 is not None:
            path = f"M{x0} {y0} H{x1} V{y1} H{x0} Z"
        else:
            start = y0 if y0 is not None else y1
            if start is None:
                msg = "an open censor envelope requires one finite endpoint"
                raise ValueError(msg)
            direction = 1 if y0 is None else -1
            tip = start + 18 * direction
            wing = tip - 5 * direction
            path = f"M{x0} {start} H{x1}"
            for x in dict.fromkeys((x0, x1)):
                path += f" M{x} {start} V{tip} M{x - 4} {wing} L{x} {tip} L{x + 4} {wing}"
        return (
            f'<path data-series="censor-rank-bound" data-year="{bounds.observation.year}" d="{path}" '
            'fill="none" stroke="#9a3412" stroke-width="1.8" stroke-dasharray="5 3">'
            f"<title>{escape(title)}</title></path>"
        )


def _definite_rank(bounds: CensorRankBounds) -> bool:
    return bounds.observation.kind == ObservationKind.EXACT and bounds.rank_min == bounds.rank_max


def _definite_rank_points(source: ExposureSource) -> tuple[PlotPoint, ...]:
    indices = _source_indices(source)
    return tuple(
        PlotPoint(
            "observed",
            float(bounds.discharge_lower),
            float(bounds.aep_min),
            float(1 - bounds.aep_min),
            bounds.observation.year,
            bounds.rank_min,
            indices[bounds.observation.source],
        )
        for bounds in source.censor_rank_bounds
        if _definite_rank(bounds) and bounds.discharge_lower is not None
    )


_RANK_COLUMNS = (
    "source_index",
    "source_id",
    "year",
    "kind",
    "observed_discharge",
    "censor_lower",
    "censor_upper",
    "rank_min",
    "rank_max",
    "AEP_min",
    "AEP_max",
    "F_min",
    "F_max",
)


def _rank_record(bounds: CensorRankBounds, index: int) -> tuple[object, ...]:
    row = bounds.observation
    return (
        index,
        row.source,
        row.year,
        row.kind.value,
        row.value,
        row.lower,
        row.upper,
        bounds.rank_min,
        bounds.rank_max,
        bounds.aep_min,
        bounds.aep_max,
        1 - bounds.aep_max,
        1 - bounds.aep_min,
    )


def _rank_records(source: ExposureSource) -> Iterator[tuple[tuple[object, ...], CensorRankBounds | None]]:
    by_id = {bounds.observation.source: bounds for bounds in source.censor_rank_bounds}
    for index, row in enumerate(source.observations, start=1):
        if row.kind.value in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
            yield (index, row.identity, row.year, row.kind.value, row.value, row.lower, row.upper, *(None,) * 6), None
        else:
            bounds = by_id[row.identity]
            yield _rank_record(bounds, index), bounds


def _censor_rank_csv(source: ExposureSource, scale: PlotScale, unit: str) -> str:
    stream = StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    rank_columns = (
        tuple(name.replace("discharge", "depth") for name in _RANK_COLUMNS) if source.depth_input else _RANK_COLUMNS
    )
    writer.writerow((*rank_columns, "unit", "svg_x_at_AEP_min", "svg_x_at_AEP_max", "svg_y_lower", "svg_y_upper"))
    for record, bounds in _rank_records(source):
        if bounds is None:
            writer.writerow((*record, unit, None, None, None, None))
            continue
        geometry = RankGeometry.from_bounds(bounds, scale)
        writer.writerow(
            (*record, unit, geometry.x_at_aep_min, geometry.x_at_aep_max, geometry.y_lower, geometry.y_upper)
        )
    return stream.getvalue()


def _censor_rank_html(source: ExposureSource, unit: str, year_definition: str) -> str:
    quantity = "depth" if source.depth_input else "discharge"
    header = "".join(f"<th>{label.replace('discharge', quantity)}</th>" for label in _RANK_COLUMNS)
    rows = "".join(
        "<tr>" + "".join(f"<td>{escape('' if v is None else str(v))}</td>" for v in record) + "</tr>"
        for record, _ in _rank_records(source)
    )
    left_note = ""
    if any(b.discharge_lower is None for b in source.censor_rank_bounds):
        left_note = (
            "A left-censored maximum has an upper bound only. Down arrows indicate no supplied "
            "lower bound. No zero cutoff is imposed. "
        )
    elif left := next(
        (b for b in source.censor_rank_bounds if b.observation.kind == ObservationKind.LEFT_CENSORED), None
    ):
        lower = "zero" if left.discharge_lower == 0 else f"the fixed GP location {left.discharge_lower} {escape(unit)}"
        left_note = (
            f"A left-censored maximum lies above {lower} and at or below its upper bound. The dashed envelope touches "
            f"{lower} only as a display limit. No zero {'depth' if source.depth_input else 'flow'} is inferred. "
        )
    return (
        f"<h2>Systematic censor rank bounds</h2><p>{source.declared_year_count} fully accounted consecutive years; "
        f"year definition: {escape(year_definition)}; {quantity} unit: {escape(unit)}. "
        f"Ranks use n = {source.informative_year_count} informative years only. "
        "Missing and excluded years have blank ranks and coordinates. Any retained excluded values are for audit "
        "only. Rankings describe the retained sample. Selective omissions can bias interpretation for the full period. "
        f"{left_note}"
        f"The {'effective' if source.source_discharge_unit or source.depth_input else 'original'} decimal exact {quantity}s and censor bounds are distinct. Blank upper censor bound "
        "for a right-censored record means unbounded, not a finite estimate. Ascending year breaks ties. "
        f"Rank endpoints use closed {quantity} envelopes conservatively; the AEP endpoints are Cunnane positions, "
        "not estimated flood probabilities. Dashed rectangles are outer envelopes, not jointly feasible regions "
        "or posterior confidence intervals. Up arrows mean no upper bound. "
        "Exact observations with uncertain rank have horizontal segments, not artificial point ranks. "
        "No censor bound is a historical surveillance threshold. Exact fractions, source identity and geometry "
        "are in censor-rank-bounds.csv; only determined exact positions and model rows are in "
        "frequency-coordinates.csv. The source classification and units remain caller assertions.</p>"
        f"<table><thead><tr>{header}</tr></thead><tbody>{rows}</tbody></table>"
    )


def _render_censor_frequency(
    source: ExposureSource,
    rows: tuple[QuantilePlotRow, ...],
    *,
    unit: str,
    year_definition: str,
    report_text: str,
    fit_label: str,
) -> dict[str, str]:
    quantity = "depth" if source.depth_input else "discharge"
    observed = _definite_rank_points(source)
    anchors = tuple(point for bounds in source.censor_rank_bounds for point in _rank_anchors(bounds))
    scale = PlotScale.from_points((*anchors, *(_model_plot_point(row) for row in rows)))
    # Reserve room for the arrowheads outside the range of finite data.
    down = any(bounds.discharge_lower is None for bounds in source.censor_rank_bounds)
    pad = 0.1 * (scale.high - scale.low)
    scale = PlotScale(scale.decades, scale.magnitude, scale.low - pad if down else scale.low, scale.high + pad)
    arrows = "Arrows: no bound in that direction" if down else f"Up arrows: no upper {quantity} bound"
    description = _bayesian_description(
        rows, "Exact observations with determined ranks", censor_bounds=True, quantity=quantity
    )
    description = QuantilePlotDescription(
        description.heading,
        description.summary,
        description.explanation,
        (
            *description.legend,
            f'<text x="110" y="568">Dashed: outer rank / {quantity} envelopes</text>',
            f'<text x="110" y="586">{arrows}</text>',
            (
                f'<text x="960" y="686" font-size="12" text-anchor="end">Ranks conditional on '
                f"{source.informative_year_count} of "
                f"{source.declared_year_count} years</text>"
            ),
        ),
    )
    shapes = tuple(
        RankGeometry.from_bounds(bounds, scale).svg(bounds)
        for bounds in source.censor_rank_bounds
        if not _definite_rank(bounds)
    )
    svg = _quantile_svg(observed, rows, scale, unit, description, fit_label, quantity=quantity, rank_shapes=shapes)
    return {
        "frequency.svg": svg,
        "frequency-coordinates.csv": _quantile_csv(observed, rows, scale, unit, quantity=quantity),
        "censor-rank-bounds.csv": _censor_rank_csv(source, scale, unit),
        "report.html": _quantile_html(
            svg, observed, rows, unit, year_definition, report_text, description, quantity=quantity, exposure=source
        ),
    }


def _validate_family_plot_source(source: ExposureSource, settings: Mapping[str, object]) -> None:
    source.require_family_plot()
    # Gumbel/GP retain their numerical schema. The byte-pinned source itself
    # declares the position method, without a second flag in the fit report.
    mismatch = settings.get("schema_version") == EXPOSURE_FAMILY_SCHEMA and (
        settings.get("single_threshold_plot_admitted") is not (source.has_historical_positions and not source.risk_sets)
        or settings.get("multiple_threshold_plot_admitted", False) is not bool(source.risk_sets)
        or settings.get("systematic_censor_rank_plot_admitted", False) is not bool(source.censor_rank_bounds)
    )
    if (
        mismatch
        or settings.get("source") != source.evidence.source
        or settings.get("declared_year_count") != source.declared_year_count
        or settings.get("informative_year_count") != source.informative_year_count
    ):
        msg = "historical or systematic plot declaration and exposure counts must match the source"
        raise ValueError(msg)


def _plot_exposure(
    result: AnalysisResult, settings: Mapping[str, object], raw_ams: bytes, unit: str, year_definition: str
) -> ExposureSource | None:
    exposure = None
    if settings.get("schema_version") in (
        REGIONAL_EXPOSURE_SCHEMA,
        EXPOSURE_SETTINGS_SCHEMA,
        EXPOSURE_FAMILY_SCHEMA,
        ADDITIONAL_EXPOSURE_SCHEMA,
    ):
        digest = result.provenance.input_sha256
        if digest is None:
            msg = "classified exposure plotting requires source-byte provenance"
            raise ValueError(msg)
        unbounded = settings.get("estimator") in (
            "classified_exposure_gev_bayesian",
            "classified_exposure_gumbel_bayesian",
        )
        exposure = parse_exposure_source(raw_ams, digest, unbounded_left=unbounded)
        if settings.get("schema_version") not in (EXPOSURE_SETTINGS_SCHEMA, REGIONAL_EXPOSURE_SCHEMA):
            _validate_family_plot_source(exposure, settings)
        if settings.get("schema_version") == ADDITIONAL_EXPOSURE_SCHEMA:
            exposure = exposure.for_additional_plot(cast(float | None, settings["fixed_location"]))
        if (
            exposure.depth_input != depth_from_metadata(settings)
            or exposure.source_discharge_unit != settings.get("source_discharge_unit")
            or exposure.evidence.series.discharge_unit != unit
            or exposure.evidence.series.year_definition != year_definition
        ):
            msg = "classified exposure plotting units and year definition must match source"
            raise ValueError(msg)
    return exposure


def _render_extended_frequency(
    result: AnalysisResult,
    *,
    settings: Mapping[str, object],
    raw_ams: bytes,
    report_text: str,
    unit: str,
    year_definition: str,
    numerical_rows: Sequence[Mapping[str, object]],
) -> dict[str, str]:
    quantity = "depth" if settings.get("quantity") == "depth" else "discharge"
    exposure = _plot_exposure(result, settings, raw_ams, unit, year_definition)
    bounds = _historical_bounds(exposure) if exposure is not None and exposure.positions is not None else ()
    if settings.get("schema_version") in BAYESIAN_PLOT_SCHEMAS:
        rows = bayesian_quantile_rows(result, settings=settings, unit=unit, numerical_rows=numerical_rows)
        observed_label = "Observed Cunnane positions"
        if exposure is not None:
            observed_label = (
                "Observed multiple-threshold positions" if exposure.risk_sets else "Observed single-threshold positions"
            )
        if bounds:
            observed_label = "Exact ranks and horizontal rank ranges"
        description = _bayesian_description(rows, observed_label, quantity=quantity)
    else:
        rows = deterministic_quantile_rows(result, settings=settings, unit=unit, numerical_rows=numerical_rows)
        description = _deterministic_description(result, settings, rows)
    if exposure is not None and exposure.censor_rank_bounds:
        return _render_censor_frequency(
            exposure,
            rows,
            unit=unit,
            year_definition=year_definition,
            report_text=report_text,
            fit_label=_fit_label(settings),
        )
    observed = _observed_points(raw_ams, settings) if exposure is None else _exposure_points(exposure)
    anchors = tuple(point for _, start, end in bounds for point in (start, end))
    scale = PlotScale.from_points((*observed, *anchors, *(_model_plot_point(row) for row in rows)))
    shapes, ranges = (
        _historical_ranges(
            bounds,
            scale,
            quantity=quantity,
            effective_unit=unit if exposure and (exposure.source_discharge_unit or exposure.depth_input) else None,
            multiple_thresholds=bool(exposure and exposure.risk_sets),
        )
        if bounds
        else ((), "")
    )
    svg = _quantile_svg(
        observed,
        rows,
        scale,
        unit,
        description,
        _fit_label(settings),
        quantity=quantity,
        stratified=exposure is not None,
        rank_shapes=shapes,
    )
    files = {
        "frequency.svg": svg,
        "frequency-coordinates.csv": _quantile_csv(
            observed, rows, scale, unit, quantity=quantity, stratified=exposure is not None
        ),
        "report.html": _quantile_html(
            svg, observed, rows, unit, year_definition, report_text, description, quantity=quantity, exposure=exposure
        ),
    }
    if bounds:
        files["historical-rank-bounds.csv"] = ranges
    if exposure is not None:
        files["exposure-positions.csv"] = _exposure_positions_csv(exposure)
    return files


def render_frequency_files(
    result: AnalysisResult,
    *,
    settings: Mapping[str, object],
    raw_ams: bytes,
    report_text: str,
    numerical_rows: Sequence[Mapping[str, object]] = (),
) -> dict[str, str]:
    """Produce additive static files; no fitting, interval construction or source defaults."""
    unit, year_definition = settings.get("discharge_unit"), settings.get("year_definition")
    if not isinstance(unit, str) or not isinstance(year_definition, str):
        msg = "frequency report requires explicit discharge units and year definition"
        raise TypeError(msg)
    validate_svg_discharge_unit(unit)
    if (
        settings.get("schema_version") in (*BAYESIAN_PLOT_SCHEMAS, SELECTED_SCHEMA)
        or settings.get("bootstrap_status") == "completed"
    ):
        return _render_extended_frequency(
            result,
            settings=settings,
            raw_ams=raw_ams,
            report_text=report_text,
            unit=unit,
            year_definition=year_definition,
            numerical_rows=numerical_rows,
        )
    if (
        settings.get("schema_version") not in DETERMINISTIC_SCHEMAS
        or settings.get("source_classification") != EXACT_ASSERTION
    ):
        msg = "frequency report requires an admitted deterministic systematic-AMS settings schema"
        raise ValueError(msg)
    if "bootstrap_status" in settings:
        msg = "frequency report requires a point fit without a bootstrap request"
        raise ValueError(msg)
    observed = _observed_points(raw_ams, settings)
    fitted = _fitted_points(result, unit)
    if tuple(point.non_exceedance for point in fitted) != deterministic_probabilities(settings):
        msg = "frequency report requires one deterministic point fit per requested probability"
        raise ValueError(msg)
    points = (*observed, *fitted)
    scale = PlotScale.from_points(points)
    quantity = "depth" if settings.get("quantity") == "depth" else "discharge"
    svg = _svg(points, scale, unit, _support_notice(result), _fit_label(settings), quantity=quantity)
    return {
        "frequency.svg": svg,
        "frequency-coordinates.csv": _coordinate_csv(points, scale, unit, quantity),
        "report.html": _html_report(svg, points, report_text, unit, year_definition, quantity),
    }
