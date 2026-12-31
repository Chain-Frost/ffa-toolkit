"""Validate report-backed quantile series and intervals without performing inference."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise
from math import isfinite
from typing import cast

from ffa_toolkit.additional_posterior import GP_COORDINATES, GUMBEL_COORDINATES
from ffa_toolkit.contracts import AnalysisResult, ProbabilityKind, ResultMeaning, ResultPoint
from ffa_toolkit.exposure_inputs import EXPOSURE_ESTIMATOR, EXPOSURE_SETTINGS_SCHEMA, EXPOSURE_SOURCE_FORMAT
from ffa_toolkit.exposure_posterior import (
    ESTIMATED_METHOD_VERSION,
    EXPOSURE_CLASSIFICATION,
    REGIONAL_ESTIMATED_VERSION,
    REGIONAL_FIXED_VERSION,
    ClassifiedAdditionalExposurePosterior,
    ClassifiedExposureFamilyPosterior,
)
from ffa_toolkit.exposure_posterior import METHOD_VERSION as EXPOSURE_METHOD_VERSION
from ffa_toolkit.family_posterior import GEV_LOCATION, GEV_LOG_SCALE, LP3_LOG_SD, LP3_MEAN
from ffa_toolkit.flat_lognormal import FLAT_LOCATION, FLAT_LOCATION_LOG_SD, flat_design_construction
from ffa_toolkit.lognormal_posterior import LOG_SD_COORDINATE, MEAN_COORDINATE
from ffa_toolkit.report_schema import (
    ADDITIONAL_EXPOSURE_SCHEMA,
    ADDITIONAL_SCHEMA,
    BAYESIAN_SCHEMA,
    DETERMINISTIC_SCHEMAS,
    EXPOSURE_FAMILY_SCHEMA,
    FIXED_LOCATION_SHAPE_SCHEMA,
    FIXED_SCALE_SHAPE_SCHEMA,
    FIXED_SHAPE_SCHEMA,
    FLAT_LOGNORMAL_SCHEMA,
    GP_SHAPE_SCHEMA,
    REGIONAL_EXPOSURE_SCHEMA,
    REGIONAL_LOGNORMAL_SCHEMA,
    SCALE_ONLY_SCHEMA,
    SELECTED_SCHEMA,
    SHAPE_SCHEMA,
    PlotEligibilityError,
    compact_json,
)
from ffa_toolkit.shape_posterior import (
    GEV_COORDINATES,
    GP_FIXED_LOCATION_COORDINATES,
    GP_FREE_LOCATION_COORDINATES,
    LP3_COORDINATES,
    ClassifiedFixedLocationShapePosterior,
    ClassifiedFixedScaleShapePosterior,
)

BAYESIAN_PLOT_SCHEMA = BAYESIAN_SCHEMA
BOUNDED_SHAPE_SCHEMA = SHAPE_SCHEMA
ADDITIONAL_PLOT_SCHEMA = ADDITIONAL_SCHEMA
FIXED_SHAPE_PLOT_SCHEMA = FIXED_SHAPE_SCHEMA
BAYESIAN_PLOT_SOURCE = "caller_asserted_classified_systematic_annual_maxima"
POSTERIOR_LIMIT = ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT
ANALYTIC_LIMIT = ResultMeaning.QUANTILE_ANALYTIC_PROBABILITY_LIMIT
POSTERIOR_CONSTRUCTION = "WP06 left-continuous weighted empirical inverse CDF; Flike interpolation unverified"
BAYESIAN_SERIES = (
    ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS,
    ResultMeaning.POSTERIOR_MEAN_QUANTILE,
    ResultMeaning.POSTERIOR_MEDIAN_QUANTILE,
    ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE,
)
_TABLE_ONLY = frozenset(
    {
        ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY,
        ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY,
        ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP,
        ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
    }
)


@dataclass(frozen=True, slots=True)
class QuantilePlotRow:
    """One actual numerical result row, not a new model evaluation."""

    index: int
    point: ResultPoint
    f: float
    precision_state: str

    @property
    def aep(self) -> float:
        """Return annual exceedance probability as a fraction.

        Notes
        -----
        The validated row stores non-exceedance F as a fraction in (0, 1).
        AEP = 1 - F. Display percentages only after conversion.
        See docs/frequency-conventions.md and docs/examples/ordinary-settings.json.

        Examples
        --------
        >>> point = ResultPoint(
        ...     meaning=ResultMeaning.DETERMINISTIC_FITTED_QUANTILE,
        ...     value=42.0, unit="m3/s", input_probability=0.99,
        ...     input_probability_kind=ProbabilityKind.NON_EXCEEDANCE,
        ... )
        >>> row = QuantilePlotRow(0, point, 0.99, "")
        >>> round(row.aep, 12)
        0.01
        """
        return 1.0 - self.f


def _posterior_requests(settings: Mapping[str, object]) -> tuple[tuple[float, ...], float]:
    raw = settings.get("outputs")
    if not isinstance(raw, dict):
        msg = "Bayesian frequency reporting requires recorded output settings"
        raise TypeError(msg)
    config = cast(dict[str, object], raw)
    mass = config.get("interval_mass")
    if isinstance(mass, bool) or not isinstance(mass, int | float) or not 0.0 < mass < 1.0:
        msg = "Bayesian frequency plotting requires the recorded central posterior interval mass"
        raise ValueError(msg)
    return _ordered_probabilities(config.get("non_exceedance_probabilities")), float(mass)


def _ordered_probabilities(data: object) -> tuple[float, ...]:
    if not isinstance(data, list | tuple):
        msg = "Bayesian frequency reporting requires recorded requested probabilities"
        raise TypeError(msg)
    values: list[float] = []
    for value in cast(Sequence[object], data):
        if isinstance(value, bool) or not isinstance(value, int | float):
            msg = "Bayesian plot probabilities must be numbers"
            raise TypeError(msg)
        f = float(value)
        if not 0.0 < f < 1.0 or (values and f <= values[-1]):
            msg = "Bayesian plot probabilities must be ordered and strictly inside (0, 1)"
            raise ValueError(msg)
        values.append(f)
    if not values:
        msg = "Bayesian frequency reporting requires requested quantiles; probability-at-flow tables are not curves"
        raise PlotEligibilityError(msg)
    return tuple(values)


def _plot_row(
    point: ResultPoint,
    record: Mapping[str, object],
    index: int,
    unit: str,
    requested: tuple[float, ...],
    *,
    require_precision: bool = True,
) -> QuantilePlotRow:
    f = point.input_probability
    if (
        f is None
        or f not in requested
        or point.input_probability_kind != ProbabilityKind.NON_EXCEEDANCE
        or point.unit != unit
        or not isfinite(point.value)
    ):
        msg = "Plot result has an invalid probability, unit or discharge"
        raise ValueError(msg)
    expected: dict[str, object] = {
        "meaning": point.meaning.value,
        "value": point.value,
        "unit": point.unit,
        "input_probability": f,
        "input_probability_kind": ProbabilityKind.NON_EXCEEDANCE.value,
        "input_non_exceedance_probability": f,
        "input_annual_exceedance_probability": 1.0 - f,
        "reported_probability_level": point.confidence_level,
        "probability_limit_side": point.probability_limit_side,
        "probability_limit_construction": point.probability_limit_construction,
    }
    if any(record.get(key) != value for key, value in expected.items()):
        msg = "Plot result does not match its canonical numerical report row"
        raise ValueError(msg)
    if not require_precision:
        if "precision_state" in record:
            msg = "deterministic plot cannot claim a Bayesian per-result precision state"
            raise ValueError(msg)
        return QuantilePlotRow(index, point, f, "")
    precision = record.get("precision_state")
    if not isinstance(precision, str) or not precision:
        msg = "Bayesian plot requires the canonical per-result numerical precision state"
        raise ValueError(msg)
    return QuantilePlotRow(index, point, f, precision)


def _check_group(
    group: tuple[QuantilePlotRow, ...], *, f: float, mass: float, mean_defined: bool, construction: str
) -> None:
    core = {row.point.meaning for row in group if row.point.meaning in BAYESIAN_SERIES}
    expected = set(BAYESIAN_SERIES)
    if not mean_defined:
        expected.remove(ResultMeaning.POSTERIOR_MEAN_QUANTILE)
    if core != expected or len(group) != len(expected) + 2:
        msg = f"Bayesian plot has incomplete or duplicate quantile estimands at F={f!r}"
        raise ValueError(msg)
    limits = [row.point for row in group if row.point.meaning in (POSTERIOR_LIMIT, ANALYTIC_LIMIT)]
    by_side = {point.probability_limit_side: point for point in limits}
    if len(limits) != 2 or set(by_side) != {"lower", "upper"}:
        msg = f"Bayesian plot requires a lower/upper posterior quantile interval pair at F={f!r}"
        raise ValueError(msg)
    if (
        any(point.confidence_level != mass or point.probability_limit_construction != construction for point in limits)
        or by_side["lower"].value > by_side["upper"].value
    ):
        msg = f"Bayesian plot interval level, construction or endpoint ordering is inconsistent at F={f!r}"
        raise ValueError(msg)
    if limits[0].meaning == ANALYTIC_LIMIT and (
        any(row.point.value <= 0 for row in group) or by_side["lower"].value == by_side["upper"].value
    ):
        msg = "analytic lognormal plots require positive discharges and distinct design limits"
        raise ValueError(msg)
    if any(
        row.point.confidence_level is not None
        or row.point.probability_limit_side is not None
        or row.point.probability_limit_construction is not None
        for row in group
        if row.point.meaning in BAYESIAN_SERIES
    ):
        msg = "Bayesian central estimands cannot carry interval endpoint metadata"
        raise ValueError(msg)


def _check_fixed_shape_plot_identity(result: AnalysisResult, settings: Mapping[str, object]) -> None:
    if settings.get("schema_version") != FIXED_SHAPE_PLOT_SCHEMA:
        return
    fixed = settings.get("fixed_log_scale")
    shape = settings.get("fixed_shape")
    expected_version = (
        "explicit-estimated-scale-family-posterior/1" if fixed is None else "explicit-fixed-family-posterior/1"
    )
    if (
        "fixed_log_scale" not in settings
        or (fixed is not None and (type(fixed) not in (int, float) or not isfinite(cast(float, fixed))))
        or type(shape) not in (int, float)
        or not isfinite(cast(float, shape))
        or result.provenance.method_version != expected_version
    ):
        msg = "fixed-shape plot assumptions do not match the executed binding"
        raise ValueError(msg)


def _check_gp_free_location_plot_identity(settings: Mapping[str, object]) -> None:
    if settings.get("estimator") == "gp_free_location_annual_maxima_bayesian":
        shape = settings.get("fixed_shape")
        if (
            "fixed_location" not in settings
            or settings["fixed_location"] is not None
            or type(shape) not in (int, float)
            or not isfinite(cast(float, shape))
            or cast(float, shape) <= -1
        ):
            msg = "free-location GP plot assumptions do not match the executed binding"
            raise ValueError(msg)


def validate_systematic_plot_settings(settings: Mapping[str, object]) -> None:
    """Check the source and requested quantiles shared by exact-record posterior plots.

    Parameters
    ----------
    settings : mapping
        Recorded source declaration, workflow and ordered non-exceedance
        fractions with central interval mass.

    Raises
    ------
    PlotEligibilityError
        If the admitted input has no eligible quantile series.
    TypeError, ValueError
        If declarations or probability settings are malformed.
    """
    source_format = settings.get("source_format")
    if source_format != "year_ams_csv" or settings.get("source_classification") != BAYESIAN_PLOT_SOURCE:
        msg = "Bayesian frequency report requires exact systematic Year,AMS CSV"
        if (
            source_format == "classified_systematic_csv"
            and settings.get("source_classification") == BAYESIAN_PLOT_SOURCE
            and settings.get("schema_version") != FLAT_LOGNORMAL_SCHEMA
        ):
            raise PlotEligibilityError(msg)
        raise ValueError(msg)
    _posterior_requests(settings)
    if settings.get("schema_version") != GP_SHAPE_SCHEMA:
        return
    estimator = settings.get("estimator")
    location = settings.get("fixed_location")
    if "fixed_location" not in settings or not (
        (
            estimator == "gp_fixed_location_estimated_shape_annual_maxima_bayesian"
            and type(location) in (int, float)
            and isfinite(cast(float, location))
            and cast(float, location) >= 0.0
        )
        or (estimator == "gp_free_location_estimated_shape_annual_maxima_bayesian" and location is None)
    ):
        msg = "estimated-shape GP plot requires matching estimator and fixed or estimated location"
        raise ValueError(msg)


def _check_gp_shape_plot_identity(result: AnalysisResult, settings: Mapping[str, object]) -> None:
    if settings.get("schema_version") != GP_SHAPE_SCHEMA:
        return
    validate_systematic_plot_settings(settings)
    coordinates = GP_FREE_LOCATION_COORDINATES if settings["fixed_location"] is None else GP_FIXED_LOCATION_COORDINATES
    if tuple(p.coordinate for p in result.parameters) != coordinates:
        msg = "estimated-shape GP plot coordinates do not match the executed binding"
        raise ValueError(msg)


def _check_constrained_shape(result: AnalysisResult, settings: Mapping[str, object]) -> None:
    schema = settings["schema_version"]
    fixed_scale = schema == FIXED_SCALE_SHAPE_SCHEMA
    location = settings.get("fixed_location")
    if "fixed_location" not in settings or ("fixed_log_scale" in settings) != fixed_scale:
        msg = "bounded plot requires explicit location and matching scale settings"
        raise ValueError(msg)
    values = [location] if location is not None or not fixed_scale else []
    if fixed_scale:
        values.append(settings["fixed_log_scale"])
    if any(type(v) not in (int, float) or not isfinite(cast(float, v)) for v in values):
        msg = "bounded plot requires finite fixed parameters"
        raise ValueError(msg)
    loc, scale, shape = GEV_COORDINATES if settings["estimator"] == "gev_bayesian" else LP3_COORDINATES
    expected = ((loc,) if location is None else ()) + (() if fixed_scale else (scale,)) + (shape,)
    if tuple(p.coordinate for p in result.parameters) != expected:
        msg = "bounded plot requires matching estimated parameters"
        raise ValueError(msg)


def _check_issue63_plot_identity(result: AnalysisResult, settings: Mapping[str, object]) -> None:
    schema = settings.get("schema_version")
    if schema == BAYESIAN_PLOT_SCHEMA and settings.get("prior_mode") == "regional":
        msg = "regional plot requires the regional settings schema"
        raise ValueError(msg)
    if schema in (FIXED_LOCATION_SHAPE_SCHEMA, FIXED_SCALE_SHAPE_SCHEMA):
        _check_constrained_shape(result, settings)
    if schema in (REGIONAL_LOGNORMAL_SCHEMA, REGIONAL_EXPOSURE_SCHEMA):
        fixed = settings.get("fixed_log_sd")
        coordinates = (MEAN_COORDINATE, LOG_SD_COORDINATE) if fixed is None else (MEAN_COORDINATE,)
        if (
            settings.get("prior_mode") != "regional"
            or "regional_prior_source" not in settings
            or result.provenance.input_sha256 is None
            or settings.get("source_sha256") != result.provenance.input_sha256
            or "fixed_log_sd" not in settings
            or (fixed is not None and (type(fixed) not in (int, float) or not isfinite(cast(float, fixed))))
            or tuple(p.coordinate for p in result.parameters) != coordinates
            or settings.get("prior_coordinates") != compact_json(coordinates)
        ):
            msg = "regional plot requires the executed regional prior coordinates, scale and source identity"
            raise ValueError(msg)
    elif schema == SCALE_ONLY_SCHEMA:
        location, shape = settings.get("fixed_location"), settings.get("fixed_shape")
        coordinate = "gev.log_scale" if settings["estimator"] == "gev_bayesian" else "lp3.loge_sd_loge_flow"
        if (
            "fixed_log_scale" not in settings
            or settings["fixed_log_scale"] is not None
            or type(location) not in (int, float)
            or not isfinite(cast(float, location))
            or type(shape) not in (int, float)
            or not isfinite(cast(float, shape))
            or tuple(p.coordinate for p in result.parameters) != (coordinate,)
        ):
            msg = "scale-only plot assumptions do not match the executed fixed-location binding"
            raise ValueError(msg)


def _flat_plot_construction(
    result: AnalysisResult, settings: Mapping[str, object], requested: tuple[float, ...]
) -> str:
    fixed = settings.get("fixed_log_sd")
    estimated = fixed is None
    mode = FLAT_LOCATION_LOG_SD if estimated else FLAT_LOCATION
    coordinates = (MEAN_COORDINATE, LOG_SD_COORDINATE) if estimated else (MEAN_COORDINATE,)
    if (
        "fixed_log_sd" not in settings
        or (fixed is not None and (type(fixed) not in (int, float) or not isfinite(cast(float, fixed))))
        or settings.get("calculation") != "analytic"
        or settings.get("precision_status") != "not_assessed"
        or settings.get("source_sha256") != result.provenance.input_sha256
        or result.provenance.input_sha256 is None
        or result.provenance.method_version != f"analytic-lognormal-{mode}/1"
        or tuple(p.coordinate for p in result.parameters) != coordinates
        or result.undefined_quantile_means_at != (requested if estimated else ())
    ):
        msg = "analytic plot requires the executed flat measure, coordinates, source and matching mean omissions"
        raise ValueError(msg)
    return flat_design_construction(estimated=estimated)


def _check_exposure_plot_identity(result: AnalysisResult, settings: Mapping[str, object]) -> None:
    if settings.get("schema_version") == REGIONAL_EXPOSURE_SCHEMA:
        return
    if settings.get("schema_version") == EXPOSURE_SETTINGS_SCHEMA:
        if (settings.get("fixed_log_sd") is None) != (result.provenance.method_version == ESTIMATED_METHOD_VERSION):
            msg = "classified exposure plot scale setting and method identity must agree"
            raise ValueError(msg)
        return
    if settings.get("schema_version") == ADDITIONAL_EXPOSURE_SCHEMA:
        gumbel = settings.get("estimator") == "classified_exposure_gumbel_bayesian"
        gp = settings.get("estimator") == "classified_exposure_gp_annual_maxima_bayesian"
        fixed = (settings.get("fixed_location"), settings.get("fixed_shape"))
        if (
            not (gumbel or gp)
            or result.provenance.method_version != ClassifiedAdditionalExposurePosterior.method_version
            or tuple(p.coordinate for p in result.parameters) != (GUMBEL_COORDINATES if gumbel else GP_COORDINATES)
            or (gumbel and fixed != (None, None))
            or (gp and not all(type(x) in (int, float) and isfinite(cast(float, x)) for x in fixed))
            or result.provenance.input_sha256 is None
            or settings.get("source_sha256") != result.provenance.input_sha256
        ):
            msg = "historical or systematic plot requires the executed Gumbel or fixed GP exposure binding"
            raise ValueError(msg)
        return
    gev = settings.get("estimator") == "classified_exposure_gev_bayesian"
    coordinates = (GEV_LOCATION, GEV_LOG_SCALE) if gev else (LP3_MEAN, LP3_LOG_SD)
    shape = settings.get("fixed_shape")
    if (
        not (gev or settings.get("estimator") == "classified_exposure_lp3_bayesian")
        or result.provenance.method_version != ClassifiedExposureFamilyPosterior.version
        or tuple(p.coordinate for p in result.parameters) != coordinates
        or "fixed_log_scale" not in settings
        or settings["fixed_log_scale"] is not None
        or type(shape) not in (int, float)
        or not isfinite(cast(float, shape))
        or result.provenance.input_sha256 is None
        or settings.get("source_sha256") != result.provenance.input_sha256
    ):
        msg = "historical or systematic plot requires the executed fixed-shape estimated-scale GEV or LP3 exposure binding"
        raise ValueError(msg)


def bayesian_quantile_rows(
    result: AnalysisResult,
    *,
    settings: Mapping[str, object],
    unit: str,
    numerical_rows: Sequence[Mapping[str, object]],
) -> tuple[QuantilePlotRow, ...]:
    """Select posterior quantiles and their recorded pointwise limits.

    Parameters
    ----------
    result : AnalysisResult
        Fit results and method provenance in canonical order.
    settings : mapping
        Recorded estimator and requested non-exceedance fractions.
    unit : str
        Physical unit expected on each plotted quantile.
    numerical_rows : sequence of mappings
        Serialised results to check against the fit, including interval metadata.

    Returns
    -------
    tuple of QuantilePlotRow
        Verified rows retaining the source indices and probability coordinates.

    Raises
    ------
    ValueError
        If workflow identifiers or numerical rows disagree with the fit.

    Notes
    -----
    Design-quantile limits describe parameter uncertainty. Keep predictive
    quantiles and Monte Carlo precision separate.
    See docs/methods/frequency-plots.md.
    """
    identity = (settings.get("schema_version"), settings.get("estimator"), result.provenance.method_version)
    systematic = (
        identity
        in (
            (BAYESIAN_PLOT_SCHEMA, "lognormal_bayesian", "explicit-lognormal-bayesian-cli/1"),
            (FLAT_LOGNORMAL_SCHEMA, "analytic_flat_lognormal", f"analytic-lognormal-{FLAT_LOCATION}/1"),
            (FLAT_LOGNORMAL_SCHEMA, "analytic_flat_lognormal", f"analytic-lognormal-{FLAT_LOCATION_LOG_SD}/1"),
            (REGIONAL_LOGNORMAL_SCHEMA, "lognormal_bayesian", "explicit-lognormal-bayesian-cli/1"),
            (SCALE_ONLY_SCHEMA, "gev_bayesian", "explicit-fixed-location-family-posterior/1"),
            (SCALE_ONLY_SCHEMA, "lp3_bayesian", "explicit-fixed-location-family-posterior/1"),
            (
                GP_SHAPE_SCHEMA,
                "gp_fixed_location_estimated_shape_annual_maxima_bayesian",
                "gp-fixed-location-bounded-shape-posterior/1",
            ),
            (
                GP_SHAPE_SCHEMA,
                "gp_free_location_estimated_shape_annual_maxima_bayesian",
                "gp-free-location-bounded-shape-posterior/1",
            ),
            (FIXED_LOCATION_SHAPE_SCHEMA, "gev_bayesian", ClassifiedFixedLocationShapePosterior.method_version),
            (FIXED_LOCATION_SHAPE_SCHEMA, "lp3_bayesian", ClassifiedFixedLocationShapePosterior.method_version),
            (FIXED_SCALE_SHAPE_SCHEMA, "gev_bayesian", ClassifiedFixedScaleShapePosterior.method_version),
            (FIXED_SCALE_SHAPE_SCHEMA, "lp3_bayesian", ClassifiedFixedScaleShapePosterior.method_version),
            (BOUNDED_SHAPE_SCHEMA, "gev_bayesian", "bounded-shape-posterior/1"),
            (BOUNDED_SHAPE_SCHEMA, "lp3_bayesian", "bounded-shape-posterior/1"),
            (ADDITIONAL_PLOT_SCHEMA, "gumbel_bayesian", "gumbel-fixed-location-gp-posterior/1"),
            (FIXED_SHAPE_PLOT_SCHEMA, "gev_bayesian", "explicit-fixed-family-posterior/1"),
            (FIXED_SHAPE_PLOT_SCHEMA, "lp3_bayesian", "explicit-fixed-family-posterior/1"),
            (FIXED_SHAPE_PLOT_SCHEMA, "gev_bayesian", "explicit-estimated-scale-family-posterior/1"),
            (FIXED_SHAPE_PLOT_SCHEMA, "lp3_bayesian", "explicit-estimated-scale-family-posterior/1"),
            (ADDITIONAL_PLOT_SCHEMA, "gp_annual_maxima_bayesian", "gumbel-fixed-location-gp-posterior/1"),
            (
                ADDITIONAL_PLOT_SCHEMA,
                "gp_free_location_annual_maxima_bayesian",
                "gp-positive-free-location-fixed-shape-posterior/1",
            ),
        )
        and settings.get("source_format") == "year_ams_csv"
        and settings.get("source_classification") == BAYESIAN_PLOT_SOURCE
    )
    exposure = (
        (
            settings.get("schema_version") in (EXPOSURE_FAMILY_SCHEMA, ADDITIONAL_EXPOSURE_SCHEMA)
            or identity
            in (
                (
                    REGIONAL_EXPOSURE_SCHEMA,
                    EXPOSURE_ESTIMATOR,
                    REGIONAL_ESTIMATED_VERSION if settings.get("fixed_log_sd") is None else REGIONAL_FIXED_VERSION,
                ),
                (EXPOSURE_SETTINGS_SCHEMA, EXPOSURE_ESTIMATOR, EXPOSURE_METHOD_VERSION),
                (EXPOSURE_SETTINGS_SCHEMA, EXPOSURE_ESTIMATOR, ESTIMATED_METHOD_VERSION),
            )
        )
        and settings.get("source_format") == EXPOSURE_SOURCE_FORMAT
        and settings.get("source_classification") == EXPOSURE_CLASSIFICATION
        and (
            settings.get("schema_version") == ADDITIONAL_EXPOSURE_SCHEMA
            or settings.get("single_threshold_plot_admitted") is True
            or settings.get("multiple_threshold_plot_admitted") is True
            or settings.get("systematic_censor_rank_plot_admitted") is True
        )
    )
    if not (systematic or exposure) or result.provenance.method_id != "quantile-estimands":
        msg = (
            "Bayesian frequency plotting requires the admitted exact systematic or classified threshold workflow, "
            "or an explicit systematic censor rank declaration"
        )
        raise ValueError(msg)
    if exposure:
        _check_exposure_plot_identity(result, settings)
    _check_fixed_shape_plot_identity(result, settings)
    _check_gp_free_location_plot_identity(settings)
    _check_gp_shape_plot_identity(result, settings)
    _check_issue63_plot_identity(result, settings)
    requested, mass = _posterior_requests(settings)
    analytic = settings.get("schema_version") == FLAT_LOGNORMAL_SCHEMA
    construction = _flat_plot_construction(result, settings, requested) if analytic else POSTERIOR_CONSTRUCTION
    design_limit = ANALYTIC_LIMIT if analytic else POSTERIOR_LIMIT
    period_limit = (
        ResultMeaning.RETURN_PERIOD_ANALYTIC_PROBABILITY_LIMIT
        if analytic
        else ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT
    )
    if len(numerical_rows) != len(result.values) or not set(result.undefined_quantile_means_at).issubset(requested):
        msg = "Bayesian frequency plotting requires complete canonical rows and matching omitted means"
        raise ValueError(msg)
    groups: dict[float, list[QuantilePlotRow]] = {f: [] for f in requested}
    for index, (point, record) in enumerate(zip(result.values, numerical_rows, strict=True), start=1):
        if point.meaning in _TABLE_ONLY or point.meaning == period_limit:
            continue
        if point.meaning not in (*BAYESIAN_SERIES, design_limit):
            msg = "unsupported Bayesian plot estimand"
            raise ValueError(msg)
        row = _plot_row(point, record, index, unit, requested)
        if (
            settings.get("schema_version")
            in (
                ADDITIONAL_PLOT_SCHEMA,
                FIXED_LOCATION_SHAPE_SCHEMA,
                FIXED_SCALE_SHAPE_SCHEMA,
                FIXED_SHAPE_PLOT_SCHEMA,
                FLAT_LOGNORMAL_SCHEMA,
                GP_SHAPE_SCHEMA,
                REGIONAL_LOGNORMAL_SCHEMA,
                SCALE_ONLY_SCHEMA,
            )
            and row.precision_state != "not_assessed"
        ):
            msg = "Fixed-shape, Gumbel/GP, regional, analytic and scale-only plot precision must remain unassessed"
            raise ValueError(msg)
        if (
            exposure
            and row.precision_state != "not_assessed"
            and not (
                settings["schema_version"] == EXPOSURE_FAMILY_SCHEMA
                and settings.get("precision_status") == "approximate_mcse"
                and point.meaning == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE
                and point.approximate_mcse is not None
                and row.precision_state == "approximate_mcse"
            )
        ):
            msg = "classified exposure plot precision must match a supported estimate"
            raise ValueError(msg)
        groups[row.f].append(row)
    for f, rows in groups.items():
        _check_group(
            tuple(rows),
            f=f,
            mass=mass,
            mean_defined=f not in result.undefined_quantile_means_at,
            construction=construction,
        )
    return tuple(row for rows in groups.values() for row in rows)


DETERMINISTIC_SOURCE = "caller_asserted_complete_exact_positive_annual_maxima"
BOOTSTRAP_LIMIT = ResultMeaning.QUANTILE_BOOTSTRAP_LIMIT
BOOTSTRAP_CONSTRUCTION = "parametric_percentile_type_7_successful_refits"


def deterministic_probabilities(settings: Mapping[str, object]) -> tuple[float, ...]:
    """Validate the recorded probability grid for deterministic plots."""
    raw = settings.get("non_exceedance_probabilities")
    if not isinstance(raw, tuple) or not raw:
        msg = "frequency report requires recorded requested deterministic probabilities"
        raise ValueError(msg)
    items = cast(tuple[object, ...], raw)
    if any(type(value) not in (int, float) for value in items):
        msg = "deterministic plot probabilities must be numbers"
        raise TypeError(msg)
    values = tuple(float(value) for value in cast(tuple[int | float, ...], items))
    if any(not 0.0 < f < 1.0 for f in values) or any(left >= right for left, right in pairwise(values)):
        msg = "deterministic plot probabilities must be ordered and strictly inside (0, 1)"
        raise ValueError(msg)
    return values


def _bootstrap_mass(settings: Mapping[str, object]) -> float | None:
    if "bootstrap_status" not in settings:
        return None
    if settings["bootstrap_status"] != "completed":
        msg = "frequency report requires a point fit without a bootstrap request or a completed bootstrap"
        raise ValueError(msg)
    mass = settings.get("bootstrap_confidence")
    if (
        isinstance(mass, bool)
        or not isinstance(mass, int | float)
        or not 0.0 < mass < 1.0
        or settings.get("bootstrap_interval_target") != "conditional_on_successful_refits"
    ):
        msg = "bootstrap frequency plot requires recorded interval mass and successful-refit target"
        raise ValueError(msg)
    return float(mass)


def _check_deterministic_group(group: list[QuantilePlotRow], *, mass: float | None) -> None:
    fits = [row.point for row in group if row.point.meaning == ResultMeaning.DETERMINISTIC_FITTED_QUANTILE]
    if len(fits) != 1 or any(
        point.confidence_level is not None
        or point.probability_limit_side is not None
        or point.probability_limit_construction is not None
        for point in fits
    ):
        msg = "frequency report requires one deterministic point fit per requested probability"
        raise ValueError(msg)
    limits = [row.point for row in group if row.point.meaning == BOOTSTRAP_LIMIT]
    if mass is None:
        if limits:
            msg = "bootstrap endpoints require a completed bootstrap"
            raise ValueError(msg)
        return
    by_side = {point.probability_limit_side: point for point in limits}
    if len(limits) != 2 or set(by_side) != {"lower", "upper"}:
        msg = "bootstrap frequency plot requires paired lower and upper endpoints"
        raise ValueError(msg)
    if (
        any(
            point.confidence_level != mass or point.probability_limit_construction != BOOTSTRAP_CONSTRUCTION
            for point in limits
        )
        or by_side["lower"].value > by_side["upper"].value
    ):
        msg = "bootstrap interval level, construction or endpoint ordering is inconsistent"
        raise ValueError(msg)


def deterministic_quantile_rows(
    result: AnalysisResult,
    *,
    settings: Mapping[str, object],
    unit: str,
    numerical_rows: Sequence[Mapping[str, object]],
) -> tuple[QuantilePlotRow, ...]:
    """Select fitted point estimates and completed bootstrap endpoints.

    Parameters
    ----------
    result : AnalysisResult
        Fit results and method provenance in canonical order.
    settings : mapping
        Recorded estimator and requested non-exceedance fractions.
    unit : str
        Physical unit expected on each plotted quantile.
    numerical_rows : sequence of mappings
        Serialised results to check against the fit, including interval metadata.

    Returns
    -------
    tuple of QuantilePlotRow
        Verified rows retaining the source indices and probability coordinates.

    Raises
    ------
    ValueError
        If workflow identifiers or numerical rows disagree with the fit.

    Notes
    -----
    Selected-H fits retain the selected shift. An unavailable bootstrap
    interval must never be reconstructed from the point estimate.
    See docs/methods/frequency-plots.md.
    """
    schema = settings.get("schema_version")
    if schema not in DETERMINISTIC_SCHEMAS or settings.get("source_classification") != DETERMINISTIC_SOURCE:
        msg = "frequency report requires an admitted deterministic systematic-AMS settings schema"
        raise ValueError(msg)
    if schema == SELECTED_SCHEMA:
        shift = settings.get("lh_shift")
        if (
            settings.get("selection") != "lowest_passing_h"
            or type(shift) is not int
            or shift not in range(5)
            or result.provenance.method_version not in ("wang-direct-lh-selected-h/1", "wang-direct-lh-selected-h/2")
        ):
            msg = "selected-H frequency report requires a successfully selected candidate"
            raise PlotEligibilityError(msg)
    requested = deterministic_probabilities(settings)
    mass = _bootstrap_mass(settings)
    if len(numerical_rows) != len(result.values):
        msg = "frequency report requires complete canonical numerical rows"
        raise ValueError(msg)
    groups: dict[float, list[QuantilePlotRow]] = {f: [] for f in requested}
    for index, (point, record) in enumerate(zip(result.values, numerical_rows, strict=True), start=1):
        if point.meaning not in (ResultMeaning.DETERMINISTIC_FITTED_QUANTILE, BOOTSTRAP_LIMIT):
            msg = "unsupported deterministic plot estimand"
            raise ValueError(msg)
        row = _plot_row(point, record, index, unit, requested, require_precision=False)
        groups[row.f].append(row)
    for rows in groups.values():
        _check_deterministic_group(rows, mass=mass)
    return tuple(row for rows in groups.values() for row in rows)
