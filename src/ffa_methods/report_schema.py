"""Shared settings identifiers and small validation/serialization primitives."""

import json
from collections.abc import Mapping
from dataclasses import dataclass
from typing import cast

BAYESIAN_SCHEMA = "ffa-lognormal-bayesian/1"
FLAT_LOGNORMAL_SCHEMA = "ffa-lognormal-explicit-flat-prior/1"
SHAPE_SCHEMA = "ffa-bounded-shape-bayesian/1"
FIXED_LOCATION_SHAPE_SCHEMA = "ffa-fixed-location-bounded-shape-bayesian/1"
FIXED_SCALE_SHAPE_SCHEMA = "ffa-fixed-scale-bounded-shape-bayesian/1"
GP_SHAPE_SCHEMA = "ffa-gp-bounded-shape-bayesian/1"
ADDITIONAL_SCHEMA = "ffa-gumbel-gp-bayesian/1"
ARR_POSITIVE_THRESHOLD_SCHEMA = "ffa-arr-positive-threshold-bayesian/1"
ARR_THRESHOLD_SCHEMA = "ffa-arr-zero-threshold-bayesian/1"
FIXED_SHAPE_SCHEMA = "ffa-fixed-shape-bayesian/1"
REGIONAL_LOGNORMAL_SCHEMA = "ffa-regional-lognormal-bayesian/1"
SCALE_ONLY_SCHEMA = "ffa-scale-only-family-bayesian/1"
MARKED_HISTORY_SCHEMA = "ffa-marked-history-lognormal/1"
MARKED_FAMILY_SCHEMA = "ffa-marked-history-fixed-shape-family/1"
MARKED_GUMBEL_SCHEMA = "ffa-marked-history-gumbel/1"
REGIONAL_EXPOSURE_SCHEMA = "ffa-classified-exposure-regional-lognormal/1"
EXPOSURE_SETTINGS_SCHEMA = "ffa-classified-exposure-lognormal/1"
ADDITIONAL_EXPOSURE_SCHEMA = "ffa-classified-exposure-gumbel-gp/1"
EXPOSURE_FAMILY_SCHEMA = "ffa-classified-exposure-fixed-shape-family/1"
ADDITIONAL_RATING_SCHEMA = "ffa-shared-rating-gumbel-gp/1"
FAMILY_RATING_SCHEMA = "ffa-shared-rating-fixed-shape-family/1"
SHARED_RATING_SCHEMA = "ffa-shared-rating-lognormal-bayesian/1"
ADDITIONAL_EXPOSURE_RATING_SCHEMA = "ffa-classified-exposure-shared-rating-gumbel-gp/1"
FAMILY_EXPOSURE_RATING_SCHEMA = "ffa-classified-exposure-shared-rating-fixed-shape-family/1"
# Both numeric fixed_log_sd and explicit null (estimated scale) use this settings schema.
EXPOSURE_RATING_SCHEMA = "ffa-classified-exposure-shared-rating-lognormal/1"
FIXED_GEV_SCHEMA = "ffa-gev-fixed-h/1"
ORDINARY_SCHEMA = "ffa-ordinary-lmoments/1"
SELECTED_SCHEMA = "ffa-gev-selected-h/1"


@dataclass(frozen=True, slots=True)
class WorkflowSpec:
    """Schema-level capabilities. Each model still checks its data and settings."""

    schema: str
    route: str
    estimators: tuple[tuple[str, str], ...]
    label: str
    method: str = "bayesian"
    method_id: str = "quantile-estimands"
    exposure: bool = False
    flat_outputs: bool = False
    plot_refusal: str | None = None

    @property
    def marked_history(self) -> bool:
        return self.schema in (MARKED_HISTORY_SCHEMA, MARKED_FAMILY_SCHEMA, MARKED_GUMBEL_SCHEMA)

    @property
    def distributions(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(family for _, family in self.estimators))

    @property
    def supports_depth(self) -> bool:
        return (
            not self.marked_history
            and self.route not in ("arr_threshold", "shared_rating", "exposure_rating")
            and self.schema not in (REGIONAL_LOGNORMAL_SCHEMA, REGIONAL_EXPOSURE_SCHEMA)
        )

    def fit_family(self, settings: Mapping[str, object]) -> str:
        """Resolve a family from an exact estimator and any explicit family declaration."""
        estimator = settings.get("estimator")
        families = tuple(family for name, family in self.estimators if estimator == name)
        if len(families) == 1 and "family" not in settings:
            return families[0]
        declared = settings.get("family")
        family = "ln" if declared == "lognormal" else declared
        if isinstance(family, str) and family in families:
            return family
        msg = f"estimator or family conflicts with workflow {self.schema}: {estimator!r}, {declared!r}"
        raise ValueError(msg)


_LN = (("lognormal_bayesian", "ln"),)
_EXPOSURE_LN = (("classified_exposure_lognormal_bayesian", "ln"),)
_FAMILY = (("gev_bayesian", "gev"), ("lp3_bayesian", "lp3"))
_EXPOSURE_FAMILY = (("classified_exposure_gev_bayesian", "gev"), ("classified_exposure_lp3_bayesian", "lp3"))
_ADDITIONAL = (
    ("gumbel_bayesian", "gumbel"),
    ("gp_annual_maxima_bayesian", "gp"),
    ("gp_free_location_annual_maxima_bayesian", "gp"),
)
_RATING_METHOD = "correlated-rating-error"
_RATING = "frequency reports cannot mix measured observations and true-discharge family fits"
_COMBINED = "frequency reports are not supported for combined measured-exposure and shared-rating fits"
_MARKED = "frequency reports are not admitted for undated historical peaks"
WORKFLOWS = (
    WorkflowSpec(BAYESIAN_SCHEMA, "lognormal", _LN, "lognormal Bayesian", flat_outputs=True),
    WorkflowSpec(
        FLAT_LOGNORMAL_SCHEMA,
        "flat_lognormal",
        (("analytic_flat_lognormal", "ln"),),
        "analytic lognormal with an explicit flat prior",
    ),
    WorkflowSpec(SHAPE_SCHEMA, "shape", _FAMILY, "bounded-shape Bayesian"),
    WorkflowSpec(
        FIXED_LOCATION_SHAPE_SCHEMA,
        "shape",
        _FAMILY,
        "fixed-location bounded-shape GEV/LP3 Bayesian",
    ),
    WorkflowSpec(
        FIXED_SCALE_SHAPE_SCHEMA,
        "shape",
        _FAMILY,
        "fixed-scale bounded-shape GEV/LP3 Bayesian",
    ),
    WorkflowSpec(
        GP_SHAPE_SCHEMA,
        "shape",
        (
            ("gp_fixed_location_estimated_shape_annual_maxima_bayesian", "gp"),
            ("gp_free_location_estimated_shape_annual_maxima_bayesian", "gp"),
        ),
        "bounded-shape GP annual-maximum Bayesian",
    ),
    WorkflowSpec(ADDITIONAL_SCHEMA, "additional", _ADDITIONAL, "Gumbel/GP annual-maximum Bayesian"),
    WorkflowSpec(FIXED_SHAPE_SCHEMA, "fixed_shape", _FAMILY, "fixed-shape GEV/LP3 Bayesian"),
    WorkflowSpec(
        REGIONAL_LOGNORMAL_SCHEMA, "lognormal", _LN, "supplied regional-prior lognormal Bayesian", flat_outputs=True
    ),
    WorkflowSpec(SCALE_ONLY_SCHEMA, "fixed_shape", _FAMILY, "fixed-location and fixed-shape GEV/LP3 Bayesian"),
    WorkflowSpec(
        REGIONAL_EXPOSURE_SCHEMA,
        "exposure",
        _EXPOSURE_LN,
        "regional-prior classified exposure lognormal Bayesian",
        exposure=True,
        flat_outputs=True,
    ),
    WorkflowSpec(
        EXPOSURE_SETTINGS_SCHEMA,
        "exposure",
        _EXPOSURE_LN,
        "classified exposure lognormal Bayesian",
        exposure=True,
        flat_outputs=True,
    ),
    WorkflowSpec(
        MARKED_HISTORY_SCHEMA,
        "exposure",
        (("marked_history_lognormal_bayesian", "ln"),),
        "marked historical lognormal Bayesian",
        exposure=True,
        flat_outputs=True,
        plot_refusal=_MARKED,
    ),
    WorkflowSpec(
        MARKED_FAMILY_SCHEMA,
        "family_exposure",
        (("marked_history_gev_bayesian", "gev"), ("marked_history_lp3_bayesian", "lp3")),
        "fixed-shape GEV/LP3 marked historical Bayesian",
        exposure=True,
        flat_outputs=True,
        plot_refusal=_MARKED,
    ),
    WorkflowSpec(
        MARKED_GUMBEL_SCHEMA,
        "additional",
        (("marked_history_gumbel_bayesian", "gumbel"),),
        "marked historical Gumbel Bayesian",
        exposure=True,
        flat_outputs=True,
        plot_refusal=_MARKED,
    ),
    WorkflowSpec(
        ADDITIONAL_EXPOSURE_SCHEMA,
        "additional",
        (
            ("classified_exposure_gumbel_bayesian", "gumbel"),
            ("classified_exposure_gp_annual_maxima_bayesian", "gp"),
        ),
        "classified exposure Gumbel/GP Bayesian",
        exposure=True,
        flat_outputs=True,
    ),
    WorkflowSpec(
        EXPOSURE_FAMILY_SCHEMA,
        "family_exposure",
        _EXPOSURE_FAMILY,
        "fixed-shape GEV/LP3 classified exposure Bayesian",
        exposure=True,
        flat_outputs=True,
    ),
    WorkflowSpec(
        SHARED_RATING_SCHEMA,
        "shared_rating",
        (("shared_rating_lognormal_bayesian", "ln"),),
        "shared-rating lognormal Bayesian",
        method_id=_RATING_METHOD,
        plot_refusal=_RATING,
    ),
    WorkflowSpec(
        FAMILY_RATING_SCHEMA,
        "shared_rating",
        (("shared_rating_gev_bayesian", "gev"), ("shared_rating_lp3_bayesian", "lp3")),
        "fixed-shape GEV/LP3 shared-rating Bayesian",
        method_id=_RATING_METHOD,
        plot_refusal=_RATING,
    ),
    WorkflowSpec(
        ADDITIONAL_RATING_SCHEMA,
        "shared_rating",
        (("shared_rating_gumbel_bayesian", "gumbel"), ("shared_rating_gp_annual_maxima_bayesian", "gp")),
        "shared-rating Gumbel/GP Bayesian",
        method_id=_RATING_METHOD,
        plot_refusal=_RATING,
    ),
    WorkflowSpec(
        EXPOSURE_RATING_SCHEMA,
        "exposure_rating",
        (
            ("classified_exposure_shared_rating_lognormal_bayesian", "ln"),
            ("pooled_group_shared_rating_lognormal_bayesian", "ln"),
        ),
        "combined classified exposure and shared-rating lognormal Bayesian",
        exposure=True,
        method_id=_RATING_METHOD,
        plot_refusal=_COMBINED,
    ),
    WorkflowSpec(
        FAMILY_EXPOSURE_RATING_SCHEMA,
        "exposure_rating",
        (
            ("classified_exposure_shared_rating_gev_bayesian", "gev"),
            ("classified_exposure_shared_rating_lp3_bayesian", "lp3"),
            ("pooled_group_shared_rating_gev_bayesian", "gev"),
            ("pooled_group_shared_rating_lp3_bayesian", "lp3"),
        ),
        "combined classified exposure and shared-rating GEV/LP3 Bayesian",
        exposure=True,
        method_id=_RATING_METHOD,
        plot_refusal=_COMBINED,
    ),
    WorkflowSpec(
        ADDITIONAL_EXPOSURE_RATING_SCHEMA,
        "exposure_rating",
        (
            ("classified_exposure_shared_rating_gumbel_bayesian", "gumbel"),
            ("classified_exposure_shared_rating_gp_annual_maxima_bayesian", "gp"),
            ("pooled_group_shared_rating_gumbel_bayesian", "gumbel"),
            ("pooled_group_shared_rating_gp_annual_maxima_bayesian", "gp"),
        ),
        "combined classified exposure and shared-rating Gumbel/GP Bayesian",
        exposure=True,
        method_id=_RATING_METHOD,
        plot_refusal=_COMBINED,
    ),
    WorkflowSpec(
        ARR_POSITIVE_THRESHOLD_SCHEMA,
        "arr_threshold",
        (("arr_positive_threshold_bayesian", "ln"), ("arr_positive_threshold_bayesian", "lp3")),
        "ARR positive-threshold LN/LP3 Bayesian",
        plot_refusal="frequency report is not admitted for ARR positive-threshold annual maxima",
    ),
    WorkflowSpec(
        ARR_THRESHOLD_SCHEMA,
        "arr_threshold",
        (("arr_zero_threshold_bayesian", "ln"), ("arr_zero_threshold_bayesian", "lp3")),
        "ARR zero-threshold LN/LP3 Bayesian",
        plot_refusal="frequency report is not admitted for ARR zero-threshold annual maxima",
    ),
    WorkflowSpec(
        FIXED_GEV_SCHEMA,
        "fixed_gev",
        (("gev_lh_fixed_h", "gev"),),
        "fixed-H GEV",
        method="deterministic",
        method_id="lh-moments-gev",
    ),
    WorkflowSpec(
        ORDINARY_SCHEMA,
        "ordinary",
        (
            ("gumbel_lmoments", "gumbel"),
            ("gp_lmoments", "gp"),
            ("lognormal_lmoments", "ln"),
            ("lp3_lmoments", "lp3"),
        ),
        "ordinary L-moments",
        method="deterministic",
        method_id="l-moments",
    ),
    WorkflowSpec(
        SELECTED_SCHEMA,
        "selected_gev",
        (("gev_lh_selected_h", "gev"),),
        "selected-H GEV",
        method="deterministic",
        method_id="lh-moments-gev",
    ),
)
_BY_SCHEMA = {item.schema: item for item in WORKFLOWS}
BAYESIAN_SCHEMAS = tuple(item.schema for item in WORKFLOWS if item.method == "bayesian")
DETERMINISTIC_SCHEMAS = tuple(item.schema for item in WORKFLOWS if item.method == "deterministic")
BAYESIAN_PLOT_SCHEMAS = tuple(item.schema for item in WORKFLOWS if item.method == "bayesian" and not item.plot_refusal)


class PlotEligibilityError(ValueError):
    """A requested frequency plot cannot represent the admitted inputs or fit."""


class UnsupportedWorkflowError(ValueError):
    """The requested fit workflow is not present in this installation."""


def workflow_for(schema: object) -> WorkflowSpec:
    """Look up an explicitly admitted workflow."""
    if not isinstance(schema, str) or schema not in _BY_SCHEMA:
        msg = f"unsupported fit schema_version: {schema!r}"
        raise UnsupportedWorkflowError(msg)
    return _BY_SCHEMA[schema]


def source_filename(schema: object) -> str:
    return "source-exposure.json" if workflow_for(schema).exposure else "source-ams.csv"


def compact_json(value: object) -> str:
    """Preserve the existing canonical settings and scenario-hash encoding."""
    return json.dumps(value, allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))


def settings_text(value: object, *, name: str) -> str:
    """Validate explicit settings text without altering the supplied value."""
    if not isinstance(value, str) or not value.strip() or any(ord(c) < 32 or ord(c) == 127 for c in value):
        msg = f"{name} must be a nonempty string without control characters"
        raise ValueError(msg)
    return value


def normalize_fit_settings(values: dict[str, object]) -> dict[str, object]:
    """Adapt unified fit requests without rewriting the original hashed document."""
    if values.get("schema_version") != "ffa-fit/2":
        return values
    if set(values) != {"schema_version", "workflow", "model", "outputs"}:
        msg = "ffa-fit/2 requires exactly schema_version, workflow, model and outputs"
        raise ValueError(msg)
    spec = workflow_for(values["workflow"])
    model = values["model"]
    outputs = values["outputs"]
    if not isinstance(model, dict) or not isinstance(outputs, dict):
        msg = "model and outputs must be objects"
        raise TypeError(msg)
    fields = cast(dict[str, object], model)
    if fields.keys() & {"schema_version", "outputs", "non_exceedance_probabilities"}:
        msg = "model cannot redefine the workflow or outputs"
        raise ValueError(msg)
    result = dict(fields, schema_version=spec.schema)
    if spec.method == "bayesian":
        result["outputs"] = outputs
    else:
        if set(cast(dict[str, object], outputs)) != {"non_exceedance_probabilities"}:
            msg = "deterministic outputs require only non_exceedance_probabilities"
            raise ValueError(msg)
        result.update(cast(dict[str, object], outputs))
    return result
