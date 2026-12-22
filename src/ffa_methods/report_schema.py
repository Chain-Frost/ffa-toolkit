"""Shared settings identifiers and small validation/serialization primitives."""

import json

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
BAYESIAN_SCHEMAS = (
    BAYESIAN_SCHEMA,
    FLAT_LOGNORMAL_SCHEMA,
    SHAPE_SCHEMA,
    FIXED_LOCATION_SHAPE_SCHEMA,
    FIXED_SCALE_SHAPE_SCHEMA,
    GP_SHAPE_SCHEMA,
    ADDITIONAL_SCHEMA,
    FIXED_SHAPE_SCHEMA,
    REGIONAL_LOGNORMAL_SCHEMA,
    SCALE_ONLY_SCHEMA,
    REGIONAL_EXPOSURE_SCHEMA,
    EXPOSURE_SETTINGS_SCHEMA,
    MARKED_HISTORY_SCHEMA,
    ADDITIONAL_EXPOSURE_SCHEMA,
    EXPOSURE_FAMILY_SCHEMA,
    SHARED_RATING_SCHEMA,
    FAMILY_RATING_SCHEMA,
    ADDITIONAL_RATING_SCHEMA,
    EXPOSURE_RATING_SCHEMA,
    FAMILY_EXPOSURE_RATING_SCHEMA,
    ADDITIONAL_EXPOSURE_RATING_SCHEMA,
    ARR_POSITIVE_THRESHOLD_SCHEMA,
    ARR_THRESHOLD_SCHEMA,
)

FIXED_GEV_SCHEMA = "ffa-gev-fixed-h/1"
ORDINARY_SCHEMA = "ffa-ordinary-lmoments/1"
SELECTED_SCHEMA = "ffa-gev-selected-h/1"
DETERMINISTIC_SCHEMAS = (FIXED_GEV_SCHEMA, ORDINARY_SCHEMA, SELECTED_SCHEMA)


def compact_json(value: object) -> str:
    """Preserve the existing canonical settings and scenario-hash encoding."""
    return json.dumps(value, allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))


def settings_text(value: object, *, name: str) -> str:
    """Validate explicit settings text without altering the supplied value."""
    if not isinstance(value, str) or not value.strip() or any(ord(c) < 32 or ord(c) == 127 for c in value):
        msg = f"{name} must be a nonempty string without control characters"
        raise ValueError(msg)
    return value
