"""Shared settings schema identifiers and canonical JSON encoding."""

import json

BAYESIAN_SCHEMA = "ffa-lognormal-bayesian/1"
SHAPE_SCHEMA = "ffa-bounded-shape-bayesian/1"
ADDITIONAL_SCHEMA = "ffa-gumbel-gp-bayesian/1"
FIXED_SHAPE_SCHEMA = "ffa-fixed-shape-bayesian/1"
EXPOSURE_SETTINGS_SCHEMA = "ffa-classified-exposure-lognormal/1"
SHARED_RATING_SCHEMA = "ffa-shared-rating-lognormal-bayesian/1"
BAYESIAN_SCHEMAS = (
    BAYESIAN_SCHEMA,
    SHAPE_SCHEMA,
    ADDITIONAL_SCHEMA,
    FIXED_SHAPE_SCHEMA,
    EXPOSURE_SETTINGS_SCHEMA,
    SHARED_RATING_SCHEMA,
)

FIXED_GEV_SCHEMA = "ffa-gev-fixed-h/1"
ORDINARY_SCHEMA = "ffa-ordinary-lmoments/1"
SELECTED_SCHEMA = "ffa-gev-selected-h/1"
DETERMINISTIC_SCHEMAS = (FIXED_GEV_SCHEMA, ORDINARY_SCHEMA, SELECTED_SCHEMA)


def compact_json(value: object) -> str:
    """Preserve the existing canonical settings and scenario-hash encoding."""
    return json.dumps(value, allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
