"""Structural JSON Schema for the installed fit request formats.

Keep statistical checks, source binding and numerical representability in the fit
validators. Building a schema must not import the inference stack or read examples.
"""

from math import sqrt
from typing import TypeAlias

from ffa_toolkit import report_schema as catalog

_Schema: TypeAlias = dict[str, object]
_TEXT: _Schema = {"type": "string", "pattern": r"\S", "not": {"pattern": r"[\u0000-\u001f\u007f]"}}
_UNIT: _Schema = {"allOf": [_TEXT, {"not": {"enum": ["probability", "years"]}}]}
_NULL: _Schema = {"type": "null"}
_NUMBER: _Schema = {"type": "number"}
_OPTIONAL_NUMBER: _Schema = {"type": ["number", "null"]}
_POSITIVE: _Schema = {"type": "number", "exclusiveMinimum": 0}
_LEVEL: _Schema = {**_POSITIVE, "exclusiveMaximum": 1}
_SEED: _Schema = {"type": "integer", "minimum": 0}
_DIGEST: _Schema = {"type": "string", "pattern": "^[0-9a-f]{64}$", "maxLength": 64}


def _obj(**fields: object) -> _Schema:
    return {"type": "object", "properties": fields, "required": list(fields), "additionalProperties": False}


def _array(items: _Schema, minimum: int = 1, maximum: int = 200) -> _Schema:
    return {"type": "array", "items": items, "minItems": minimum, "maxItems": maximum}


def _const(value: object) -> _Schema:
    return {"const": value}


def _sampling() -> _Schema:
    return _obj(
        rng=_const("python_random_gauss"),
        draw_count={"type": "integer", "minimum": 2, "maximum": 1_000_000},
        random_seed={**_SEED, "exclusiveMaximum": 2**64},
        minimum_effective_size=_POSITIVE,
        maximum_single_weight={**_POSITIVE, "maximum": 1},
    )


def _normal_fields() -> _Schema:
    vector = _array(_NUMBER, 1, 2)
    return {"source": _TEXT, "coordinates": _array(_TEXT, 1, 2), "means": vector, "covariance": _array(vector, 1, 2)}


def _prior(spec: catalog.WorkflowSpec) -> _Schema:
    if spec.route == "flat_lognormal":
        return _obj(
            mode={"enum": ["flat_location", "flat_location_and_log_sd"]}, source=_TEXT, coordinates=_array(_TEXT, 1, 2)
        )
    if spec.route == "shape":
        vector = _array(_NUMBER, 1, 3)
        return _obj(
            law=_const("gaussian_scaled_logit"),
            source=_TEXT,
            coordinates=_array(_TEXT, 1, 3),
            means=vector,
            lower_factor=_array(vector, 1, 3),
            shape_bounds=_array(_NUMBER, 2, 2),
        )
    if spec.schema in (catalog.REGIONAL_LOGNORMAL_SCHEMA, catalog.REGIONAL_EXPOSURE_SCHEMA):
        return _obj(
            **_normal_fields(),
            mode=_const("regional"),
            reference_discharge=_POSITIVE,
            discharge_unit=_UNIT,
            analysed_gauge=_TEXT,
            training_gauges=_array(_TEXT, 1, 10000),
            gauge_id_namespace=_TEXT,
            training_source=_TEXT,
            site_in_regional_estimate=_const(False),
            overlap_policy=_const("disjoint_training_gauges_only"),
        )
    return _obj(mode=_const("supplied"), **_normal_fields())


def _proposal(spec: catalog.WorkflowSpec) -> _Schema:
    if spec.route == "shape":
        return _obj(law=_const("scaled_prior_innovations"), gamma={"type": "number", "minimum": sqrt(0.5)})
    if spec.route == "additional":
        return _obj(law=_const("supplied_prior"), gamma=_const(1))
    if spec.route in ("shared_rating", "exposure_rating"):
        return _obj(law=_const("normal"), **_normal_fields())
    if spec.exposure or spec.route == "arr_threshold":
        return _obj(**_normal_fields())
    tolerance = {**_POSITIVE, "maximum": 0.01}
    return _obj(
        start=_array(_NUMBER, 1, 2),
        gamma=_POSITIVE,
        scales=_array({"type": "number", "minimum": 1e-12, "maximum": 1e12}, 1, 2),
        initial_step={"type": "number", "minimum": 1e-6, "maximum": 0.1},
        max_refinements={"type": "integer", "minimum": 1, "maximum": 8},
        max_iterations={"type": "integer", "minimum": 1, "maximum": 100},
        gradient_tolerance=tolerance,
        mode_tolerance=tolerance,
        curvature_tolerance=tolerance,
        max_condition={"type": "number", "minimum": 1, "maximum": 1e8},
    )


def _precision(spec: catalog.WorkflowSpec) -> _Schema:
    if spec.schema in (catalog.FAMILY_EXPOSURE_RATING_SCHEMA, catalog.FIXED_SHAPE_SCHEMA, catalog.SCALE_ONLY_SCHEMA):
        return _obj(mode={"enum": ["not_assessed", "approximate_mcse"]})
    if spec.schema in (catalog.EXPOSURE_FAMILY_SCHEMA, catalog.EXPOSURE_SETTINGS_SCHEMA):
        return {"oneOf": [_NULL, _obj(mode=_const("approximate_mcse"))]}
    if spec.route in ("exposure", "family_exposure"):
        return _NULL
    if spec.schema != catalog.BAYESIAN_SCHEMA:
        return _obj(mode=_const("not_assessed"))
    request = _obj(
        meaning=_TEXT,
        absolute_tolerance=_POSITIVE,
        non_exceedance=_OPTIONAL_NUMBER,
        discharge=_OPTIONAL_NUMBER,
        interval_mass=_OPTIONAL_NUMBER,
        side={"enum": [None, "lower", "upper"]},
        log_moment={"enum": [None, "mean", "standard_deviation"]},
    )
    count: _Schema = {"type": "integer", "minimum": 1}
    budget = _obj(
        mode=_const("fixed_budget"),
        audit_seeds={**_array({**_SEED, "exclusiveMaximum": 2**64}, 2), "uniqueItems": True},
        maximum_total_draws=count,
        maximum_scalar_evaluations=count,
        alpha=_LEVEL,
        minimum_side_count=count,
        minimum_side_ess=_POSITIVE,
        maximum_log_ratio=_POSITIVE,
        criterion_source=_TEXT,
        requests=_array(request),
    )
    return {"oneOf": [_obj(mode={"enum": ["not_assessed", "approximate_mcse"]}), budget]}


def _rating(*, exposure: bool, pooled: bool) -> _Schema:
    years = _array({"type": "integer"}, 0, 10000)
    epoch: _Schema = {"identifier": _TEXT, "source_record": _TEXT}
    frame: _Schema = {}
    if exposure:
        epoch.update(annual_years=years, period_source_records=_array(_TEXT, 0, 10000))
        if pooled:
            epoch["pooled_group_years"] = years
        frame["threshold_frame"] = _const("measured_discharge")
    else:
        epoch["years"] = years
    scenario = _obj(identifier=_TEXT, weight=_POSITIVE, offsets=_array(_obj(epoch=_TEXT, log_error=_NUMBER)))
    return _obj(
        measurement_law=_const("shared-log-multiplicative-epoch/1"),
        scenario_source=_TEXT,
        epochs=_array(_obj(**epoch)),
        scenarios=_array(scenario),
        **frame,
    )


def _source(spec: catalog.WorkflowSpec) -> _Schema:
    if spec.exposure:
        if spec.marked_history:
            reporting = _obj(
                law=_const("independent_of_year_and_magnitude_given_exceedance"),
                source=_TEXT,
                discharge_unit=_UNIT,
                year_definition=_TEXT,
                dated=_TEXT,
                undated=_TEXT,
                count_only=_TEXT,
            )
            return {"source_format": _const("marked_history_json"), "source_sha256": _DIGEST, "reporting": reporting}
        return {"source_format": _const("classified_exposure_json"), "source_sha256": _DIGEST}
    fields: _Schema = {"discharge_unit": _UNIT, "year_definition": _TEXT}
    if spec.method == "deterministic":
        fields["source_classification"] = _const("caller_asserted_complete_exact_positive_annual_maxima")
        return fields
    fields.update(
        source=_TEXT,
        source_classification=_const("caller_asserted_classified_systematic_annual_maxima"),
        source_format={"enum": ["year_ams_csv", "classified_systematic_csv"]},
    )
    if (
        spec.route in ("shared_rating", "arr_threshold", "flat_lognormal")
        or spec.schema == catalog.REGIONAL_LOGNORMAL_SCHEMA
    ):
        fields["source_sha256"] = _DIGEST
    if spec.route == "arr_threshold":
        fields.update(_threshold(spec))
    if spec.route == "flat_lognormal":
        fields["source_format"] = _const("year_ams_csv")
    return fields


_SKEW: _Schema = {
    "type": "number",
    "exclusiveMinimum": -2,
    "exclusiveMaximum": 2,
    "anyOf": [_const(0), {"maximum": -1.6e-5}, {"minimum": 1.6e-5}],
}


def _threshold(spec: catalog.WorkflowSpec) -> _Schema:
    fields: _Schema = {
        "reference_discharge": _POSITIVE,
        "fixed_log_sd": _NUMBER,
        "fixed_probability": {"anyOf": [_NULL, _LEVEL]},
        "source_format": _const("classified_systematic_csv"),
    }
    if spec.schema == catalog.ARR_POSITIVE_THRESHOLD_SCHEMA:
        fields.update(
            estimator=_const("arr_positive_threshold_bayesian"),
            threshold_discharge=_POSITIVE,
            source_classification=_const("caller_adopted_positive_threshold_systematic_annual_maxima"),
        )
    else:
        fields.update(
            estimator=_const("arr_zero_threshold_bayesian"),
            zero_threshold=_const(0),
            source_classification=_const("caller_asserted_zero_threshold_systematic_annual_maxima"),
        )
    return fields


def _deterministic(spec: catalog.WorkflowSpec) -> list[_Schema]:
    if spec.schema == catalog.FIXED_GEV_SCHEMA:
        return [{"estimator": _const("gev_lh_fixed_h"), "lh_shift": {"type": "integer", "minimum": 0, "maximum": 4}}]
    if spec.schema == catalog.SELECTED_SCHEMA:
        return [{"estimator": _const("gev_lh_selected_h"), "critical_z": _POSITIVE, "calibration_seed": _SEED}]
    return [
        {"estimator": _const("gumbel_lmoments")},
        {"estimator": {"enum": ["lognormal_lmoments", "lp3_lmoments"]}, "reference_discharge": _POSITIVE},
        {"estimator": _const("gp_lmoments"), "gp_location_mode": _const("fixed"), "gp_location": _NUMBER},
        {"estimator": _const("gp_lmoments"), "gp_location_mode": _const("free")},
    ]


def _gev_lp3(spec: catalog.WorkflowSpec, prefix: str) -> list[_Schema]:
    fields: _Schema = {}
    if spec.route != "shape" and not spec.exposure:
        fields["fixed_log_scale"] = _OPTIONAL_NUMBER if spec.schema == catalog.FIXED_SHAPE_SCHEMA else _NULL
    if spec.schema in (catalog.FIXED_LOCATION_SHAPE_SCHEMA, catalog.SCALE_ONLY_SCHEMA):
        fields["fixed_location"] = _NUMBER
    if spec.schema == catalog.FIXED_SCALE_SHAPE_SCHEMA:
        fields.update(fixed_location=_OPTIONAL_NUMBER, fixed_log_scale=_NUMBER)
    gev = {**fields, "estimator": _const(f"{prefix}gev_bayesian"), "reference_discharge": _NULL}
    lp3 = {**fields, "estimator": _const(f"{prefix}lp3_bayesian"), "reference_discharge": _POSITIVE}
    if spec.route != "shape":
        gev["fixed_shape"] = {"type": "number", "exclusiveMinimum": -1}
        lp3["fixed_shape"] = _SKEW
    return [gev, lp3]


def _additional(spec: catalog.WorkflowSpec, prefix: str) -> list[_Schema]:
    location: _Schema = {"type": "number", "minimum": 0}
    if spec.schema == catalog.GP_SHAPE_SCHEMA:
        return [
            {
                "estimator": _const(f"gp_{kind}_location_estimated_shape_annual_maxima_bayesian"),
                "fixed_location": value,
                "reference_discharge": _NULL,
            }
            for kind, value in (("fixed", location), ("free", _NULL))
        ]
    shape: _Schema = {"type": "number", "exclusiveMinimum": -1}
    variants: list[_Schema] = [
        {
            "estimator": _const(f"{prefix}gumbel_bayesian"),
            "reference_discharge": _NULL,
            "fixed_location": _NULL,
            "fixed_shape": _NULL,
        },
    ]
    if spec.schema == catalog.MARKED_GUMBEL_SCHEMA:
        return variants
    variants.append(
        {
            "estimator": _const(f"{prefix}gp_annual_maxima_bayesian"),
            "reference_discharge": _NULL,
            "fixed_location": location,
            "fixed_shape": shape,
        }
    )
    if spec.schema == catalog.ADDITIONAL_SCHEMA:
        variants.append(
            {
                "estimator": _const("gp_free_location_annual_maxima_bayesian"),
                "reference_discharge": _NULL,
                "fixed_location": _NULL,
                "fixed_shape": shape,
            }
        )
    return variants


def _variants(spec: catalog.WorkflowSpec) -> list[_Schema]:
    if spec.method == "deterministic":
        return _deterministic(spec)
    if spec.route == "arr_threshold":
        return [
            {"family": _const("lognormal"), "fixed_skew": _const(0)},
            {"family": _const("lp3"), "fixed_skew": _SKEW},
        ]
    prefix = "classified_exposure_" if spec.exposure else ""
    if spec.marked_history:
        prefix = "marked_history_"
    if spec.route in ("shared_rating", "exposure_rating"):
        prefix += "shared_rating_"
    if spec.schema in (catalog.FAMILY_EXPOSURE_RATING_SCHEMA, catalog.ADDITIONAL_EXPOSURE_RATING_SCHEMA):
        variants_for = _additional if "gp" in spec.distributions else _gev_lp3
        return [
            {**variant, "rating": _rating(exposure=True, pooled=pooled)}
            for pooled in (False, True)
            for variant in variants_for(spec, "pooled_group_shared_rating_" if pooled else prefix)
        ]
    if "gp" in spec.distributions or spec.schema == catalog.MARKED_GUMBEL_SCHEMA:
        return _additional(spec, prefix)
    if "gev" in spec.distributions:
        return _gev_lp3(spec, prefix)
    estimator = {
        catalog.FLAT_LOGNORMAL_SCHEMA: "analytic_flat_lognormal",
        catalog.MARKED_HISTORY_SCHEMA: "marked_history_lognormal_bayesian",
    }.get(spec.schema, f"{prefix}lognormal_bayesian")
    fields: _Schema = {"reference_discharge": _POSITIVE, "fixed_log_sd": _OPTIONAL_NUMBER}
    variants = [{**fields, "estimator": _const(estimator)}]
    if spec.schema == catalog.EXPOSURE_RATING_SCHEMA:
        variants[0]["rating"] = _rating(exposure=True, pooled=False)
        variants.append(
            {
                **fields,
                "estimator": _const("pooled_group_shared_rating_lognormal_bayesian"),
                "rating": _rating(exposure=True, pooled=True),
            }
        )
    return variants


def _outputs(spec: catalog.WorkflowSpec) -> _Schema:
    if spec.method == "deterministic":
        return _obj(non_exceedance_probabilities={**_array(_LEVEL), "uniqueItems": True})
    flow: _Schema = {"type": "number", "minimum": 0} if spec.route == "arr_threshold" else _POSITIVE
    output = _obj(
        non_exceedance_probabilities={**_array(_LEVEL, 0), "uniqueItems": True},
        discharges={**_array(flow, 0), "uniqueItems": True},
        interval_mass=_LEVEL,
    )
    output["anyOf"] = [{"properties": {key: {"minItems": 1}}} for key in ("non_exceedance_probabilities", "discharges")]
    return output


def _csv_quantity_conditions() -> list[_Schema]:
    length = {"enum": ["m", "mm"]}
    length_fields = ("source_length_unit", "vertical_datum", "reference_elevation")
    discharge_fields = ("discharge_unit", "source_discharge_unit", "low_discharge_warning_threshold")
    depth = {
        "properties": {
            "source_length_unit": length,
            "vertical_datum": _TEXT,
            "reference_elevation": _obj(
                value={"type": "string", "pattern": r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$"},
                unit=length,
                datum=_TEXT,
            ),
        },
        "required": ["source_length_unit"],
        "not": {"anyOf": [{"required": [key]} for key in discharge_fields]},
    }
    return [
        {
            "if": {"properties": {"quantity": {"enum": ["depth", "elevation"]}}, "required": ["quantity"]},
            "then": depth,
            "else": {
                "required": ["discharge_unit"],
                "not": {"anyOf": [{"required": [key]} for key in length_fields]},
            },
        },
        {
            "if": {"properties": {"quantity": _const("elevation")}, "required": ["quantity"]},
            "then": {"required": ["vertical_datum", "reference_elevation"]},
            "else": {"not": {"anyOf": [{"required": [key]} for key in length_fields[1:]]}},
        },
    ]


def _model(spec: catalog.WorkflowSpec, *, unified: bool) -> _Schema:
    fields = _source(spec)
    optional: _Schema = {"low_discharge_warning_threshold": _POSITIVE}
    conditions: _Schema = {}
    if not spec.exposure:
        optional["source_discharge_unit"] = _UNIT
        optional["quantity"] = _const("discharge")
        if spec.supports_depth:
            optional.update(
                discharge_unit=fields.pop("discharge_unit"),
                quantity={"enum": ["discharge", "depth", "elevation"]},
                source_length_unit={},
                vertical_datum={},
                reference_elevation={},
            )
            conditions["allOf"] = _csv_quantity_conditions()
    if spec.method == "deterministic":
        optional["bootstrap"] = _obj(
            replications={"type": "integer", "minimum": 1, "maximum": 100000},
            seed=_SEED,
            confidence=_LEVEL,
            maximum_failure_fraction={"type": "number", "minimum": 0, "exclusiveMaximum": 1},
            endpoint_tolerance=_POSITIVE,
        )
    else:
        fields.update(prior=_prior(spec), precision=_precision(spec))
        if spec.route != "flat_lognormal":
            fields.update(sampling=_sampling(), proposal=_proposal(spec))
        if spec.route in ("shared_rating", "exposure_rating") and spec.schema not in (
            catalog.EXPOSURE_RATING_SCHEMA,
            catalog.FAMILY_EXPOSURE_RATING_SCHEMA,
            catalog.ADDITIONAL_EXPOSURE_RATING_SCHEMA,
        ):
            fields["rating"] = _rating(exposure=spec.exposure, pooled=False)
    if not unified:
        fields["schema_version"] = _const(spec.schema)
        if spec.method == "deterministic":
            fields["non_exceedance_probabilities"] = {**_array(_LEVEL), "uniqueItems": True}
        else:
            fields["outputs"] = _outputs(spec)
    variants = _variants(spec)
    if spec.schema in (catalog.EXPOSURE_RATING_SCHEMA, catalog.MARKED_HISTORY_SCHEMA):
        supplied = fields.pop("prior")
        regional = _prior(catalog.workflow_for(catalog.REGIONAL_EXPOSURE_SCHEMA))
        variants = [
            {**variant, **law}
            for variant in variants
            for law in ({"prior": supplied}, {"prior": regional, "independent_regional_training": _const(True)})
        ]
    if len(variants) == 1:
        fields.update(variants[0])
        return {**_obj(**fields), "properties": {**fields, **optional}, **conditions}
    # Only the selected estimator may contribute its variant-specific fields.
    branches = [{"properties": variant, "required": list(variant)} for variant in variants]

    return {
        "type": "object",
        "properties": {**fields, **optional},
        "required": list(fields),
        "oneOf": branches,
        "unevaluatedProperties": False,
        **conditions,
    }


def settings_schema(workflow: str, *, unified: bool = False) -> dict[str, object]:
    """Return a standalone Draft 2020-12 schema for a single installed workflow."""
    spec = catalog.workflow_for(workflow)
    model = _model(spec, unified=unified)
    request = (
        _obj(schema_version=_const("ffa-fit/2"), workflow=_const(workflow), model=model, outputs=_outputs(spec))
        if unified
        else model
    )
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": spec.label,
        "description": "Structural checks only. Use ffa validate for source binding, ordered probabilities, coordinate dimensions and model-specific constraints.",
        **request,
    }
