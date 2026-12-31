"""Keep exported request schemas aligned with actual bundled fit contracts."""

import json
from typing import cast

import pytest

from ffa_toolkit import report_schema as catalog
from ffa_toolkit.cli import main
from ffa_toolkit.discovery import example_pairs
from ffa_toolkit.guidance import read_examples
from ffa_toolkit.report_schema import WORKFLOWS, normalize_fit_settings
from ffa_toolkit.settings_schema import settings_schema


def _properties(schema: dict[str, object]) -> dict[str, dict[str, object]]:
    return cast(dict[str, dict[str, object]], schema["properties"])


def test_schema_matches_all_bundled_estimator_fields() -> None:
    files = read_examples()
    seen: set[str] = set()
    for _, name in example_pairs(files, None, None):
        values = normalize_fit_settings(json.loads(files[name]))
        workflow = str(values["schema_version"])
        seen.add(workflow)
        schema = settings_schema(workflow)
        required = set(cast(list[str], schema["required"]))
        assert required <= values.keys()
        fields = _properties(schema)
        assert fields["schema_version"] == {"const": workflow}
        # Pin estimator-specific fields without adding a JSON Schema engine to runtime dependencies.
        alternatives = cast(list[dict[str, object]], schema.get("oneOf", [schema]))
        estimators = [(fields | _properties(item))["estimator"] for item in alternatives]
        assert any(
            values["estimator"] in cast(list[object], prop.get("enum", [prop.get("const")])) for prop in estimators
        )
        assert any(
            set(cast(list[str], item["required"])) <= values.keys() <= fields.keys() | _properties(item).keys()
            for item in alternatives
        )
    assert seen == {spec.schema for spec in WORKFLOWS}


@pytest.mark.parametrize("unified", [False, True])
def test_schema_cli_round_trip(unified: bool, capsys: pytest.CaptureFixture[str]) -> None:
    for spec in WORKFLOWS:
        args = ["schema", "--workflow", spec.schema]
        if unified:
            args.append("--unified")
        assert main(args) == 0
        output = capsys.readouterr()
        assert not output.err
        schema: dict[str, object] = json.loads(output.out)
        assert schema == settings_schema(spec.schema, unified=unified)
        assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
        fields = _properties(schema)
        if unified:
            assert fields["schema_version"] == {"const": "ffa-fit/2"}
            assert fields["workflow"] == {"const": spec.schema}
            assert set(fields) == {"schema_version", "workflow", "model", "outputs"}
            model = _properties(fields["model"])
            assert "outputs" not in model
            assert "non_exceedance_probabilities" not in model
            assert "schema_version" not in model
        else:
            assert fields["schema_version"] == {"const": spec.schema}
            model = fields
        assert ("bootstrap" in model) == (spec.method == "deterministic")
        assert "low_discharge_warning_threshold" in model
        assert ("source_discharge_unit" in model) == (not spec.exposure)


def test_unknown_workflow_refused() -> None:
    with pytest.raises(ValueError, match="unsupported fit schema"):
        settings_schema("ffa-unknown/1")


def test_numerical_controls_have_physical_bounds() -> None:

    shape = _properties(settings_schema(catalog.SHAPE_SCHEMA))
    assert _properties(shape["proposal"])["gamma"]["minimum"] == 0.5**0.5
    rating = _properties(settings_schema(catalog.SHARED_RATING_SCHEMA))["rating"]
    scenarios = _properties(rating)["scenarios"]
    item = cast(dict[str, object], scenarios["items"])
    assert _properties(item)["weight"]["exclusiveMinimum"] == 0
    precision = _properties(settings_schema(catalog.BAYESIAN_SCHEMA))["precision"]
    alternatives = cast(list[dict[str, object]], precision["oneOf"])
    budget = next(_properties(v) for v in alternatives if "audit_seeds" in _properties(v))
    for key in ("maximum_total_draws", "maximum_scalar_evaluations", "minimum_side_count"):
        assert budget[key]["minimum"] == 1


def test_mixed_exposure_precision_and_independent_training() -> None:
    exposure = _properties(settings_schema(catalog.EXPOSURE_FAMILY_SCHEMA))
    choices = cast(list[dict[str, object]], exposure["precision"]["oneOf"])
    assert {"type": "null"} in choices
    assert any(_properties(item)["mode"] == {"const": "approximate_mcse"} for item in choices if "properties" in item)
    rated = settings_schema(catalog.EXPOSURE_RATING_SCHEMA)
    branches = cast(list[dict[str, object]], rated["oneOf"])
    for branch in branches:
        properties = _properties(branch)
        regional = _properties(properties["prior"])["mode"] == {"const": "regional"}
        assert ("independent_regional_training" in cast(list[str], branch["required"])) == regional
        if regional:
            assert properties["independent_regional_training"] == {"const": True}
