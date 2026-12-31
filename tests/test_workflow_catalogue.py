"""Exercise the installed interface and every example without running inference for discovery."""

import json
from pathlib import Path
from typing import cast

import pytest

from ffa_toolkit.cli import main
from ffa_toolkit.deterministic_workflow import validate_from_bytes
from ffa_toolkit.discovery import DISTRIBUTIONS, example_pairs
from ffa_toolkit.guidance import read_examples
from ffa_toolkit.report_schema import WORKFLOWS, normalize_fit_settings, workflow_for


def unified(raw: bytes) -> bytes:
    model: dict[str, object] = json.loads(raw)
    workflow = model.pop("schema_version")
    outputs = (
        model.pop("outputs")
        if "outputs" in model
        else {"non_exceedance_probabilities": model.pop("non_exceedance_probabilities")}
    )
    return json.dumps(
        {"schema_version": "ffa-fit/2", "workflow": workflow, "model": model, "outputs": outputs}
    ).encode()


def test_all_fit_examples_validate_in_both_formats() -> None:
    files = read_examples()
    pairs = list(example_pairs(files, None, None))
    assert sorted(pairs) == sorted(pair for family in DISTRIBUTIONS for pair in example_pairs(files, family, None))
    seen: set[str] = set()
    for source, settings in pairs:
        raw = files[settings]
        document: dict[str, object] = json.loads(raw)
        spec = workflow_for(document["schema_version"])
        seen.add(spec.schema)
        assert spec.exposure == source.endswith(".json")
        adapted = unified(raw)
        assert normalize_fit_settings(json.loads(adapted)) == document
        counts = validate_from_bytes(files[source], raw)
        assert counts == validate_from_bytes(files[source], adapted)
        assert 0 < counts[1] <= counts[0]
    assert len(seen) == len(WORKFLOWS)


def test_legacy_example_rejects_structurally_valid_substitute_source() -> None:
    files = read_examples()
    substitute = files["bayesian-fixed-shape-ams.csv"]
    assert validate_from_bytes(substitute, files["ordinary-settings.json"])[1] > 0
    files["ordinary-ams.csv"] = substitute
    with pytest.raises(ValueError, match="source digest mismatch for bundled example"):
        list(example_pairs(files, None, None))


def test_capabilities_and_filtered_export(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["capabilities", "--distribution", "GEV", "--format", "json"]) == 0
    specs: list[dict[str, object]] = json.loads(capsys.readouterr().out)
    assert specs
    assert all("gev" in cast(list[str], row["distributions"]) for row in specs)
    args = ["examples", "--distribution", "gev", "--method", "deterministic"]
    assert main(args) == 0
    assert "ffa fit --ams fixed-gev-ams.csv --settings fixed-gev-settings.json" in capsys.readouterr().out
    target = tmp_path / "subset"
    assert main([*args, "--output", str(target)]) == 0
    assert not (target / "ordinary-settings.json").exists()
    assert (
        main(
            [
                "validate",
                "--ams",
                str(target / "fixed-gev-ams.csv"),
                "--settings",
                str(target / "fixed-gev-settings.json"),
            ]
        )
        == 0
    )
    assert "informative years" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("source", "settings"),
    [("ordinary-ams.csv", "ordinary-settings.json"), ("bayesian-flat-ams.csv", "bayesian-flat-fixed.json")],
)
def test_presentation_preserves_unified_request(tmp_path: Path, source: str, settings: str) -> None:
    files = read_examples()
    (tmp_path / source).write_bytes(files[source])
    destination = tmp_path
    for name, raw in (("original", files[settings]), ("adapted", unified(files[settings]))):
        (tmp_path / settings).write_bytes(raw)
        assert (
            main(
                [
                    "fit",
                    "--ams",
                    str(tmp_path / source),
                    "--settings",
                    str(tmp_path / settings),
                    "--output",
                    str(destination / name),
                    "--frequency-report",
                ]
            )
            == 0
        )
        assert (destination / name / "source-settings.json").read_bytes() == raw
    for file in ("results.csv", "frequency-coordinates.csv"):
        assert (destination / "original" / file).read_bytes() == (destination / "adapted" / file).read_bytes()


@pytest.mark.parametrize("field", ["outputs", "non_exceedance_probabilities", "schema_version"])
def test_unified_rejects_conflicting_fields(field: str) -> None:
    request: dict[str, object] = json.loads(unified(read_examples()["ordinary-settings.json"]))
    cast(dict[str, object], request["model"])[field] = None
    with pytest.raises(ValueError, match="redefine"):
        normalize_fit_settings(request)


@pytest.mark.parametrize(
    ("source", "settings"),
    [("ordinary-ams.csv", "ordinary-settings.json"), ("bayesian-flat-ams.csv", "bayesian-flat-fixed.json")],
)
@pytest.mark.parametrize(("field", "level"), [("aep_fraction", 0.1), ("aep_percent", 10), ("ey", 0.1), ("ari", 10)])
def test_frequency_fields_cannot_replace_non_exceedance(source: str, settings: str, field: str, level: float) -> None:
    files = read_examples()
    request: dict[str, object] = json.loads(unified(files[settings]))
    outputs = cast(dict[str, object], request["outputs"])
    del outputs["non_exceedance_probabilities"]
    outputs[field] = [level]
    with pytest.raises(ValueError, match="non_exceedance_probabilities"):
        validate_from_bytes(files[source], json.dumps(request).encode())
