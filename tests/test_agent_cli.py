"""Integration contract for machine-readable discovery, preflight and analysis."""

import json
from hashlib import sha256
from pathlib import Path
from typing import Any

import pytest

from ffa_methods.cli import main
from ffa_methods.discovery import available_templates
from ffa_methods.guidance import read_examples
from ffa_methods.templates import initialise

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


def _invoke(capsys: pytest.CaptureFixture[str], *args: str, status: int = 0) -> dict[str, Any]:
    fmt = [] if args[0] == "schema" else ["--format", "json"]
    assert main([*args, *fmt]) == status
    io = capsys.readouterr()
    assert not io.err
    reply: dict[str, Any] = json.loads(io.out)
    if status:
        assert reply["ok"] is False
        assert reply["schema_version"] == "ffa-error/1"
    return reply


def test_template_to_comparison(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    target = tmp_path / "demo with spaces"
    template = _invoke(
        capsys,
        "init",
        "--method",
        "deterministic",
        "--distribution",
        "gumbel",
        "--output",
        str(target),
        "--unified",
        "--non-exceedance",
        "0.5",
        "0.9",
    )
    schema = _invoke(capsys, "schema", "--workflow", template["workflow"], "--unified")
    assert schema["properties"]["workflow"]["const"] == template["workflow"]
    raw = target / template["source"]
    settings = target / template["settings"]
    assert raw.read_bytes() == (EXAMPLES / "ordinary-ams.csv").read_bytes()
    assert json.loads(settings.read_bytes())["schema_version"] == "ffa-fit/2"
    source = _invoke(capsys, "inspect", "--ams", str(raw))
    assert template["workflow"] in source["candidate_workflows"]
    args = ["--ams", str(raw), "--settings", str(settings), "--frequency-report"]
    validation = _invoke(capsys, "validate", *args)
    assert validation["input_sha256"] == source["source_sha256"] == sha256(raw.read_bytes()).hexdigest()
    assert validation["settings_sha256"] == sha256(settings.read_bytes()).hexdigest()
    assert validation["informative_year_count"] == 3
    assert validation["fit_performed"] is False
    assert validation["warnings"][0]["code"] == "rare_probability"
    first = _invoke(capsys, "fit", *args, "--output", str(tmp_path / "a"))
    second = _invoke(
        capsys,
        "fit",
        "--ams",
        str(raw),
        "--settings",
        str(EXAMPLES / "ordinary-ln2-settings.json"),
        "--output",
        str(tmp_path / "b"),
    )
    assert first["status"] == second["status"] == "fitted"
    report = _invoke(capsys, "compare", first["results"], str(tmp_path / "b"))
    assert report["input_sha256"] == source["source_sha256"]
    assert [r["snapshot_status"] for r in report["reports"]] == ["unverified", "verified"]
    assert len(report["rows"]) == 2
    for row in report["rows"]:
        assert row["match"] == "complete"
        assert row["differences_from_first"][1] == row["values"][1] - row["values"][0]
    refusal = _invoke(capsys, "fit", *args, "--output", str(tmp_path / "a"), status=2)
    assert refusal["error"]["code"] == "output_exists"


def test_every_template_preserves_bytes(tmp_path: Path) -> None:
    files = read_examples()
    templates = available_templates(files, workflow=None, distribution=None, method=None)
    for i, template in enumerate(templates):
        path = tmp_path / str(i)
        result = initialise(files, templates, path, example=template.settings, unified=False, probabilities=None)
        assert result["synthetic"] is True
        assert (path / template.settings).read_bytes() == files[template.settings]
        assert (path / template.source).read_bytes() == files[template.source]


def test_ambiguous_selector_lists_exact_choices(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    options = ["--distribution", "gp", "--method", "deterministic"]
    assert main(["examples", *options, "--format=json"]) == 0
    listing: list[dict[str, str]] = json.loads(capsys.readouterr().out)
    target = tmp_path / "no-output"
    reply = _invoke(capsys, "init", *options, "--output", str(target), status=2)
    assert reply["error"]["code"] == "ambiguous_template"
    assert reply["error"]["choices"] == [item["settings"] for item in listing]
    assert not target.exists()


@pytest.mark.parametrize(
    ("argv", "code"),
    [
        (["validate"], "invalid_arguments"),
        (["schema", "--workflow", "unknown"], "unsupported_workflow"),
        (["inspect", "--ams", str(EXAMPLES / "ordinary-settings.json")], "invalid_source"),
        (["compare", str(EXAMPLES / "ordinary-settings.json")], "invalid_comparison"),
        (
            ["validate", "--ams", str(EXAMPLES / "ordinary-ams.csv"), "--settings", str(EXAMPLES / "ordinary-ams.csv")],
            "invalid_settings",
        ),
        (
            [
                "validate",
                "--ams",
                str(EXAMPLES / "bayesian-shared-rating-ams.csv"),
                "--settings",
                str(EXAMPLES / "bayesian-shared-rating-gev.json"),
                "--frequency-report",
            ],
            "plot_unsupported",
        ),
        (
            [
                "validate",
                "--ams",
                str(EXAMPLES / "ordinary-settings.json"),
                "--settings",
                str(EXAMPLES / "ordinary-settings.json"),
            ],
            "invalid_inputs",
        ),
    ],
)
def test_machine_failures(argv: list[str], code: str, capsys: pytest.CaptureFixture[str]) -> None:
    assert _invoke(capsys, *argv, status=2)["error"]["code"] == code


def test_io_and_invalid_templates_leave_no_output(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    missing = str(tmp_path / "missing")
    assert _invoke(capsys, "inspect", "--ams", missing, status=1)["error"]["code"] == "io_error"
    for example, code in (("unknown", "template_not_found"), ("ordinary-settings.json", "invalid_template")):
        result = _invoke(
            capsys, "init", "--example", example, "--output", missing, "--non-exceedance", "0.9", "0.8", status=2
        )
        assert result["error"]["code"] == code
    assert not list(tmp_path.iterdir())


def test_modified_grid_and_source_binding(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    dest = tmp_path / "fit"
    template = _invoke(
        capsys,
        "init",
        "--example",
        "classified-exposure-settings.json",
        "--output",
        str(dest),
        "--non-exceedance",
        "0.6",
        "0.95",
    )
    request = dest / template["settings"]
    assert json.loads(request.read_bytes())["outputs"]["non_exceedance_probabilities"] == [0.6, 0.95]
    source = dest / template["source"]
    source.write_bytes(source.read_bytes() + b" ")
    result = _invoke(capsys, "validate", "--ams", str(source), "--settings", str(request), status=2)
    assert result["error"]["code"] == "invalid_inputs"


@pytest.mark.parametrize("command", ["validate", "fit"])
def test_unknown_unified_workflow_has_stable_error(
    command: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    settings = tmp_path / "settings.json"
    settings.write_text('{"schema_version":"ffa-fit/2","workflow":"unknown","model":{},"outputs":{}}', encoding="utf-8")
    output = ["--output", str(tmp_path / "out")] if command == "fit" else []
    result = _invoke(
        capsys, command, "--ams", str(EXAMPLES / "ordinary-ams.csv"), "--settings", str(settings), *output, status=2
    )
    assert result["error"]["code"] == "unsupported_workflow"


@pytest.mark.parametrize(
    ("source", "settings"),
    [
        ("bayesian-censored-ams.csv", "bayesian-censored-settings.json"),
        ("bayesian-shared-rating-ams.csv", "bayesian-shared-rating-gev.json"),
    ],
)
def test_plot_eligibility_error_matches_in_validation_and_fit(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], source: str, settings: str
) -> None:
    args = ("--ams", str(EXAMPLES / source), "--settings", str(EXAMPLES / settings))
    assert _invoke(capsys, "validate", *args)["ok"] is True
    target = tmp_path / "unsupported-plot"
    validation = _invoke(capsys, "validate", *args, "--frequency-report", status=2)
    fit = _invoke(capsys, "fit", *args, "--frequency-report", "--output", str(target), status=2)
    assert validation["error"] == fit["error"]
    assert fit["error"]["code"] == "plot_unsupported"
    assert not target.exists()


def test_fit_receipt_and_reports_carry_the_nonphysical_warning(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    settings = json.loads((EXAMPLES / "ordinary-settings.json").read_bytes())
    settings["non_exceedance_probabilities"] = [0.001, 0.9]
    config = tmp_path / "settings.json"
    config.write_text(json.dumps(settings), encoding="utf-8")
    args = (
        "--ams",
        str(EXAMPLES / "ordinary-ams.csv"),
        "--settings",
        str(config),
        "--frequency-report",
    )
    target = tmp_path / "json-fit"
    receipt = _invoke(capsys, "fit", *args, "--output", str(target))
    saved = json.loads(Path(receipt["results"]).read_bytes())
    assert saved["results"][0]["value"] < 0
    assert receipt["warnings"] == saved["warnings"]
    assert receipt["warning_details"] == saved["warning_details"]
    warnings = [w["message"] for w in receipt["warning_details"] if w["code"] == "nonphysical_discharge"]
    assert len(warnings) == 1
    message = warnings[0]
    assert saved["warnings"].count(message) == 1
    assert saved["formatter_notice"] not in receipt["warnings"]
    assert (target / "report.txt").read_text(encoding="utf-8").count(message) == 1
    assert (target / "report.html").read_text(encoding="utf-8").count(message) == 1
    assert main(["fit", *args, "--output", str(tmp_path / "text-fit")]) == 0
    assert capsys.readouterr().err.count(message) == 1
