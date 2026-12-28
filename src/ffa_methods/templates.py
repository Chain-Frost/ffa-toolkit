"""Select one synthetic fit explicitly and export its paired source and settings."""

import json
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import cast

from ffa_methods.cli_support import CommandError
from ffa_methods.discovery import Template
from ffa_methods.output_path import validate_output_path
from ffa_methods.report_schema import normalize_fit_settings


def _settings(data: bytes, *, unified: bool, probabilities: list[float] | None) -> bytes:
    if not unified and probabilities is None:
        return data
    model = normalize_fit_settings(json.loads(data))
    workflow = model.pop("schema_version")
    outputs = (
        cast(dict[str, object], model.pop("outputs"))
        if "outputs" in model
        else {"non_exceedance_probabilities": model.pop("non_exceedance_probabilities")}
    )
    if probabilities is not None:
        outputs["non_exceedance_probabilities"] = probabilities
    request = {"schema_version": "ffa-fit/2", "workflow": workflow, "model": model, "outputs": outputs}
    result = request if unified else normalize_fit_settings(request)
    return (json.dumps(result, indent=2, allow_nan=False) + "\n").encode()


def initialise(
    files: dict[str, bytes],
    templates: list[Template],
    output: Path,
    *,
    example: str | None,
    unified: bool,
    probabilities: list[float] | None,
) -> dict[str, object]:
    """Never select a parameterisation by ordering, or rebind priors to real inputs."""
    from ffa_methods.deterministic_workflow import validate_from_bytes  # noqa: PLC0415 - offline listings need no SciPy

    matches = [t for t in templates if (t.quantity == "discharge" if example is None else t.settings == example)]
    if not matches:
        msg = "No matching fit template. Use ffa examples --format json to list choices."
        raise CommandError(msg, code="template_not_found")
    if len(matches) != 1:
        choices = [t.settings for t in matches]
        msg = "Choose one template with --example from " + ", ".join(choices)
        raise CommandError(msg, code="ambiguous_template", choices=choices)
    template = matches[0]
    target = validate_output_path(output)
    source = files[template.source]
    settings = _settings(files[template.settings], unified=unified, probabilities=probabilities)
    validate_from_bytes(source, settings)
    with TemporaryDirectory(dir=target.parent) as folder:
        staging = Path(folder) / "template"
        staging.mkdir()
        (staging / template.source).write_bytes(source)
        (staging / template.settings).write_bytes(settings)
        validate_output_path(target)
        staging.rename(target)
    return {
        "schema_version": "ffa-template/1",
        "ok": True,
        "synthetic": True,
        **asdict(template),
        "directory": str(target),
        "unified": unified,
    }
