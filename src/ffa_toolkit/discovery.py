"""Offline workflow discovery from the same catalogue and resources used for fitting."""

import json
from collections.abc import Iterator
from dataclasses import dataclass

from ffa_toolkit.guidance import read_example_entries
from ffa_toolkit.report_schema import WORKFLOWS, workflow_for
from ffa_toolkit.resource_inventory import fit_examples

DISTRIBUTIONS = sorted({name for spec in WORKFLOWS for name in spec.distributions})
METHODS = sorted({spec.method for spec in WORKFLOWS})


def capabilities(distribution: str | None, method: str | None, *, as_json: bool) -> str:
    """Report schema-level support without promising admission of individual records."""
    specs = [
        s
        for s in WORKFLOWS
        if (not distribution or distribution in s.distributions) and (not method or s.method == method)
    ]
    if as_json:
        return json.dumps(
            [
                {
                    "schema": s.schema,
                    "method": s.method,
                    "distributions": s.distributions,
                    "description": s.label,
                    "input_quantities": ["discharge", "depth", "elevation"] if s.supports_depth else ["discharge"],
                    "source": "json" if s.exposure else "csv",
                    "frequency_report": "unsupported" if s.plot_refusal else "conditional",
                    "reason": s.plot_refusal,
                }
                for s in specs
            ],
            indent=2,
        )
    lines = ["Workflow | Method | Distributions | Source | Frequency report | Description"]
    for spec in specs:
        source = "JSON" if spec.exposure else "CSV"
        plot = "unsupported" if spec.plot_refusal else "conditional"
        lines.append(
            f"{spec.schema} | {spec.method} | {', '.join(spec.distributions)} | {source} | {plot} | {spec.label}"
        )
    return "\n".join([*lines, "Run ffa validate with your source and settings to check input eligibility."])


@dataclass(frozen=True, slots=True)
class Template:
    source: str
    settings: str
    workflow: str
    distribution: str
    method: str
    estimator: str
    quantity: str


def available_templates(
    files: dict[str, bytes], *, workflow: str | None, distribution: str | None, method: str | None
) -> list[Template]:
    if workflow is not None:
        workflow_for(workflow)
    templates: list[Template] = []
    for name, source, settings in fit_examples(files, read_example_entries()):
        spec = workflow_for(settings.get("schema_version"))
        if workflow and workflow != spec.schema:
            continue
        family = spec.fit_family(settings)
        if (method and spec.method != method) or (distribution and family != distribution):
            continue
        declaration = json.loads(files[source]) if spec.exposure else settings
        quantity = str(declaration.get("quantity", "discharge"))
        templates.append(Template(source, name, spec.schema, family, spec.method, str(settings["estimator"]), quantity))
    return templates


def example_pairs(
    examples: dict[str, bytes], distribution: str | None, method: str | None
) -> Iterator[tuple[str, str]]:
    """Return compatible input and settings names for each selected template."""
    for t in available_templates(examples, workflow=None, distribution=distribution, method=method):
        yield t.source, t.settings
