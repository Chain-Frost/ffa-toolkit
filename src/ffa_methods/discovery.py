"""Offline workflow discovery from the same catalogue and resources used for fitting."""

import json
from collections.abc import Iterator
from dataclasses import dataclass
from hashlib import sha256
from typing import cast

from ffa_methods.report_schema import WORKFLOWS, WorkflowSpec, normalize_fit_settings, workflow_for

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


def fit_distribution(settings: dict[str, object], spec: WorkflowSpec) -> str:
    if len(spec.distributions) == 1:
        return spec.distributions[0]
    tokens = str(settings.get("family") or settings.get("estimator")).replace("lognormal", "ln").split("_")
    for name in spec.distributions:
        if name in tokens:
            return name
    msg = f"unrecognised example distribution for {spec.schema}"
    raise ValueError(msg)


# Original CSV settings predate the source hash. Pair them with the documented examples.
_CSV_BY_ROUTE = {
    "fixed_gev": "fixed-gev",
    "selected_gev": "selected-h",
    "ordinary": "ordinary",
    "fixed_shape": "bayesian-fixed-shape",
}


def _csv_example(spec: WorkflowSpec, name: str, settings: dict[str, object]) -> str:
    if spec.route == "lognormal":
        stem = "bayesian-censored" if settings.get("source_format") == "classified_systematic_csv" else "bayesian-fixed"
    elif spec.route == "additional":
        stem = "bayesian-fixed-shape" if settings.get("source_format") == "year_ams_csv" else "bayesian-additional"
    elif spec.route == "shape":
        if spec.distributions == ("gp",):
            stem = name.removesuffix("-settings.json")
        else:
            stem = "ordinary" if settings.get("source_format") == "year_ams_csv" else "bayesian-shape"
    else:
        if spec.route not in _CSV_BY_ROUTE:
            msg = f"no matching CSV for {name}"
            raise ValueError(msg)
        stem = _CSV_BY_ROUTE[spec.route]
    return f"{stem}-ams.csv"


@dataclass(frozen=True, slots=True)
class Template:
    source: str
    settings: str
    workflow: str
    distribution: str
    method: str
    estimator: str


def available_templates(
    files: dict[str, bytes], *, workflow: str | None, distribution: str | None, method: str | None
) -> list[Template]:
    if workflow is not None:
        workflow_for(workflow)
    templates: list[Template] = []
    by_hash = {sha256(data).hexdigest(): name for name, data in files.items()}
    for name, data in files.items():
        if not name.endswith(".json") or name.endswith("-template.json"):
            continue
        raw: object = json.loads(data)
        if not isinstance(raw, dict):
            msg = f"expected an object in {name}"
            raise TypeError(msg)
        settings = normalize_fit_settings(cast(dict[str, object], raw))
        if "estimator" not in settings:
            continue
        spec = workflow_for(settings.get("schema_version"))
        if workflow and workflow != spec.schema:
            continue
        family = fit_distribution(settings, spec)
        if (method and spec.method != method) or (distribution and family != distribution):
            continue
        digest = settings.get("source_sha256")
        source = by_hash.get(str(digest)) if digest is not None else _csv_example(spec, name, settings)
        if source is None or source not in files:
            msg = f"missing source for bundled example {name}"
            raise ValueError(msg)
        templates.append(Template(source, name, spec.schema, family, spec.method, str(settings["estimator"])))
    return templates


def example_pairs(
    examples: dict[str, bytes], distribution: str | None, method: str | None
) -> Iterator[tuple[str, str]]:
    """Return compatible input and settings names for each selected template."""
    for t in available_templates(examples, workflow=None, distribution=distribution, method=method):
        yield t.source, t.settings
