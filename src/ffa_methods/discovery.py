"""Offline workflow discovery from the same catalogue and resources used for fitting."""

import json
from collections.abc import Iterator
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


def _example_distribution(settings: dict[str, object], spec: WorkflowSpec) -> str:
    if len(spec.distributions) == 1:
        return spec.distributions[0]
    tokens = str(settings.get("family", settings["estimator"])).replace("lognormal", "ln").split("_")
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


def example_pairs(
    examples: dict[str, bytes], distribution: str | None, method: str | None
) -> Iterator[tuple[str, str]]:
    """Yield each runnable fit with its original input, excluding templates and decisions."""
    by_hash = {sha256(data).hexdigest(): name for name, data in examples.items()}
    for name, data in examples.items():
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
        if (method and spec.method != method) or (
            distribution and _example_distribution(settings, spec) != distribution
        ):
            continue
        digest = settings.get("source_sha256")
        source = by_hash.get(str(digest)) if digest is not None else _csv_example(spec, name, settings)
        if source is None or source not in examples:
            msg = f"missing source for bundled example {name}"
            raise ValueError(msg)
        yield source, name
