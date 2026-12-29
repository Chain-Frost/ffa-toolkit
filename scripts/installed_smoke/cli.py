"""Installed help resources, example exports and agent commands."""

import json
from pathlib import Path
from typing import Any
from zipfile import ZipFile

from .common import invoke, timed


def check_installed_method_pages(console: Path, output: Path, env: dict[str, str]) -> None:
    """Require all declared offline method pages in the installed wheel."""
    for method_id in (
        "mgb-low-flow-screen",
        "legacy-zero-threshold",
        "censored-historical-likelihood",
        "correlated-rating-error",
        "quantile-estimands",
        "importance-sampling-reference",
        "lh-moments-gev",
        "l-moments",
        "frequency-plots",
    ):
        page = invoke(
            [str(console), "explain", method_id, "--format", "markdown"],
            cwd=output,
            env=env,
            expected_code=0,
            encoding="utf-8",
        )
        # These original pages also remain readable in the legacy Western code page.
        page.stdout.encode("cp1252")
        if not page.stdout.startswith("# ") or f"Method ID:** `{method_id}`" not in page.stdout:
            msg = f"installed wheel has missing or incorrect offline technical page: {method_id}"
            raise RuntimeError(msg)
    invoke([str(console), "explain", "--format", "markdown"], cwd=output, env=env, expected_code=2)
    for method_id in ("gev", "lp3", "lognormal", "gumbel", "generalised-pareto"):
        page = invoke(
            [str(console), "explain", method_id, "--format", "markdown"],
            cwd=output,
            env=env,
            expected_code=0,
            encoding="utf-8",
        )
        if not page.stdout.startswith("# WP03") or "Γ" not in page.stdout:
            msg = f"installed wheel lacks the shared distribution guidance for {method_id}"
            raise RuntimeError(msg)
    invoke(
        [str(console), "explain", "annual-maxima-observations", "--format", "markdown"],
        cwd=output,
        env=env,
        expected_code=2,
    )

    manual = invoke([str(console), "manual"], cwd=output, env=env, expected_code=0)
    if not manual.stdout.startswith("<!doctype html>") or 'id="examples"' not in manual.stdout:
        msg = "installed wheel lacks the offline HTML method manual"
        raise RuntimeError(msg)


def check_exported_examples(console: Path, output: Path, env: dict[str, str], wheel: Path) -> Path:
    """Exercise the public export command and check every bundled example byte."""
    listing = invoke([str(console), "examples"], cwd=output, env=env, expected_code=0)
    destination = output / "examples"
    args = [str(console), "examples", "--output", str(destination)]
    invoke(args, cwd=output, env=env, expected_code=0)
    prefix = "ffa_methods/resources/examples/"
    with ZipFile(wheel) as archive:
        expected = {
            name.removeprefix(prefix): archive.read(name)
            for name in archive.namelist()
            if name.startswith(prefix) and not name.endswith("/")
        }
        inventory = archive.read("ffa_methods/resources/example-inventory.txt").decode("utf-8")
    bindings = {fields[0]: fields[1] for line in inventory.splitlines() if len(fields := line.split()) > 1}
    templates = invoke([str(console), "examples", "--format", "json"], cwd=output, env=env, expected_code=0)
    discovered: list[dict[str, str]] = json.loads(templates.stdout)
    if len(discovered) != len(bindings) or {item["settings"]: item["source"] for item in discovered} != bindings:
        msg = "installed fit template sources differ from the reviewed example inventory"
        raise RuntimeError(msg)
    listing_lines = listing.stdout.splitlines()
    listed = {line.strip().split()[0] for line in listing_lines if line.startswith("  ")}
    invoke(args, cwd=output, env=env, expected_code=2)
    exported = {path.name: path.read_bytes() for path in destination.iterdir()}
    if not expected or listed != set(expected) or exported != expected:
        msg = "installed example listing/export differs from bundled wheel resources"
        raise RuntimeError(msg)
    for name in expected:
        if name.endswith("-template.json") and f"  {name} (template; analyst input required)" not in listing_lines:
            msg = f"installed example listing lacks analyst-input template label: {name}"
            raise RuntimeError(msg)
    print(f"Installed listing and export match all {len(expected)} approved example files", flush=True)
    return destination


@timed
def check_agent_commands(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise discovery, template validation and comparison using the installed wheel."""

    def read(*args: str, status: int = 0) -> dict[str, Any]:
        return json.loads(invoke([str(console), *args], cwd=output, env=env, expected_code=status).stdout)

    workflow = "ffa-ordinary-lmoments/1"
    guide = invoke([str(console), "agent-usage"], cwd=output, env=env, expected_code=0)
    schema = read("schema", "--workflow", workflow, "--unified")
    template = read(
        "init", "--example", "ordinary-settings.json", "--unified", "--output", "starter", "--format", "json"
    )
    source = read("inspect", "--ams", "starter/ordinary-ams.csv", "--format", "json")
    receipt = read(
        "validate",
        "--ams",
        "starter/ordinary-ams.csv",
        "--settings",
        "starter/ordinary-settings.json",
        "--format",
        "json",
    )
    comparison = read("compare", "gumbel-frequency-report", "ln2-frequency-report", "--format", "json")
    bad = read("validate", "--format", "json", status=2)
    if (
        not guide.stdout.strip()
        or schema["properties"]["workflow"]["const"] != workflow
        or template["workflow"] != workflow
        or workflow not in source["candidate_workflows"]
        or source["source_sha256"] != receipt["input_sha256"]
        or receipt["fit_performed"] is not False
        or comparison["input_sha256"] != receipt["input_sha256"]
        or len(comparison["rows"]) != 2
        or bad["error"]["code"] != "invalid_arguments"
    ):
        msg = "installed agent commands disagree on the ordinary example"
        raise RuntimeError(msg)
