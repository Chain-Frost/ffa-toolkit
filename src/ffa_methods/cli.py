"""Installed FFA CLI: offline guidance and explicitly configured mathematical fits."""

import argparse
import sys
from collections.abc import Sequence
from dataclasses import asdict
from pathlib import Path

from ffa_methods import __version__
from ffa_methods.ams_qa_cli import add_ams_qa_commands, run_ams_qa
from ffa_methods.cli_support import CommandError, JsonArgumentParser, emit_failure, emit_json
from ffa_methods.discovery import DISTRIBUTIONS, METHODS, available_templates, capabilities
from ffa_methods.dwer_cli import add_convert_dwer_parser, run_convert_dwer
from ffa_methods.guidance import agent_usage, explain, method_manual, read_examples, references
from ffa_methods.output_path import validate_output_path
from ffa_methods.report_schema import UnsupportedWorkflowError
from ffa_methods.templates import initialise


def make_parser(*, machine: bool = False) -> argparse.ArgumentParser:
    """Expose only validated, explicit-settings mathematical calculations."""
    parser_type: type[argparse.ArgumentParser] = JsonArgumentParser if machine else argparse.ArgumentParser
    parser = parser_type(
        prog="ffa",
        allow_abbrev=False,
        description="FFA Toolkit: independent flood frequency analysis CLI.",
        epilog=(
            "Explicit settings for complete positive annual maxima support fixed-H GEV and ordinary L-moment fits, "
            "selected-H GEV and parametric bootstrap. Use ffa capabilities for Bayesian and deterministic "
            "options, ffa examples for inputs and ffa validate to check a request before fitting."
        ),
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__} (legacy target: Flike 5.0.306.0; file 3.10)",
    )
    commands = parser.add_subparsers(dest="command", required=False, parser_class=parser_type)
    explain_parser = commands.add_parser(
        "explain",
        allow_abbrev=False,
        help="Read packaged method guidance and recorded qualification status",
        description="Show offline guidance; a registered method is not proof of legacy qualification.",
    )
    explain_parser.add_argument("method_id", nargs="?", help="registered method ID; omit to list all entries")
    explain_parser.add_argument("--format", choices=("text", "json", "markdown"), default="text", dest="output_format")
    commands.add_parser("manual", allow_abbrev=False, help="Write the offline HTML method manual to standard output")
    examples_parser = commands.add_parser(
        "examples", allow_abbrev=False, help="List or export the bundled synthetic examples and templates"
    )
    catalogue = commands.add_parser(
        "capabilities", allow_abbrev=False, help="List supported fit workflows and plot eligibility"
    )
    commands.add_parser("agent-usage", allow_abbrev=False, help="Print the offline AGENT_USAGE.md guide")
    schema = commands.add_parser("schema", allow_abbrev=False, help="Export the JSON Schema for one fit workflow")
    schema.add_argument("--workflow", required=True, metavar="SCHEMA_ID")
    schema.add_argument("--format", choices=("json",), default="json")
    init = commands.add_parser(
        "init", allow_abbrev=False, help="Prepare one validated synthetic source and settings pair"
    )
    init.add_argument(
        "--example", metavar="SETTINGS_FILENAME", help="Exact bundled template name from examples --format json"
    )
    init.add_argument("--output", type=Path, required=True, metavar="NEW_DIRECTORY")
    init.add_argument(
        "--non-exceedance",
        nargs="+",
        type=float,
        metavar="F",
        help="Set increasing non-exceedance fractions 0 < F < 1 (0.99 for 1%% AEP)",
    )
    for command in (init, examples_parser):
        command.add_argument("--workflow", metavar="SCHEMA_ID")
    for command in (schema, init):
        command.add_argument("--unified", action="store_true", help="Use the ffa-fit/2 settings format")
    inspect = commands.add_parser(
        "inspect", allow_abbrev=False, help="Summarise source records and suggest candidate workflows"
    )
    inspect.add_argument("--ams", type=Path, required=True, metavar="SOURCE")
    compare = commands.add_parser(
        "compare", allow_abbrev=False, help="Compare compatible numerical reports against the first"
    )
    compare.add_argument("reports", type=Path, nargs="+", metavar="REPORT")
    for command in (catalogue, examples_parser, init):
        command.add_argument("--distribution", choices=DISTRIBUTIONS, type=str.lower)
        command.add_argument("--method", choices=METHODS, type=str.lower)
    examples_parser.add_argument(
        "--output", type=Path, metavar="NEW_DIRECTORY", help="Copy exact example bytes into a new directory"
    )
    references_parser = commands.add_parser(
        "references",
        allow_abbrev=False,
        help="Read the bundled scientific and software reference register offline",
    )
    references_parser.add_argument("source_key", nargs="?", help="optional citation key, e.g. ARR3 or WANG1997")
    fit_parser = commands.add_parser(
        "fit",
        allow_abbrev=False,
        help="Fit explicit deterministic or configured Bayesian mathematics (unqualified)",
        description="Requires explicit JSON settings and admitted annual observations; see ffa explain quantile-estimands.",
    )
    validate = commands.add_parser(
        "validate", allow_abbrev=False, help="Check fit inputs without inference or file creation"
    )
    for command in (validate, fit_parser, examples_parser, catalogue, init, inspect, compare):
        command.add_argument("--format", choices=("text", "json"), default="text")
    fit_parser.add_argument("--output", required=True, type=Path, metavar="NEW_REPORT_DIRECTORY")
    for command in (fit_parser, validate):
        command.add_argument("--ams", required=True, type=Path, metavar="ANNUAL_OBSERVATIONS_SOURCE")
        command.add_argument(
            "--settings",
            required=True,
            type=Path,
            metavar="SETTINGS_JSON",
            help="Explicit fit settings; optional low_discharge_warning_threshold in declared units (default 0.001 m3/s).",
        )
        command.add_argument(
            "--frequency-report",
            action="store_true",
            help="Request static frequency SVG, coordinate CSV and HTML report checks",
        )
    screen_parser = commands.add_parser(
        "screen-low-flow", allow_abbrev=False, help="Run independent advisory low-flow screening"
    )
    screen_parser.add_argument("--ams", required=True, type=Path)
    screen_parser.add_argument("--settings", required=True, type=Path)
    screen_parser.add_argument("--output", required=True, type=Path)
    adopt_parser = commands.add_parser(
        "adopt-low-flow", allow_abbrev=False, help="Prepare an explicitly approved paired-censor likelihood source"
    )
    adopt_parser.add_argument("--screening", required=True, type=Path)
    adopt_parser.add_argument("--decision", required=True, type=Path)
    adopt_parser.add_argument("--output", required=True, type=Path)
    add_ams_qa_commands(commands)
    add_convert_dwer_parser(commands)
    return parser


def _run_examples(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    examples = read_examples()
    if args.command == "init" or args.format == "json" or args.workflow or args.method or args.distribution:
        templates = available_templates(
            examples, workflow=args.workflow, distribution=args.distribution, method=args.method
        )
        if args.command == "init":
            result = initialise(
                examples,
                templates,
                args.output,
                example=args.example,
                unified=args.unified,
                probabilities=args.non_exceedance,
            )
            if args.format == "json":
                emit_json(result)
            else:
                print(f"Synthetic template in {args.output}. Review assumptions and run inside that directory.")
                print(f"ffa validate --ams {result['source']} --settings {result['settings']}")
            return 0
        if args.format == "json":
            if args.output is not None:
                parser.error("use --format json to list templates or --output to export them")
            emit_json([asdict(template) for template in templates])
            return 0
        pairs = [(item.source, item.settings) for item in templates]
    else:
        pairs = None
    return _export_examples(args, parser, examples, pairs)


def _export_examples(
    args: argparse.Namespace,
    parser: argparse.ArgumentParser,
    examples: dict[str, bytes],
    pairs: list[tuple[str, str]] | None,
) -> int:
    try:
        if pairs is not None:
            if not pairs:
                parser.error("no matching fit examples")
            if args.output is None:
                for source, settings in pairs:
                    print(
                        f"ffa fit --ams {source} --settings {settings} --output {settings.removesuffix('.json')}-report"
                    )
                return 0
            selected = {name for pair in pairs for name in pair}
            examples = {name: data for name, data in examples.items() if name in selected}
        if args.output is None:
            print("Bundled synthetic example files (not engineering defaults):")
            for name in examples:
                suffix = " (template; analyst input required)" if name.endswith("-template.json") else ""
                print(f"  {name}{suffix}")
            print("Export with: ffa examples --output NEW_DIRECTORY")
        else:
            target = validate_output_path(args.output)
            target.mkdir()
            for name, content in examples.items():
                with (target / name).open("xb") as stream:
                    stream.write(content)
            print(f"Exported {len(examples)} example files to {target}. Templates require analyst input.")
    except (ValueError, TypeError, FileExistsError) as exc:
        parser.error(str(exc))
    except OSError as exc:
        print(f"ffa: example I/O failure: {exc}", file=sys.stderr)
        return 1
    return 0


def _run_analysis_tool(args: argparse.Namespace) -> int:
    if args.command == "schema":
        from ffa_methods.settings_schema import settings_schema  # noqa: PLC0415

        emit_json(settings_schema(args.workflow, unified=args.unified))
        return 0
    if args.command == "inspect":
        from ffa_methods.inspection import inspect_source, render_inspection  # noqa: PLC0415

        report = inspect_source(args.ams.read_bytes())
        if args.format == "text":
            print(render_inspection(report))
            return 0
    else:
        from ffa_methods.comparison import compare_reports, render_comparison  # noqa: PLC0415

        report = compare_reports(args.reports)
        if args.format == "text":
            print(render_comparison(report))
            return 0
    emit_json(report)
    return 0


def _dispatch(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    if args.command in ("screen-ams", "adopt-ams-review"):
        return run_ams_qa(args)
    if args.command == "convert-dwer":
        return run_convert_dwer(args)
    if args.command in ("schema", "inspect", "compare"):
        return _run_analysis_tool(args)
    if args.command == "agent-usage":
        sys.stdout.buffer.write(agent_usage().encode("utf-8"))
        return 0
    if args.command in ("explain", "references", "manual"):
        return _guidance(args, parser)
    if args.command == "capabilities":
        print(capabilities(args.distribution, args.method, as_json=args.format == "json"))
        return 0
    if args.command in ("examples", "init"):
        return _run_examples(args, parser)
    if args.command is None:
        parser.error("no command selected; use --help")
    from ffa_methods import cli_calculations  # noqa: PLC0415 - avoid SciPy startup for offline guidance

    handler = {"validate": cli_calculations.run_validate, "fit": cli_calculations.run_fit}.get(
        args.command, cli_calculations.run_low_flow
    )
    return handler(args, parser)


def _guidance(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    if args.command == "manual":
        sys.stdout.buffer.write(method_manual().encode("utf-8"))
        return 0
    try:
        content = (
            explain(args.method_id, output_format=args.output_format)
            if args.command == "explain"
            else references(args.source_key)
        )
    except LookupError as exc:
        parser.error(str(exc))
    if args.command == "explain" and args.output_format == "markdown":
        sys.stdout.buffer.write(content.encode("utf-8"))
    else:
        print(content, end="")
    return 0


def _machine_request(argv: list[str]) -> bool:
    # Argument syntax errors also need a JSON response before argparse can return a namespace.
    if argv and argv[0] == "schema":
        return True
    return any(
        arg == "--format=json" or (arg == "--format" and argv[i + 1 : i + 2] == ["json"]) for i, arg in enumerate(argv)
    )


def main(argv: Sequence[str] | None = None) -> int:
    """Return 0 on success, 2 for invalid inputs, 1 for IO/broken resources."""
    tokens = list(sys.argv[1:] if argv is None else argv)
    machine = _machine_request(tokens)
    parser = make_parser(machine=machine)
    try:
        if machine and sum(t == "--format" or t.startswith("--format=") for t in tokens) > 1:
            parser.error("provide --format only once")
        args = parser.parse_args(tokens)
        return _dispatch(args, parser)
    except (TypeError, ValueError, ArithmeticError, FileExistsError, RecursionError) as exc:
        if not machine:
            parser.error(str(exc))
        if isinstance(exc, CommandError):
            return emit_failure(exc.code, str(exc), **exc.details)
        if isinstance(exc, UnsupportedWorkflowError):
            return emit_failure("unsupported_workflow", str(exc))
        if isinstance(exc, FileExistsError):
            return emit_failure("output_exists", str(exc))
        code = {
            "init": "invalid_template",
            "schema": "unsupported_workflow",
            "inspect": "invalid_source",
            "compare": "invalid_comparison",
            "examples": "invalid_template",
        }.get(tokens[0], "invalid_inputs")
        return emit_failure(code, str(exc))
    except OSError as exc:
        if machine:
            return emit_failure("io_error", str(exc))
        print(f"ffa: {exc}", file=sys.stderr)
        return 1
