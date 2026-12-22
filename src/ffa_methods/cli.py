"""Installed FFA CLI: offline guidance and explicitly configured mathematical fits."""

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from ffa_methods import __version__
from ffa_methods.discovery import DISTRIBUTIONS, METHODS, capabilities, example_pairs
from ffa_methods.guidance import explain, method_manual, read_examples, references
from ffa_methods.output_path import validate_output_path


def make_parser() -> argparse.ArgumentParser:
    """Expose only validated, explicit-settings mathematical calculations."""
    parser = argparse.ArgumentParser(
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
    commands = parser.add_subparsers(dest="command", required=False)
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
    catalogue.add_argument("--format", choices=("text", "json"), default="text")
    for command in (catalogue, examples_parser):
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
    return parser


def _run_examples(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    try:
        examples = read_examples()
        if args.method or args.distribution:
            pairs = list(example_pairs(examples, args.distribution, args.method))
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


def main(argv: Sequence[str] | None = None) -> int:
    """Return 0 on success, 2 for invalid inputs, 1 for IO/broken resources."""
    parser = make_parser()
    args = parser.parse_args(argv)
    if args.command == "capabilities":
        print(capabilities(args.distribution, args.method, as_json=args.format == "json"))
        return 0
    if args.command == "examples":
        return _run_examples(args, parser)
    if args.command == "manual":
        try:
            sys.stdout.buffer.write(method_manual().encode("utf-8"))
        except (OSError, TypeError, ValueError) as exc:
            print(f"ffa: failed to write packaged method manual: {exc}", file=sys.stderr)
            return 1
        return 0
    if args.command in ("explain", "references"):
        try:
            content = (
                explain(args.method_id, output_format=args.output_format)
                if args.command == "explain"
                else references(args.source_key)
            )
            print(content, end="")
        except LookupError as exc:
            parser.error(str(exc))
        except (OSError, TypeError, ValueError) as exc:
            print(f"ffa: failed to read packaged method guidance: {exc}", file=sys.stderr)
            return 1
        return 0
    if args.command in ("fit", "validate", "screen-low-flow", "adopt-low-flow"):
        from ffa_methods import cli_calculations  # noqa: PLC0415 - keep offline commands independent of SciPy startup

        handler = {
            "validate": cli_calculations.run_validate,
            "fit": cli_calculations.run_fit,
        }.get(args.command, cli_calculations.run_low_flow)
        return handler(args, parser)
    parser.error("no command selected; use --help")
    return 2  # Unreachable: parser.error raises SystemExit.
