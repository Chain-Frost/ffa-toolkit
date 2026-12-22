"""Installed FFA CLI: offline guidance and explicitly configured mathematical fits."""

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from ffa_methods import __version__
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
            "selected-H GEV and parametric bootstrap. Explicit lognormal and fixed- or bounded-shape GEV/LP3 "
            "Bayesian fits are available, including fixed-location/fixed-shape GEV/LP3 scale-only fits. "
            "GEV and LP3 allow fixed or estimated scale and location with bounded estimated shape. "
            "Gumbel and fixed-location, fixed-shape annual-maximum GP support classified exposure and "
            "shared rating separately or together for measured periods within one epoch each. Systematic GP fits also allow estimated location or shape. "
            "Fixed- or estimated-log-SD lognormal fits support explicit classified historical/grouped exposure "
            "or systematic shared rating, including combined measured exposure and shared rating with complete epoch "
            "membership. Fixed-shape estimated-scale GEV/LP3 support shared rating with systematic or classified exposure. "
            "Undated historical peaks require explicit complete detection and reporting probabilities with fixed or estimated log-SD. "
            "Disjoint regional Gaussian priors support fixed- and estimated-scale lognormal fits "
            "with systematic or classified exposure. Explicit ARR zero-threshold and positive-threshold fixed-log-SD LN/LP3 fits are available. "
            "Exact positive systematic lognormal records admit explicitly named analytic flat-prior fits. "
            "Low-flow screening and analyst-approved censor adoption are separate commands."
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
    fit_parser.add_argument("--ams", required=True, type=Path, metavar="ANNUAL_OBSERVATIONS_SOURCE")
    fit_parser.add_argument(
        "--settings",
        required=True,
        type=Path,
        metavar="SETTINGS_JSON",
        help="Explicit fit settings; optional low_discharge_warning_threshold in declared units (default 0.001 m3/s).",
    )
    fit_parser.add_argument("--output", required=True, type=Path, metavar="NEW_REPORT_DIRECTORY")
    fit_parser.add_argument(
        "--frequency-report", action="store_true", help="Add static frequency SVG, coordinate CSV and HTML report"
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
    except (ValueError, FileExistsError) as exc:
        parser.error(str(exc))
    except OSError as exc:
        print(f"ffa: example I/O failure: {exc}", file=sys.stderr)
        return 1
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    """Return 0 on success, 2 for invalid inputs, 1 for IO/broken resources."""
    parser = make_parser()
    args = parser.parse_args(argv)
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
    if args.command in ("fit", "screen-low-flow", "adopt-low-flow"):
        from ffa_methods import cli_calculations  # noqa: PLC0415 - keep offline commands independent of SciPy startup

        if args.command == "fit":
            return cli_calculations.run_fit(args, parser)
        return cli_calculations.run_low_flow(args, parser)
    parser.error("no command selected; use --help")
    return 2  # Unreachable: parser.error raises SystemExit.
