"""Installed FFA CLI: offline guidance and explicitly configured mathematical fits."""

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from ffa_methods import __version__
from ffa_methods.bayesian_workflow import (
    ADDITIONAL_SCHEMA,
    BAYESIAN_SCHEMA,
    BAYESIAN_SCHEMAS,
    FIXED_SHAPE_SCHEMA,
    GP_SHAPE_SCHEMA,
    REGIONAL_LOGNORMAL_SCHEMA,
    SCALE_ONLY_SCHEMA,
    SHAPE_SCHEMA,
    SHARED_RATING_SCHEMA,
)
from ffa_methods.deterministic_workflow import ORDINARY_SCHEMA, SELECTION_FAILURE_PREFIX, calculate_from_bytes
from ffa_methods.discharge_advisory import WARNING_PREFIX
from ffa_methods.exposure_inputs import EXPOSURE_SETTINGS_SCHEMA
from ffa_methods.guidance import explain, method_manual, read_examples, references
from ffa_methods.low_flow_workflow import write_adoption_bundle, write_screening_bundle
from ffa_methods.report_schema import (
    ARR_POSITIVE_THRESHOLD_SCHEMA,
    ARR_THRESHOLD_SCHEMA,
    EXPOSURE_FAMILY_SCHEMA,
    EXPOSURE_RATING_SCHEMA,
    FAMILY_EXPOSURE_RATING_SCHEMA,
    FAMILY_RATING_SCHEMA,
    FLAT_LOGNORMAL_SCHEMA,
    MARKED_HISTORY_SCHEMA,
)
from ffa_methods.reporting import validate_output_path, write_report_bundle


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
            "Gumbel and GP annual-maximum Bayesian fits include explicitly fixed or estimated location and shape. "
            "Fixed- or estimated-log-SD lognormal fits support explicit classified historical/grouped exposure "
            "or systematic shared rating, including combined measured exposure and shared rating with complete epoch "
            "membership. Fixed-shape estimated-scale GEV/LP3 support shared rating with systematic or classified exposure. "
            "Undated historical peaks require explicit complete detection and reporting probabilities with fixed or estimated log-SD. "
            "Disjoint regional Gaussian priors are supported for estimated-scale "
            "systematic lognormal fits. Explicit ARR zero-threshold and positive-threshold fixed-log-SD LN/LP3 fits are available. "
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


def _run_low_flow(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    try:
        if args.command == "screen-low-flow":
            write_screening_bundle(args.ams.read_bytes(), args.settings.read_bytes(), args.output)
            print(f"Advisory independent screening only; no censoring applied. Reports: {args.output}")
        else:
            write_adoption_bundle(args.screening, args.decision.read_bytes(), args.output)
            print(f"Approved derived source; no fit executed. Reports: {args.output}")
    except (ValueError, TypeError, ArithmeticError, FileExistsError) as exc:
        parser.error(str(exc))
    except OSError as exc:
        print(f"ffa: low-flow I/O failure: {exc}", file=sys.stderr)
        return 1
    return 0


def _print_fit_advisories(warnings: Sequence[str]) -> None:
    for warning in warnings:
        if warning.startswith((WARNING_PREFIX, SELECTION_FAILURE_PREFIX)):
            print(f"ffa: {warning}", file=sys.stderr)


def _run_fit(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    try:
        raw_ams = args.ams.read_bytes()
        raw_settings = args.settings.read_bytes()
        validate_output_path(args.output)
        result, settings = calculate_from_bytes(raw_ams, raw_settings, frequency_report=args.frequency_report)
        source_inputs = (
            (raw_ams, raw_settings)
            if args.frequency_report or settings["schema_version"] in (ORDINARY_SCHEMA, *BAYESIAN_SCHEMAS)
            else None
        )
        paths = write_report_bundle(
            result,
            args.output,
            settings=settings,
            source_inputs=source_inputs,
            frequency_report=args.frequency_report,
        )
    except (ValueError, TypeError, OverflowError, FileExistsError) as exc:
        parser.error(str(exc))
    except OSError as exc:
        print(f"ffa: fit I/O failure: {exc}", file=sys.stderr)
        return 1
    _print_fit_advisories(result.warnings)
    if settings.get("bootstrap_status") == "refused":
        detail = settings["bootstrap_refusal_detail"]
        if settings.get("bootstrap_refusal_code") == "failure_fraction" and any(
            warning.startswith(SELECTION_FAILURE_PREFIX) for warning in result.warnings
        ):
            detail = "bootstrap failure criterion exceeded. Intervals refused"
        print(f"ffa: {detail}. Point fit and attempt ledger: {paths[0].parent}", file=sys.stderr)
        return 2
    mode = {
        BAYESIAN_SCHEMA: "lognormal Bayesian",
        FLAT_LOGNORMAL_SCHEMA: "analytic lognormal with an explicit flat prior",
        ARR_POSITIVE_THRESHOLD_SCHEMA: "ARR positive-threshold LN/LP3 Bayesian",
        ARR_THRESHOLD_SCHEMA: "ARR zero-threshold LN/LP3 Bayesian",
        SHAPE_SCHEMA: "bounded-shape Bayesian",
        GP_SHAPE_SCHEMA: "bounded-shape GP annual-maximum Bayesian",
        FIXED_SHAPE_SCHEMA: "fixed-shape GEV/LP3 Bayesian",
        SCALE_ONLY_SCHEMA: "fixed-location and fixed-shape GEV/LP3 Bayesian",
        ADDITIONAL_SCHEMA: "Gumbel/GP annual-maximum Bayesian",
        MARKED_HISTORY_SCHEMA: (
            "estimated-log-SD marked historical lognormal Bayesian"
            if settings.get("fixed_log_sd") is None
            else "fixed-log-SD marked historical lognormal Bayesian"
        ),
        EXPOSURE_SETTINGS_SCHEMA: "classified exposure lognormal Bayesian",
        EXPOSURE_FAMILY_SCHEMA: "fixed-shape GEV/LP3 classified exposure Bayesian",
        FAMILY_RATING_SCHEMA: "fixed-shape GEV/LP3 shared-rating Bayesian",
        SHARED_RATING_SCHEMA: "shared-rating lognormal Bayesian",
        FAMILY_EXPOSURE_RATING_SCHEMA: "combined classified exposure and shared-rating GEV/LP3 Bayesian",
        EXPOSURE_RATING_SCHEMA: "combined classified exposure and shared-rating lognormal Bayesian",
        REGIONAL_LOGNORMAL_SCHEMA: "supplied regional-prior lognormal Bayesian",
    }.get(str(settings["schema_version"]), "deterministic")
    print(f"Independent {mode} mathematical fit only — not native Flike-qualified. Reports: {paths[0].parent}")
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
    if args.command in ("screen-low-flow", "adopt-low-flow"):
        return _run_low_flow(args, parser)
    if args.command == "fit":
        return _run_fit(args, parser)
    parser.error("no command selected; use --help")
    return 2  # Unreachable: parser.error raises SystemExit.
