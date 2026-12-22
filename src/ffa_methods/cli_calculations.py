"""Command handlers that need the numerical and reporting stack."""

import argparse
import sys
from collections.abc import Sequence

from ffa_methods.deterministic_workflow import (
    RECORD_CAUTION_PREFIX,
    SELECTION_FAILURE_PREFIX,
    calculate_from_bytes,
    validate_from_bytes,
)
from ffa_methods.discharge_advisory import WARNING_PREFIX
from ffa_methods.low_flow_workflow import write_adoption_bundle, write_screening_bundle
from ffa_methods.output_path import validate_output_path
from ffa_methods.report_schema import (
    BAYESIAN_SCHEMAS,
    MARKED_HISTORY_SCHEMA,
    ORDINARY_SCHEMA,
    workflow_for,
)
from ffa_methods.reporting import write_report_bundle


def run_low_flow(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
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
        if warning.startswith((WARNING_PREFIX, SELECTION_FAILURE_PREFIX, RECORD_CAUTION_PREFIX)):
            print(f"ffa: {warning}", file=sys.stderr)


def run_fit(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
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
    if settings.get("selection") == "no_pass":
        unavailable = settings.get("bootstrap_status") == "unavailable_without_selected_fit"
        detail = " Bootstrap could not run." if unavailable else ""
        print(
            f"ffa: No candidate passed the declared cutoff. No fitted quantiles.{detail} Candidate report: {paths[0].parent}",
            file=sys.stderr,
        )
        return 2 if unavailable else 0
    if settings.get("bootstrap_status") == "refused":
        detail = settings["bootstrap_refusal_detail"]
        if settings.get("bootstrap_refusal_code") == "failure_fraction" and any(
            warning.startswith(SELECTION_FAILURE_PREFIX) for warning in result.warnings
        ):
            detail = "bootstrap failure criterion exceeded. Intervals refused"
        print(f"ffa: {detail}. Point fit and attempt ledger: {paths[0].parent}", file=sys.stderr)
        return 2
    spec = workflow_for(settings["schema_version"])
    mode = spec.label if spec.method == "bayesian" else "deterministic"
    if spec.schema == MARKED_HISTORY_SCHEMA:
        mode = ("estimated" if settings.get("fixed_log_sd") is None else "fixed") + "-log-SD " + mode
    print(f"Independent {mode} mathematical fit only — not native Flike-qualified. Reports: {paths[0].parent}")
    return 0


def run_validate(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    """Perform input checks only. Fit-dependent refusals remain possible."""
    try:
        declared, informative = validate_from_bytes(
            args.ams.read_bytes(), args.settings.read_bytes(), frequency_report=args.frequency_report
        )
    except (ValueError, TypeError, ArithmeticError) as exc:
        parser.error(str(exc))
    except OSError as exc:
        print(f"ffa: validation I/O failure: {exc}", file=sys.stderr)
        return 1
    print(
        f"Inputs accepted. {declared} declared years, {informative} informative years. "
        "No fit performed. Numerical and fit-dependent checks remain."
    )
    return 0
