"""Command handlers that need the numerical and reporting stack."""

import argparse
import sys
from collections.abc import Sequence
from hashlib import sha256
from pathlib import Path
from typing import cast

from ffa_methods.cli_support import emit_failure, emit_json
from ffa_methods.deterministic_workflow import (
    RECORD_CAUTION_PREFIX,
    SELECTION_FAILURE_PREFIX,
    calculate_from_bytes,
    parse_fit_settings,
    validate_request,
)
from ffa_methods.discharge_advisory import WARNING_PREFIX
from ffa_methods.low_flow_workflow import write_adoption_bundle, write_screening_bundle
from ffa_methods.output_path import validate_output_path
from ffa_methods.report_schema import (
    BAYESIAN_SCHEMAS,
    MARKED_HISTORY_SCHEMA,
    ORDINARY_SCHEMA,
    UnsupportedWorkflowError,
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
    except (UnsupportedWorkflowError, FileExistsError):
        raise
    except (ValueError, TypeError, ArithmeticError) as exc:
        if args.format == "json":
            return emit_failure("fit_refused", str(exc))
        parser.error(str(exc))
    except OSError as exc:
        if args.format == "json":
            return emit_failure("io_error", str(exc))
        print(f"ffa: fit I/O failure: {exc}", file=sys.stderr)
        return 1
    if args.format == "json":
        return _fit_receipt(paths[0].parent, settings, result.warnings)
    return _show_fit(paths[0].parent, settings, result.warnings)


def _show_fit(directory: Path, settings: dict[str, object], warnings: Sequence[str]) -> int:
    _print_fit_advisories(warnings)
    if settings.get("selection") == "no_pass":
        unavailable = settings.get("bootstrap_status") == "unavailable_without_selected_fit"
        detail = " Bootstrap could not run." if unavailable else ""
        print(
            f"ffa: No candidate passed the declared cutoff. No fitted quantiles.{detail} Candidate report: {directory}",
            file=sys.stderr,
        )
        return 2 if unavailable else 0
    if settings.get("bootstrap_status") == "refused":
        detail = settings["bootstrap_refusal_detail"]
        if settings.get("bootstrap_refusal_code") == "failure_fraction" and any(
            warning.startswith(SELECTION_FAILURE_PREFIX) for warning in warnings
        ):
            detail = "bootstrap failure criterion exceeded. Intervals refused"
        print(f"ffa: {detail}. Point fit and attempt ledger: {directory}", file=sys.stderr)
        return 2
    spec = workflow_for(settings["schema_version"])
    mode = spec.label if spec.method == "bayesian" else "deterministic"
    if spec.schema == MARKED_HISTORY_SCHEMA:
        mode = ("estimated" if settings.get("fixed_log_sd") is None else "fixed") + "-log-SD " + mode
    print(f"Independent {mode} mathematical fit only — not native Flike-qualified. Reports: {directory}")
    return 0


def _fit_receipt(directory: Path, settings: dict[str, object], warnings: Sequence[str]) -> int:
    """Preserve partial-result directories and the original fit exit semantics."""
    no_selection = settings.get("selection") == "no_pass"
    bootstrap = settings.get("bootstrap_status")
    refused = bootstrap in ("refused", "unavailable_without_selected_fit")
    artifact = str(directory / "results.json")
    if refused:
        detail = str(settings.get("bootstrap_refusal_detail", "No selected fit available for bootstrap"))
        return emit_failure(
            "bootstrap_refused",
            detail,
            results=artifact,
            warnings=warnings,
            reason=settings.get("bootstrap_refusal_code"),
            selection=settings.get("selection"),
        )
    emit_json(
        {
            "schema_version": "ffa-fit-receipt/1",
            "ok": True,
            "workflow": settings["schema_version"],
            "status": "no_selection" if no_selection else "fitted",
            "results": artifact,
            "warnings": warnings,
            "bootstrap_status": bootstrap,
        }
    )
    return 0


def _preflight_warnings(values: dict[str, object], declared: int, informative: int) -> list[dict[str, str]]:
    warnings: list[dict[str, str]] = []
    if informative < declared:
        warnings.append(
            {"code": "incomplete_record", "message": f"{declared - informative} declared years are uninformative."}
        )
    outputs = cast(dict[str, object], values.get("outputs", values))
    levels = cast(list[float], outputs.get("non_exceedance_probabilities", []))
    if informative and levels and levels[-1] > (informative - 1) / informative:
        warnings.append(
            {
                "code": "rare_probability",
                "message": "The rarest requested annual probability implies fewer than one expected exceedance over the informative years. Review uncertainty.",
            }
        )
    return warnings


def run_validate(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    """Use the same input binders as fitting. Never optimise, sample or publish."""
    failure = "invalid_settings"
    try:
        source = args.ams.read_bytes()
        settings = args.settings.read_bytes()
        values = parse_fit_settings(settings)
        spec = workflow_for(values.get("schema_version"))
        failure = "plot_unsupported" if args.frequency_report and spec.plot_refusal else "invalid_inputs"
        declared, informative = validate_request(source, values, frequency_report=args.frequency_report)
    except UnsupportedWorkflowError:
        raise
    except (ValueError, TypeError, ArithmeticError) as exc:
        if args.format == "json":
            return emit_failure(failure, str(exc))
        parser.error(str(exc))
    except OSError as exc:
        if args.format == "json":
            return emit_failure("io_error", str(exc))
        print(f"ffa: validation I/O failure: {exc}", file=sys.stderr)
        return 1
    if args.format == "json":
        emit_json(
            {
                "schema_version": "ffa-validation/1",
                "ok": True,
                "workflow": spec.schema,
                "estimator": values["estimator"],
                "fit_performed": False,
                "frequency_report": args.frequency_report,
                "declared_year_count": declared,
                "informative_year_count": informative,
                "input_sha256": sha256(source).hexdigest(),
                "settings_sha256": sha256(settings).hexdigest(),
                "warnings": _preflight_warnings(values, declared, informative),
            }
        )
    else:
        print(
            f"Inputs accepted. {declared} declared years, {informative} informative years. "
            "No fit performed. Numerical and fit-dependent checks remain."
        )
    return 0
