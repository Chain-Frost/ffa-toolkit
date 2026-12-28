"""CLI entry point for the DWER daily maximum extraction utility."""

import argparse
from pathlib import Path

from ffa_methods.cli_support import CommandError, emit_json


def add_convert_dwer_parser(
    commands: "argparse._SubParsersAction[argparse.ArgumentParser]",  # pyright: ignore[reportPrivateUsage]
) -> None:
    parser = commands.add_parser(
        "convert-dwer", allow_abbrev=False, help="Extract per-station annual peak candidates from a DWER cross-tab"
    )
    parser.add_argument("--input", type=Path, required=True, metavar="DWER_EXPORT")
    parser.add_argument("--worksheet", help="Exact worksheet name for XLSX input")
    parser.add_argument(
        "--water-year-start-month", type=int, required=True, metavar="MONTH", help="Month number (1 for calendar year)"
    )
    parser.add_argument("--year-label", choices=("start", "end"), required=True)
    parser.add_argument("--station", action="append", metavar="SITE_REF", help="Repeat to select multiple sites")
    parser.add_argument("--first-year", type=int, metavar="YYYY", help="First included water-year label")
    parser.add_argument("--last-year", type=int, metavar="YYYY", help="Last included water-year label")
    parser.add_argument("--station-names", type=Path, metavar="MAP_JSON", help="Optional JSON object from IDs to names")
    parser.add_argument("--output", type=Path, required=True, metavar="NEW_DIRECTORY")
    parser.add_argument("--format", choices=("text", "json"), default="text")


def run_convert_dwer(args: argparse.Namespace) -> int:
    from ffa_methods.dwer_conversion import Selection, WaterYear, convert_dwer  # noqa: PLC0415

    try:
        summary = convert_dwer(
            args.input,
            args.output,
            WaterYear(args.water_year_start_month, args.year_label),
            worksheet=args.worksheet,
            selection=Selection(tuple(args.station or ()), args.first_year, args.last_year),
            station_names=args.station_names,
        )
    except ValueError as exc:
        raise CommandError(str(exc), code="invalid_inputs") from exc
    if args.format == "json":
        emit_json({"schema_version": "ffa-dwer-summary/1", "ok": True, "output": str(args.output), **summary})
    else:
        print(
            f"Exported {summary['stations_exported']} of {summary['stations_selected']} stations and "
            f"{summary['years_exported']} annual peak candidates to {args.output}."
        )
        print(
            f"{summary['years_partial']} partial, {summary['years_incomplete']} incomplete, "
            f"{summary['years_missing']} missing and {summary['years_zero']} zero-peak years. "
            f"{summary['warning_count']} warnings, {summary['conflict_days']} unresolved station/date conflicts, "
            f"{summary['unresolved_row_count']} unassigned input rows. See dwer-extraction.json."
        )
    return 0
