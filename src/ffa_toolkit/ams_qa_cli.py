"""Installed argument and output handling for AMS QA."""

import argparse
from pathlib import Path

from ffa_toolkit.cli_support import emit_json


def add_ams_qa_commands(
    commands: "argparse._SubParsersAction[argparse.ArgumentParser]",  # pyright: ignore[reportPrivateUsage]
) -> None:
    screen = commands.add_parser(
        "screen-ams", allow_abbrev=False, help="Review annual maxima against hydrological evidence"
    )
    screen.add_argument("--ams", type=Path, required=True)
    screen.add_argument("--evidence", type=Path)
    adopt = commands.add_parser(
        "adopt-ams-review", allow_abbrev=False, help="Adopt explicitly approved AMS QA dispositions"
    )
    adopt.add_argument("--review", type=Path, required=True)
    adopt.add_argument("--decision", type=Path, required=True)
    adopt.add_argument("--derive", action="store_true", help="Also write a validated classified exposure source")
    for command in (screen, adopt):
        command.add_argument("--output", type=Path, required=True)
        command.add_argument("--format", choices=("text", "json"), default="text")


def run_ams_qa(args: argparse.Namespace) -> int:
    from ffa_toolkit.ams_qa import (  # noqa: PLC0415
        ADOPTION_SCHEMA,
        REVIEW_SCHEMA,
        write_adoption_bundle,
        write_review_bundle,
    )

    output = Path(args.output)
    if args.command == "screen-ams":
        evidence = None if args.evidence is None else Path(args.evidence).read_bytes()
        report_hash = write_review_bundle(Path(args.ams).read_bytes(), evidence, output)
        schema = REVIEW_SCHEMA
        message = "Advisory hydrological review"
    else:
        report_hash = write_adoption_bundle(
            Path(args.review), Path(args.decision).read_bytes(), output, derive=args.derive
        )
        schema = ADOPTION_SCHEMA
        message = "Approved hydrological review"
    if args.format == "json":
        emit_json({"schema_version": schema, "ok": True, "output": str(output), "report_sha256": report_hash})
    else:
        print(f"{message} written to {output}")
    return 0
