"""Shared machine-readable CLI responses and command failures."""

import argparse
import json
from typing import NoReturn


class CommandError(ValueError):
    """Give callers a stable category independent of human-readable wording."""

    def __init__(self, message: str, *, code: str, **details: object) -> None:
        super().__init__(message)
        self.code = code
        self.details = details


class JsonArgumentParser(argparse.ArgumentParser):
    """Keep invalid JSON-mode invocations on the same output channel."""

    def error(self, message: str) -> NoReturn:
        raise CommandError(message, code="invalid_arguments")


def emit_json(document: object) -> None:
    """Use strict JSON and ASCII escapes even on legacy Windows consoles."""
    print(json.dumps(document, allow_nan=False, indent=2))


def emit_failure(code: str, message: str, **details: object) -> int:
    emit_json({"schema_version": "ffa-error/1", "ok": False, "error": {"code": code, "message": message, **details}})
    return 1 if code == "io_error" else 2
