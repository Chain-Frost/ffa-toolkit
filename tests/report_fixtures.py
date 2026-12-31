"""Reusable fits of admitted examples for report and comparison tests."""

from collections.abc import Mapping
from functools import cache
from pathlib import Path
from types import MappingProxyType
from typing import NamedTuple

from ffa_toolkit.contracts import AnalysisResult
from ffa_toolkit.deterministic_workflow import calculate_from_bytes

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


class ExampleFit(NamedTuple):
    result: AnalysisResult
    settings: Mapping[str, object]
    source_inputs: tuple[bytes, bytes]


@cache
def fit_report_example(source: str, settings: str) -> ExampleFit:
    """Share the underlying fit while each test renders its own report or bundle."""
    raw = (EXAMPLES / source).read_bytes()
    config = (EXAMPLES / settings).read_bytes()
    result, recorded_settings = calculate_from_bytes(raw, config)
    return ExampleFit(result, MappingProxyType(recorded_settings), (raw, config))
