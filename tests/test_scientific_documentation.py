"""Exercise the scoped internal scientific documentation pilot in normal CI."""

import subprocess
import sys
from collections.abc import Callable, Iterator
from importlib import import_module
from pathlib import Path
from typing import Protocol, cast

import pytest

from scripts.ci_changes import DOCTEST_MODULES

ROOT = Path(__file__).resolve().parents[1]


class _Validate(Protocol):
    def __call__(self, name: str, /) -> dict[str, list[tuple[str, str]]]: ...


validate = cast("_Validate", import_module("numpydoc.validate").validate)

# Keep these checks limited to the callables listed below.
CHECKS = frozenset(
    {
        "GL06",
        "GL07",
        "GL08",
        "PR01",
        "PR02",
        "PR03",
        "PR04",
        "PR05",
        "PR06",
        "PR07",
        "PR08",
        "PR09",
        "PR10",
        "RT01",
        "RT02",
        "RT03",
        "RT04",
        "RT05",
        "YD01",
        "SA02",
        "SA03",
        "SA04",
    }
)


def _validation_errors(name: str) -> list[tuple[str, str]]:
    """Return only errors in the scoped policy."""
    return [error for error in validate(name)["errors"] if error[0] in CHECKS]


@pytest.mark.parametrize(
    "name",
    [
        "distributions.gev_xi_to_scipy_c",
        "distributions.pearson3_probabilities",
        "estimators.gev_lh.fit_gev_lh",
        "likelihood.prepare_likelihood",
        "likelihood.log_likelihood",
        "importance_sampling.independent_importance_sample",
        "bayesian_outputs.predictive_quantile",
        "bayesian_outputs.PosteriorEvaluator.probability",
        "bayesian_outputs.PosteriorEvaluator.probabilities",
        "bayesian_outputs.PosteriorEvaluator.quantiles",
    ],
)
def test_scientific_parameters_and_returns(name: str) -> None:
    assert not _validation_errors(f"ffa_methods.{name}")


def test_scientific_examples() -> None:
    # Keep doctest collection separate from application entry points and the main test suite.
    subprocess.run(  # noqa: S603 - fixed interpreter and explicitly reviewed modules
        [
            sys.executable,
            "-m",
            "pytest",
            "--doctest-modules",
            *DOCTEST_MODULES,
        ],
        cwd=ROOT,
        check=True,
    )


def _value(amount: int, *, scale: int) -> int:
    """Scale an amount.

    Parameters
    ----------
    amount : int
        Original amount.
    scale : int
        Positive multiplier.

    Returns
    -------
    int
        Scaled amount.

    See Also
    --------
    _values : Yield successive amounts.
    """
    return amount * scale


def _values() -> Iterator[int]:
    """Yield successive amounts.

    Yields
    ------
    int
        The next amount.
    """
    yield 1


def _side_effect() -> None:
    """Document a function that has no result."""
    return


@pytest.mark.parametrize("function", [_value, _values, _side_effect])
def test_docstring_check_accepts_applicable_sections(function: Callable[..., object]) -> None:
    assert not _validation_errors(f"{__name__}.{function.__name__}")


def test_docstring_check_reports_missing_docstring(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(_value, "__doc__", None)
    assert [code for code, _ in _validation_errors(f"{__name__}._value")] == ["GL08"]


@pytest.mark.filterwarnings("ignore:^Unknown section Results in the docstring of _value:UserWarning")
@pytest.mark.parametrize(
    ("name", "original", "replacement", "expected"),
    [
        ("_value", "Returns\n    -------", "Results\n    -------", {"GL06", "RT01"}),
        ("_value", "amount : int", "other : int", {"PR01", "PR02"}),
        (
            "_value",
            "amount : int\n        Original amount.\n    scale : int\n        Positive multiplier.",
            "scale : int\n        Positive multiplier.\n    amount : int\n        Original amount.",
            {"PR03"},
        ),
        ("_value", "amount : int", "amount", {"PR04"}),
        ("_value", "amount : int", "amount : integer.", {"PR05", "PR06"}),
        ("_value", "        Original amount.\n", "", {"PR07"}),
        ("_value", "Original amount.", "original amount", {"PR08", "PR09"}),
        ("_value", "amount : int", "amount:int", {"PR10"}),
        ("_value", "    Returns\n    -------\n    int\n        Scaled amount.\n\n", "", {"RT01"}),
        ("_value", "    int\n        Scaled amount.", "    result : int\n        Scaled amount.", {"RT02"}),
        ("_value", "        Scaled amount.\n", "", {"RT03"}),
        ("_value", "Scaled amount.", "scaled amount", {"RT04", "RT05"}),
        (
            "_value",
            "    See Also\n    --------",
            "    Notes\n    -----\n    Text.\n\n    See Also\n    --------",
            {"GL07"},
        ),
        ("_value", "Yield successive amounts.", "yield successive amounts", {"SA02", "SA03"}),
        ("_value", "_values : Yield successive amounts.", "_values", {"SA04"}),
        ("_values", "    Yields\n    ------\n    int\n        The next amount.\n", "", {"YD01"}),
    ],
)
def test_docstring_check_reports_malformed_sections(
    monkeypatch: pytest.MonkeyPatch,
    name: str,
    original: str,
    replacement: str,
    expected: set[str],
) -> None:
    function = _value if name == "_value" else _values
    docstring = function.__doc__
    assert docstring is not None
    assert original in docstring
    monkeypatch.setattr(function, "__doc__", docstring.replace(original, replacement, 1))
    assert expected <= {code for code, _ in _validation_errors(f"{__name__}.{name}")}
