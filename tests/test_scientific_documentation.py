"""Exercise the scoped internal scientific documentation pilot in normal CI."""

import subprocess
import sys
from importlib import import_module
from pathlib import Path
from typing import Protocol, cast

import pytest

from scripts.ci_changes import DOCTEST_MODULES

ROOT = Path(__file__).resolve().parents[1]
CHECKS = frozenset({"PR01", "PR02", "PR03", "RT03"})


class _Validate(Protocol):
    def __call__(self, name: str, /) -> dict[str, list[tuple[str, str]]]: ...


@pytest.mark.parametrize(
    "name",
    [
        "distributions.gev_xi_to_scipy_c",
        "distributions.pearson3_probabilities",
        "estimators.gev_lh.fit_gev_lh",
        "likelihood.log_likelihood",
        "importance_sampling.independent_importance_sample",
        "bayesian_outputs.predictive_quantile",
    ],
)
def test_scientific_parameters_and_returns(name: str) -> None:
    validate = cast("_Validate", import_module("numpydoc.validate").validate)
    errors = validate(f"ffa_methods.{name}")["errors"]
    assert not [error for error in errors if error[0] in CHECKS]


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
