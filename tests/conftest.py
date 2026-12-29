"""Select the routine or full synthetic scientific comparator scope."""

import os
from pathlib import Path
from time import perf_counter

import pytest

_STARTED = pytest.StashKey[float]()


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--routine-comparators",
        action="store_true",
        default=False,
        help="Run only seed 87 in the shared comparator fixture; default pytest retains both original seeds.",
    )


def _comparator_seeds(config: pytest.Config) -> tuple[int, ...]:
    if config.getoption("--routine-comparators") is True:
        return (87,)
    return (51, 87)


@pytest.fixture
def issue13_seeds(request: pytest.FixtureRequest) -> tuple[int, ...]:
    """Use the existing WP06 seed for routine checks and both seeds for qualification."""
    return _comparator_seeds(request.config)


def pytest_report_collectionfinish(config: pytest.Config, items: list[pytest.Item]) -> str:
    """Report the selected seeds and the actual number of collected fixture consumers."""
    count = sum(isinstance(item, pytest.Function) and "issue13_seeds" in item.fixturenames for item in items)
    seeds = ", ".join(str(seed) for seed in _comparator_seeds(config))
    summary = f"Comparator seed schedule for {count} collected cases: {seeds}"
    _write_summary(summary)
    return summary


def _write_summary(summary: str) -> None:
    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path:
        with Path(summary_path).open("a", encoding="utf-8") as output:
            output.write(summary + "\n\n")


def pytest_sessionstart(session: pytest.Session) -> None:
    session.config.stash[_STARTED] = perf_counter()


def pytest_sessionfinish(session: pytest.Session) -> None:
    elapsed = perf_counter() - session.config.stash[_STARTED]
    summary = f"Pytest elapsed time: {elapsed:.1f} s"
    if (
        elapsed > 480
        and session.config.getoption("--routine-comparators")
        and os.environ.get("GITHUB_EVENT_NAME")
        in {
            "pull_request",
            "push",
        }
    ):
        summary += " (above the 8-minute routine pytest advisory level)"
    _write_summary(summary)
