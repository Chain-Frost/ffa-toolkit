"""Select comparator seeds and report test timings and scientific receipts."""

import os
from collections import defaultdict
from pathlib import Path
from time import perf_counter

import pytest

_STARTED = pytest.StashKey[float]()
_VALIDATION_MODULES = frozenset(
    {
        "test_contracts.py",
        "test_settings_schema.py",
        "test_bayesian_validation.py",
        "test_deterministic_validation.py",
    }
)


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--validation-first",
        action="store_true",
        help="Schedule quick input, schema and contract checks before fitting models.",
    )
    parser.addoption(
        "--routine-comparators",
        action="store_true",
        default=False,
        help="Run only seed 87 in the shared comparator fixture; default pytest retains both original seeds.",
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    """Prioritise validation without splitting the suite or disturbing order within each group."""
    if config.getoption("--validation-first"):
        items.sort(key=lambda item: item.path.name not in _VALIDATION_MODULES)


def _comparator_seeds(config: pytest.Config) -> tuple[int, ...]:
    if config.getoption("--routine-comparators") is True:
        return (87,)
    return (51, 87)


@pytest.fixture
def issue13_seeds(request: pytest.FixtureRequest) -> tuple[int, ...]:
    """Use the existing WP06 seed for routine checks and both seeds for qualification."""
    return _comparator_seeds(request.config)


def pytest_collection_finish(session: pytest.Session) -> None:
    """Each xdist worker collects the same suite. Publish the seed schedule once."""
    worker = os.environ.get("PYTEST_XDIST_WORKER")
    if worker not in (None, "gw0") or (worker is None and session.config.getoption("numprocesses", default=None)):
        return
    items = session.items
    config = session.config
    count = sum(isinstance(item, pytest.Function) and "issue13_seeds" in item.fixturenames for item in items)
    seeds = ", ".join(str(seed) for seed in _comparator_seeds(config))
    summary = f"Comparator seed schedule for {count} collected cases: {seeds}"
    _write_summary(summary)
    if worker is None:
        reporter = config.pluginmanager.get_plugin("terminalreporter")
        if isinstance(reporter, pytest.TerminalReporter):
            reporter.write_line(summary)


def _write_summary(summary: str) -> None:
    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path:
        with Path(summary_path).open("a", encoding="utf-8") as output:
            output.write(summary + "\n\n")


def pytest_sessionstart(session: pytest.Session) -> None:
    session.config.stash[_STARTED] = perf_counter()


def pytest_sessionfinish(session: pytest.Session) -> None:
    if hasattr(session.config, "workerinput"):
        return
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


def pytest_terminal_summary(terminalreporter: pytest.TerminalReporter) -> None:
    """Sum setup, call and teardown across workers, including unsuccessful cases."""
    if hasattr(terminalreporter.config, "workerinput"):
        return
    # Worker stdout is not forwarded by xdist. Test properties reach the controller.
    seconds: defaultdict[str, float] = defaultdict(float)
    for reports in terminalreporter.stats.values():
        for report in reports:
            if not isinstance(report, pytest.TestReport):
                continue
            seconds[report.nodeid.partition("::")[0]] += report.duration
            if report.when == "call":
                for name, value in report.user_properties:
                    if name == "comparator_receipt":
                        terminalreporter.write_line(str(value))
    if not seconds:
        return
    title = "Pytest module time (summed worker seconds, including setup and teardown)"
    terminalreporter.write_sep("-", title)
    rows = sorted(seconds.items(), key=lambda pair: (-pair[1], pair[0]))
    for module, duration in rows[:10]:
        terminalreporter.write_line(f"{duration:8.2f}s  {module}")
    table = ["| Test module | Seconds |", "| --- | ---: |"]
    table.extend(f"| `{module}` | {duration:.2f} |" for module, duration in rows)
    _write_summary("\n".join([f"### {title}", "", *table]))
