"""Shared command, timing and report assertions for installed smoke checks."""

import json
import os
import subprocess
from collections.abc import Callable
from dataclasses import dataclass, replace
from functools import wraps
from hashlib import sha256
from pathlib import Path
from time import perf_counter
from typing import Any, ParamSpec

_FREQUENCY_FILES = ("frequency.svg", "frequency-coordinates.csv", "report.html")


def report_total_time(elapsed: float) -> None:
    """Report the smoke duration and flag an overrun in the GitHub step summary."""
    print(f"smoke total including environment setup and cleanup: {elapsed:.2f}s", flush=True)
    if summary_path := os.environ.get("GITHUB_STEP_SUMMARY"):
        with Path(summary_path).open("a", encoding="utf-8") as summary:
            summary.write(f"Installed-wheel smoke including environment setup and cleanup took {elapsed:.2f}s.\n")
            if elapsed > 180:
                summary.write("\nAdvisory: installed-wheel smoke exceeded the 180s timing target.\n")


def invoke(
    command: list[str],
    *,
    cwd: Path,
    env: dict[str, str],
    expected_code: int,
    label: str | None = None,
    encoding: str | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run a fixed argument vector and report its elapsed wall time."""
    started = perf_counter()
    result = subprocess.run(command, check=False, text=True, encoding=encoding, capture_output=True, cwd=cwd, env=env)
    elapsed = perf_counter() - started
    if label is None:
        label = " ".join([Path(command[0]).name, *(arg.removeprefix(f"{cwd}{os.sep}") for arg in command[1:])])
    print(f"smoke {elapsed:.2f}s (exit {result.returncode}): {label}", flush=True)
    if result.returncode != expected_code:
        msg = (
            f"command failed: {command!r}; status={result.returncode}, "
            f"expected={expected_code}; stdout={result.stdout!r}; stderr={result.stderr!r}"
        )
        raise RuntimeError(msg)
    return result


_Args = ParamSpec("_Args")


def timed(check: Callable[_Args, None]) -> Callable[_Args, None]:
    """Include all processes, replays, refusals and assertions in each group time."""

    @wraps(check)
    def run(*args: _Args.args, **kwargs: _Args.kwargs) -> None:
        started = perf_counter()
        try:
            check(*args, **kwargs)
        finally:
            name = check.__name__.removeprefix("check_").removesuffix("_installed")
            print(f"smoke workflow {name} {perf_counter() - started:.2f}s", flush=True)

    return run


@dataclass(frozen=True, slots=True)
class FitCase:
    """One installed fit, with its expected source filename specified independently of production."""

    console: Path
    source: Path
    settings: Path
    destination: Path
    snapshot: str = "source-ams.csv"

    def invoke(self, env: dict[str, str], *, plotted: bool = False, expected_code: int = 0) -> None:
        args = [
            str(self.console),
            "fit",
            "--ams",
            str(self.source),
            "--settings",
            str(self.settings),
            "--output",
            str(self.destination),
        ]
        if plotted:
            args.append("--frequency-report")
        invoke(args, cwd=self.destination.parent, env=env, expected_code=expected_code)

    def run(self, env: dict[str, str], *, plotted: bool = False) -> dict[str, Any]:
        source, settings = self.source.read_bytes(), self.settings.read_bytes()
        self.invoke(env, plotted=plotted)
        report = json.loads((self.destination / "results.json").read_bytes())
        if (
            report["method_qualification"] != "not_established_by_formatter"
            or report["provenance"]["input_sha256"] != sha256(source).hexdigest()
            or report["provenance"]["settings_sha256"] != sha256(settings).hexdigest()
            or (self.destination / self.snapshot).read_bytes() != source
            or (self.destination / "source-settings.json").read_bytes() != settings
            or self.source.read_bytes() != source
            or self.settings.read_bytes() != settings
        ):
            msg = f"{self.destination.name} changed qualification, input bytes or source provenance"
            raise RuntimeError(msg)
        if plotted:
            require_frequency_files(self.destination, snapshot=self.snapshot)
        return report

    def check_replay(self, env: dict[str, str], replay: Path, *, plotted: bool = False) -> None:
        """Replay saved inputs without plotting and compare the complete plain bundle."""
        saved = replace(
            self,
            source=self.destination / self.snapshot,
            settings=self.destination / "source-settings.json",
            destination=replay,
        )
        saved.run(env)
        original = {
            item.name: item.read_bytes()
            for item in self.destination.iterdir()
            if not plotted or item.name not in _FREQUENCY_FILES
        }
        if original != {item.name: item.read_bytes() for item in replay.iterdir()}:
            msg = f"{self.destination.name} replay from saved inputs differs"
            raise RuntimeError(msg)

    def check_plot(self, env: dict[str, str], plotted: Path) -> None:
        replace(self, destination=plotted).run(env, plotted=True)
        for item in self.destination.iterdir():
            if item.read_bytes() != (plotted / item.name).read_bytes():
                msg = f"{self.destination.name} plot changed {item.name}"
                raise RuntimeError(msg)

    def check_plot_refused(self, env: dict[str, str], refused: Path) -> None:
        replace(self, destination=refused).invoke(env, plotted=True, expected_code=2)
        if refused.exists():
            msg = f"unsupported {self.destination.name} plot published an output bundle"
            raise RuntimeError(msg)


def require_frequency_files(plotted: Path, *, snapshot: str = "source-ams.csv") -> None:
    """Check installed numerical, static report and source snapshot files."""
    for name in (
        "results.json",
        "results.csv",
        "report.txt",
        *_FREQUENCY_FILES,
        snapshot,
        "source-settings.json",
    ):
        if not (plotted / name).is_file():
            msg = f"installed frequency report missing {name}"
            raise RuntimeError(msg)


def check_frequency_files(plotted: Path, plain: Path, *, source: Path, settings: Path) -> None:
    """Check numerical report identity and the plotted snapshots against their inputs."""
    require_frequency_files(plotted)
    for name in ("results.json", "results.csv", "report.txt"):
        if (plotted / name).read_bytes() != (plain / name).read_bytes():
            msg = f"frequency report changed {name}"
            raise RuntimeError(msg)
    for name, original in (("source-ams.csv", source), ("source-settings.json", settings)):
        if (plotted / name).read_bytes() != original.read_bytes():
            msg = f"frequency report changed {name}"
            raise RuntimeError(msg)
