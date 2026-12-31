"""Exercise first-parent allocation and distribution identity without accessing GitHub or PyPI."""

import tomllib
from datetime import UTC, datetime
from pathlib import Path

import pytest

from scripts.release_calendar import ANCHOR, release_tag, stamp


def test_version_follows_main_history_and_rejects_stale_or_unrelated_heads() -> None:
    now = datetime(2026, 12, 30, 16, tzinfo=UTC)
    history = ["A", "cutover", ANCHOR]
    assert release_tag(history, "A", ["0.1.0a23", "26.12.30.51a1"], now) == "v26.12.31.1"
    assert release_tag(history, "A", ["26.12.31.1a1", "26.12.31.6a1"], now) == "v26.12.31.7"
    assert release_tag(history, "A", ["26.12.31.2a1", "26.12.31.3"], now) == "v26.12.31.4"
    assert release_tag(history, "A", ["26.12.31.2a1"], now) == "v26.12.31.3"
    with pytest.raises(ValueError, match="Unexpected release"):
        release_tag(history, "A", ["broken"], now)
    for history in ([], [ANCHOR], ["A", ANCHOR], ["B", "A", "cutover", ANCHOR], ["A", "B"]):
        with pytest.raises(ValueError, match="first-parent"):
            release_tag(history, "A", [], now)


def test_stamp_aligns_project_cli_and_installation(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def history(*_args: object, **_kwargs: object) -> str:
        command = str(_args[0])
        if "rev-list" in command:
            return f"A\ncutover\n{ANCHOR}\n"
        return "v26.12.31.2"

    monkeypatch.setattr("scripts.release_calendar.subprocess.check_output", history)
    project = tmp_path / "pyproject.toml"
    module = tmp_path / "src/ffa_toolkit/__init__.py"
    module.parent.mkdir(parents=True)
    readme = tmp_path / "README.md"
    project.write_text('[project]\nname = "ffa-toolkit"\nversion = "0.1.0.dev0"\n', encoding="utf-8")
    module.write_text('__version__ = "0.1.0.dev0"\n', encoding="utf-8")
    readme.write_text("python -m pip install ffa-toolkit\n", encoding="utf-8")
    assert stamp(tmp_path, "A") == "v26.12.31.2"
    assert tomllib.loads(project.read_text(encoding="utf-8"))["project"]["version"] == "26.12.31.2"
    assert module.read_text(encoding="utf-8") == '__version__ = "26.12.31.2"\n'
    assert readme.read_text(encoding="utf-8") == 'python -m pip install "ffa-toolkit==26.12.31.2"\n'
    with pytest.raises(ValueError, match="source identity"):
        stamp(tmp_path, "A")
