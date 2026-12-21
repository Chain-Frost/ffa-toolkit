"""Exercise first-parent allocation and distribution identity without accessing GitHub or PyPI."""

import tomllib
from pathlib import Path

import pytest

from scripts.release_alpha import ANCHOR, release_tag, stamp


def test_version_follows_main_history_and_rejects_stale_or_unrelated_heads() -> None:
    assert release_tag(["A", "cutover", ANCHOR], "A") == "v0.1.0a2"
    assert release_tag(["B", "A", "cutover", ANCHOR], "B") == "v0.1.0a3"
    for history in ([], [ANCHOR], ["A", ANCHOR], ["B", "A", "cutover", ANCHOR], ["A", "B"]):
        with pytest.raises(ValueError, match="first-parent"):
            release_tag(history, "A")


def test_stamp_aligns_project_cli_and_installation(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def history(*_args: object, **_kwargs: object) -> str:
        return f"A\ncutover\n{ANCHOR}\n"

    monkeypatch.setattr("scripts.release_alpha.subprocess.check_output", history)
    project = tmp_path / "pyproject.toml"
    module = tmp_path / "src/ffa_methods/__init__.py"
    module.parent.mkdir(parents=True)
    readme = tmp_path / "README.md"
    project.write_text('[project]\nname = "ffa-toolkit"\nversion = "0.1.0.dev0"\n', encoding="utf-8")
    module.write_text('__version__ = "0.1.0.dev0"\n', encoding="utf-8")
    readme.write_text("python -m pip install --pre ffa-toolkit\n", encoding="utf-8")
    assert stamp(tmp_path, "A") == "v0.1.0a2"
    assert tomllib.loads(project.read_text(encoding="utf-8"))["project"]["version"] == "0.1.0a2"
    assert module.read_text(encoding="utf-8") == '__version__ = "0.1.0a2"\n'
    assert readme.read_text(encoding="utf-8") == 'python -m pip install "ffa-toolkit==0.1.0a2"\n'
    with pytest.raises(ValueError, match="source identity"):
        stamp(tmp_path, "A")
