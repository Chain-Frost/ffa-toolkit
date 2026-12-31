"""Exercise FFA staging and the released Core publication boundary."""

import sys
from pathlib import Path

import pytest
from ryan_core.functions import file_publication

from ffa_toolkit.output_path import publish_bundle, staged_bundle


def test_bundle_appears_complete(tmp_path: Path) -> None:
    target = tmp_path / "report"
    with staged_bundle(target) as staging:
        (staging / "first").write_bytes(b"1")
        assert not target.exists()
        (staging / "second").write_bytes(b"2")
    assert {path.name: path.read_bytes() for path in target.iterdir()} == {"first": b"1", "second": b"2"}
    assert list(tmp_path.iterdir()) == [target]


def test_bundle_cleans_up_after_partial_write(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="Invalid bundle filename"):
        publish_bundle(tmp_path / "report", {"first": b"1", "../escape": b"2"})
    assert not list(tmp_path.iterdir())


def test_competing_empty_directory_survives_final_rename(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    target = tmp_path / "report"
    publish = file_publication.publish_new_path

    def compete(stage: Path, destination: Path) -> None:
        # Deliberately race after FFA's final validation. Plain POSIX rename would replace it.
        destination.mkdir()
        publish(stage, destination)

    monkeypatch.setattr(file_publication, "publish_new_path", compete)
    with pytest.raises(FileExistsError):
        publish_bundle(target, {"first": b"1"})
    assert list(tmp_path.iterdir()) == [target]
    assert not list(target.iterdir())


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX directory permissions")
def test_private_report_directory(tmp_path: Path) -> None:
    target = tmp_path / "private"
    publish_bundle(target, {"source": b"private observations"})
    assert target.stat().st_mode & 0o077 == 0
