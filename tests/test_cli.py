"""The CLI admits explicit deterministic fitting and offline guidance."""

from pathlib import Path
from unittest.mock import patch

import pytest

from ffa_methods import __version__, guidance
from ffa_methods.cli import main


def test_help_is_successful(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as exit_info:
        main(["--help"])
    assert exit_info.value.code == 0
    output = capsys.readouterr().out
    assert "FFA Toolkit: independent flood frequency analysis" in output
    help_text = " ".join(output.split())
    assert "fixed-H GEV and ordinary L-moment fits" in help_text
    assert "selected-H GEV and parametric bootstrap" in help_text


def test_version_distinguishes_package_and_vendor(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as exit_info:
        main(["--version"])
    assert exit_info.value.code == 0
    output = capsys.readouterr().out
    assert f"ffa {__version__}" in output
    assert "5.0.306.0" in output
    assert "file 3.10" in output


@pytest.mark.parametrize("args", [[], ["fit"], ["--unexpected"], ["--ver"]])
def test_unimplemented_operation_is_failure(args: list[str], capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as exit_info:
        main(args)
    assert exit_info.value.code == 2
    assert "error:" in capsys.readouterr().err


def test_examples_list_and_export(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source = Path(__file__).resolve().parents[1] / "docs" / "examples"
    expected = {path.name: path.read_bytes() for path in source.iterdir() if path.is_file()}
    assert main(["examples"]) == 0
    listing = capsys.readouterr().out
    assert {line.strip().split()[0] for line in listing.splitlines() if line.startswith("  ")} == set(expected)
    assert "ffa examples --output NEW_DIRECTORY" in listing
    for name in expected:
        if name.endswith("-template.json"):
            assert f"{name} (template; analyst input required)" in listing
    destination = tmp_path / "export"
    assert main(["examples", "--output", str(destination)]) == 0
    assert {path.name: path.read_bytes() for path in destination.iterdir()} == expected


@pytest.mark.parametrize("existing", ["empty", "populated", "file"])
def test_examples_refuse_existing_output(tmp_path: Path, capsys: pytest.CaptureFixture[str], existing: str) -> None:
    destination = tmp_path / "export"
    if existing == "file":
        destination.write_bytes(b"keep")
    else:
        destination.mkdir()
        if existing == "populated":
            (destination / "ordinary-ams.csv").write_bytes(b"keep")
    with pytest.raises(SystemExit) as error:
        main(["examples", "--output", str(destination)])
    assert error.value.code == 2
    assert "output directory already exists" in capsys.readouterr().err
    if existing == "file":
        assert destination.read_bytes() == b"keep"
    elif existing == "populated":
        assert {path.name: path.read_bytes() for path in destination.iterdir()} == {"ordinary-ams.csv": b"keep"}
    else:
        assert not list(destination.iterdir())


def test_examples_missing_resource(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    package = tmp_path / "site" / "ffa_methods"
    destination = tmp_path / "export"
    with (
        patch.object(guidance, "files", return_value=package),
        patch.object(guidance, "__file__", str(package / "guidance.py")),
    ):
        assert main(["examples"]) == 1
        assert "required packaged reference resource is absent: examples/" in capsys.readouterr().err
        assert main(["examples", "--output", str(destination)]) == 1
    assert "required packaged reference resource is absent: examples/" in capsys.readouterr().err
    assert not destination.exists()


def test_examples_write_failure(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    destination = tmp_path / "export"
    with (
        patch("ffa_methods.cli.read_examples", return_value={"ordinary-ams.csv": b"Year,AMS\n"}),
        patch.object(Path, "open", side_effect=PermissionError("test denied write")),
    ):
        assert main(["examples", "--output", str(destination)]) == 1
    assert "example I/O failure: test denied write" in capsys.readouterr().err
