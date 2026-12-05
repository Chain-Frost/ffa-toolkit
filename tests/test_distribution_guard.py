"""Ensure the archive verifier rejects path-based and filename-based evidence leakage."""

import tarfile
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import pytest

from scripts import verify_distribution as verifier
from scripts.build_examples import example_mapping
from scripts.verify_distribution import check_member_names


@pytest.mark.parametrize(
    "filename",
    [
        "ffa_toolkit-0.0.0.dev0/reference/legacy-candidates/project.fld",
        "ffa_toolkit-0.0.0.dev0/reference/legacy-candidates/manifest.json",
        "ffa_toolkit-0.0.0.dev0/src/ffa_methods/data/source.7z",
        "ffa_methods/samples/case-b_Bayes_Out.txt",
        "ffa_methods/samples/AMS_case-a.csv",
        "ffa_methods/../outside",
    ],
)
def test_refuse_unqualified_evidence_in_distributions(filename: str) -> None:
    with pytest.raises(ValueError, match=r"disallowed archive member|Flike input"):
        check_member_names([filename])


@pytest.mark.parametrize(
    "filename",
    [
        "ffa_methods/resources/examples/bayesian-precision-ams.csv",
        "ffa_toolkit-0.0.0.dev0/docs/examples/bayesian-precision-settings.json",
        "ffa_toolkit-0.0.0.dev0/tests/fixtures/withdrawn-reference/README.md",
    ],
)
def test_refuse_retired_reference_fixtures_in_distributions(filename: str) -> None:
    with pytest.raises(ValueError, match=r"disallowed archive member|retired reference fixture"):
        check_member_names([filename])


def test_allow_documentation_and_typed_marker() -> None:
    check_member_names(
        [
            "ffa_methods/resources/references.md",
            "ffa_methods/resources/method-registry.json",
            "ffa_methods/py.typed",
        ]
    )


@pytest.mark.parametrize("target", ["wheel", "sdist"])
def test_build_selects_only_approved_examples(tmp_path: Path, target: str) -> None:
    docs = tmp_path / "docs"
    examples = docs / "examples"
    examples.mkdir(parents=True)
    inventory = docs / "example-inventory.txt"
    inventory.write_text("approved.csv\n", encoding="utf-8")
    (examples / "approved.csv").write_bytes(b"approved")
    (examples / "unapproved.json").write_bytes(b"not approved")
    prefix = "ffa_methods/resources/examples" if target == "wheel" else "docs/examples"
    assert example_mapping(tmp_path, target) == {"docs/examples/approved.csv": f"{prefix}/approved.csv"}
    inventory.write_text("approved.csv\nunapproved.json\n", encoding="utf-8")
    assert example_mapping(tmp_path, target) == {
        "docs/examples/approved.csv": f"{prefix}/approved.csv",
        "docs/examples/unapproved.json": f"{prefix}/unapproved.json",
    }
    (examples / "approved.csv").unlink()
    with pytest.raises(FileNotFoundError, match="approved example is absent"):
        example_mapping(tmp_path, target)


@pytest.mark.parametrize("inventory", ["", "approved.csv\napproved.csv\n", "../outside.csv\n"])
def test_invalid_example_inventory(tmp_path: Path, inventory: str) -> None:
    docs = tmp_path / "docs"
    docs.mkdir()
    (docs / "example-inventory.txt").write_text(inventory, encoding="utf-8")
    with pytest.raises(ValueError, match="example inventory"):
        example_mapping(tmp_path, "wheel")


def _write_archives(dist: Path, wheel: dict[str, bytes], sdist: dict[str, bytes]) -> None:
    dist.mkdir()
    with ZipFile(dist / "ffa_toolkit-0.0.0.dev0-py3-none-any.whl", "w") as archive:
        for name, payload in wheel.items():
            archive.writestr(name, payload)
    with tarfile.open(dist / "ffa_toolkit-0.0.0.dev0.tar.gz", "w:gz") as archive:
        for name, payload in sdist.items():
            member = tarfile.TarInfo(f"ffa_toolkit-0.0.0.dev0/{name}")
            member.size = len(payload)
            archive.addfile(member, BytesIO(payload))


@pytest.mark.parametrize("target", ["wheel", "sdist"])
@pytest.mark.parametrize("fault", ["none", "missing", "changed", "unexpected"])
def test_verify_example_payloads(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, target: str, fault: str) -> None:
    inventory = b"approved.csv\n"
    payload = b"Year,AMS\n2001,42\n"
    source = tmp_path / "docs"
    (source / "examples").mkdir(parents=True)
    (source / "example-inventory.txt").write_bytes(inventory)
    (source / "examples/approved.csv").write_bytes(payload)
    monkeypatch.setattr(verifier, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(
        verifier,
        "RESOURCE_FILES",
        (("docs/example-inventory.txt", "ffa_methods/resources/example-inventory.txt"),),
    )
    wheel = {
        "ffa_methods/py.typed": b"",
        "ffa_methods/cli.py": b"",
        "ffa_methods/contracts.py": b"",
        "ffa_methods/resources/example-inventory.txt": inventory,
        "ffa_methods/resources/examples/approved.csv": payload,
    }
    sdist = {
        "src/ffa_methods/py.typed": b"",
        "docs/example-inventory.txt": inventory,
        "docs/examples/approved.csv": payload,
    }
    selected = wheel if target == "wheel" else sdist
    prefix = "ffa_methods/resources/examples" if target == "wheel" else "docs/examples"
    if fault == "missing":
        del selected[f"{prefix}/approved.csv"]
    elif fault == "changed":
        selected[f"{prefix}/approved.csv"] = b"altered"
    elif fault == "unexpected":
        selected[f"{prefix}/unapproved.json"] = b"unexpected"
    dist = tmp_path / "dist"
    _write_archives(dist, wheel, sdist)
    if fault == "none":
        verifier.verify_distribution(dist)
    else:
        with pytest.raises(ValueError, match=r"example inventory mismatch|guidance differs"):
            verifier.verify_distribution(dist)
