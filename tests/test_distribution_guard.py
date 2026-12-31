"""Ensure the archive verifier rejects path-based and filename-based evidence leakage."""

import tarfile
from base64 import urlsafe_b64encode
from collections.abc import Iterable
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import pytest

from scripts import verify_distribution as verifier
from scripts.build_examples import resource_mapping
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


def _write_sources(root: Path, inventory: bytes) -> dict[str, bytes]:
    resources = {
        "docs/example-inventory.txt": inventory,
        "docs/resource-inventory.txt": b"docs/example-inventory.txt\ndocs/resource-inventory.txt\n",
    }
    for name, payload in resources.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
    return resources


@pytest.mark.parametrize("target", ["wheel", "sdist"])
def test_build_selects_only_approved_examples(tmp_path: Path, target: str) -> None:
    example_dir = tmp_path / "docs/examples"
    example_dir.mkdir(parents=True)
    resources = _write_sources(tmp_path, b"approved.csv\n")
    (example_dir / "approved.csv").write_bytes(b"approved")
    (example_dir / "unapproved.json").write_bytes(b"not approved")
    prefix = "ffa_methods/resources/" if target == "wheel" else "docs/"
    expected = {name: prefix + name.removeprefix("docs/") for name in resources}
    expected["docs/examples/approved.csv"] = prefix + "examples/approved.csv"
    assert resource_mapping(tmp_path, target) == expected
    _write_sources(tmp_path, b"approved.csv\nunapproved.json\n")
    expected["docs/examples/unapproved.json"] = prefix + "examples/unapproved.json"
    assert resource_mapping(tmp_path, target) == expected
    (example_dir / "approved.csv").unlink()
    with pytest.raises(FileNotFoundError, match="approved resource is absent"):
        resource_mapping(tmp_path, target)


@pytest.mark.parametrize("inventory", [b"", b"approved.csv\napproved.csv\n", b"../outside.csv\n"])
def test_invalid_example_inventory(tmp_path: Path, inventory: bytes) -> None:
    _write_sources(tmp_path, inventory)
    with pytest.raises(ValueError, match="example inventory"):
        resource_mapping(tmp_path, "wheel")


_DIST_NAME = "ffa_toolkit-0.0.0.dev0"
_METADATA = f"{_DIST_NAME}.dist-info/METADATA"
_RECORD = f"{_DIST_NAME}.dist-info/RECORD"


def _write_record(wheel: dict[str, bytes]) -> None:
    entries = [
        f"{name},sha256={urlsafe_b64encode(sha256(data).digest()).rstrip(b'=').decode('ascii')},{len(data)}\n"
        for name, data in wheel.items()
        if name != _RECORD
    ]
    wheel[_RECORD] = ("".join(entries) + f"{_RECORD},,\n").encode("utf-8")


def _write_archives(dist: Path, wheel: Iterable[tuple[str, bytes]], sdist: Iterable[tuple[str, bytes]]) -> None:
    dist.mkdir()
    with ZipFile(dist / f"{_DIST_NAME}-py3-none-any.whl", "w") as archive:
        for name, payload in wheel:
            archive.writestr(name, payload)
    with tarfile.open(dist / f"{_DIST_NAME}.tar.gz", "w:gz") as archive:
        for name, payload in sdist:
            member = tarfile.TarInfo(f"{_DIST_NAME}/{name}")
            member.size = len(payload)
            archive.addfile(member, BytesIO(payload))


@pytest.fixture
def archives(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[dict[str, bytes], dict[str, bytes]]:
    resources = _write_sources(tmp_path, b"approved.csv\n")
    resources["docs/examples/approved.csv"] = b"Year,AMS\n2001,42\n"
    code = {
        "src/ffa_methods/py.typed": b"",
        "src/ffa_methods/cli.py": b"",
        "src/ffa_methods/contracts.py": b"",
        "src/ffa_methods/capabilities.json": b"[]",
    }
    metadata_sources = (".gitignore", "LICENSE", "README.md", "pyproject.toml", "scripts/build_examples.py")
    sdist = resources | code | dict.fromkeys(metadata_sources, b"")
    for name, payload in sdist.items():
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
    sdist["PKG-INFO"] = b"Metadata-Version: 2.4\nSummary: Original summary\n"
    wheel = {name.removeprefix("src/"): payload for name, payload in code.items()}
    wheel.update(
        {"ffa_methods/resources/" + name.removeprefix("docs/"): payload for name, payload in resources.items()}
    )
    wheel.update(
        dict.fromkeys(
            [f"{_DIST_NAME}.dist-info/{name}" for name in ("WHEEL", "entry_points.txt", "licenses/LICENSE")],
            b"",
        )
    )
    wheel[_METADATA] = sdist["PKG-INFO"]
    _write_record(wheel)
    monkeypatch.setattr(verifier, "REPO_ROOT", tmp_path)
    return wheel, sdist


@pytest.mark.parametrize("target", ["wheel", "sdist"])
@pytest.mark.parametrize("fault", ["none", "missing", "changed", "unexpected", "duplicate", "restricted"])
@pytest.mark.parametrize("resource", ["examples/approved.csv", "example-inventory.txt"])
def test_verify_resource_payloads(
    tmp_path: Path, archives: tuple[dict[str, bytes], dict[str, bytes]], target: str, fault: str, resource: str
) -> None:
    wheel, sdist = archives
    selected = wheel if target == "wheel" else sdist
    prefix = "ffa_methods/resources/" if target == "wheel" else "docs/"
    name = prefix + resource
    duplicate: list[tuple[str, bytes]] = []
    if fault == "missing":
        del selected[name]
    elif fault == "changed":
        selected[name] = b"altered"
    elif fault == "unexpected":
        selected[prefix + "unapproved.json"] = b"unexpected"
    elif fault == "restricted":
        selected[prefix + "legacy-candidates/private.csv"] = b"restricted"
    elif fault == "duplicate":
        duplicate.append((name, selected[name]))
    dist = tmp_path / "dist"
    wheel_names = [*wheel.items(), *(duplicate if target == "wheel" else [])]
    sdist_names = [*sdist.items(), *(duplicate if target == "sdist" else [])]
    if fault == "duplicate" and target == "wheel":
        with pytest.warns(UserWarning, match="Duplicate name"):
            _write_archives(dist, wheel_names, sdist_names)
    else:
        _write_archives(dist, wheel_names, sdist_names)
    if fault == "none":
        verifier.verify_distribution(dist)
    else:
        with pytest.raises(
            ValueError,
            match=r"archive membership mismatch|differs from maintained source|duplicate archive|disallowed archive",
        ):
            verifier.verify_distribution(dist)


@pytest.mark.parametrize("member", ["METADATA", "WHEEL", "entry_points.txt"])
def test_reject_changed_generated_wheel_file(
    tmp_path: Path, archives: tuple[dict[str, bytes], dict[str, bytes]], member: str
) -> None:
    wheel, sdist = archives
    name = f"{_DIST_NAME}.dist-info/{member}"
    wheel[name] += b"Summary: Changed summary\n"
    dist = tmp_path / "dist"
    _write_archives(dist, wheel.items(), sdist.items())
    with pytest.raises(ValueError, match="wheel member digest or size disagrees with RECORD"):
        verifier.verify_distribution(dist)


@pytest.mark.parametrize("altered_archive", ["wheel", "sdist"])
def test_require_matching_generated_metadata(
    tmp_path: Path, archives: tuple[dict[str, bytes], dict[str, bytes]], altered_archive: str
) -> None:
    wheel, sdist = archives
    if altered_archive == "wheel":
        wheel[_METADATA] = wheel[_METADATA].replace(b"Original", b"Changed")
        _write_record(wheel)
    else:
        sdist["PKG-INFO"] = sdist["PKG-INFO"].replace(b"Original", b"Changed")
    dist = tmp_path / "dist"
    _write_archives(dist, wheel.items(), sdist.items())
    with pytest.raises(ValueError, match="sdist PKG-INFO differs from wheel METADATA"):
        verifier.verify_distribution(dist)


@pytest.mark.parametrize("fault", ["duplicate", "missing", "self_digest", "wrong_size"])
def test_reject_invalid_wheel_record(
    tmp_path: Path, archives: tuple[dict[str, bytes], dict[str, bytes]], fault: str
) -> None:
    wheel, sdist = archives
    entries = wheel[_RECORD].splitlines()
    if fault == "duplicate":
        entries.append(entries[0])
    elif fault == "missing":
        del entries[0]
    elif fault == "self_digest":
        entries[-1] = f"{_RECORD},sha256=bad,0".encode("ascii")
    else:
        entries[0] = entries[0].rsplit(b",", 1)[0] + b",999"
    wheel[_RECORD] = b"\n".join(entries) + b"\n"
    dist = tmp_path / "dist"
    _write_archives(dist, wheel.items(), sdist.items())
    with pytest.raises(ValueError, match=r"wheel RECORD|disagrees with RECORD"):
        verifier.verify_distribution(dist)
