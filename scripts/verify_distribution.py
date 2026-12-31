"""Fail closed if a wheel/sdist contains private evidence or lacks packaged guidance."""

import csv
import hashlib
import sys
import tarfile
import zipfile
from base64 import urlsafe_b64encode
from collections import Counter
from collections.abc import Mapping
from io import StringIO
from pathlib import Path
from stat import S_IFMT, S_IFREG

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ffa_toolkit.resource_inventory import (
    EXAMPLE_INVENTORY,
    RESOURCE_INVENTORY,
    example_entries,
    fit_examples,
    guidance_sources,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
BLOCKED_COMPONENTS = frozenset(
    {"reference", "legacy-candidates", "private-evidence", "local-evidence", "withdrawn-reference"}
)
RETIRED_FIXTURE_NAMES = frozenset({"bayesian-precision-ams.csv", "bayesian-precision-settings.json"})
BLOCKED_SUFFIXES = (".fld", ".fid", ".7z")


def check_member_names(names: list[str]) -> None:
    """Reject retained evidence, archive traversal and source Flike project files."""
    repeats = sorted(name for name, count in Counter(name.casefold() for name in names).items() if count > 1)
    if repeats:
        msg = f"duplicate archive members: {repeats}"
        raise ValueError(msg)
    for name in names:
        parts = name.split("/")
        if (
            "\\" in name
            or ":" in name
            or any(part in {"", ".", ".."} or part.casefold() in BLOCKED_COMPONENTS for part in parts)
        ):
            msg = f"disallowed archive member: {name}"
            raise ValueError(msg)
        basename = parts[-1].casefold()
        if basename in RETIRED_FIXTURE_NAMES:
            msg = f"retired reference fixture in distribution: {name}"
            raise ValueError(msg)
        if (
            basename.endswith(BLOCKED_SUFFIXES)
            or "_bayes_out" in basename
            or (basename.startswith("ams_") and basename.endswith(".csv"))
        ):
            msg = f"Flike input, unqualified report or original archive in distribution: {name}"
            raise ValueError(msg)


def _one_file(folder: Path, suffix: str) -> Path:
    """Identify exactly one expected artifact for reproducible verification."""
    candidates = sorted(p for p in folder.iterdir() if p.is_file() and p.name.endswith(suffix))
    if len(candidates) != 1:
        msg = f"expected one {suffix} in {folder}, got {len(candidates)}"
        raise ValueError(msg)
    return candidates[0]


def _check_members(names: list[str], expected: set[str]) -> None:
    check_member_names(names)
    actual = set(names)
    if actual != expected:
        msg = (
            f"archive membership mismatch; missing {sorted(expected - actual)}, unexpected {sorted(actual - expected)}"
        )
        raise ValueError(msg)


def _check_bytes(name: str, data: bytes, source: str) -> None:
    if data != (REPO_ROOT / source).read_bytes():
        msg = f"archive member differs from maintained source: {name} ({source})"
        raise ValueError(msg)


def _wheel_record(archive: zipfile.ZipFile, name: str) -> dict[str, tuple[str, str]]:
    """Read the pinned wheel builder's complete file ledger."""
    record: dict[str, tuple[str, str]] = {}
    text = archive.read(name).decode("utf-8")
    for row in csv.reader(StringIO(text, newline=""), strict=True):
        if len(row) != 3 or row[0] in record:
            msg = f"invalid or duplicate wheel RECORD row: {row!r}"
            raise ValueError(msg)
        path, digest, size = row
        record[path] = (digest, size)
    if record.keys() != set(archive.namelist()) or record.get(name) != ("", ""):
        msg = "wheel RECORD must cover every archive member and omit its own digest and size"
        raise ValueError(msg)
    return record


def _verify_wheel(wheel: Path, sources: Mapping[str, str], distribution: str) -> bytes:
    metadata = f"{distribution}.dist-info"
    record_name = f"{metadata}/RECORD"
    generated = {f"{metadata}/{name}" for name in ("METADATA", "WHEEL", "entry_points.txt", "RECORD")}
    expected = dict(sources) | {f"{metadata}/licenses/LICENSE": "LICENSE"}
    with zipfile.ZipFile(wheel) as archive:
        _check_members(archive.namelist(), set(expected) | generated)
        record = _wheel_record(archive, record_name)
        for member in archive.infolist():
            name = member.filename
            if S_IFMT(member.external_attr >> 16) not in {0, S_IFREG}:
                msg = f"wheel member is not a regular file: {name}"
                raise ValueError(msg)
            if name == record_name:
                continue
            data = archive.read(member)
            if name in expected:
                _check_bytes(name, data, expected[name])
            digest = urlsafe_b64encode(hashlib.sha256(data).digest()).decode("ascii").rstrip("=")
            if record[name] != (f"sha256={digest}", str(len(data))):
                msg = f"wheel member digest or size disagrees with RECORD: {name}"
                raise ValueError(msg)
        return archive.read(f"{metadata}/METADATA")


def _verify_sdist(source_dist: Path, sources: set[str], distribution: str, metadata: bytes) -> None:
    root = f"{distribution}/"
    with tarfile.open(source_dist, mode="r:gz") as archive:
        _check_members(archive.getnames(), {root + name for name in sources | {"PKG-INFO"}})
        for member in archive.getmembers():
            if not member.isfile():
                msg = f"sdist member is not a regular file: {member.name}"
                raise ValueError(msg)
            stream = archive.extractfile(member)
            if stream is None:
                msg = f"sdist member cannot be read: {member.name}"
                raise ValueError(msg)
            with stream:
                data = stream.read()
            source = member.name.removeprefix(root)
            if source == "PKG-INFO":
                if data != metadata:
                    msg = "sdist PKG-INFO differs from wheel METADATA"
                    raise ValueError(msg)
            else:
                _check_bytes(member.name, data, source)


def verify_distribution(dist_dir: Path) -> tuple[Path, Path]:
    """Inspect both archives read-only and check their exact current source payloads."""
    if not dist_dir.is_dir():
        msg = f"distribution directory does not exist: {dist_dir}"
        raise ValueError(msg)
    wheel = _one_file(dist_dir, ".whl")
    source_dist = _one_file(dist_dir, ".tar.gz")
    distribution = source_dist.name.removesuffix(".tar.gz")
    if not wheel.name.startswith(distribution + "-"):
        msg = "wheel and sdist name or version differ"
        raise ValueError(msg)

    docs = REPO_ROOT / "docs"
    resources = guidance_sources((docs / RESOURCE_INVENTORY).read_text(encoding="utf-8"))
    examples = example_entries((docs / EXAMPLE_INVENTORY).read_text(encoding="utf-8"))
    package = REPO_ROOT / "src/ffa_toolkit"
    code = {
        path.relative_to(REPO_ROOT / "src").as_posix(): path.relative_to(REPO_ROOT).as_posix()
        for path in [*package.rglob("*.py"), package / "py.typed", package / "capabilities.json"]
    }
    code_required = {"ffa_toolkit/cli.py", "ffa_toolkit/contracts.py", "ffa_toolkit/capabilities.json"}
    if not code_required <= code.keys():
        msg = f"missing mandatory package source: {sorted(code_required - code.keys())}"
        raise ValueError(msg)
    resources.update({f"examples/{name}": f"docs/examples/{name}" for name in examples})
    wheel_sources = code | {f"ffa_toolkit/resources/{name}": source for name, source in resources.items()}
    sdist_sources = {
        *wheel_sources.values(),
        ".gitignore",
        "scripts/build_examples.py",
        "README.md",
        "LICENSE",
        "pyproject.toml",
    }
    metadata = _verify_wheel(wheel, wheel_sources, distribution)
    _verify_sdist(source_dist, sdist_sources, distribution, metadata)

    payloads = {name: (docs / "examples" / name).read_bytes() for name in examples}
    count = sum(1 for _ in fit_examples(payloads, examples))
    print(f"Verified {len(examples)} approved example files and {count} fit pairings in wheel and sdist")

    for artifact in (wheel, source_dist):
        checksum = hashlib.sha256(artifact.read_bytes()).hexdigest()
        print(f"{artifact.name}: sha256={checksum}")
    return wheel, source_dist


def main(args: list[str] | None = None) -> int:
    """Report verification failures through a nonzero process exit code."""
    argv = sys.argv[1:] if args is None else args
    if len(argv) != 1:
        msg = "usage: python scripts/verify_distribution.py DIST_DIRECTORY"
        raise SystemExit(msg)
    verify_distribution(Path(argv[0]).resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
