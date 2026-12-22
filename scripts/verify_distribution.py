"""Fail closed if a wheel/sdist contains private evidence or lacks packaged guidance."""

import hashlib
import sys
import tarfile
import zipfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESOURCE_FILES: tuple[tuple[str, str], ...] = (
    ("AGENT_USAGE.md", "ffa_methods/resources/AGENT_USAGE.md"),
    ("docs/example-inventory.txt", "ffa_methods/resources/example-inventory.txt"),
    ("docs/method-registry.json", "ffa_methods/resources/method-registry.json"),
    ("docs/references.md", "ffa_methods/resources/references.md"),
    ("docs/methods/correlated-rating-error.md", "ffa_methods/resources/methods/correlated-rating-error.md"),
    ("docs/wp08-bayesian-cli.md", "ffa_methods/resources/wp08-bayesian-cli.md"),
    ("docs/compatibility-contract.md", "ffa_methods/resources/compatibility-contract.md"),
    ("docs/distribution-kernels.md", "ffa_methods/resources/distribution-kernels.md"),
    ("docs/methods/mgb-low-flow-screen.md", "ffa_methods/resources/methods/mgb-low-flow-screen.md"),
    ("docs/methods/legacy-zero-threshold.md", "ffa_methods/resources/methods/legacy-zero-threshold.md"),
    (
        "docs/methods/censored-historical-likelihood.md",
        "ffa_methods/resources/methods/censored-historical-likelihood.md",
    ),
    ("docs/methods/quantile-estimands.md", "ffa_methods/resources/methods/quantile-estimands.md"),
    ("docs/methods/importance-sampling-reference.md", "ffa_methods/resources/methods/importance-sampling-reference.md"),
    ("docs/methods/lh-moments-gev.md", "ffa_methods/resources/methods/lh-moments-gev.md"),
    ("docs/methods/l-moments.md", "ffa_methods/resources/methods/l-moments.md"),
    ("docs/work/issue-63-regional-prior.md", "ffa_methods/resources/work/issue-63-regional-prior.md"),
    ("docs/methods/frequency-plots.md", "ffa_methods/resources/methods/frequency-plots.md"),
    ("docs/methods/manual.html", "ffa_methods/resources/methods/manual.html"),
    ("docs/wp06-additional-family-posterior.md", "ffa_methods/resources/wp06-additional-family-posterior.md"),
    ("docs/work/issue-63-scale-only.md", "ffa_methods/resources/work/issue-63-scale-only.md"),
    (
        "docs/work/installed-classified-exposure.md",
        "ffa_methods/resources/work/installed-classified-exposure.md",
    ),
    ("docs/work/installed-low-flow.md", "ffa_methods/resources/work/installed-low-flow.md"),
)
BLOCKED_COMPONENTS = frozenset(
    {"reference", "legacy-candidates", "private-evidence", "local-evidence", "withdrawn-reference"}
)
RETIRED_FIXTURE_NAMES = frozenset({"bayesian-precision-ams.csv", "bayesian-precision-settings.json"})
BLOCKED_SUFFIXES = (".fld", ".fid", ".7z")


def check_member_names(names: list[str]) -> None:
    """Reject retained evidence, archive traversal and source Flike project files."""
    for name in names:
        parts = name.replace("\\", "/").strip("/").split("/")
        if ".." in parts or any(part in BLOCKED_COMPONENTS for part in parts):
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


def _check_example_members(names: list[str], prefix: str, expected: list[str]) -> None:
    """Reject missing, extra, nested or duplicate example payloads."""
    actual = sorted(name.removeprefix(prefix) for name in names if name.startswith(prefix))
    if actual != sorted(expected):
        msg = f"example inventory mismatch at {prefix}: expected {sorted(expected)}, found {actual}"
        raise ValueError(msg)


def _verify_sdist(source_dist: Path, resources: tuple[tuple[str, str], ...], examples: list[str]) -> None:
    """Check source-archive membership and compare the bundled guidance bytes."""
    with tarfile.open(source_dist, mode="r:gz") as archive:
        names = archive.getnames()
        check_member_names(names)
        root = source_dist.name.removesuffix(".tar.gz")
        payloads = [member.name for member in archive.getmembers() if not member.isdir()]
        _check_example_members(payloads, f"{root}/docs/examples/", examples)
        _check_example_members(payloads, f"{root}/src/ffa_methods/resources/examples/", [])
        for source, _ in resources:
            name = f"{root}/{source}"
            if name not in names:
                msg = f"sdist missing required guidance: {source}"
                raise ValueError(msg)
            member = archive.getmember(name)
            stream = archive.extractfile(member) if member.isfile() else None
            if stream is None:
                msg = f"sdist guidance is not a regular file: {source}"
                raise ValueError(msg)
            with stream:
                if stream.read() != (REPO_ROOT / source).read_bytes():
                    msg = f"sdist guidance differs from maintained source: {source}"
                    raise ValueError(msg)
        if f"{root}/src/ffa_methods/py.typed" not in names:
            msg = "sdist missing typed package marker"
            raise ValueError(msg)


def verify_distribution(dist_dir: Path) -> tuple[Path, Path]:
    """Inspect both archives read-only and check documentation is byte-for-byte current."""
    if not dist_dir.is_dir():
        msg = f"distribution directory does not exist: {dist_dir}"
        raise ValueError(msg)
    wheel = _one_file(dist_dir, ".whl")
    source_dist = _one_file(dist_dir, ".tar.gz")
    examples = (REPO_ROOT / "docs/example-inventory.txt").read_text(encoding="utf-8").splitlines()
    resources = (
        *RESOURCE_FILES,
        *((f"docs/examples/{name}", f"ffa_methods/resources/examples/{name}") for name in examples),
    )

    with zipfile.ZipFile(wheel) as archive:
        names = archive.namelist()
        check_member_names(names)
        _check_example_members(
            [name for name in names if not name.endswith("/")], "ffa_methods/resources/examples/", examples
        )
        required = {"ffa_methods/py.typed", "ffa_methods/cli.py", "ffa_methods/contracts.py"}
        required.update(target for _, target in resources)
        missing = required.difference(names)
        if missing:
            msg = f"wheel missing mandatory content: {sorted(missing)}"
            raise ValueError(msg)
        for source, target in resources:
            if archive.read(target) != (REPO_ROOT / source).read_bytes():
                msg = f"packaged guidance differs from maintained source: {source}"
                raise ValueError(msg)

    _verify_sdist(source_dist, resources, examples)

    print(f"Verified {len(examples)} approved example files in wheel and sdist")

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
