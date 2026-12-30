"""Materialise deterministic release metadata in a disposable, full-history Actions checkout."""

import json
import re
import shutil
import subprocess
import sys
import tomllib
from datetime import UTC, date, datetime, timedelta, timezone
from pathlib import Path
from urllib.request import urlopen

ANCHOR = "685005baff6dcb2e82a0e1d91da60327e0691d78"
SOURCE_VERSION = "0.1.0.dev0"


def release_tag(history: list[str], expected_sha: str, versions: list[str], now: datetime) -> str:
    """Keep the first-parent eligibility check and allocate a Perth daily alpha."""
    if not history or history[0] != expected_sha or ANCHOR not in history[2:]:
        msg = "Expected the exact CI commit descending from the first alpha on the first-parent chain"
        raise ValueError(msg)
    today = now.astimezone(timezone(timedelta(hours=8))).date()
    day, revision = today, 0
    for version in versions:
        if re.fullmatch(r"0\.1\.0a[1-9][0-9]*", version):
            continue
        match = re.fullmatch(r"([1-9][0-9])\.([1-9][0-9]?)\.([1-9][0-9]?)\.([1-9][0-9]*)(?:a1)?", version)
        if not match:
            msg = f"Unexpected release version {version!r}"
            raise ValueError(msg)
        year, month, number, counter = map(int, match.groups())
        day, revision = max((day, revision), (date(2000 + year, month, number), counter))
    return f"v{day.year % 100}.{day.month}.{day.day}.{revision + 1}a1"


def published_versions() -> list[str]:
    """Read all PyPI versions, including yanked releases."""
    with urlopen("https://pypi.org/pypi/ffa-toolkit/json", timeout=30) as response:
        versions: dict[str, object] = json.load(response)["releases"]
    if not versions:
        msg = "Missing FFA Toolkit release history"
        raise ValueError(msg)
    return list(versions)


def stamp(root: Path, expected_sha: str) -> str:
    """Prepare the same version in build metadata, installed provenance and PyPI instructions."""
    git = shutil.which("git")
    if not git:
        msg = "Git is required for release version generation"
        raise RuntimeError(msg)
    output = subprocess.check_output([git, "rev-list", "--first-parent", "HEAD"], cwd=root, text=True)
    history = output.splitlines()
    tags = subprocess.check_output([git, "tag", "--list", "v[0-9]*"], cwd=root, text=True).splitlines()
    existing = subprocess.check_output([git, "tag", "--points-at", "HEAD", "v[0-9]*"], cwd=root, text=True).splitlines()
    if len(existing) > 1:
        msg = "Multiple release tags on this commit"
        raise ValueError(msg)
    versions = [item[1:] for item in tags]
    if not existing:
        versions.extend(published_versions())
    next_tag = release_tag(history, expected_sha, versions, datetime.now(UTC))
    tag = existing[0] if existing else next_tag
    project = root / "pyproject.toml"
    module = root / "src/ffa_methods/__init__.py"
    readme = root / "README.md"
    metadata = project.read_text(encoding="utf-8")
    source = module.read_text(encoding="utf-8")
    instructions = readme.read_text(encoding="utf-8")
    version = tag[1:]
    if (
        tomllib.loads(metadata)["project"]["name"] != "ffa-toolkit"
        or metadata.count(f'version = "{SOURCE_VERSION}"') != 1
        or source.count(f'__version__ = "{SOURCE_VERSION}"') != 1
        or instructions.count("pip install --pre ffa-toolkit") != 1
    ):
        msg = "Unexpected source identity or installation instructions"
        raise ValueError(msg)
    metadata = metadata.replace(f'version = "{SOURCE_VERSION}"', f'version = "{version}"')
    if tomllib.loads(metadata)["project"]["version"] != version:
        msg = "Generated version did not match the project version"
        raise ValueError(msg)
    instructions = instructions.replace("pip install --pre ffa-toolkit", f'pip install "ffa-toolkit=={version}"')
    for path, content in (
        (project, metadata),
        (module, source.replace(SOURCE_VERSION, version)),
        (readme, instructions),
    ):
        base = "github.com/Chain-Frost/ffa-toolkit/blob"
        text = content.replace(f"{base}/main/", f"{base}/{tag}/")
        path.write_text(text, encoding="utf-8", newline="\n")
    return tag


if __name__ == "__main__":
    print(stamp(Path.cwd(), sys.argv[1]))
