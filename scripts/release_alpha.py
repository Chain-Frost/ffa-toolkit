"""Materialise deterministic release metadata in a disposable, full-history Actions checkout."""

import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

ANCHOR = "685005baff6dcb2e82a0e1d91da60327e0691d78"
SOURCE_VERSION = "0.1.0.dev0"


def release_tag(history: list[str], expected_sha: str) -> str:
    """Count mainline commits after the protected first alpha, independent of tag creation order."""
    if not history or history[0] != expected_sha or ANCHOR not in history[1:]:
        msg = "Expected the exact CI commit descending from the first alpha on the first-parent chain"
        raise ValueError(msg)
    return f"v0.1.0a{history.index(ANCHOR) + 1}"


def stamp(root: Path, expected_sha: str) -> str:
    """Prepare the same version in build metadata, installed provenance and PyPI instructions."""
    git = shutil.which("git")
    if not git:
        msg = "Git is required for release version generation"
        raise RuntimeError(msg)
    output = subprocess.check_output([git, "rev-list", "--first-parent", "HEAD"], cwd=root, text=True)
    history = output.splitlines()
    tag = release_tag(history, expected_sha)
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
