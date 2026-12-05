"""Select only the approved synthetic example files in both distributions."""

import re
from pathlib import Path
from typing import Any, cast

from hatchling.builders.config import BuilderConfig
from hatchling.builders.hooks.plugin.interface import BuildHookInterface


def example_mapping(root: Path, target: str) -> dict[str, str]:
    """Map the single approval inventory to the appropriate archive paths."""
    names = (root / "docs/example-inventory.txt").read_text(encoding="utf-8").splitlines()
    if (
        not names
        or names != sorted(set(names))
        or any(re.fullmatch(r"[a-z0-9-]+\.(?:csv|json)", name) is None for name in names)
    ):
        msg = "example inventory must contain sorted, unique, flat CSV/JSON filenames"
        raise ValueError(msg)
    prefix = "ffa_methods/resources/examples" if target == "wheel" else "docs/examples"
    mapping: dict[str, str] = {}
    for name in names:
        source = f"docs/examples/{name}"
        path = root / source
        if not path.is_file() or path.is_symlink():
            msg = f"approved example is absent or not a regular source file: {source}"
            raise FileNotFoundError(msg)
        mapping[source] = f"{prefix}/{name}"
    return mapping


class ExampleBuildHook(BuildHookInterface[BuilderConfig]):
    """Apply the same explicit selection to wheel, editable wheel and sdist."""

    def initialize(self, version: str, build_data: dict[str, Any]) -> None:  # noqa: ARG002
        force_include = cast(dict[str, str], build_data["force_include"])
        force_include.update(example_mapping(Path(self.root), self.target_name))
