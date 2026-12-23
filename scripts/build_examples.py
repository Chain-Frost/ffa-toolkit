"""Select only reviewed guidance and synthetic examples for both distributions."""

import sys
from pathlib import Path
from typing import Any, cast

from hatchling.builders.config import BuilderConfig
from hatchling.builders.hooks.plugin.interface import BuildHookInterface

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ffa_methods.resource_inventory import EXAMPLE_INVENTORY, RESOURCE_INVENTORY, example_entries, guidance_sources


def resource_mapping(root: Path, target: str) -> dict[str, str]:
    """Map the approved resources to their archive paths."""
    docs = root / "docs"
    guidance = guidance_sources((docs / RESOURCE_INVENTORY).read_text(encoding="utf-8"))
    examples = example_entries((docs / EXAMPLE_INVENTORY).read_text(encoding="utf-8"))
    resources = guidance | {f"examples/{name}": f"docs/examples/{name}" for name in examples}
    mapping: dict[str, str] = {}
    for resource, source in resources.items():
        path = root / source
        if not path.is_file() or path.is_symlink() or path.resolve() != root.resolve() / source:
            msg = f"approved resource is absent or not a regular source file: {source}"
            raise FileNotFoundError(msg)
        mapping[source] = f"ffa_methods/resources/{resource}" if target == "wheel" else source
    return mapping


class ExampleBuildHook(BuildHookInterface[BuilderConfig]):
    """Apply the same explicit selection to wheel, editable wheel and sdist."""

    def initialize(self, version: str, build_data: dict[str, Any]) -> None:  # noqa: ARG002
        force_include = cast(dict[str, str], build_data["force_include"])
        force_include.update(resource_mapping(Path(self.root), self.target_name))
