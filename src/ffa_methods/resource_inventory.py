"""Parse the reviewed inventories shared by the build and offline commands."""

import json
import re
from collections.abc import Iterator
from hashlib import sha256
from typing import cast

from ffa_methods.report_schema import normalize_fit_settings

RESOURCE_INVENTORY = "resource-inventory.txt"
EXAMPLE_INVENTORY = "example-inventory.txt"
_GUIDANCE_PATH = re.compile(r"AGENT_USAGE\.md|docs/(?:[a-z0-9-]+/)*[a-z0-9-]+\.(?:html|json|md|txt)")
_EXAMPLE_NAME = re.compile(r"[a-z0-9-]+\.(?:csv|json)")
_DIGEST = re.compile(r"[0-9a-f]{64}")


def guidance_sources(text: str) -> dict[str, str]:
    """Map allowed installed resource names to original repository paths."""
    paths = text.splitlines()
    if paths != sorted(set(paths)) or any(
        not _GUIDANCE_PATH.fullmatch(path) or path.startswith("docs/examples/") for path in paths
    ):
        msg = "resource inventory must contain sorted, unique guidance paths"
        raise ValueError(msg)
    sources = {path.removeprefix("docs/"): path for path in paths}
    if not {RESOURCE_INVENTORY, EXAMPLE_INVENTORY} <= sources.keys():
        msg = "resource inventory must include both inventories"
        raise ValueError(msg)
    return sources


def example_entries(text: str) -> dict[str, tuple[str, str | None] | None]:
    """Read filename, optional source filename and legacy source digest for each entry."""
    entries: dict[str, tuple[str, str | None] | None] = {}
    for line in text.splitlines():
        fields = line.split()
        if (
            len(fields) not in {1, 2, 3}
            or any(not _EXAMPLE_NAME.fullmatch(name) for name in fields[:2])
            or fields[0] in entries
            or (len(fields) > 1 and (not fields[0].endswith(".json") or fields[0].endswith("-template.json")))
            or (len(fields) == 3 and not _DIGEST.fullmatch(fields[2]))
        ):
            msg = f"invalid example inventory row: {line!r}"
            raise ValueError(msg)
        entries[fields[0]] = (fields[1], fields[2] if len(fields) == 3 else None) if len(fields) > 1 else None
    if not entries or list(entries) != sorted(entries):
        msg = "example inventory must contain sorted, unique filenames"
        raise ValueError(msg)
    for name, binding in entries.items():
        if binding is not None and (binding[0] not in entries or entries[binding[0]] is not None):
            msg = f"example inventory must list the source for {name} as a separate payload"
            raise ValueError(msg)
    return entries


def fit_examples(
    payloads: dict[str, bytes], entries: dict[str, tuple[str, str | None] | None]
) -> Iterator[tuple[str, str, dict[str, object]]]:
    """Check every fit binding against the original settings or pinned legacy source bytes."""
    if payloads.keys() != entries.keys():
        msg = "bundled examples do not match the example inventory"
        raise ValueError(msg)
    for name, binding in entries.items():
        if not name.endswith(".json") or name.endswith("-template.json"):
            continue
        raw: object = json.loads(payloads[name])
        if not isinstance(raw, dict):
            msg = f"expected an object in {name}"
            raise TypeError(msg)
        settings = normalize_fit_settings(cast(dict[str, object], raw))
        if "estimator" not in settings and binding is None:
            continue
        if "estimator" not in settings or binding is None:
            msg = f"example inventory has a missing or invalid fit binding for {name}"
            raise ValueError(msg)
        source, legacy_digest = binding
        digest = settings.get("source_sha256", legacy_digest)
        if digest != sha256(payloads[source]).hexdigest() or (
            "source_sha256" in settings and legacy_digest is not None
        ):
            msg = f"source digest mismatch for bundled example {name}: {source}"
            raise ValueError(msg)
        yield name, source, settings
