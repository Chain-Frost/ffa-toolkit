"""Check the whole incoming patch and classify strictly scoped documentation changes."""

import ast
import os
import re
import shutil
import subprocess
import sys
import tokenize
import tomllib
from collections.abc import Iterator
from enum import StrEnum
from io import BytesIO
from itertools import accumulate, chain
from pathlib import Path
from typing import cast
from urllib.parse import unquote, urlsplit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ffa_toolkit.resource_inventory import RESOURCE_INVENTORY, guidance_sources

REPO_ROOT = Path(__file__).resolve().parents[1]
DOCTEST_MODULES = (
    "src/ffa_toolkit/distributions.py",
    "src/ffa_toolkit/frequency_quantiles.py",
    "src/ffa_toolkit/likelihood.py",
    "src/ffa_toolkit/importance_sampling.py",
    "src/ffa_toolkit/lognormal_posterior.py",
    "src/ffa_toolkit/bayesian_outputs.py",
    "src/ffa_toolkit/estimators/ordinary_lmoments.py",
    "src/ffa_toolkit/estimators/gev_lh.py",
    "src/ffa_toolkit/estimators/parametric_bootstrap.py",
)
# Keep this list narrow. Remove a document when it becomes a package/test input.
DOCUMENTATION_ONLY = frozenset(
    {
        "AGENTS.md",
        "docs/agent-work-scopes.md",
        "docs/development-stages.md",
        "docs/development.md",
        "docs/external-reference-audit.md",
        "docs/flike-feature-audit.md",
        "docs/implementation-plan.md",
        "docs/primary-literature-acquisition.md",
        "docs/repository-setup.md",
        "docs/sample-data-audit.md",
        # Evidence receipts reviewed as prose. No runtime, test or build reads these files.
        "docs/work/assignment-e-optimization-validation.md",
        "docs/work/ffa-f3.md",
        "docs/work/ffa-f4.md",
    }
)
_INLINE_LINK = re.compile(r"\[[^\]\n]+\]\(<?([^\s)>]+)>?(?:\s+\"[^\"]*\")?\)")
_UNRESOLVED_WORK_PATH = re.compile(r"""docs[/\\]work(?!/[a-z0-9-]+\.md\b)|["']docs["']\)?\s*[/,]\s*["']work["']""")
_REFERENCE_LINK = re.compile(r"^\[[^\]\n]+\]:\s*<?([^\s>]+)>?", re.MULTILINE)


class Scope(StrEnum):
    """The applicable checks after the mandatory preflight."""

    FULL = "full quality"
    DOCUMENTATION = "documentation (UTF-8, local links, patch whitespace)"
    DOCSTRINGS = "production docstrings (focused scientific documentation tests)"


def _git(root: Path, *args: str) -> str:
    executable = shutil.which("git")
    if executable is None:
        msg = "git is required for CI patch validation"
        raise RuntimeError(msg)
    # Keep blob line endings intact when comparing source outside docstring tokens.
    result = subprocess.run([executable, *args], cwd=root, check=False, capture_output=True, input=b"")
    if result.returncode:
        print(result.stdout.decode("utf-8", errors="replace"), end="")
        print(result.stderr.decode("utf-8", errors="replace"), file=sys.stderr, end="")
    result.check_returncode()
    return result.stdout.decode("utf-8")


def _table(value: object) -> dict[str, object]:
    if not isinstance(value, dict):
        msg = "unrecognised packaging table"
        raise TypeError(msg)
    return cast("dict[str, object]", value)


def _strings(value: object) -> list[str]:
    if not isinstance(value, list) or not all(isinstance(item, str) for item in cast("list[object]", value)):
        msg = "unrecognised packaging input list"
        raise TypeError(msg)
    return cast("list[str]", value)


def _package_inputs(root: Path) -> list[str]:
    """Recognise the current explicit Hatch layout; uncertain layouts cannot skip tests."""
    config = cast("dict[str, object]", tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8")))
    build_system = _table(config["build-system"])
    hatch = _table(_table(config["tool"])["hatch"])
    build = _table(hatch["build"])
    targets = _table(build["targets"])
    wheel = _table(targets["wheel"])
    sdist = _table(targets["sdist"])
    wheel_packages = _strings(wheel["packages"])
    sdist_inputs = _strings(sdist["include"])
    project = _table(config["project"])
    readme = project["readme"]
    if (
        build_system["build-backend"] != "hatchling.build"
        or set(build_system) != {"requires", "build-backend"}
        or not all(item.startswith("hatchling==") for item in _strings(build_system["requires"]))
        or set(hatch) != {"build"}
        or set(build) != {"targets", "hooks"}
        or build["hooks"] != {"custom": {"path": "scripts/build_examples.py"}}
        or set(targets) != {"wheel", "sdist"}
        or set(wheel) != {"packages"}
        or set(sdist) != {"include", "exclude"}
        or not wheel_packages
        or not sdist_inputs
        or not isinstance(readme, str)
    ):
        msg = "packaging configuration needs a fresh documentation-scope review"
        raise ValueError(msg)
    # Exclusions are deliberately ignored: an overinclusive match runs full CI.
    sources = [
        readme,
        *_strings(project["license-files"]),
        *wheel_packages,
        *guidance_sources((root / "docs" / RESOURCE_INVENTORY).read_text(encoding="utf-8")).values(),
    ]
    inputs = [*sources, *sdist_inputs, "docs/examples"]
    if any(source.startswith("/") for source in sources) or any(
        re.search(r"[*?\[!\\]", pattern) or any(part in {"", ".", ".."} for part in pattern.strip("/").split("/"))
        for pattern in inputs
    ):
        # Hatch uses gitwildmatch, including zero-directory ** matches. Do not
        # approximate its glob rules with pathlib/fnmatch and risk skipping a resource.
        msg = "packaging patterns need a fresh documentation-scope review"
        raise ValueError(msg)
    return inputs


def documentation_only(root: Path, changed: list[str]) -> bool:
    """Require an explicit allowlist, no packaged input and no first-party consumer."""
    if not changed or any(path not in DOCUMENTATION_ONLY for path in changed):
        return False
    try:
        package_inputs = _package_inputs(root)
        consumers = _git(root, "ls-files", "-z", "--", "src", "tests", "scripts", ".github").split("\0")
        text = "\n".join(
            (root / path).read_text(encoding="utf-8")
            for path in consumers
            if path and path not in {"scripts/ci_changes.py", "tests/test_ci_changes.py"}
        )
    except (KeyError, OSError, TypeError, ValueError, subprocess.CalledProcessError):
        return False
    for path in changed:
        if path.startswith("docs/work/") and _UNRESOLVED_WORK_PATH.search(text):
            return False
        for package_input in package_inputs:
            pattern = package_input.lstrip("/").rstrip("/")
            if path == pattern or path.startswith(pattern + "/"):
                return False
        if path in text or Path(path).name in text:
            return False
    return True


_Owner = ast.Module | ast.ClassDef | ast.FunctionDef | ast.AsyncFunctionDef


def _docstring_owners(node: _Owner) -> Iterator[_Owner]:
    """Visit module and class attributes, excluding locals inside function bodies."""
    yield node
    if isinstance(node, (ast.Module, ast.ClassDef)):
        for child in node.body:
            if isinstance(child, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
                yield from _docstring_owners(child)


def _docstring_signature(source: str) -> tuple[str, str, set[int]]:
    """Keep all non-docstring bytes and track which definitions already have documentation."""
    encoded = source.encode("utf-8")
    tree = ast.parse(encoded, type_comments=True)
    tokens = tokenize.tokenize(BytesIO(encoded).readline)
    if next(tokens).string != "utf-8":
        msg = "docstring comparison requires UTF-8 source"
        raise ValueError(msg)

    lines = source.split("\n")
    line_offsets = list(accumulate((len(line) + 1 for line in lines), initial=0))
    literals: dict[tuple[int, int, int | None, int | None], tuple[int, int]] = {}
    for token in tokens:
        if token.type == tokenize.STRING:
            start_row, start_column = token.start
            end_row, end_column = token.end
            # tokenize uses character offsets and ast uses UTF-8 byte offsets.
            start_byte = len(lines[start_row - 1][:start_column].encode("utf-8"))
            end_byte = len(lines[end_row - 1][:end_column].encode("utf-8"))
            literals[(start_row, start_byte, end_row, end_byte)] = (
                line_offsets[start_row - 1] + start_column,
                line_offsets[end_row - 1] + end_column,
            )

    spans: list[tuple[int, int]] = []
    documented: set[int] = set()
    for index, owner in enumerate(_docstring_owners(tree)):
        if not owner.body or not isinstance(statement := owner.body[0], ast.Expr):
            continue
        if not isinstance(statement.value, ast.Constant) or not isinstance(statement.value.value, str):
            continue
        span = literals.get((statement.lineno, statement.col_offset, statement.end_lineno, statement.end_col_offset))
        if span is None:
            continue
        documented.add(index)
        start, end = span
        line_start = line_offsets[statement.lineno - 1]
        # Only drop a whole line when it contains nothing else. Keep inline
        # statements, comments and type directives in the exact comparison.
        if not source[line_start:start].strip() and source[end : end + 1] == "\n":
            spans.append((line_start, end + 1))
            del owner.body[0]
        else:
            spans.append(span)
            statement.value = ast.Constant(value="")

    parts: list[str] = []
    previous = 0
    for start, end in sorted(spans):
        parts.append(source[previous:start])
        previous = end
    parts.append(source[previous:])
    return ast.dump(tree), "".join(parts), documented


def _docstrings_only(root: Path, base: str, changed: list[str]) -> bool:
    """Require the same regular-file modes and source outside added or edited docstrings."""
    if not changed or any(path not in DOCTEST_MODULES for path in changed):
        return False
    try:
        records = _git(root, "diff", "--raw", "--no-renames", "-z", base, "HEAD", "--").split("\0")
        # A raw NUL-delimited record is metadata followed by path. Renames are disabled.
        if records[1::2] != changed or any(
            re.fullmatch(r":100644 100644 [0-9a-f]+ [0-9a-f]+ M", record) is None for record in records[:-1:2]
        ):
            return False
        for path in changed:
            old_tree, old_code, old_docs = _docstring_signature(_git(root, "show", f"{base}:{path}"))
            tree, code, docs = _docstring_signature(_git(root, "show", f"HEAD:{path}"))
            if old_tree != tree or old_code != code or not old_docs <= docs:
                return False
    except (OSError, RecursionError, SyntaxError, ValueError, tokenize.TokenError, subprocess.CalledProcessError):
        return False
    return True


_MAIN_LINKS = (
    "https://github.com/Chain-Frost/ffa-toolkit/blob/main/",
    "https://github.com/Chain-Frost/ffa-toolkit/tree/main/",
    "https://raw.githubusercontent.com/Chain-Frost/ffa-toolkit/main/",
)


def _check_evidence_index(root: Path, tracked: set[str]) -> None:
    """Require a route for each work record and a pinned source for retired paths."""
    index = root / "docs/validation/README.md"
    entries = re.findall(
        r"^\| `([^`]+\.md)` \| [^|]+ \| \[.*?\]\(([^)]+)\)", index.read_text(encoding="utf-8"), re.MULTILINE
    )
    indexed: set[str] = set()
    for name, target in entries:
        original = f"docs/work/{name}"
        if original in indexed:
            msg = f"duplicate work record: {name}"
            raise ValueError(msg)
        indexed.add(original)
        if original in tracked and target == f"../work/{name}":
            continue
        report, _, anchor = target.partition("#")
        if not anchor or f"docs/validation/{report}" not in tracked:
            msg = f"missing indexed evidence: {target}"
            raise ValueError(msg)
        sections = (index.parent / report).read_text(encoding="utf-8").split("\n## ")[1:]
        pin = rf"https://github\.com/Chain-Frost/ffa-toolkit/blob/[0-9a-f]{{40}}/{re.escape(original)}\)"
        if not any(
            section.partition("\n")[0].lower().replace(" ", "-") == anchor and re.search(pin, section)
            for section in sections
        ):
            msg = f"missing evidence section or immutable source for {name}: {target}"
            raise ValueError(msg)
    missing = sorted(path for path in tracked - indexed if path.startswith("docs/work/"))
    if missing:
        msg = f"unindexed work records: {missing}"
        raise ValueError(msg)


def check_documentation(root: Path) -> None:
    """Check tracked Markdown text and relative and main-branch link targets, including deleted targets."""
    tracked = set(_git(root, "ls-files", "-z", "--", "*.md").split("\0")) - {""}
    for name in sorted(tracked):
        path = root / name
        text = path.read_text(encoding="utf-8")
        if "\0" in text:
            msg = f"NUL byte in Markdown document: {name}"
            raise ValueError(msg)
        text = re.sub(r"^```[^\n]*\n.*?^```[^\n]*$", "", text, flags=re.MULTILINE | re.DOTALL)
        for match in chain(_INLINE_LINK.finditer(text), _REFERENCE_LINK.finditer(text)):
            target = match.group(1)
            # PyPI needs absolute README links. Resolve our own main links against the proposed tree.
            base = path.parent
            for prefix in _MAIN_LINKS:
                if target.startswith(prefix):
                    base = root
                    target = target.removeprefix(prefix)
                    break
            url = urlsplit(target)
            if url.scheme or url.netloc or not url.path or url.path.startswith("/"):
                continue
            destination = (base / unquote(url.path)).resolve()
            if not destination.is_relative_to(root.resolve()) or not destination.exists():
                msg = f"missing or outside-checkout Markdown target in {name}: {target}"
                raise ValueError(msg)
    _check_evidence_index(root, tracked)


def check_changes(root: Path, event_name: str, before_sha: str = "") -> Scope:
    """Return the applicable scope after mandatory patch/documentation checks."""
    if event_name == "push":
        if re.fullmatch(r"[0-9a-f]{40}", before_sha) is None:
            msg = "main push needs its nonzero before SHA for whole-push whitespace validation"
            raise ValueError(msg)
        base = before_sha
        if before_sha == "0" * 40:
            if _git(root, "rev-list", "--count", "HEAD").strip() != "1":
                msg = "zero before SHA is valid only for the initial root commit"
                raise ValueError(msg)
            base = _git(root, "hash-object", "-t", "tree", "--stdin").strip()
    elif event_name in {"pull_request", "workflow_dispatch"}:
        # Default PR checkout is the merge result: its first parent is the target base.
        base = "HEAD^1"
        if event_name == "workflow_dispatch" and _git(root, "rev-list", "--count", "HEAD").strip() == "1":
            base = _git(root, "hash-object", "-t", "tree", "--stdin").strip()
    else:
        msg = f"unsupported CI event: {event_name}"
        raise ValueError(msg)
    _git(root, "diff", "--check", base, "HEAD", "--")
    changed = _git(root, "diff", "--name-only", "--no-renames", "-z", base, "HEAD", "--").split("\0")
    changed = [path for path in changed if path]
    scope = Scope.FULL
    if event_name == "pull_request":
        if documentation_only(root, changed):
            scope = Scope.DOCUMENTATION
        elif _docstrings_only(root, base, changed):
            scope = Scope.DOCSTRINGS
    check_documentation(root)
    print(f"CI scope: {scope}")
    print(f"Compared {base}..HEAD; changed paths: {len(changed)}")
    return scope


def main() -> int:
    """Publish a skip output only after every applicable preflight check has succeeded."""
    scope = check_changes(REPO_ROOT, os.environ["CI_EVENT_NAME"], os.environ.get("CI_BEFORE_SHA", ""))
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        output.write(f"full={str(scope is not Scope.DOCUMENTATION).lower()}\n")
        output.write(f"docstrings={str(scope is Scope.DOCSTRINGS).lower()}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
