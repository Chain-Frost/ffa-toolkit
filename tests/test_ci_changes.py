"""Exercise CI skip decisions against real Git patches and packaging consumers."""

import shutil
import subprocess
from pathlib import Path

import pytest

from scripts import ci_changes

ROOT = Path(__file__).resolve().parents[1]
RECEIPT = "docs/work/assignment-e-optimization-validation.md"
DOCTEST_MODULE = "src/ffa_toolkit/distributions.py"
ORIGINAL_DOCSTRING = '"""Original prose."""'


def _git(root: Path, *args: str) -> str:
    executable = shutil.which("git")
    assert executable is not None
    command = [
        executable,
        "-c",
        "user.name=CI scope test",
        "-c",
        "user.email=ci-scope@example.invalid",
        "-c",
        "commit.gpgsign=false",
        "-c",
        "core.autocrlf=false",
        *args,
    ]
    # Fixed Git executable and argument vector; no shell or downloaded code.
    return subprocess.run(command, cwd=root, check=True, capture_output=True, encoding="utf-8").stdout.strip()  # noqa: S603


def _write(root: Path, name: str, text: str) -> None:
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def _commit(root: Path) -> None:
    _git(root, "add", "--all")
    _git(root, "commit", "--quiet", "-m", "CI scope fixture")


@pytest.fixture(scope="module")
def initial_repository(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Commit the maintained package manifest and synthetic inputs once."""
    root = tmp_path_factory.mktemp("initial-repository")
    _git(root, "init", "--quiet", "--initial-branch=main")
    _write(root, "pyproject.toml", (ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    inventory = "docs/resource-inventory.txt"
    _write(root, inventory, (ROOT / inventory).read_text(encoding="utf-8"))
    _write(root, "README.md", "# Package\n")
    _write(root, "docs/development.md", "# Development\n")
    _write(root, RECEIPT, "# Reviewed research receipt\n")
    name = Path(RECEIPT).name
    _write(root, "docs/validation/README.md", f"| `{name}` | Evidence | [Receipt](../work/{name}) |\n")
    _write(root, "src/ffa_toolkit/example.py", "VALUE = 1\n")
    _commit(root)
    return root


@pytest.fixture
def repository(initial_repository: Path, tmp_path: Path) -> Path:
    """Isolate the index, refs and working tree for each real Git patch."""
    return shutil.copytree(initial_repository, tmp_path / "repository")


def test_documentation_shortcut_and_manual_full_validation(repository: Path) -> None:
    _write(repository, "docs/development.md", "# Updated development\n\n[Package](../README.md)\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.DOCUMENTATION
    assert ci_changes.check_changes(repository, "workflow_dispatch") is ci_changes.Scope.FULL


def test_new_method_docstring_preserves_body_and_existing_docs(repository: Path) -> None:
    original = "class Model:\n    def fit(self):\n        return 1\n"
    updated = original.replace("        return", '        """Fit the model."""\n        return')
    _write(repository, DOCTEST_MODULE, original)
    _commit(repository)
    _write(repository, DOCTEST_MODULE, updated)
    _commit(repository)
    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.DOCSTRINGS
    _write(repository, DOCTEST_MODULE, original)
    _commit(repository)
    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_docstring_shortcut_and_full_non_pr_validation(
    repository: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source = ORIGINAL_DOCSTRING + '\n\nclass Mesuré:\n    def café(self): """Old units."""; return 1\n'
    _write(repository, DOCTEST_MODULE, source)
    _commit(repository)
    before = _git(repository, "rev-parse", "HEAD")
    _write(repository, DOCTEST_MODULE, source.replace("Original prose.", "Updated\nsummary.").replace("Old", "New"))
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.DOCSTRINGS
    assert ci_changes.check_changes(repository, "workflow_dispatch") is ci_changes.Scope.FULL
    assert ci_changes.check_changes(repository, "push", before) is ci_changes.Scope.FULL

    output = tmp_path / "github-output"
    monkeypatch.setattr(ci_changes, "REPO_ROOT", repository)
    monkeypatch.setenv("CI_EVENT_NAME", "pull_request")
    monkeypatch.setenv("GITHUB_OUTPUT", str(output))
    assert ci_changes.main() == 0
    assert output.read_text(encoding="utf-8") == "full=true\ndocstrings=true\n"


@pytest.mark.parametrize(
    "updated",
    [
        '"""New prose."""\nVALUE = 2\n',
        '"""New prose."""\nVALUE = 1  # noqa\n',
        '"""New prose."""\nVALUE = (1)\n',
        '"""New prose."""\nVALUE = 0x1\n',
        '"""New prose."""\n\nVALUE = 1\n',
        '"""New prose.""" "Concatenated."\nVALUE = 1\n',
        'f"""New prose."""\nVALUE = 1\n',
        '"""Unterminated prose.\nVALUE = 1\n',
        "VALUE = 1\n",
    ],
)
def test_scope_rejects_changes_outside_existing_single_literal_docstrings(repository: Path, updated: str) -> None:
    _write(repository, DOCTEST_MODULE, ORIGINAL_DOCSTRING + "\nVALUE = 1\n")
    _commit(repository)
    _write(repository, DOCTEST_MODULE, updated)
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_mode_change_rejects_docstring_shortcut(repository: Path) -> None:
    _write(repository, DOCTEST_MODULE, ORIGINAL_DOCSTRING + "\n")
    _commit(repository)
    _write(repository, DOCTEST_MODULE, '"""New prose."""\n')
    _git(repository, "add", DOCTEST_MODULE)
    _git(repository, "update-index", "--chmod=+x", DOCTEST_MODULE)
    _git(repository, "commit", "--quiet", "-m", "Change source mode")

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


@pytest.mark.parametrize("other_path", ["docs/development.md", "src/ffa_toolkit/example.py"])
def test_other_paths_reject_docstring_shortcut(repository: Path, other_path: str) -> None:
    _write(repository, DOCTEST_MODULE, ORIGINAL_DOCSTRING + "\n")
    _write(repository, other_path, ORIGINAL_DOCSTRING + "\n")
    _commit(repository)
    for path in (DOCTEST_MODULE, other_path):
        _write(repository, path, '"""New prose."""\n')
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_new_module_with_only_a_docstring_runs_full_suite(repository: Path) -> None:
    _write(repository, DOCTEST_MODULE, ORIGINAL_DOCSTRING + "\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_shallow_pr_merge_checks_earlier_code_change(repository: Path, tmp_path: Path) -> None:
    """The last PR commit is prose, but the whole merge patch contains numerical code."""
    _git(repository, "checkout", "--quiet", "-b", "feature")
    _write(repository, "src/ffa_toolkit/example.py", "VALUE = 2\n")
    _commit(repository)
    _write(repository, "docs/development.md", "# Final PR prose\n")
    _commit(repository)
    _git(repository, "checkout", "--quiet", "main")
    _write(repository, "README.md", "# Base advanced independently\n")
    _commit(repository)
    _git(repository, "merge", "--quiet", "--no-ff", "--no-edit", "feature")

    checkout = tmp_path / "shallow-checkout"
    _git(tmp_path, "clone", "--quiet", "--no-local", "--depth=2", repository.as_uri(), str(checkout))
    assert _git(checkout, "rev-parse", "--is-shallow-repository") == "true"
    assert ci_changes.check_changes(checkout, "pull_request") is ci_changes.Scope.FULL


def test_rename_into_documentation_cannot_hide_deleted_code(repository: Path) -> None:
    (repository / "src/ffa_toolkit/example.py").replace(repository / RECEIPT)
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_main_whitespace_check_covers_all_pushed_commits(repository: Path) -> None:
    before = _git(repository, "rev-parse", "HEAD")
    _write(repository, "src/ffa_toolkit/example.py", "VALUE = 2   \n")
    _commit(repository)
    _write(repository, "docs/development.md", "# Clean final commit\n")
    _commit(repository)
    assert _git(repository, "diff", "--check", "HEAD^1", "HEAD") == ""

    with pytest.raises(subprocess.CalledProcessError):
        ci_changes.check_changes(repository, "push", before)


@pytest.mark.parametrize(
    "path",
    [
        "docs/methods/lh-moments-gev.md",
        "docs/method-registry.json",
        "docs/references.md",
        "docs/examples/input.csv",
        "docs/example-inventory.txt",
        "docs/resource-inventory.txt",
        "scripts/build_examples.py",
        "reference/fixture.json",
        "qualification/evidence.json",
        ".github/workflows/python-quality.yml",
        "docs/unreviewed-document.md",
        "docs/work/unreviewed-evidence.md",
    ],
)
def test_protected_or_unreviewed_input_runs_full_suite(repository: Path, path: str) -> None:
    if path.startswith("docs/work/"):
        name = Path(path).name
        with (repository / "docs/validation/README.md").open("a", encoding="utf-8") as index:
            index.write(f"| `{name}` | Evidence | [New](../work/{name}) |\n")
        _commit(repository)
    _write(repository, path, "Changed input\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_mixed_code_and_administrative_prose_runs_full_suite(repository: Path) -> None:
    _write(repository, "src/ffa_toolkit/example.py", "VALUE = 2\n")
    _write(repository, "docs/development.md", "# Updated instructions\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


@pytest.mark.parametrize(
    ("metadata_input", "document"),
    [
        ("readme", "docs/development.md"),
        ("readme", "./docs/development.md"),
        ("readme", "docs//development.md"),
        ("license-files", "docs/development.md"),
    ],
)
def test_metadata_document_cannot_use_shortcut_after_admission(
    repository: Path, metadata_input: str, document: str
) -> None:
    manifest = repository / "pyproject.toml"
    text = manifest.read_text(encoding="utf-8")
    if metadata_input == "readme":
        text = text.replace('readme = "README.md"', f'readme = "{document}"')
    else:
        text = text.replace('license-files = ["LICENSE"]', f'license-files = ["LICENSE", "{document}"]')
    manifest.write_text(text, encoding="utf-8", newline="\n")
    _commit(repository)
    _write(repository, "docs/development.md", "# Updated installed metadata\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


@pytest.mark.parametrize("pattern", ["/docs/**", "/docs/**/*.md"])
def test_broader_package_glob_vetoes_previously_safe_document(repository: Path, pattern: str) -> None:
    manifest = repository / "pyproject.toml"
    text = manifest.read_text(encoding="utf-8").replace('    "/src/ffa_toolkit",', f'    "{pattern}",')
    manifest.write_text(text, encoding="utf-8", newline="\n")
    _commit(repository)
    _write(repository, "docs/development.md", "# Now packaged by a broad glob\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


@pytest.mark.parametrize("change", ["custom-hook", "default-sdist", "default-wheel"])
def test_uncertain_packaging_layout_runs_full_suite(repository: Path, change: str) -> None:
    manifest = repository / "pyproject.toml"
    text = manifest.read_text(encoding="utf-8")
    if change == "custom-hook":
        text = text.replace('path = "scripts/build_examples.py"', 'path = "hooks.py"')
    elif change == "default-wheel":
        text = text.replace('packages = ["src/ffa_toolkit"]', "packages = []")
    else:
        start = text.index("include = [", text.index("[tool.hatch.build.targets.sdist]"))
        end = text.index("]", start)
        text = text[:start] + "include = []" + text[end + 1 :]
    manifest.write_text(text, encoding="utf-8", newline="\n")
    _commit(repository)
    _write(repository, "docs/development.md", "# Hook inputs need review\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_first_party_consumer_vetoes_documentation_shortcut(repository: Path) -> None:
    _write(
        repository,
        "tests/test_resource.py",
        'from pathlib import Path\n\nINPUT = Path("docs") / "development.md"\n',
    )
    _commit(repository)
    _write(repository, "docs/development.md", "# A test now consumes these bytes\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_reviewed_receipt_shortcut_ignores_references_to_other_receipts(repository: Path) -> None:
    _write(repository, "tests/test_evidence.py", '"""Evidence in docs/work/another-receipt.md."""\n')
    _write(repository, RECEIPT, "# Updated historical receipt\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL

    _write(repository, RECEIPT, "# Revised historical receipt\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.DOCUMENTATION


@pytest.mark.parametrize("consumer", ["tests/test_evidence.py", ".github/workflows/evidence.yml"])
def test_reviewed_receipt_cannot_skip_after_adding_consumer(repository: Path, consumer: str) -> None:
    _write(repository, consumer, f"# Opens {RECEIPT}\n")
    _commit(repository)
    _write(repository, RECEIPT, "# Updated evidence input\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_ambiguous_work_directory_consumer_runs_full_suite(repository: Path) -> None:
    _write(repository, "scripts/check_evidence.py", 'from pathlib import Path\n\nPath("docs/work").glob("*.md")\n')
    _commit(repository)
    _write(repository, RECEIPT, "# Updated evidence input\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_reviewed_receipt_cannot_skip_after_adding_to_package(repository: Path) -> None:
    inventory = repository / "docs/resource-inventory.txt"
    names = sorted([*inventory.read_text(encoding="utf-8").splitlines(), RECEIPT])
    inventory.write_text("\n".join(names) + "\n", encoding="utf-8", newline="\n")
    _commit(repository)
    _write(repository, RECEIPT, "# Updated offline evidence input\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_unreadable_consumer_cannot_authorize_shortcut(repository: Path) -> None:
    (repository / "src/ffa_toolkit/input.bin").write_bytes(b"\xff\xfe")
    _commit(repository)
    _write(repository, "docs/development.md", "# Consumer scan is uncertain\n")
    _commit(repository)

    assert ci_changes.check_changes(repository, "pull_request") is ci_changes.Scope.FULL


def test_push_without_usable_before_sha_fails_closed(repository: Path) -> None:
    for before in ("", "not-a-commit"):
        with pytest.raises(ValueError, match="before SHA"):
            ci_changes.check_changes(repository, "push", before)


def test_failed_documentation_validation_never_emits_skip_output(
    repository: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write(repository, "docs/development.md", "# Updated prose\n\n[Missing](missing.md)\n")
    _commit(repository)
    output = tmp_path / "github-output"
    monkeypatch.setattr(ci_changes, "REPO_ROOT", repository)
    monkeypatch.setenv("CI_EVENT_NAME", "pull_request")
    monkeypatch.setenv("GITHUB_OUTPUT", str(output))

    with pytest.raises(ValueError, match="Markdown target"):
        ci_changes.main()
    assert not output.exists()

    _write(repository, "docs/development.md", "# Fixed prose\n\n[Package](../README.md)\n")
    _commit(repository)
    assert ci_changes.main() == 0
    assert output.read_text(encoding="utf-8") == "full=false\ndocstrings=false\n"


@pytest.mark.parametrize("event", ["pull_request", "push", "workflow_dispatch"])
def test_full_scope_still_checks_relative_links(repository: Path, event: str) -> None:
    before = _git(repository, "rev-parse", "HEAD")
    _write(repository, "src/ffa_toolkit/example.py", "VALUE = 2\n")
    _write(repository, RECEIPT, "# Updated receipt\n\n[Missing](missing.md)\n")
    _commit(repository)

    with pytest.raises(ValueError, match="Markdown target"):
        ci_changes.check_changes(repository, event, before)


def test_document_deletion_checks_inbound_links(repository: Path) -> None:
    _write(repository, "docs/development.md", f"# Instructions\n\n[Receipt]({RECEIPT.removeprefix('docs/')})\n")
    _commit(repository)
    (repository / RECEIPT).unlink()
    _commit(repository)

    with pytest.raises(ValueError, match="Markdown target"):
        ci_changes.check_changes(repository, "pull_request")


def test_initial_root_commit_gets_full_push_and_manual_validation(repository: Path) -> None:
    assert ci_changes.check_changes(repository, "push", "0" * 40) is ci_changes.Scope.FULL
    assert ci_changes.check_changes(repository, "workflow_dispatch") is ci_changes.Scope.FULL
    _write(repository, "other.txt", "another commit\n")
    _commit(repository)
    with pytest.raises(ValueError, match="initial root commit"):
        ci_changes.check_changes(repository, "push", "0" * 40)


@pytest.mark.parametrize(
    "prefix",
    [
        "https://github.com/Chain-Frost/ffa-toolkit/blob/main/",
        "https://raw.githubusercontent.com/Chain-Frost/ffa-toolkit/main/",
    ],
)
def test_absolute_main_links_follow_proposed_tree(repository: Path, prefix: str) -> None:
    target = repository / "docs/plot example.svg"
    _write(repository, "docs/plot example.svg", "<svg/>")
    _write(
        repository,
        "docs/development.md",
        f"![Plot]({prefix}docs/plot%20example.svg#series)\n[External](https://example.org/guide)\n",
    )
    _commit(repository)
    ci_changes.check_documentation(repository)
    target.unlink()
    with pytest.raises(ValueError, match="missing or outside-checkout"):
        ci_changes.check_documentation(repository)


def test_evidence_index_requires_new_records_and_pinned_replacements(repository: Path) -> None:
    _write(repository, "docs/work/new.md", "# Investigation\n")
    _commit(repository)
    with pytest.raises(ValueError, match="unindexed work"):
        ci_changes.check_documentation(repository)

    name = Path(RECEIPT).name
    _git(repository, "rm", RECEIPT)
    _write(
        repository,
        "docs/validation/README.md",
        f"| `{name}` | Historical | [Study](study.md#first-result) |\n"
        "| `new.md` | Evidence | [New](../work/new.md) |\n",
    )
    report = "docs/validation/study.md"
    _write(repository, report, "# Study\n\n## First result\n")
    _commit(repository)
    with pytest.raises(ValueError, match="immutable source"):
        ci_changes.check_documentation(repository)
    pin = _git(repository, "rev-parse", "HEAD^").strip()
    _write(
        repository,
        report,
        f"# Study\n\n## First result\n[Source](https://github.com/Chain-Frost/ffa-toolkit/blob/{pin}/{RECEIPT})\n",
    )
    ci_changes.check_documentation(repository)
