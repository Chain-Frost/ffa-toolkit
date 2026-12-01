"""The routine budget selector must not hide unlisted tests or stale exclusions."""

import pytest

from scripts.ci_tests import DEFERRED_NODEIDS, select_routine_nodeids


def test_routine_selection_matches_exact_node_ids() -> None:
    old = "tests/test_example.py::test_science[old]"
    new = "tests/test_example.py::test_science[new]"
    other = "tests/test_example.py::test_failure"
    assert select_routine_nodeids([other, old, new], frozenset({old})) == [other, new]


def test_routine_selection_rejects_stale_exclusions() -> None:
    with pytest.raises(pytest.UsageError, match="Stale deferred test IDs"):
        select_routine_nodeids(["tests/test_example.py::test_new"], frozenset({"tests/test_example.py::test_old"}))


def test_routine_selection_cannot_exclude_entire_suite() -> None:
    with pytest.raises(pytest.UsageError, match="nonempty test suite"):
        select_routine_nodeids(["test_old"], frozenset({"test_old"}))


def test_routine_selection_without_deferrals_preserves_collection() -> None:
    nodeids = ["test_one", "test_two"]
    assert select_routine_nodeids(nodeids, frozenset()) == nodeids


def test_deferral_manifest_contains_individual_test_ids() -> None:
    assert all(nodeid.startswith("tests/") and ".py::test_" in nodeid for nodeid in DEFERRED_NODEIDS)
