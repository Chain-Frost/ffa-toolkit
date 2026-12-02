"""Run the bounded routine CI suite; preserve full pytest for explicit qualification (#116)."""

import pytest

# Exact collected node IDs only. New tests and new parametrizations remain enabled.
# Remove individual entries after reviewed reinstatement; never broaden to file/pattern exclusions.
DEFERRED_NODEIDS: frozenset[str] = frozenset()


def select_routine_nodeids(nodeids: list[str], deferred: frozenset[str]) -> list[str]:
    """Fail closed on stale exclusions, and preserve all other collected tests in order."""
    missing = deferred.difference(nodeids)
    if missing:
        msg = f"Stale deferred test IDs; reconcile issue #116 before routine CI: {sorted(missing)}"
        raise pytest.UsageError(msg)
    selected = [nodeid for nodeid in nodeids if nodeid not in deferred]
    if not selected:
        msg = "Routine CI must retain a nonempty test suite"
        raise pytest.UsageError(msg)
    return selected


class RoutineSelection:
    """Deselect only the explicitly tracked expensive cases after normal collection."""

    def pytest_collection_modifyitems(self, config: pytest.Config, items: list[pytest.Item]) -> None:
        retained = set(select_routine_nodeids([item.nodeid for item in items], DEFERRED_NODEIDS))
        excluded = [item for item in items if item.nodeid not in retained]
        items[:] = [item for item in items if item.nodeid in retained]
        if excluded:
            config.hook.pytest_deselected(items=excluded)


def main() -> int:
    """Run every collected test except the exact temporary exclusions."""
    print(f"Routine CI: {len(DEFERRED_NODEIDS)} temporarily deferred scientific tests; issue #116.", flush=True)
    for nodeid in sorted(DEFERRED_NODEIDS):
        print(f"Deferred: {nodeid}", flush=True)
    print("Routine issue #13 comparators: seed 87; no case or tolerance changes.", flush=True)
    print("Full two-seed qualification: python -m pytest (manual quality or release preparation).", flush=True)
    return int(pytest.main(["--routine-comparators", "--durations=25"], plugins=[RoutineSelection()]))


if __name__ == "__main__":
    raise SystemExit(main())
