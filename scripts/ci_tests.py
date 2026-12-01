"""Run the bounded routine CI suite; preserve full pytest for explicit qualification (#116)."""

import pytest

# Exact collected node IDs only. New tests and new parametrizations remain enabled.
# Remove individual entries after reviewed reinstatement; never broaden to file/pattern exclusions.
DEFERRED_NODEIDS = frozenset(
    {
        "tests/test_estimated_scale_reference.py::test_centered_log_moments_against_independent_correlated_quadrature",
        "tests/test_estimated_scale_reference.py::test_estimated_design_endpoints_against_correlated_reference",
        "tests/test_estimated_scale_reference.py::test_estimated_predictive_endpoints_against_correlated_reference",
        "tests/test_gp_predictive_precision.py::test_installed_gp_inverse[False]",
        "tests/test_gp_predictive_precision.py::test_installed_gp_inverse[True]",
        "tests/test_issue13_additional_family.py::test_issue13_additional_family[gp-negative]",
        "tests/test_issue13_additional_family.py::test_issue13_additional_family[gp-positive]",
        "tests/test_issue13_additional_family.py::test_issue13_additional_family[gp-zero]",
        "tests/test_issue13_additional_family.py::test_issue13_additional_family[gumbel]",
        "tests/test_issue13_bounded_shape.py::test_issue13_bounded_shape[gev]",
        "tests/test_issue13_bounded_shape.py::test_issue13_bounded_shape[lp3-negative]",
        "tests/test_issue13_bounded_shape.py::test_issue13_bounded_shape[lp3-positive]",
        "tests/test_issue13_installed_exposure_rating.py::test_issue13_installed_exposure_rating[exposure]",
        "tests/test_issue13_installed_exposure_rating.py::test_issue13_installed_exposure_rating[rating]",
        "tests/test_issue13_joint_lognormal.py::test_issue13_joint_estimated_scale",
        "tests/test_issue13_posterior_comparator.py::test_matched_posterior[gev-negative]",
        "tests/test_issue13_posterior_comparator.py::test_matched_posterior[gev-positive]",
        "tests/test_issue13_posterior_comparator.py::test_matched_posterior[gp-negative]",
        "tests/test_issue13_posterior_comparator.py::test_matched_posterior[ln-censored]",
        "tests/test_issue13_posterior_comparator.py::test_matched_posterior[ln-exact]",
        "tests/test_issue13_posterior_comparator.py::test_matched_posterior[lp3-negative]",
        "tests/test_issue13_posterior_comparator.py::test_matched_posterior[lp3-positive]",
        "tests/test_wp06_bound_censor_reference.py::test_fixed_budget_censored_audit_uses_complete_reference_enclosures",
        "tests/test_wp06_bound_censor_reference.py::test_fixed_scale_full_route_scalar_moments_against_analytic_reference",
        "tests/test_wp06_bound_censor_reference.py::test_fixed_scale_inverse_independent_endpoint_checks",
        "tests/test_wp06_estimated_scale_audit.py::test_estimated_design_inverse_strict_reference_and_replicate_brackets",
        "tests/test_wp06_estimated_scale_audit.py::test_estimated_predictive_inverse_strict_reference_and_replicate_brackets",
        "tests/test_wp06_estimated_scale_audit.py::test_estimated_return_period_limits_full_endpoint_and_replicate_acceptance",
        "tests/test_wp06_estimated_scale_audit.py::test_estimated_scale_finite_lower_design_mean_fixed_budget",
    }
)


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
    print("Full scientific qualification: python -m pytest (manual quality or release preparation).", flush=True)
    return int(pytest.main(["--durations=25"], plugins=[RoutineSelection()]))


if __name__ == "__main__":
    raise SystemExit(main())
