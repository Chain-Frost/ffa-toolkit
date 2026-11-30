"""Frozen independent GP probability enclosures and actual installed sampler replays."""

import json
from dataclasses import replace
from decimal import Decimal
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.additional_posterior import execute_additional_posterior
from ffa_methods.bayesian_workflow import _additional_model  # pyright: ignore[reportPrivateUsage]
from ffa_methods.censored_reference import CensoredReferenceError, ReferenceControls
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.gp_precision import audit_gp_probability_precision, gp_probability_request
from ffa_methods.gp_precision_reference import GPProbabilityRequest, gp_probability_reference
from ffa_methods.importance_precision import PrecisionPlan, PrecisionRequest, PrecisionState, PrecisionUnavailableError
from ffa_methods.importance_sampling import ExplicitSamplingControls
from ffa_methods.reporting import report_document

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
AEP = ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY
CDF = ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY


def _inputs() -> tuple[bytes, dict[str, object]]:
    return (
        (EXAMPLES / "bayesian-additional-ams.csv").read_bytes(),
        cast(dict[str, object], json.loads((EXAMPLES / "bayesian-gp-settings.json").read_bytes())),
    )


def _controls(*, level: int = 5, extent: int = 12, requests: int = 1) -> ReferenceControls:
    cells = 2 * extent * 2**level
    return ReferenceControls(
        extent=extent,
        dyadic_level=level,
        maximum_cells=cells,
        maximum_cell_terms=cells * (15 + requests),
        maximum_log_ratio=8.0,
    )


@pytest.mark.parametrize(
    ("shape", "normalizer", "aep"),
    [
        (0.2, "0.006524679580217587283781437621924971", "0.275250597300552412652929474885514396"),
        (0.0, "0.008424286718514224861996648639343764", "0.231486318064732452084511070302179576"),
        (-0.2, "0.011098459334719264011571892337758568", "0.180378766352501996472187851043917481"),
    ],
)
def test_independent_probability_enclosure(shape: float, normalizer: str, aep: str) -> None:
    raw, settings = _inputs()
    settings["fixed_shape"] = shape
    model = _additional_model(raw, settings)
    controls = _controls(requests=3)
    requests = (
        GPProbabilityRequest(discharge=4.0, survival=True),
        GPProbabilityRequest(discharge=4.0, survival=False),
        GPProbabilityRequest(discharge=1.0, survival=True),
    )
    ref = gp_probability_reference(model, controls, requests)
    assert ref.ratio_eligible
    assert ref.normalizer.contains(Decimal(normalizer))
    assert ref.values[0].bounds.contains(Decimal(aep))
    assert ref.values[1].bounds.contains(1 - Decimal(aep))
    assert ref.values[2].bounds.lower == ref.values[2].bounds.upper == 1
    assert ref.reserved_cell_terms == controls.maximum_cell_terms
    assert ref.values[0].bounds.upper - ref.values[0].bounds.lower < Decimal("0.1")
    with pytest.raises(CensoredReferenceError, match="cell-term"):
        gp_probability_reference(
            model, replace(controls, maximum_cell_terms=controls.maximum_cell_terms - 1), requests
        )


def test_direct_rare_tail_reference() -> None:
    raw, settings = _inputs()
    model = _additional_model(raw, settings)
    ref = gp_probability_reference(model, _controls(), (GPProbabilityRequest(discharge=100000.0, survival=True),))
    bounds = ref.values[0].bounds
    assert bounds.contains(Decimal("1.442633290401730834183205911600980179e-20"))
    assert bounds.lower > Decimal("1e-20")
    assert bounds.upper < Decimal("2e-20")


def _request_record(meaning: ResultMeaning) -> dict[str, object]:
    return {
        "meaning": meaning.value,
        "absolute_tolerance": 0.03,
        "non_exceedance": None,
        "discharge": 4.0,
        "interval_mass": None,
        "side": None,
        "log_moment": None,
    }


def _moving_settings() -> tuple[bytes, dict[str, object]]:
    raw, settings = _inputs()
    settings["fixed_shape"] = -0.5
    prior = cast(dict[str, object], settings["prior"])
    prior["covariance"] = [[0.8**2]]
    controls = _controls(level=9, extent=8, requests=2)
    settings["precision"] = {
        "mode": "fixed_budget_reference/1",
        "audit_seeds": [51, 123],
        "maximum_total_draws": 6400,
        "maximum_scalar_evaluations": 86400,
        "alpha": 0.05,
        "minimum_side_count": 20,
        "minimum_side_ess": 10,
        "maximum_log_ratio": 8.0,
        "criterion_source": "synthetic regression; absolute probability tolerance 0.03",
        "requests": [_request_record(AEP), _request_record(CDF)],
        "reference_controls": {
            "route": "gp_fixed_location_shape_probability",
            "extent": controls.extent,
            "dyadic_level": controls.dyadic_level,
            "maximum_cells": controls.maximum_cells,
            "maximum_cell_terms": controls.maximum_cell_terms,
        },
    }
    return raw, settings


def test_installed_moving_support_precision_replay() -> None:
    raw, settings = _moving_settings()
    result, report_settings = calculate_from_bytes(raw, json.dumps(settings).encode())
    audit = result.precision_audit
    assert audit is not None
    assert audit.state == PrecisionState.CONDITIONAL_PASS, audit.attempts
    assert audit.completed_count == 3
    assert audit.plan.seeds == (87, 51, 123)
    assert audit.reserved_evaluations == 38400
    assert report_settings["precision_scheduled_draws_including_report"] == 6400
    ref = audit.gp_probability_reference
    assert ref is not None
    assert ref.normalizer.contains(Decimal("0.009316333135196238889059379006596802"))
    assert ref.values[0].bounds.contains(Decimal("0.204012282644171532140183199737212769"))
    assert ref.values[1].bounds.contains(Decimal("0.795987717355828467859816800262787231"))
    assert all(check.scalar_checks for attempt in audit.attempts[1:] for check in attempt.outputs)
    model = _additional_model(raw, settings)
    run = execute_additional_posterior(model, sampling=audit.plan.primary)
    assert run.moments.zero_weight_count > 0
    doc = report_document(result, settings=report_settings)
    ledger = cast(dict[str, object], doc["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/7"
    rows = cast(list[dict[str, object]], doc["results"])
    for i, meaning in enumerate((AEP, CDF)):
        row = next(row for row in rows if row["meaning"] == meaning.value)
        assert row["precision_state"] == "conditional_pass"
        assert row["value"] == audit.attempts[0].outputs[i].estimate
    assert all(
        row["precision_state"] == "not_assessed" for row in rows if row["meaning"] not in (AEP.value, CDF.value)
    )


def test_budget_and_unsupported_routes() -> None:
    raw, settings = _moving_settings()
    precision = cast(dict[str, object], settings["precision"])
    precision["maximum_total_draws"] = 6399
    with pytest.raises(ValueError, match="resource budget"):
        calculate_from_bytes(raw, json.dumps(settings).encode())
    precision["maximum_total_draws"] = 6400
    precision["maximum_scalar_evaluations"] = 86399
    with pytest.raises(ValueError, match="output evaluations"):
        calculate_from_bytes(raw, json.dumps(settings).encode())
    precision["maximum_scalar_evaluations"] = 86400
    ref = cast(dict[str, object], precision["reference_controls"])
    ref["maximum_cell_terms"] = _controls(level=9, extent=8, requests=2).maximum_cell_terms - 1
    result, _ = calculate_from_bytes(raw, json.dumps(settings).encode())
    audit = result.precision_audit
    assert audit is not None
    assert audit.state == PrecisionState.INDETERMINATE
    assert audit.attempted_count == 0
    with pytest.raises(PrecisionUnavailableError, match="only expected"):
        gp_probability_request(
            PrecisionRequest(
                meaning=ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP, discharge=4.0, absolute_tolerance=0.1
            )
        )


def test_true_rare_tail_collapse_is_not_a_pass() -> None:
    raw, settings = _moving_settings()
    model = _additional_model(raw, settings)
    sampling = ExplicitSamplingControls(
        draw_count=400, random_seed=87, minimum_effective_size=20, maximum_single_weight=0.1
    )
    run = execute_additional_posterior(model, sampling=sampling)
    controls = _controls(level=2)
    plan = PrecisionPlan(
        primary=sampling,
        audit_seeds=(51, 123),
        maximum_total_draws=1200,
        maximum_scalar_evaluations=4800,
        alpha=0.05,
        minimum_side_count=5,
        minimum_side_ess=3,
        maximum_log_ratio=8.0,
        criterion_source="synthetic exterior-support collapse",
        gp_probability_reference_controls=controls,
    )
    audit = audit_gp_probability_precision(
        model=model,
        provenance=run.particles.provenance,
        plan=plan,
        requests=(PrecisionRequest(meaning=AEP, discharge=1e6, absolute_tolerance=1e-8),),
    )
    assert audit.state == PrecisionState.INDETERMINATE
    assert audit.attempted_count == 3
    assert audit.attempts[0].outputs[0].estimate is None
