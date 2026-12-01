"""Independent GP inverse references, actual sampler acceptance and budget refusal."""

import json
from dataclasses import replace
from decimal import Decimal
from math import inf
from pathlib import Path
from statistics import NormalDist
from typing import cast
from unittest.mock import Mock

import pytest

from ffa_methods import gp_precision
from ffa_methods.bayesian_workflow import _additional_model  # pyright: ignore[reportPrivateUsage]
from ffa_methods.censored_reference import CensoredReferenceError, ReferenceControls
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.gp_precision_reference import GPInverseReference, GPProbabilityRequest, prepare_gp_inverse_reference
from ffa_methods.importance_precision import PrecisionState
from ffa_methods.reporting import report_document

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
MEANING = ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE


def _request(p: float, tolerance: float) -> dict[str, object]:
    return {
        "meaning": MEANING.value,
        "absolute_tolerance": tolerance,
        "non_exceedance": p,
        "discharge": None,
        "interval_mass": None,
        "side": None,
        "log_moment": None,
    }


def _settings(negative: bool = False) -> tuple[bytes, dict[str, object]]:
    raw = (EXAMPLES / "bayesian-additional-ams.csv").read_bytes()
    settings = cast(dict[str, object], json.loads((EXAMPLES / "bayesian-gp-settings.json").read_bytes()))
    if negative:
        settings["fixed_shape"] = -0.5
        prior = cast(dict[str, object], settings["prior"])
        prior["covariance"] = [[0.8**2]]
    pairs = ((0.8, 0.3),) if negative else ((0.2, 0.025), (0.99, 0.5))
    outputs = cast(dict[str, object], settings["outputs"])
    outputs["non_exceedance_probabilities"] = [p for p, _ in pairs]
    outputs["discharges"] = []
    level = 9 if negative else 10
    cells = 16 * 2**level
    settings["precision"] = {
        "mode": "fixed_budget_reference/1",
        "audit_seeds": [51, 123],
        "maximum_total_draws": 6400,
        "maximum_scalar_evaluations": 1744000 if negative else 3472000,
        "alpha": 0.05,
        "minimum_side_count": 20,
        "minimum_side_ess": 10,
        "maximum_log_ratio": 8.0,
        "criterion_source": "frozen independent GP predictive inverse regression",
        "requests": [_request(p, tolerance) for p, tolerance in pairs],
        "reference_controls": {
            "route": "gp_fixed_location_shape_predictive_inverse",
            "extent": 8,
            "dyadic_level": level,
            "maximum_cells": cells,
            "maximum_cell_terms": cells * (15 + 2 * len(pairs)),
        },
    }
    return raw, settings


@pytest.mark.parametrize("negative", [False, True])
def test_installed_gp_inverse(negative: bool) -> None:
    raw, settings = _settings(negative)
    result, meta = calculate_from_bytes(raw, json.dumps(settings).encode())
    audit = result.precision_audit
    assert audit is not None
    assert audit.state == PrecisionState.CONDITIONAL_PASS, audit.attempts
    assert audit.completed_count == 3
    assert audit.plan.seeds == (87, 51, 123)
    count = 1 if negative else 2
    assert audit.reserved_evaluations == 4800 * 260 * count
    assert audit.critical_value >= -NormalDist().inv_cdf(0.05 / (8 * count))
    assert meta["precision_scheduled_draws_including_report"] == 6400
    reservation = audit.inverse_reference_reservation
    assert reservation is not None
    assert reservation.cells == (8192 if negative else 16384)
    assert reservation.cell_terms == (139264 if negative else 311296)
    assert audit.gp_probability_reference is not None
    assert audit.gp_probability_reference.reserved_cell_terms == reservation.cell_terms
    reference_quantiles = (
        (4.02903362704387158043164153505969548810228898,)
        if negative
        else (
            1.45918363782688346807055206219763731016352753,
            16.8155870674174940325936002008820197733622326,
        )
    )
    for index, expected in enumerate(reference_quantiles):
        primary = audit.attempts[0].outputs[index]
        assert primary.window is not None
        assert primary.window.contains(expected)
        reference = primary.inverse_reference
        assert isinstance(reference, GPInverseReference)
        probability = primary.request.inverse_level
        assert reference.survival == (probability > 0.5)
        target = Decimal(1 - probability if reference.survival else probability)
        for replicate in audit.attempts[1:]:
            check = replicate.outputs[index]
            assert check.inverse_reference == reference
            assert len(check.inverse_endpoint_checks) == 2
            assert check.estimate is not None
            assert primary.window.contains(check.estimate)
            for endpoint, endpoint_check in zip(reference.endpoints, check.inverse_endpoint_checks, strict=True):
                scalar = endpoint_check.scalar_check
                assert scalar is not None
                assert scalar.interval is not None
                assert scalar.reference == endpoint.probability
                assert Decimal(scalar.interval.lower) <= endpoint.probability.lower
                assert endpoint.probability.upper <= Decimal(scalar.interval.upper)
            left, right = reference.endpoints
            if reference.survival:
                assert left.probability.lower > target > right.probability.upper
            else:
                assert left.probability.upper < target < right.probability.lower
    doc = report_document(result, settings=meta)
    ledger = cast(dict[str, object], doc["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/8"
    assert ledger["inverse_reference_reservation"] == {
        "cells": reservation.cells,
        "cell_terms": reservation.cell_terms,
    }
    rows = cast(list[dict[str, object]], doc["results"])
    for index, request in enumerate(audit.requests):
        row = next(
            row
            for row in rows
            if row["meaning"] == MEANING.value and row["input_probability"] == request.non_exceedance
        )
        assert row["precision_state"] == "conditional_pass"
        assert row["value"] == audit.attempts[0].outputs[index].estimate
    assert all(row["precision_state"] == "not_assessed" for row in rows if row["meaning"] != MEANING.value)


def test_reference_partition_mixed_scalar_and_inverse() -> None:
    raw, settings = _settings()
    model = _additional_model(raw, settings)
    controls = ReferenceControls(
        extent=12, dyadic_level=6, maximum_cells=1536, maximum_cell_terms=29184, maximum_log_ratio=8.0
    )
    scalar = GPProbabilityRequest(discharge=4.0, survival=True)
    prepared = prepare_gp_inverse_reference(model, controls, (scalar,), inverse_count=1)
    assert prepared.reference.normalizer.contains(Decimal("0.00652467958021758728378143762192497103"))
    assert prepared.reference.values[0].bounds.contains(Decimal("0.275250597300552412652929474885514396"))
    endpoints = prepared.endpoints(16.3, 17.3, survival=True)
    assert endpoints.endpoints[0].probability.contains(Decimal("0.0110236471442754700491052469561016080"))
    assert endpoints.endpoints[1].probability.contains(Decimal("0.00914088193351707826336221329147749488"))
    assert prepared.reference.reserved_cell_terms == 27648
    with pytest.raises(CensoredReferenceError, match="cell-term"):
        prepare_gp_inverse_reference(model, replace(controls, maximum_cell_terms=27647), (scalar,), inverse_count=1)
    with pytest.raises(CensoredReferenceError, match="strictly above"):
        prepared.endpoints(1.0, 2.0, survival=False)


def test_inverse_resource_and_route_refusal() -> None:
    raw, settings = _settings()
    precision = cast(dict[str, object], settings["precision"])
    for key, value, match in (
        ("maximum_total_draws", 6400, "resource budget"),
        ("maximum_scalar_evaluations", 3472000, "output evaluations"),
    ):
        precision[key] = value - 1
        with pytest.raises(ValueError, match=match):
            calculate_from_bytes(raw, json.dumps(settings).encode())
        precision[key] = value
    ref = cast(dict[str, object], precision["reference_controls"])
    ref["route"] = "gp_fixed_location_shape_probability"
    with pytest.raises(ValueError, match="only expected"):
        calculate_from_bytes(raw, json.dumps(settings).encode())
    ref["route"] = "gp_fixed_location_shape_predictive_inverse"
    # Keep the independent primary report cheap, but exhaust exactly one
    # reserved cell term. No audit sampling or partial partition is permitted.
    ref["maximum_cell_terms"] = 311295
    sampling = cast(dict[str, object], settings["sampling"])
    sampling.update(draw_count=80, minimum_effective_size=10, maximum_single_weight=0.2)
    result, _ = calculate_from_bytes(raw, json.dumps(settings).encode())
    audit = result.precision_audit
    assert audit is not None
    assert audit.state == PrecisionState.INDETERMINATE
    assert audit.attempted_count == 0
    assert audit.not_attempted_count == 3
    assert audit.inverse_reference_reservation is not None
    assert audit.inverse_reference_reservation.cell_terms == 311296


def test_gp_inverse_primary_window_refusal_retains_schedule() -> None:
    raw, settings = _settings()
    sampling = cast(dict[str, object], settings["sampling"])
    sampling.update(draw_count=80, minimum_effective_size=10, maximum_single_weight=0.2)
    outputs = cast(dict[str, object], settings["outputs"])
    outputs["non_exceedance_probabilities"] = [0.2]
    precision = cast(dict[str, object], settings["precision"])
    precision["requests"] = [_request(0.2, 1.0)]
    ref = cast(dict[str, object], precision["reference_controls"])
    ref.update(extent=8, dyadic_level=4, maximum_cells=256, maximum_cell_terms=4352)
    result, _ = calculate_from_bytes(raw, json.dumps(settings).encode())
    audit = result.precision_audit
    assert audit is not None
    assert audit.state == PrecisionState.INDETERMINATE
    assert audit.completed_count == 3
    assert audit.attempts[0].outputs[0].inverse_reference is None
    assert "strictly above" in (audit.attempts[0].outputs[0].reason or "")
    assert all(attempt.outputs[0].state == PrecisionState.INDETERMINATE for attempt in audit.attempts)


@pytest.mark.parametrize("bad", [inf, float("nan"), 0.0])
def test_gp_inverse_nonfinite_or_nonpositive_sample_refuses(bad: float, monkeypatch: pytest.MonkeyPatch) -> None:
    raw, settings = _settings()
    sampling = cast(dict[str, object], settings["sampling"])
    sampling.update(draw_count=80, minimum_effective_size=10, maximum_single_weight=0.2)
    outputs = cast(dict[str, object], settings["outputs"])
    outputs["non_exceedance_probabilities"] = [0.2]
    precision = cast(dict[str, object], settings["precision"])
    precision["requests"] = [_request(0.2, 0.025)]
    ref = cast(dict[str, object], precision["reference_controls"])
    ref.update(extent=8, dyadic_level=4, maximum_cells=256, maximum_cell_terms=4352)
    # Fault injection is confined to the audit inverse. The independent
    # report sampler and reference partition still execute.
    monkeypatch.setattr(gp_precision, "predictive_quantile", Mock(return_value=bad))
    result, meta = calculate_from_bytes(raw, json.dumps(settings).encode())
    audit = result.precision_audit
    assert audit is not None
    assert audit.completed_count == 3
    assert audit.state == PrecisionState.INDETERMINATE
    assert all(attempt.outputs[0].estimate is None for attempt in audit.attempts)
    doc = report_document(result, settings=meta)
    json.dumps(doc, allow_nan=False)
