"""GP posterior design quantile and extended-real return-period precision."""

import json
from decimal import Decimal
from math import inf, nextafter
from pathlib import Path
from statistics import NormalDist
from typing import cast

import pytest

from ffa_methods.bayesian_workflow import _additional_model  # pyright: ignore[reportPrivateUsage]
from ffa_methods.censored_reference import CensoredReferenceError, ReferenceBounds, ReferenceControls
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.gp_indicator_precision import _component_period  # pyright: ignore[reportPrivateUsage]
from ffa_methods.gp_precision_reference import (
    GPDesignInverseReference,
    GPIndicator,
    GPPeriodInverseReference,
    classify_gp_period,
    prepare_gp_inverse_reference,
)
from ffa_methods.importance_precision import PrecisionState, PrecisionUnavailableError
from ffa_methods.reporting import report_document

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
DESIGN = ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT
MEDIAN = ResultMeaning.POSTERIOR_MEDIAN_QUANTILE
PERIOD = ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT
MASS = Decimal("0.79158149490675496300507271947737199")


def _request(
    meaning: ResultMeaning, tolerance: float, *, discharge: float | None = None, side: str | None = None
) -> dict[str, object]:
    return {
        "meaning": meaning.value,
        "absolute_tolerance": tolerance,
        "non_exceedance": None if meaning == PERIOD else 0.99,
        "discharge": discharge,
        "interval_mass": 0.9 if side is not None else None,
        "side": side,
        "log_moment": None,
    }


def _settings(negative: bool = False) -> tuple[bytes, dict[str, object]]:
    raw = (EXAMPLES / "bayesian-additional-ams.csv").read_bytes()
    settings = cast(dict[str, object], json.loads((EXAMPLES / "bayesian-gp-settings.json").read_bytes()))
    if negative:
        settings["fixed_shape"] = -0.5
        prior = cast(dict[str, object], settings["prior"])
        prior["covariance"] = [[0.8**2]]
    q = 8.0 if negative else 4.0
    tolerances = (0.25, 1.0, 2.0, 5.0, 1.0) if negative else (1.0, 1.0, 1.35, 0.16, 0.7)
    outputs = cast(dict[str, object], settings["outputs"])
    outputs.update(non_exceedance_probabilities=[0.99], discharges=[q], interval_mass=0.9)
    level = 9 if negative else 10
    cells = 16 * 2**level
    settings["precision"] = {
        "mode": "fixed_budget_reference/1",
        "audit_seeds": [51, 123],
        "maximum_total_draws": 6400,
        "maximum_scalar_evaluations": 988800,
        "alpha": 0.05,
        "minimum_side_count": 20,
        "minimum_side_ess": 10,
        "maximum_log_ratio": 8.0,
        "criterion_source": "frozen independent GP posterior indicator regression",
        "requests": [
            _request(DESIGN, tolerances[0], side="lower"),
            _request(MEDIAN, tolerances[1]),
            _request(DESIGN, tolerances[2], side="upper"),
            _request(PERIOD, tolerances[3], discharge=q, side="lower"),
            _request(PERIOD, tolerances[4], discharge=q, side="upper"),
        ],
        "reference_controls": {
            "route": "gp_fixed_location_shape_posterior_inverse",
            "extent": 8,
            "dyadic_level": level,
            "maximum_cells": cells,
            "maximum_cell_terms": cells * 27,
        },
    }
    return raw, settings


@pytest.mark.parametrize("negative", [False, True])
def test_installed_gp_posterior_inverses(negative: bool) -> None:
    raw, settings = _settings(negative)
    result, meta = calculate_from_bytes(raw, json.dumps(settings).encode())
    audit = result.precision_audit
    assert audit is not None
    accepted = PrecisionState.CONDITIONAL_PASS
    expected_states = (accepted,) * 4 + (PrecisionState.POSITIVE_INFINITY if negative else accepted,)
    assert audit.states == expected_states, audit.attempts
    assert audit.state == expected_states[-1]
    assert audit.completed_count == 3
    assert audit.plan.seeds == (87, 51, 123)
    assert audit.reserved_evaluations == 460800
    assert audit.critical_value >= -NormalDist().inv_cdf(0.05 / 48)
    assert meta["precision_scheduled_draws_including_report"] == 6400
    reservation = audit.inverse_reference_reservation
    assert reservation is not None
    assert reservation.cells == (8192 if negative else 16384)
    assert reservation.cell_terms == (221184 if negative else 442368)
    assert audit.gp_probability_reference is not None
    assert audit.gp_probability_reference.reserved_cell_terms == reservation.cell_terms
    # Independent 35/45-digit defining-law quadrature, frozen before implementation.
    targets = (
        (
            3.9632578120333258201913024511492567,
            5.6738520396016259243270427702037613,
            9.9808549945877036532347643206749978,
            11.222476914174122787937302022272866,
            inf,
        )
        if negative
        else (
            12.93176470291739733416164383385047,
            16.339886116397155577899069593911213,
            20.742307936355314310870269249662719,
            2.812367018537559060022886285623442,
            5.0073152737840176898286156473190484,
        )
    )
    for index, target in enumerate(targets):
        primary = audit.attempts[0].outputs[index]
        if index < 3:
            reference = primary.inverse_reference
            assert isinstance(reference, GPDesignInverseReference)
            assert reference.design_non_exceedance == 0.99
        else:
            reference = primary.return_period_reference
            assert isinstance(reference, GPPeriodInverseReference)
            assert reference.infinity_mass.probability.contains(MASS if negative else Decimal(0))
            assert reference.classification == ("positive_infinity" if target == inf else "finite")
        if target == inf:
            assert primary.estimate is None
            assert primary.window is None
            assert primary.return_period_sample_infinite is True
            assert not reference.endpoints
            for attempt in audit.attempts[1:]:
                output = attempt.outputs[index]
                assert output.return_period_sample_infinite is True
                assert output.estimate is None
                assert output.return_period_mass_check is not None
                assert output.return_period_mass_check.interval is not None
                assert output.return_period_mass_check.interval.lower > 0.05
            continue
        assert primary.window is not None
        assert primary.window.contains(target)
        assert len(reference.endpoints) == 2
        for attempt in audit.attempts[1:]:
            output = attempt.outputs[index]
            assert output.estimate is not None
            assert primary.window.contains(output.estimate)
            checks = output.inverse_endpoint_checks if index < 3 else output.return_period_endpoint_checks
            assert len(checks) == 2
            for endpoint, check in zip(reference.endpoints, checks, strict=True):
                assert check.scalar_check is not None
                interval = check.scalar_check.interval
                assert interval is not None
                assert check.scalar_check.reference == endpoint.probability
                assert Decimal(interval.lower) <= endpoint.probability.lower
                assert endpoint.probability.upper <= Decimal(interval.upper)
        level = primary.request.inverse_level
        p = Decimal(1 - level if reference.survival else level)
        lower, upper = reference.endpoints
        if reference.survival:
            assert lower.probability.lower > p > upper.probability.upper
        else:
            assert lower.probability.upper < p < upper.probability.lower
    doc = report_document(result, settings=meta)
    json.dumps(doc, allow_nan=False)
    ledger = cast(dict[str, object], doc["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/9"
    assert ledger["inverse_reference_reservation"] == {
        "cells": reservation.cells,
        "cell_terms": reservation.cell_terms,
    }
    rows = cast(list[dict[str, object]], doc["results"])
    for index, request in enumerate(audit.requests):
        selected = [
            row
            for row in rows
            if row["meaning"] == request.meaning
            and row["input_probability"] == request.non_exceedance
            and row["input_discharge"] == request.discharge
            and row["probability_limit_side"] == request.side
        ]
        if expected_states[index] == PrecisionState.POSITIVE_INFINITY:
            assert not selected
            assert any("upper is +infinity; no finite surrogate exported" in warning for warning in result.warnings)
        else:
            assert len(selected) == 1
            assert selected[0]["precision_state"] == "conditional_pass"
            assert selected[0]["value"] == audit.attempts[0].outputs[index].estimate


def test_gp_directed_indicators_and_ties() -> None:
    point = ReferenceBounds(Decimal("0.5"), Decimal("0.5"))
    assert GPIndicator(point, "le").bounds(point).lower == 1
    assert GPIndicator(point, "ge").bounds(point).lower == 1
    assert GPIndicator(point, "lt").bounds(point).upper == 0
    assert GPIndicator(point, "gt").bounds(point).upper == 0
    uncertain = ReferenceBounds(Decimal("0.49"), Decimal("0.51"))
    assert GPIndicator(uncertain, "le").bounds(point) == ReferenceBounds(Decimal(0), Decimal(1))
    assert GPIndicator(uncertain, "gt").bounds(point) == ReferenceBounds(Decimal(0), Decimal(1))
    assert classify_gp_period(point, 0.5) == "indeterminate"
    assert classify_gp_period(uncertain, 0.5) == "indeterminate"
    assert classify_gp_period(point, 0.6) == "positive_infinity"
    assert classify_gp_period(point, 0.4) == "finite"


def test_gp_component_infinity_and_numerical_failure() -> None:
    assert _component_period(0.0, 1.0, positive_weight=True) == inf
    with pytest.raises(PrecisionUnavailableError, match="not certified"):
        _component_period(0.0, 0.0, positive_weight=True)
    with pytest.raises(PrecisionUnavailableError, match="not representable"):
        _component_period(nextafter(0.0, 1.0), 0.0, positive_weight=True)
    with pytest.raises(PrecisionUnavailableError, match="invalid"):
        _component_period(float("nan"), 0.0, positive_weight=True)


def test_zero_shape_and_structural_lower_endpoint_references() -> None:
    raw, settings = _settings()
    settings["fixed_shape"] = 0.0
    model = _additional_model(raw, settings)
    controls = ReferenceControls(
        extent=8, dyadic_level=6, maximum_cells=1024, maximum_cell_terms=23552, maximum_log_ratio=8.0
    )
    prepared = prepare_gp_inverse_reference(model, controls, (), inverse_count=1, period_count=2)
    reference = prepared.design_endpoints(5.0, 20.0, 0.99, survival=False)
    assert reference.endpoints[0].probability.upper < reference.endpoints[1].probability.lower
    mass = prepared.period_mass(model, 1.0, 0.95)
    assert mass.classification == "constant_one"
    assert mass.infinity_mass.probability.upper == 0
    finite = prepared.period_mass(model, 4.0, 0.95)
    assert finite.classification == "finite"
    assert finite.infinity_mass.probability.upper == 0
    with pytest.raises(CensoredReferenceError, match="strictly above one"):
        prepared.period_endpoints(finite, 1.0, 2.0)


def test_gp_posterior_inverse_budget_refusals() -> None:
    raw, settings = _settings(True)
    precision = cast(dict[str, object], settings["precision"])
    for key, value, match in (
        ("maximum_total_draws", 6400, "resource budget"),
        ("maximum_scalar_evaluations", 988800, "output evaluations"),
    ):
        precision[key] = value - 1
        with pytest.raises(ValueError, match=match):
            calculate_from_bytes(raw, json.dumps(settings).encode())
        precision[key] = value
    ref = cast(dict[str, object], precision["reference_controls"])
    ref["route"] = "gp_fixed_location_shape_predictive_inverse"
    with pytest.raises(ValueError, match="only expected"):
        calculate_from_bytes(raw, json.dumps(settings).encode())
    ref["route"] = "gp_fixed_location_shape_posterior_inverse"
    ref["maximum_cell_terms"] = 221183
    sampling = cast(dict[str, object], settings["sampling"])
    sampling.update(draw_count=80, minimum_effective_size=10, maximum_single_weight=0.2)
    result, _ = calculate_from_bytes(raw, json.dumps(settings).encode())
    audit = result.precision_audit
    assert audit is not None
    assert audit.state == PrecisionState.INDETERMINATE
    assert audit.attempted_count == 0
    assert audit.not_attempted_count == 3
    assert audit.inverse_reference_reservation is not None
    assert audit.inverse_reference_reservation.cell_terms == 221184


def test_gp_structural_zero_infinite_mass_from_observation_support() -> None:
    raw, settings = _settings(True)
    model = _additional_model(raw, settings)
    controls = ReferenceControls(
        extent=8, dyadic_level=6, maximum_cells=1024, maximum_cell_terms=18432, maximum_log_ratio=8.0
    )
    prepared = prepare_gp_inverse_reference(model, controls, (), inverse_count=0, period_count=1)
    reference = prepared.period_mass(model, 3.2, 0.95)
    assert reference.classification == "finite"
    assert reference.infinity_mass.indicator.constant is False
    assert reference.infinity_mass.probability == ReferenceBounds(Decimal(0), Decimal(0))
