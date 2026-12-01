"""Versioned installed deterministic-reference controls and complete report evidence."""

import json
from decimal import Decimal
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.importance_precision import PrecisionState, audit_lognormal_precision
from ffa_methods.lognormal_posterior import ClassifiedLognormalPosterior
from ffa_methods.reporting import render_report_files, report_document

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _settings(kind: str) -> dict[str, object]:
    return cast(dict[str, object], json.loads((EXAMPLES / f"bayesian-{kind}-settings.json").read_bytes()))


def _encode(settings: dict[str, object]) -> bytes:
    return json.dumps(settings, allow_nan=False).encode()


def _controls(settings: dict[str, object]) -> dict[str, object]:
    precision = cast(dict[str, object], settings["precision"])
    return cast(dict[str, object], precision["reference_controls"])


def test_installed_estimated_reference_retains_whole_intervals_and_replay() -> None:
    raw = (EXAMPLES / "bayesian-precision-ams.csv").read_bytes()
    settings = (EXAMPLES / "bayesian-precision-settings.json").read_bytes()
    result, report_settings = calculate_from_bytes(raw, settings)
    audit = result.precision_audit
    assert audit is not None
    bound = audit.estimated_scale_reference
    assert bound is not None
    assert bound.ratio_eligible
    assert audit.completed_count == 3
    assert audit.states[-1] == PrecisionState.UNDEFINED
    assert audit.plan.total_draws == 120
    assert report_settings["precision_scheduled_draws_including_report"] == 160
    assert bound.reference.normalizer.contains(Decimal("0.5"))
    assert isinstance(audit.model, ClassifiedLognormalPosterior)
    assert audit == audit_lognormal_precision(
        model=audit.model,
        proposal=audit.proposal,
        provenance=audit.provenance,
        plan=audit.plan,
        requests=audit.requests,
    )
    # Independent conditional Normal integration: see accepted #53/#55.
    expected = (
        Decimal("-0.0007803205570087061"),
        Decimal("0.49968702530850073"),
        Decimal("7.198829371758733"),
        Decimal("0.858349994499808"),
        Decimal("0.037452678472623686"),
    )
    for index, oracle in enumerate(expected):
        reference = audit.attempts[0].outputs[index].reference_interval
        assert reference is not None
        assert reference.contains(oracle)
    document = report_document(result, settings=report_settings)
    ledger = cast(dict[str, object], document["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/1"
    assert "return_period_inverse" not in cast(dict[str, object], ledger["plan"])
    assert ledger["parameter_mean_coordinate"] == audit.model.coordinates[0]
    attempts = cast(list[dict[str, object]], ledger["attempts"])
    for attempt, typed in zip(attempts, audit.attempts, strict=True):
        assert attempt["seed"] == typed.seed
        outputs = cast(list[dict[str, object]], attempt["outputs"])
        for output, checked in zip(outputs, typed.outputs, strict=True):
            if checked.reference_interval is not None:
                assert output["reference_interval"] == {
                    "lower": str(checked.reference_interval.lower),
                    "upper": str(checked.reference_interval.upper),
                }
    rows = cast(list[dict[str, object]], document["results"])
    for index in (3, 4):
        request = audit.requests[index]
        row = next(
            row
            for row in rows
            if row["meaning"] == request.meaning
            and row["input_probability"] == request.non_exceedance
            and row["log10_moment_kind"] == request.log_moment
        )
        assert row["value"] == audit.attempts[0].outputs[index].estimate
        assert row["precision_state"] == audit.states[index].value
    assert not any(row["meaning"] == ResultMeaning.POSTERIOR_MEAN_QUANTILE for row in rows)
    assert json.loads(render_report_files(result, settings=report_settings)["results.json"]) == json.loads(
        json.dumps(document, allow_nan=False)
    )


def test_fixed_scale_reference_through_cli(tmp_path: Path) -> None:
    config = _settings("fixed")
    config["source_format"] = "classified_systematic_csv"
    config["source"] = "synthetic single left censor at reference discharge"
    config["reference_discharge"] = 2
    proposal = cast(dict[str, object], config["proposal"])
    proposal["gamma"] = 2.0
    outputs = cast(dict[str, object], config["outputs"])
    outputs["discharges"] = [2.0]
    precision = cast(dict[str, object], config["precision"])
    precision.update(
        mode="fixed_budget_reference/1",
        maximum_log_ratio=8,
        reference_controls={
            "route": "fixed_scale_censored",
            "extent": 8,
            "dyadic_level": 5,
            "maximum_cells": 512,
            "maximum_cell_terms": 2000,
        },
    )
    request = cast(list[dict[str, object]], precision["requests"])[0]
    request.update(discharge=2.0, absolute_tolerance=0.15)
    ams, settings, output = tmp_path / "ams.csv", tmp_path / "settings.json", tmp_path / "report"
    ams.write_bytes(b"Year,Kind,Value,Lower,Upper\n2000,left_censored,,,2\n")
    settings.write_bytes(_encode(config))
    assert main(["fit", "--ams", str(ams), "--settings", str(settings), "--output", str(output)]) == 0
    document = json.loads((output / "results.json").read_text(encoding="utf-8"))
    audit = document["precision_audit"]
    assert audit["completed_count"] == 3
    assert audit["deterministic_reference"]["ratio_eligible"]
    reference = audit["attempts"][0]["outputs"][0]["reference_interval"]
    # Phi(mu) is Uniform(0,1) under this prior; weighting by 1-Phi(mu)
    # makes the expected annual survival at the censor threshold exactly 1/3.
    assert Decimal(reference["lower"]) <= Decimal(1) / 3 <= Decimal(reference["upper"])
    row = next(row for row in document["results"] if row["meaning"] == request["meaning"])
    assert row["value"] == audit["attempts"][0]["outputs"][0]["estimate"]
    assert row["precision_state"] == audit["states"][0]
    assert (output / "source-settings.json").read_bytes() == settings.read_bytes()


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("route", "fixed_scale_censored", "route must match"),
        ("dyadic_level", True, "must be an integer"),
        ("maximum_cells", 2303, "cell budget"),
        ("extent", 17, "extent"),
        ("unknown", 1, "keys must match"),
    ],
)
def test_explicit_controls_reject_invalid_plans(field: str, value: object, message: str) -> None:
    config = _settings("precision")
    _controls(config)[field] = value
    with pytest.raises(ValueError, match=message):
        calculate_from_bytes((EXAMPLES / "bayesian-precision-ams.csv").read_bytes(), _encode(config))


def test_insufficient_reference_terms_retains_every_seed_without_audit_draws() -> None:
    config = _settings("precision")
    _controls(config)["maximum_cell_terms"] = 1
    result, settings = calculate_from_bytes((EXAMPLES / "bayesian-precision-ams.csv").read_bytes(), _encode(config))
    audit = result.precision_audit
    assert audit is not None
    assert audit.attempted_count == 0
    assert audit.not_attempted_count == 3
    assert audit.states == (PrecisionState.INDETERMINATE,) * 5 + (PrecisionState.UNDEFINED,)
    document = report_document(result, settings=settings)
    ledger = cast(dict[str, object], document["precision_audit"])
    attempts = cast(list[dict[str, object]], ledger["attempts"])
    assert [attempt["seed"] for attempt in attempts] == [51, 52, 53]
    assert all("cell-term budget" in str(attempt["reason"]) for attempt in attempts)
    assert settings["precision_audit_attempted_primary_replay"] is False


def test_installed_inverse_schema_retains_strict_endpoint_evidence() -> None:
    config = _settings("fixed")
    config["source_format"] = "classified_systematic_csv"
    config["source"] = "synthetic single left censor"
    config["reference_discharge"] = 2
    cast(dict[str, object], config["proposal"])["gamma"] = 2.0
    precision = cast(dict[str, object], config["precision"])
    precision.update(
        mode="fixed_budget_reference/1",
        maximum_log_ratio=8,
        maximum_scalar_evaluations=10_000_000,
        reference_controls={
            "route": "fixed_scale_censored_inverse",
            "extent": 8,
            "dyadic_level": 4,
            "maximum_cells": 512,
            "maximum_cell_terms": 2000,
        },
    )
    request = cast(list[dict[str, object]], precision["requests"])[0]
    request.update(
        meaning="posterior_predictive_quantile",
        discharge=None,
        non_exceedance=0.9,
        absolute_tolerance=2.0,
    )
    result, settings = calculate_from_bytes(b"Year,Kind,Value,Lower,Upper\n2000,left_censored,,,2\n", _encode(config))
    audit = result.precision_audit
    assert audit is not None
    assert audit.plan.fixed_scale_inverse
    assert audit.completed_count == 3
    document = report_document(result, settings=settings)
    ledger = cast(dict[str, object], document["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/2"
    assert ledger["inverse_reference_reservation"] == {"cells": 512, "cell_terms": 1562}
    attempts = cast(list[dict[str, object]], ledger["attempts"])
    outputs = cast(list[dict[str, object]], attempts[0]["outputs"])
    reference = cast(dict[str, object], outputs[0]["inverse_reference"])
    assert reference["survival"] is True
    endpoints = cast(list[dict[str, object]], reference["endpoints"])
    assert len(endpoints) == 2
    assert all(isinstance(cast(dict[str, object], endpoint["probability"])["lower"], str) for endpoint in endpoints)
    rows = cast(list[dict[str, object]], document["results"])
    row = next(
        row
        for row in rows
        if row["meaning"] == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE and row["input_probability"] == 0.9
    )
    assert row["value"] == audit.attempts[0].outputs[0].estimate
    assert row["precision_state"] == audit.states[0].value


def test_installed_finite_lower_mean_audit_keeps_output_identity() -> None:
    config = _settings("precision")
    outputs = cast(dict[str, object], config["outputs"])
    outputs["non_exceedance_probabilities"] = [0.2, 0.5, 0.9]
    precision = cast(dict[str, object], config["precision"])
    template = cast(list[dict[str, object]], precision["requests"])[-1]
    precision["requests"] = [
        template | {"non_exceedance": p, "absolute_tolerance": d} for p, d in ((0.2, 0.25), (0.5, 0.5), (0.9, 1.0))
    ]
    result, settings = calculate_from_bytes((EXAMPLES / "bayesian-precision-ams.csv").read_bytes(), _encode(config))
    audit = result.precision_audit
    assert audit is not None
    assert audit.completed_count == 3
    assert audit.states[-1] == PrecisionState.UNDEFINED
    assert audit.attempts[0].outputs[-1].estimate is None
    document = report_document(result, settings=settings)
    rows = cast(list[dict[str, object]], document["results"])
    mean_rows = [row for row in rows if row["meaning"] == ResultMeaning.POSTERIOR_MEAN_QUANTILE]
    assert [row["input_probability"] for row in mean_rows] == [0.2, 0.5]
    for row, checked, state in zip(mean_rows, audit.attempts[0].outputs[:2], audit.states[:2], strict=True):
        assert row["value"] == checked.estimate
        assert row["precision_state"] == state.value
        assert checked.reference_interval is not None


def test_installed_estimated_predictive_inverse_report_identity() -> None:
    config = _settings("precision")
    outputs = cast(dict[str, object], config["outputs"])
    outputs["non_exceedance_probabilities"] = [0.9, 0.999]
    precision = cast(dict[str, object], config["precision"])
    controls = cast(dict[str, object], precision["reference_controls"])
    controls.update(route="estimated_scale_predictive_inverse", maximum_cells=4608, maximum_cell_terms=18772)
    template = cast(list[dict[str, object]], precision["requests"])[-1]
    precision["requests"] = [
        template
        | {
            "meaning": "posterior_predictive_quantile",
            "non_exceedance": 0.999,
            "absolute_tolerance": 12.0,
        },
        template,
    ]
    result, settings = calculate_from_bytes((EXAMPLES / "bayesian-precision-ams.csv").read_bytes(), _encode(config))
    audit = result.precision_audit
    assert audit is not None
    assert audit.plan.estimated_scale_predictive_inverse
    assert audit.completed_count == 3
    assert audit.states[-1] == PrecisionState.UNDEFINED
    first = audit.attempts[0].outputs[0]
    assert first.inverse_reference is not None
    document = report_document(result, settings=settings)
    ledger = cast(dict[str, object], document["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/3"
    assert ledger["inverse_reference_reservation"] == {"cells": 4608, "cell_terms": 18772}
    reference = cast(dict[str, object], ledger["deterministic_reference"])
    assert reference["route"] == "estimated_scale_predictive_inverse"
    attempts = cast(list[dict[str, object]], ledger["attempts"])
    checked = cast(list[dict[str, object]], attempts[0]["outputs"])[0]
    endpoint_reference = cast(dict[str, object], checked["inverse_reference"])
    assert endpoint_reference["survival"] is True
    endpoints = cast(list[dict[str, object]], endpoint_reference["endpoints"])
    assert all(isinstance(cast(dict[str, object], e["probability"])["lower"], str) for e in endpoints)
    rows = cast(list[dict[str, object]], document["results"])
    row = next(
        row
        for row in rows
        if row["meaning"] == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE and row["input_probability"] == 0.999
    )
    assert row["value"] == first.estimate
    assert row["precision_state"] == audit.states[0].value
    assert not any(row["meaning"] == ResultMeaning.POSTERIOR_MEAN_QUANTILE for row in rows)


def test_installed_estimated_design_and_predictive_inverse_identities() -> None:
    config = _settings("precision")
    outputs = cast(dict[str, object], config["outputs"])
    outputs["non_exceedance_probabilities"] = [0.9, 0.999]
    precision = cast(dict[str, object], config["precision"])
    controls = cast(dict[str, object], precision["reference_controls"])
    controls.update(route="estimated_scale_inverse", maximum_cells=6912, maximum_cell_terms=33191)
    template = cast(list[dict[str, object]], precision["requests"])[-1]
    precision["requests"] = [
        template | {"meaning": "posterior_median_quantile", "non_exceedance": 0.9, "absolute_tolerance": 0.8},
        template | {"meaning": "posterior_predictive_quantile", "non_exceedance": 0.999, "absolute_tolerance": 12.0},
        template,
    ]
    result, settings = calculate_from_bytes((EXAMPLES / "bayesian-precision-ams.csv").read_bytes(), _encode(config))
    audit = result.precision_audit
    assert audit is not None
    assert audit.plan.estimated_scale_inverse
    assert audit.completed_count == 3
    assert audit.states[-1] == PrecisionState.UNDEFINED
    document = report_document(result, settings=settings)
    ledger = cast(dict[str, object], document["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/4"
    assert ledger["inverse_reference_reservation"] == {"cells": 6912, "cell_terms": 33191}
    reference = cast(dict[str, object], ledger["deterministic_reference"])
    assert reference["route"] == "estimated_scale_inverse"
    attempts = cast(list[dict[str, object]], ledger["attempts"])
    checked = cast(list[dict[str, object]], attempts[0]["outputs"])
    design = cast(dict[str, object], checked[0]["inverse_reference"])
    assert design["design_non_exceedance"] == 0.9
    assert design["survival"] is False
    for endpoint in cast(list[dict[str, object]], design["endpoints"]):
        indicator = cast(dict[str, object], endpoint["indicator"])
        assert isinstance(cast(dict[str, object], indicator["score"])["lower"], str)
        assert isinstance(cast(dict[str, object], indicator["log_threshold"])["upper"], str)
    predictive = cast(dict[str, object], checked[1]["inverse_reference"])
    assert predictive["survival"] is True
    rows = cast(list[dict[str, object]], document["results"])
    for index, request in enumerate(audit.requests[:2]):
        row = next(
            row
            for row in rows
            if row["meaning"] == request.meaning and row["input_probability"] == request.non_exceedance
        )
        assert row["value"] == audit.attempts[0].outputs[index].estimate
        assert row["precision_state"] == audit.states[index].value
    assert not any(row["meaning"] == ResultMeaning.POSTERIOR_MEAN_QUANTILE for row in rows)


@pytest.mark.parametrize("fixed", [True, False])
def test_installed_return_period_limits_preserve_years_and_discharge_identity(fixed: bool) -> None:
    config = _settings("fixed" if fixed else "precision")
    config["source_format"] = "classified_systematic_csv"
    config["source"] = "synthetic single left censor at the reference discharge"
    config["reference_discharge"] = 2.0
    discharge = 2.0 if fixed else 4.0
    if fixed:
        cast(dict[str, object], config["proposal"])["gamma"] = 2.0
    outputs = cast(dict[str, object], config["outputs"])
    outputs["discharges"] = [discharge]
    precision = cast(dict[str, object], config["precision"])
    route = "fixed_scale_censored_period_inverse" if fixed else "estimated_scale_period_inverse"
    cells, terms = (1536, 7994) if fixed else (6912, 34318)
    precision.update(
        mode="fixed_budget_reference/1",
        maximum_log_ratio=8.0,
        reference_controls={
            "route": route,
            "extent": 8 if fixed else 6,
            "dyadic_level": 5 if fixed else 2,
            "maximum_cells": cells,
            "maximum_cell_terms": terms,
        },
    )
    tolerances = (0.15, 10.0) if fixed else (0.22, 0.25)
    precision["requests"] = [
        {
            "meaning": "return_period_monte_carlo_probability_limit",
            "absolute_tolerance": tolerance,
            "discharge": discharge,
            "interval_mass": 0.8,
            "side": side,
            "non_exceedance": None,
            "log_moment": None,
        }
        for side, tolerance in zip(("lower", "upper"), tolerances, strict=True)
    ]
    raw = b"Year,Kind,Value,Lower,Upper\n2000,left_censored,,,2\n"
    result, settings = calculate_from_bytes(raw, _encode(config))
    audit = result.precision_audit
    assert audit is not None
    assert audit.plan.return_period_inverse
    assert audit.completed_count == 3
    document = report_document(result, settings=settings)
    ledger = cast(dict[str, object], document["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/5"
    assert ledger["inverse_reference_reservation"] == {"cells": cells, "cell_terms": terms}
    assert cast(dict[str, object], ledger["deterministic_reference"])["route"] == route
    rows = cast(list[dict[str, object]], document["results"])
    attempts = cast(list[dict[str, object]], ledger["attempts"])
    checked = cast(list[dict[str, object]], attempts[0]["outputs"])
    for index, request in enumerate(audit.requests):
        row = next(
            row
            for row in rows
            if row["meaning"] == request.meaning
            and row["input_discharge"] == discharge
            and row["probability_limit_side"] == request.side
        )
        assert row["unit"] == "years"
        assert row["reported_probability_level"] == 0.8
        assert row["value"] == audit.attempts[0].outputs[index].estimate
        assert row["precision_state"] == audit.states[index].value
        reference = cast(dict[str, object], checked[index]["return_period_reference"])
        assert reference["discharge"] == discharge
        assert checked[index]["inverse_reference"] is None
        for endpoint in cast(list[dict[str, object]], reference["endpoints"]):
            assert "return_period" in endpoint
            assert "discharge" not in endpoint
            indicator = cast(dict[str, object], endpoint["indicator"])
            assert isinstance(cast(dict[str, object], indicator["reciprocal"])["lower"], str)
            assert isinstance(cast(dict[str, object], indicator["score"])["upper"], str)
    period = next(row for row in rows if row["meaning"] == ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP)
    assert period["precision_state"] == "not_assessed"


def test_installed_fixed_scale_full_moment_identities() -> None:
    config = _settings("fixed")
    config["source_format"] = "classified_systematic_csv"
    config["source"] = "synthetic single left censor at the reference discharge"
    config["reference_discharge"] = 2.0
    cast(dict[str, object], config["proposal"])["gamma"] = 2.0
    cast(dict[str, object], config["outputs"])["discharges"] = [2.0]
    precision = cast(dict[str, object], config["precision"])
    precision.update(
        mode="fixed_budget_reference/1",
        maximum_log_ratio=8.0,
        reference_controls={
            "route": "fixed_scale_censored_full",
            "extent": 8,
            "dyadic_level": 6,
            "maximum_cells": 1024,
            "maximum_cell_terms": 6166,
        },
    )
    template = cast(list[dict[str, object]], precision["requests"])[0]
    precision["requests"] = [
        template
        | {
            "meaning": "posterior_mean_quantile",
            "non_exceedance": 0.9,
            "discharge": None,
            "absolute_tolerance": 0.6,
        },
        template
        | {
            "meaning": "quantile_at_expected_parameters",
            "non_exceedance": 0.9,
            "discharge": None,
            "absolute_tolerance": 0.45,
        },
        template
        | {
            "meaning": "log10_quantile_posterior_moment",
            "non_exceedance": 0.9,
            "discharge": None,
            "log_moment": "mean",
            "absolute_tolerance": 0.08,
        },
        template
        | {
            "meaning": "log10_quantile_posterior_moment",
            "non_exceedance": 0.9,
            "discharge": None,
            "log_moment": "standard_deviation",
            "absolute_tolerance": 0.1,
        },
        template | {"meaning": "return_period_from_expected_aep", "discharge": 2.0, "absolute_tolerance": 0.4},
    ]
    raw = b"Year,Kind,Value,Lower,Upper\n2000,left_censored,,,2\n"
    result, settings = calculate_from_bytes(raw, _encode(config))
    audit = result.precision_audit
    assert audit is not None
    assert audit.plan.fixed_scale_moments
    assert audit.completed_count == 3
    document = report_document(result, settings=settings)
    ledger = cast(dict[str, object], document["precision_audit"])
    assert ledger["reference_schema"] == "ffa-precision-reference/6"
    assert ledger["inverse_reference_reservation"] == {"cells": 1024, "cell_terms": 6166}
    assert cast(dict[str, object], ledger["deterministic_reference"])["route"] == "fixed_scale_censored_full"
    rows = cast(list[dict[str, object]], document["results"])
    for index, request in enumerate(audit.requests):
        row = next(
            row
            for row in rows
            if row["meaning"] == request.meaning
            and row.get("input_probability") == request.non_exceedance
            and row.get("input_discharge") == request.discharge
            and row.get("log10_moment_kind") == request.log_moment
        )
        checked = audit.attempts[0].outputs[index]
        assert checked.reference_interval is not None
        assert row["value"] == checked.estimate
        assert row["precision_state"] == audit.states[index].value
