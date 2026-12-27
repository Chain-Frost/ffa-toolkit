"""Installed low-flow screening, explicit adoption and actual exposure fitting."""

import json
from decimal import Decimal
from hashlib import sha256
from math import exp, fsum, isclose, log
from pathlib import Path
from statistics import mean, stdev
from typing import cast

import pytest
from scipy.integrate import quad
from scipy.stats import norm

from ffa_methods.cli import main
from ffa_methods.contracts import ObservationKind
from ffa_methods.exposure_inputs import parse_exposure_source
from ffa_methods.exposure_posterior import ClassifiedExposureLognormalPosterior
from ffa_methods.lognormal_posterior import MEAN_COORDINATE
from ffa_methods.low_flow_workflow import calculate_screening, prepare_approved_source
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


def _object(raw: bytes) -> dict[str, object]:
    return cast(dict[str, object], json.loads(raw))


def _json(value: object) -> bytes:
    return json.dumps(value, allow_nan=False).encode("utf-8")


def _digest(raw: bytes) -> str:
    return sha256(raw).hexdigest()


def _source_and_settings() -> tuple[bytes, bytes]:
    return (
        (EXAMPLES / "low-flow-source.json").read_bytes(),
        (EXAMPLES / "low-flow-screen-settings.json").read_bytes(),
    )


def _decision(report: bytes, **changes: object) -> bytes:
    decision = _object((EXAMPLES / "low-flow-decision-template.json").read_bytes())
    decision["screening_sha256"] = _digest(report)
    decision.update(changes)
    return _json(decision)


@pytest.fixture(scope="module")
def screened() -> tuple[bytes, bytes, bytes]:
    source, settings = _source_and_settings()
    return source, settings, calculate_screening(source, settings).report


def _scaled_screening(source_unit: str, effective: str) -> tuple[bytes, bytes, bytes]:
    source, settings = _source_and_settings()
    data = _object(source)
    data.update(source_discharge_unit=source_unit, discharge_unit=effective)
    if source_unit == "L/s":
        for row in cast(list[dict[str, object]], data["annual"]):
            if row["value"] is not None:
                row["value"] = str(Decimal(str(row["value"])) * 1000)
    source = _json(data)
    settings = _json({**_object(settings), "source_sha256": _digest(source)})
    return source, settings, calculate_screening(source, settings).report


def test_screen_and_adopt_litres_with_effective_cubic_metres(screened: tuple[bytes, bytes, bytes]) -> None:
    source, settings, report = _scaled_screening("L/s", "m3/s")
    data = _object(report)
    assert data["source"] == _object(source)
    assert data["source_sha256"] == _digest(source)
    for key in ("statistics", "decision", "candidate_years", "binary64_tied_years"):
        assert data[key] == _object(screened[2])[key]
    threshold = "10.000000000000000000000000000002"
    decision = _decision(report, discharge_unit="m³/s", censor_threshold=threshold)
    derived, ledger = prepare_approved_source(source, settings, report, decision)
    for record in (data, _object(ledger), _object(derived)):
        assert record["source_discharge_unit"] == "L/s"
        assert record["discharge_unit"] == "m3/s"
    assert _object(ledger)["threshold_decimal"] == threshold
    rows = cast(list[dict[str, object]], _object(derived)["annual"])
    assert [row["value"] for row in rows[:2]] == ["1000.00", "1000.0"]
    assert all(Decimal(str(row["upper"])) == Decimal("10000.000000000000000000000000002") for row in rows[:2])
    parsed = parse_exposure_source(derived, _digest(derived))
    assert parsed.observations[0].upper == Decimal(threshold)
    original, _ = prepare_approved_source(*screened, _decision(screened[2], censor_threshold=threshold))
    assert parsed.evidence.series == parse_exposure_source(original, _digest(original)).evidence.series


def test_adoption_requires_explicit_effective_scale_and_writes_bound_in_source_units() -> None:
    source, settings, report = _scaled_screening("m^3/s", "L/s")
    approval = _decision(report, censor_threshold="10000")
    with pytest.raises(ValueError, match="decision discharge_unit"):
        prepare_approved_source(source, settings, report, approval)
    with pytest.raises(ValueError, match="decision discharge_unit"):
        prepare_approved_source(
            source, settings, report, _decision(report, censor_threshold="10000", discharge_unit="m3/s")
        )
    decision = _decision(report, censor_threshold="10000", discharge_unit="L/s")
    derived, _ = prepare_approved_source(source, settings, report, decision)
    rows = cast(list[dict[str, object]], _object(derived)["annual"])
    assert Decimal(str(rows[0]["upper"])) == 10
    assert parse_exposure_source(derived, _digest(derived)).observations[0].upper == 10000


def test_screening_refuses_incompatible_source_scale() -> None:
    with pytest.raises(ValueError, match="unit"):
        _scaled_screening("mm", "m3/s")


def test_screen_report_source_and_independent_statistics(screened: tuple[bytes, bytes, bytes]) -> None:
    source, settings, report = screened
    data = _object(report)
    assert data["source"] == _object(source)
    assert data["source_sha256"] == _digest(source)
    assert data["settings_sha256"] == _digest(settings)
    assert data["status"] == "advisory_only"
    assert data["candidate_years"] == [2000, 2001]
    assert data["binary64_tied_years"] == [[2000, 2001]]
    assert data["existing_excluded_years"] == [2011]
    assert data["missing_years"] == [2012]
    decision = cast(dict[str, object], data["decision"])
    assert decision["threshold"] == 20
    assert decision["out_sweep_rank"] == 2
    assert decision["in_sweep_rank"] == 2
    assert decision["zero_in_sweep_rank"] == 0
    # Independent direct sample-variance calculation, and a separately evaluated
    # 1024-point fixed Gauss-Legendre integral for this synthetic cohort.
    values = (1.0, 1.0, 20.0, 40.0, 75.0, 120.0, 170.0, 190.0, 250.0, 300.0, 500.0)
    logged = [log(value) for value in values]
    expected = [(logged[i] - mean(logged[i + 1 :])) / stdev(logged[i + 1 :]) for i in range(5)]
    statistics = cast(dict[str, object], data["statistics"])
    assert all(
        isclose(actual, reference, rel_tol=1e-13)
        for actual, reference in zip(cast(list[float], statistics["rank_omegas"]), expected, strict=True)
    )
    pvalues = [
        0.2624348485433013,
        0.001428641452123806,
        0.059390700779532686,
        0.058998259175405035,
        0.11367697316259762,
    ]
    assert all(
        isclose(actual, reference, abs_tol=2e-7, rel_tol=0)
        for actual, reference in zip(cast(list[float], decision["rank_pvalues"]), pvalues, strict=True)
    )


def test_approved_source_conserves_real_years_and_likelihood(screened: tuple[bytes, bytes, bytes]) -> None:
    source, settings, report = screened
    derived, ledger = prepare_approved_source(source, settings, report, _decision(report))
    evidence = parse_exposure_source(derived, _digest(derived))
    assert evidence.declared_year_count == 13
    assert evidence.informative_year_count == 11
    assert evidence.evidence.series.groups == ()
    observations = evidence.observations
    assert [row.kind for row in observations[:2]] == [ObservationKind.LEFT_CENSORED] * 2
    assert [str(row.value) for row in observations[:2]] == ["1.00", "1.0"]
    assert [str(row.upper) for row in observations[:2]] == ["10.00", "10.00"]
    original = cast(list[dict[str, object]], _object(source)["annual"])
    derived_rows = cast(list[dict[str, object]], _object(derived)["annual"])
    assert derived_rows[2:] == original[2:]
    for before, after in zip(original[:2], derived_rows[:2], strict=True):
        assert (before["id"], before["year"], before["value"]) == (after["id"], after["year"], after["value"])
    # Retain the independent four-location likelihood witness as a regression
    # of the actual classified binding, including the prepared likelihood ledger.
    exact = (20, 40, 75, 120, 170, 190, 250, 300, 500)
    model = ClassifiedExposureLognormalPosterior(
        evidence=evidence.evidence,
        reference_discharge=100.0,
        fixed_log_sd=0.0,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE,),
            means=(0.0,),
            covariance=((1.0,),),
            source="synthetic supplied mean prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )
    for mu in (-1.5, -0.25, 0.0, 1.5):
        actual = model.evaluate((mu,))
        censor = float(norm.logcdf(log(10 / 100), loc=mu))
        expected = [censor, censor, *(float(norm.logpdf(log(q / 100), loc=mu)) - log(q) for q in exact), 0.0, 0.0]
        assert len(actual.terms) == 13
        assert [term.source for term in actual.terms] == [
            "annual:2000:left_censored",
            "annual:2001:left_censored",
            *(f"annual:{year}:exact" for year in range(2002, 2011)),
            "annual:2011:excluded",
            "annual:2012:missing",
        ]
        assert [term.included for term in actual.terms] == [True] * 11 + [False, False]
        assert all(
            isclose(term.log_value, reference, abs_tol=1e-12, rel_tol=0)
            for term, reference in zip(actual.terms, expected, strict=True)
        )
        assert isclose(actual.log_value, fsum(expected), abs_tol=1e-12, rel_tol=0)

    recorded = _object(ledger)
    assert recorded["likelihood_source_sha256"] == _digest(derived)
    assert recorded["likelihood_group_count"] == 0
    group = cast(dict[str, object], recorded["editor_placeholder_group_not_in_likelihood"])
    assert (group["count_at_or_below"], group["count_above"], group["start_year"], group["end_year"]) == (
        2,
        0,
        -1000,
        -999,
    )


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"approve": False}, "explicit paired-censor approval"),
        ({"candidate_years": [2000]}, "match all selected candidate years"),
        ({"candidate_years": [2000, 2000]}, "match all selected candidate years"),
        ({"censor_threshold": "1.00"}, "strictly between"),
        ({"censor_threshold": "20"}, "strictly between"),
        ({"censor_threshold": "1.00000000000000001"}, "strictly between"),
        ({"censor_threshold": "19.99999999999999999"}, "strictly between"),
        ({"synthetic_start_year": 2000}, "before year zero"),
    ],
)
def test_invalid_approval_refuses(
    screened: tuple[bytes, bytes, bytes], changes: dict[str, object], message: str
) -> None:
    source, settings, report = screened
    with pytest.raises(ValueError, match=message):
        prepare_approved_source(source, settings, report, _decision(report, **changes))


def test_changed_source_and_report_refuse(screened: tuple[bytes, bytes, bytes]) -> None:
    source, settings, report = screened
    with pytest.raises(ValueError, match="SHA-256"):
        prepare_approved_source(
            source.replace(b'"1.00"', b'"1.00000000000000001"'), settings, report, _decision(report)
        )
    tampered = _object(report)
    tampered["candidate_years"] = [2000]
    raw = _json(tampered)
    with pytest.raises(ValueError, match="replayed"):
        prepare_approved_source(source, settings, raw, _decision(raw))


def test_partial_screening_cohort_cannot_be_adopted() -> None:
    source, raw_settings = _source_and_settings()
    settings = _object(raw_settings)
    settings["screened_years"] = list(range(2000, 2010))
    partial_settings = _json(settings)
    report = calculate_screening(source, partial_settings).report
    result = _object(report)
    assert result["unscreened_exact_years"] == [2010]
    decision = _decision(report, candidate_years=result["candidate_years"])
    with pytest.raises(ValueError, match="complete exact systematic cohort"):
        prepare_approved_source(source, partial_settings, report, decision)


def test_duplicate_or_grouped_exposure_refuses() -> None:
    source, settings = _source_and_settings()
    original = _object(source)
    rows = cast(list[dict[str, object]], original["annual"])
    rows[1]["year"] = rows[0]["year"]
    changed = _json(original)
    configuration = _object(settings)
    configuration["source_sha256"] = _digest(changed)
    with pytest.raises(ValueError, match="overlapping"):
        calculate_screening(changed, _json(configuration))
    original["groups"] = [{"id": "overlap", "start_year": 2000, "end_year": 2001}]
    changed = _json(original)
    configuration["source_sha256"] = _digest(changed)
    with pytest.raises(ValueError, match="grouped"):
        calculate_screening(changed, _json(configuration))


def test_zero_measurements_are_screened_but_not_adopted() -> None:
    raw, settings = _source_and_settings()
    source = _object(raw)
    rows = cast(list[dict[str, object]], source["annual"])
    for row, flow in zip(rows[:10], ("0", "0.00", "4", "12", "30", "45", "50", "70", "95", "120"), strict=True):
        row["value"] = flow
    del rows[10]
    raw = _json(source)
    configuration = _object(settings)
    configuration.update(source_sha256=_digest(raw), screened_years=list(range(2000, 2010)))
    settings = _json(configuration)
    report = calculate_screening(raw, settings).report
    assert _object(report)["exact_zero_years"] == [2000, 2001]
    assert _object(report)["candidate_years"] == [2000, 2001]
    with pytest.raises(ValueError, match="zero-valued exact"):
        prepare_approved_source(raw, settings, report, _decision(report, censor_threshold="2"))


def _independent_posterior_mean() -> float:
    exact = (20, 40, 75, 120, 170, 190, 250, 300, 500)

    def density(mu: float) -> float:
        log_density = float(norm.logpdf(mu)) + sum(float(norm.logpdf(log(q / 100), loc=mu)) - log(q) for q in exact)
        log_density += 2 * float(norm.logcdf(log(10 / 100), loc=mu))
        # A fixed harmless scaling keeps the independent integration well conditioned.
        return exp(log_density + 60)

    denominator = quad(density, -10, 10, epsabs=1e-12, epsrel=1e-10)[0]
    numerator = quad(lambda mu: mu * density(mu), -10, 10, epsabs=1e-12, epsrel=1e-10)[0]
    return numerator / denominator


def test_cli_screen_adopt_fit_and_snapshot_conservation(tmp_path: Path) -> None:
    screen_dir, adopted_dir, fit_dir = (tmp_path / name for name in ("screened", "adopted", "fitted"))
    assert (
        main(
            [
                "screen-low-flow",
                "--ams",
                str(EXAMPLES / "low-flow-source.json"),
                "--settings",
                str(EXAMPLES / "low-flow-screen-settings.json"),
                "--output",
                str(screen_dir),
            ]
        )
        == 0
    )
    assert (screen_dir / "source.json").read_bytes() == (EXAMPLES / "low-flow-source.json").read_bytes()
    report = (screen_dir / "screening.json").read_bytes()
    decision_path = tmp_path / "decision.json"
    decision_path.write_bytes(_decision(report))
    assert (
        main(
            [
                "adopt-low-flow",
                "--screening",
                str(screen_dir),
                "--decision",
                str(decision_path),
                "--output",
                str(adopted_dir),
            ]
        )
        == 0
    )
    for filename in ("source.json", "screen-settings.json", "screening.json"):
        assert (adopted_dir / filename).read_bytes() == (screen_dir / filename).read_bytes()
    assert (adopted_dir / "decision.json").read_bytes() == decision_path.read_bytes()
    derived = adopted_dir / "likelihood-source.json"
    fit_settings = _object((EXAMPLES / "low-flow-fit-settings-template.json").read_bytes())
    fit_settings["source_sha256"] = _digest(derived.read_bytes())
    # A fit-time physical advisory is not the MGBT selection or adopted censor threshold.
    fit_settings["low_discharge_warning_threshold"] = 30.0
    fit_path = tmp_path / "fit-settings.json"
    fit_path.write_bytes(_json(fit_settings))
    assert main(["fit", "--ams", str(derived), "--settings", str(fit_path), "--output", str(fit_dir)]) == 0
    assert (fit_dir / "source-exposure.json").read_bytes() == derived.read_bytes()
    assert (fit_dir / "source-settings.json").read_bytes() == fit_path.read_bytes()
    result = _object((fit_dir / "results.json").read_bytes())
    report_settings = cast(dict[str, object], result["settings"])
    assert report_settings["low_discharge_warning_threshold"] == 30.0
    assert report_settings["low_discharge_warning_threshold_source"] == "explicit"
    warnings = cast(list[str], result["warnings"])
    observed = [warning for warning in warnings if "Low-discharge advisory:" in warning and "exact annual" in warning]
    assert len(observed) == 1
    assert "year 2002" in observed[0]
    assert "year 2000" not in observed[0]
    assert "year 2001" not in observed[0]
    assert _object((adopted_dir / "adoption.json").read_bytes())["threshold_decimal"] == "10.00"
    parameters = cast(list[dict[str, object]], result["parameters"])
    expected_mean = _independent_posterior_mean()
    assert isclose(expected_mean, -0.2651979344558593, abs_tol=1e-10, rel_tol=0)
    assert isclose(cast(float, parameters[0]["mean"]), expected_mean, abs_tol=0.02, rel_tol=0)
    provenance = cast(dict[str, object], result["provenance"])
    assert provenance["input_sha256"] == _digest(derived.read_bytes())

    commands = (
        (
            screen_dir,
            [
                "screen-low-flow",
                "--ams",
                str(EXAMPLES / "low-flow-source.json"),
                "--settings",
                str(EXAMPLES / "low-flow-screen-settings.json"),
            ],
        ),
        (adopted_dir, ["adopt-low-flow", "--screening", str(screen_dir), "--decision", str(decision_path)]),
        (fit_dir, ["fit", "--ams", str(derived), "--settings", str(fit_path)]),
    )
    for destination, command in commands:
        before = {path.name: path.read_bytes() for path in destination.iterdir()}
        with pytest.raises(SystemExit) as refused:
            main([*command, "--output", str(destination)])
        assert refused.value.code == 2
        assert {path.name: path.read_bytes() for path in destination.iterdir()} == before
