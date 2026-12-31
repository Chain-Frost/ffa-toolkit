"""Advisory checks, byte replay, exposure conservation and the existing fit binder."""

import csv
import json
from io import StringIO
from math import fsum, log
from pathlib import Path
from typing import cast

import pytest

from ffa_toolkit.ams_qa import calculate_review, prepare_adoption, write_adoption_bundle, write_review_bundle
from ffa_toolkit.ams_qa_inputs import digest, json_bytes
from ffa_toolkit.cli import main
from ffa_toolkit.contracts import ObservationKind
from ffa_toolkit.exposure_inputs import parse_exposure_source

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


def _read(raw: bytes) -> dict[str, object]:
    return cast(dict[str, object], json.loads(raw))


def _records(report: dict[str, object]) -> dict[int, dict[str, object]]:
    return {cast(int, item["year"]): item for item in cast(list[dict[str, object]], report["annual"])}


def _statuses(row: dict[str, object]) -> dict[str, str]:
    return {item["reason_code"]: item["status"] for item in cast(list[dict[str, str]], row["checks"])}


def _evidence(*years: dict[str, object], **overrides: object) -> bytes:
    return json_bytes(
        {
            "schema_version": "ffa-ams-qa-evidence/1",
            "station_id": "synthetic",
            "discharge_unit": "m3/s",
            "water_year_start": "07-01",
            "water_year_label": "end",
            "years": years,
            **overrides,
        }
    )


def _decision(review: bytes, *decisions: dict[str, object], **overrides: object) -> bytes:
    register = _read(review)
    return json_bytes(
        {
            "schema_version": "ffa-ams-qa-decision/1",
            "source_sha256": register["source_sha256"],
            "evidence_sha256": register["evidence_sha256"],
            "review_sha256": digest(review),
            "approve": True,
            "analyst": "Synthetic reviewer",
            "decisions": decisions,
            **overrides,
        }
    )


def _disposition(year: int, action: str, refs: tuple[str, ...] = (), **overrides: object) -> dict[str, object]:
    return {
        "source_row_id": f"csv-row-{year - 2000}",
        "year": year,
        "disposition": action,
        "justification": "Reason supported by the synthetic year evidence.",
        "evidence_refs": refs,
        **overrides,
    }


def test_ams_qa_statuses_gap_and_actual_event_evidence() -> None:
    source = b"Year,AMS\n2001,120.0\n2002,110\n2003,95\n2004,140\n2005,130\n2006,105\n2007,160\n"
    evidence = _evidence(
        {
            "year": 2001,
            "peak_date": "2001-06-30",
            "event_id": "flood-1",
            "completeness": "incomplete",
            "monitoring_gaps": [{"start": "2000-10-01", "end": "2000-10-11", "reference": "depot log"}],
            "maximum_established": {
                "reference": "nearby gauge",
                "detail": "Nearby gauge confirms no flood during gap.",
            },
            "evidence_refs": ["hydrograph before boundary"],
        },
        {
            "year": 2002,
            "peak_date": "2001-07-01",
            "event_id": "flood-1",
            "completeness": "incomplete",
            "monitoring_gaps": [{"start": "2001-08-01", "end": "2001-08-11", "reference": "repair log"}],
            "quality_flags": [{"code": "clipped", "status": "verified_problem", "reference": "logger log"}],
            "checks": {
                "rating_curve": {"status": "candidate", "reference": "rating 2", "detail": "Check extrapolation."},
                "non_homogeneity": {"status": "candidate", "reference": "site history", "detail": "Gauge relocation."},
            },
            "evidence_refs": ["hydrograph after boundary"],
        },
        {"year": 2003, "peak_date": "2003-07-01", "measurement_basis": "daily_mean", "discharge_unit": "L/s"},
        {"year": 2004, "peak_date": "2004-06-30"},
        {"year": 2005, "peak_date": "2004-07-01", "completeness": "complete"},
        {"year": 2006, "completeness": "complete"},
        boundary_candidate_days=2,
    )
    rows = _records(_read(calculate_review(source, evidence).report()))
    assert _statuses(rows[2001])["incomplete_water_year"] == "clear"
    assert _statuses(rows[2002])["incomplete_water_year"] == "candidate"
    assert (
        _statuses(rows[2001])["boundary_dependency"]
        == _statuses(rows[2002])["boundary_dependency"]
        == "verified_problem"
    )
    assert _statuses(rows[2002])["instrument"] == "verified_problem"
    assert _statuses(rows[2002])["rating_curve"] == "candidate"
    assert _statuses(rows[2002])["non_homogeneity"] == "candidate"
    assert _statuses(rows[2003])["ams_extraction"] == "verified_problem"
    assert _statuses(rows[2004])["boundary_dependency"] == _statuses(rows[2005])["boundary_dependency"] == "candidate"
    assert _statuses(rows[2006])["incomplete_water_year"] == "clear"
    assert _statuses(rows[2007])["incomplete_water_year"] == "not_assessed"
    assert rows[2002]["final_disposition"] is None
    assert rows[2002]["proposed_disposition"] is None


def test_ams_qa_zero_missing_sentinel_negative_and_small_positive_are_distinct() -> None:
    source = b"Year,AMS\n2001,0.000\n2002,-9999\n2003,-3\n2004,0\n2005,0.000001\n2006,\n"
    evidence = _evidence(
        {"year": 2001, "value_status": "true_zero", "evidence_refs": ["dry camera"]},
        {"year": 2002, "value_status": "missing_sentinel", "evidence_refs": ["manual"]},
        {"year": 2007, "completeness": "missing", "evidence_refs": ["maintenance log"]},
    )
    review = calculate_review(source, evidence).report()
    rows = _records(_read(review))
    assert _statuses(rows[2001])["zero_negative_missing"] == "clear"
    assert _statuses(rows[2002])["zero_negative_missing"] == "verified_problem"
    assert _statuses(rows[2003])["zero_negative_missing"] == "verified_problem"
    assert _statuses(rows[2004])["zero_negative_missing"] == "candidate"
    assert _statuses(rows[2005])["zero_negative_missing"] == "clear"
    assert rows[2006]["kind"] == "missing"
    assert rows[2007]["kind"] == "missing"
    assert rows[2007]["in_source"] is False
    decision = _decision(
        review, _disposition(2001, "retain", ("dry camera",)), _disposition(2002, "missing", ("manual",))
    )
    adoption, derived, _ = prepare_adoption(source, evidence, review, decision, derive=False)
    assert derived is None
    adopted = _records(_read(adoption))
    assert adopted[2001]["resulting_value"] == "0.000"
    assert adopted[2002]["value"] == "-9999"
    assert adopted[2002]["resulting_value"] is None
    assert adopted[2002]["resulting_kind"] == "missing"
    with pytest.raises(ValueError, match="strictly positive"):
        prepare_adoption(source, evidence, review, decision, derive=True)


def test_ams_qa_pilf_only_does_not_authorize_exclusion_or_censor() -> None:
    source = b"Year,AMS\n2001,1.00\n2002,490\n"
    evidence = _evidence(
        {
            "year": 2001,
            "checks": {"pilf": {"status": "candidate", "reference": "MGBT report", "detail": "Selected rank one."}},
        }
    )
    review = calculate_review(source, evidence).report()
    studies = _records(_read(review))
    assert _statuses(studies[2001])["pilf"] == "candidate"
    with pytest.raises(ValueError, match="supporting hydrological evidence"):
        prepare_adoption(
            source, evidence, review, _decision(review, _disposition(2001, "exclude", ("MGBT report",))), derive=True
        )
    with pytest.raises(ValueError, match="adopt-low-flow"):
        prepare_adoption(source, evidence, review, _decision(review, _disposition(2001, "censor")), derive=True)
    _, derivative, _ = prepare_adoption(
        source, evidence, review, _decision(review, _disposition(2002, "retain")), derive=True
    )
    assert derivative is not None
    assert _records(_read(derivative))[2001]["value"] == "1.00"


def test_ams_qa_existing_classifications_keep_exposure_and_tokens() -> None:
    source = b"Year,Kind,Value,Lower,Upper\n2001,exact,150.250,,\n2002,left_censored,2.00,,10.0\n2003,excluded,-1.0,,\n2004,missing,,,\n"
    evidence = _evidence({"year": 2005, "completeness": "missing"})
    review = calculate_review(source, evidence).report()
    decision = _decision(review, _disposition(2002, "censor"), _disposition(2003, "exclude"))
    result, derivative, _ = prepare_adoption(source, evidence, review, decision, derive=True)
    assert derivative is not None
    parsed = parse_exposure_source(derivative, digest(derivative))
    assert parsed.declared_year_count == 5
    assert parsed.informative_year_count == 2
    assert parsed.evidence.series.groups == ()
    assert [obs.kind for obs in parsed.observations] == [
        ObservationKind.EXACT,
        ObservationKind.LEFT_CENSORED,
        ObservationKind.EXCLUDED,
        ObservationKind.MISSING,
        ObservationKind.MISSING,
    ]
    rows = _records(_read(derivative))
    assert [rows[year]["value"] for year in range(2001, 2006)] == ["150.250", "2.00", "-1.0", None, None]
    assert rows[2002]["upper"] == "10.0"
    assert _read(result)["approved_counts"] == _read(result)["original_counts"]


def test_ams_qa_csv_escapes_text_with_numeric_tokens_and_canonical_evidence_intact(tmp_path: Path) -> None:
    station, source_name, unit, identity = " =1+1", '@Gauging, "café"', "+m3/s", "-001"
    empty = {"value": None, "lower": None, "upper": None, "reason": None}
    source = json_bytes(
        {
            "schema_version": "ffa-classified-exposure/1",
            "source": source_name,
            "source_classification": "caller_asserted_disjoint_classified_annual_maximum_exposure",
            "discharge_unit": unit,
            "year_definition": "July-June ending year",
            "annual": [
                {**empty, "id": identity, "year": 2001, "kind": "exact", "value": "+12.30"},
                {
                    **empty,
                    "id": "limit",
                    "year": 2002,
                    "kind": "interval_censored",
                    "lower": "+1.50",
                    "upper": "+3.500",
                },
                {**empty, "id": "excluded", "year": 2003, "kind": "excluded", "value": "-9999", "reason": "Sentinel"},
            ],
            "groups": [],
            "historical_periods": [],
            "plotting": None,
        }
    )
    evidence = _evidence(station_id=station, discharge_unit=unit)
    screened, adopted = tmp_path / "review", tmp_path / "adopted"
    write_review_bundle(source, evidence, screened)
    review = (screened / "review.json").read_bytes()
    decision = _decision(review, _disposition(2001, "retain", source_row_id=identity), analyst="=2+2")
    write_adoption_bundle(screened, decision, adopted, derive=False)

    for name, path in (("review", screened), ("adoption", adopted)):
        raw_csv = (path / f"{name}.csv").read_bytes()
        assert raw_csv.startswith(b"station_id,source,discharge_unit,year,id,")
        assert b"\r" not in raw_csv
        assert raw_csv.endswith(b"\n")
        rows = list(csv.DictReader(StringIO(raw_csv.decode("utf-8"), newline="")))
        assert [row["year"] for row in rows] == ["2001", "2002", "2003"]
        for column, value in (("station_id", station), ("source", source_name), ("discharge_unit", unit)):
            assert all(row[column] == "'" + value for row in rows)
        assert rows[0]["id"] == "'" + identity
        assert rows[1]["id"] == "limit"
        assert rows[0]["value"] == "+12.30"
        assert rows[1]["lower"] == "+1.50"
        assert rows[1]["upper"] == "+3.500"
        assert rows[2]["value"] == "-9999"
        if name == "adoption":
            assert rows[0]["resulting_value"] == "+12.30"
            assert rows[2]["resulting_value"] == "-9999"
            assert json.loads(rows[0]["approval"])["analyst"] == "=2+2"
        canonical = _read((path / f"{name}.json").read_bytes())
        assert canonical["station_id"] == station
        assert canonical["source"] == source_name
        assert canonical["discharge_unit"] == unit
        assert _records(canonical)[2001]["id"] == identity
        assert canonical["source_sha256"] == digest(source)
        assert canonical["evidence_sha256"] == digest(evidence)
        assert (path / "source.snapshot").read_bytes() == source
        assert (path / "evidence.json").read_bytes() == evidence
    assert (adopted / "decision.json").read_bytes() == decision


@pytest.mark.parametrize(
    ("source", "evidence", "error"),
    [
        (b"Year,AMS\n2001,3\n2001,5\n", None, "duplicate annual years"),
        (b"Year,Peak\n2001,3\n", None, "requires Year,AMS"),
        (b"Year,AMS\n2001,3,4\n", None, "unexpected number of cells"),
        (b'Year,AMS\n2001,"3\n', None, "malformed AMS QA CSV"),
        (b"Year,AMS\n2001,3\x00\n", None, "contains NUL bytes"),
        (b"Year,AMS\n2001,3\n", _evidence({"year": 2001}, {"year": 2001}), "duplicate AMS QA evidence year"),
        (b"Year,AMS\n2001,3\n", _evidence({"year": 2002}), "unobserved declaration"),
        (b"Year,AMS\n2001,3\n", _evidence(discharge_unit="mm"), "length unit"),
        (b"Year,AMS\n2001,3\n", _evidence(source_sha256="1" * 64), "SHA-256"),
    ],
)
def test_ams_qa_refuses_ambiguous_sources(source: bytes, evidence: bytes | None, error: str) -> None:
    with pytest.raises(ValueError, match=error):
        calculate_review(source, evidence)


@pytest.mark.parametrize(
    ("changes", "error"),
    [
        ({"peak_date": "20010701"}, "dates must be ISO"),
        (
            {"monitoring_gaps": [{"start": "2001-07-28", "end": "2001-07-05", "reference": "gauge log"}]},
            "monitoring gap dates are reversed",
        ),
        ({"verified_maximum": {"discharge": "-1", "reference": "gauge log"}}, "maximum must be nonnegative"),
        ({"value_status": "true_zero"}, "require evidence_refs"),
        ({"event_id": "flood-2001"}, "require evidence_refs"),
    ],
)
def test_ams_qa_refuses_unusable_annual_evidence(changes: dict[str, object], error: str) -> None:
    with pytest.raises(ValueError, match=error):
        calculate_review(b"Year,AMS\n2001,3\n", _evidence({"year": 2001, **changes}))


@pytest.mark.parametrize(
    ("changes", "evidence_unit", "error"),
    [
        ({"source_classification": "unresolved"}, "m3/s", "explicitly classified exposure source"),
        ({"groups": [{"start_year": 1900, "end_year": 1909}]}, "m3/s", "grouped and historical exposure"),
        ({"historical_periods": [{"start_year": 1900, "end_year": 1909}]}, "m3/s", "grouped and historical exposure"),
        ({"annual": []}, "m3/s", "at least one annual source row"),
        ({}, "ft3/s", "must match the source measurement unit"),
    ],
)
def test_ams_qa_refuses_mismatched_classified_exposure(
    changes: dict[str, object], evidence_unit: str, error: str
) -> None:
    source = json_bytes(
        {
            "schema_version": "ffa-classified-exposure/1",
            "source": "synthetic systematic series",
            "source_classification": "caller_asserted_disjoint_classified_annual_maximum_exposure",
            "discharge_unit": "m3/s",
            "year_definition": "July-June ending year",
            "annual": [
                {
                    "id": "row-a",
                    "year": 2001,
                    "kind": "exact",
                    "value": "3",
                    "lower": None,
                    "upper": None,
                    "reason": None,
                }
            ],
            "groups": [],
            "historical_periods": [],
            "plotting": None,
            **changes,
        }
    )
    with pytest.raises(ValueError, match=error):
        calculate_review(source, _evidence(discharge_unit=evidence_unit))


def test_ams_qa_replay_and_contradictory_decisions() -> None:
    source = b"Year,AMS\n2001,200\n2002,130\n2004,150\n"
    evidence = _evidence({"year": 2001, "verified_maximum": {"discharge": "180", "reference": "verified data"}})
    review = calculate_review(source, evidence).report()
    action = _disposition(2001, "correct", ("verified data",), corrected_discharge="180.00")
    decision = _decision(review, action)
    assert _read(review)["unlisted_year_ranges"] == [[2003, 2003]]
    assert prepare_adoption(source, evidence, review, decision, derive=True) == prepare_adoption(
        source, evidence, review, decision, derive=True
    )
    with pytest.raises(ValueError, match="replay"):
        prepare_adoption(source.replace(b"200\n", b"201\n"), evidence, review, decision, derive=True)
    with pytest.raises(ValueError, match="replay"):
        prepare_adoption(source, evidence + b"\n", review, decision, derive=True)
    with pytest.raises(ValueError, match="replay"):
        prepare_adoption(source, evidence, review + b" ", decision, derive=True)
    with pytest.raises(ValueError, match="literal approval"):
        prepare_adoption(source, evidence, review, _decision(review, action, approve=1), derive=True)
    with pytest.raises(ValueError, match="duplicate AMS QA decision"):
        prepare_adoption(source, evidence, review, _decision(review, action, action), derive=True)
    wrong_flow = {**action, "corrected_discharge": "181"}
    with pytest.raises(ValueError, match="must agree with the verified maximum"):
        prepare_adoption(source, evidence, review, _decision(review, wrong_flow), derive=True)
    wrong_reference = {**action, "evidence_refs": ["external unchecked correction"]}
    with pytest.raises(ValueError, match="must refer to the reviewed evidence"):
        prepare_adoption(source, evidence, review, _decision(review, wrong_reference), derive=True)
    with pytest.raises(ValueError, match="retention contradicts the verified maximum"):
        prepare_adoption(source, evidence, review, _decision(review, _disposition(2001, "retain")), derive=True)


def test_ams_qa_date_only_correction_preserves_value_and_exposure() -> None:
    source = b"Year,AMS\n2001,12.50\n"
    evidence = _evidence(
        {
            "year": 2001,
            "peak_date": "2001-07-01",
            "verified_maximum": {"discharge": "12.5", "peak_date": "2001-06-30", "reference": "hydrograph"},
        }
    )
    review = calculate_review(source, evidence).report()
    decision = _decision(review, _disposition(2001, "correct", ("hydrograph",), corrected_discharge="12.50"))
    adoption, derivative, _ = prepare_adoption(source, evidence, review, decision, derive=True)

    report = _read(adoption)
    row = _records(report)[2001]
    assert row["peak_date"] == "2001-07-01"
    assert row["approved_peak_date"] == "2001-06-30"
    assert row["value"] == row["resulting_value"] == "12.50"
    assert report["approved_counts"] == {**cast(dict[str, int], report["original_counts"]), "corrected": 1}
    assert derivative is not None
    parsed = parse_exposure_source(derivative, digest(derivative))
    assert report["likelihood_source_sha256"] == digest(derivative)
    assert parsed.declared_year_count == parsed.informative_year_count == 1
    assert parsed.observations[0].identity == "csv-row-1"
    assert str(parsed.observations[0].value) == "12.50"


@pytest.mark.parametrize(
    ("replacement", "references", "message"),
    [
        ({"peak_date": "2001-06-30", "discharge": "12.5"}, ("hydrograph",), "must change"),
        ({"peak_date": "2001-07-01"}, ("hydrograph",), "outside the declared water year"),
        ({"peak_date": "2001-06-30", "event_id": "other flood"}, ("hydrograph",), "original peak date"),
        ({"peak_date": "2001-06-29"}, ("logger log",), "requires a matching verified_maximum"),
    ],
)
def test_ams_qa_rejects_unsupported_corrections(
    replacement: dict[str, str], references: tuple[str, ...], message: str
) -> None:
    source = b"Year,AMS\n2001,12.50\n"
    maximum = {"discharge": "11", "reference": "hydrograph", **replacement}
    evidence = _evidence(
        {
            "year": 2001,
            "peak_date": "2001-06-30",
            "event_id": "original flood",
            "evidence_refs": ["logger log"],
            "verified_maximum": maximum,
        }
    )
    review = calculate_review(source, evidence).report()
    correction = _disposition(2001, "correct", references, corrected_discharge=maximum["discharge"])
    with pytest.raises(ValueError, match=message):
        prepare_adoption(source, evidence, review, _decision(review, correction), derive=True)


def test_ams_qa_verified_maximum_cannot_replace_existing_censor() -> None:
    source = b"Year,Kind,Value,Lower,Upper\n2001,interval_censored,8,5,10\n"
    evidence = _evidence({"year": 2001, "verified_maximum": {"discharge": "8", "reference": "hydrograph"}})
    review = calculate_review(source, evidence).report()
    correction = _disposition(2001, "correct", ("hydrograph",), corrected_discharge="8")
    with pytest.raises(
        ValueError, match="existing censor, threshold and exclusion classifications cannot be corrected"
    ):
        prepare_adoption(source, evidence, review, _decision(review, correction), derive=True)
    with pytest.raises(ValueError, match="matching missing, excluded or censor disposition"):
        prepare_adoption(source, evidence, review, _decision(review, _disposition(2001, "retain")), derive=True)

    _, derivative, _ = prepare_adoption(
        source, evidence, review, _decision(review, _disposition(2001, "censor")), derive=True
    )
    assert derivative is not None
    row = _records(_read(derivative))[2001]
    assert (row["kind"], row["value"], row["lower"], row["upper"]) == ("interval_censored", "8", "5", "10")


@pytest.mark.parametrize(
    ("evidence_item", "error"),
    [
        ({"completeness": "missing"}, "invalid or missing"),
        ({"peak_date": "2001-07-01"}, "declared water year"),
        ({"discharge_unit": "L/s"}, "declared source discharge unit"),
        (
            {
                "peak_date": "2000-08-11",
                "verified_maximum": {"discharge": "200", "peak_date": "2000-08-12", "reference": "verified date"},
            },
            "verified maximum",
        ),
    ],
)
def test_ams_qa_rejects_retention_against_explicit_evidence(evidence_item: dict[str, object], error: str) -> None:
    source = b"Year,AMS\n2001,200\n2002,130\n"
    evidence = _evidence({"year": 2001, **evidence_item})
    review = calculate_review(source, evidence).report()
    with pytest.raises(ValueError, match=error):
        prepare_adoption(source, evidence, review, _decision(review, _disposition(2001, "retain")), derive=True)


def test_ams_qa_refuses_exclusion_based_on_clear_evidence() -> None:
    source = b"Year,AMS\n2001,200\n2002,130\n"
    evidence = _evidence(
        {
            "year": 2001,
            "peak_date": "2001-07-01",
            "evidence_refs": ["checked date"],
            "verified_maximum": {"discharge": "200", "reference": "checked amount"},
        }
    )
    review = calculate_review(source, evidence).report()
    decision = _decision(review, _disposition(2001, "exclude", ("checked amount",)))
    with pytest.raises(ValueError, match="supporting hydrological evidence"):
        prepare_adoption(source, evidence, review, decision, derive=True)


def test_ams_qa_cli_screen_adopt_and_existing_fit(tmp_path: Path) -> None:
    source = EXAMPLES / "low-flow-source.json"
    evidence = EXAMPLES / "ams-qa-evidence.json"
    source_before, evidence_before = source.read_bytes(), evidence.read_bytes()
    screened, adopted = tmp_path / "screened", tmp_path / "adopted"
    assert main(["screen-ams", "--ams", str(source), "--evidence", str(evidence), "--output", str(screened)]) == 0
    assert not (screened / "likelihood-source.json").exists()
    assert (screened / "source.snapshot").read_bytes() == source_before
    assert (screened / "evidence.json").read_bytes() == evidence_before
    assert (screened / "review.csv").is_file()
    review = (screened / "review.json").read_bytes()
    assert _statuses(_records(_read(review))[2010])["extreme_high_peak"] == "candidate"
    template = _read((EXAMPLES / "ams-qa-decision-template.json").read_bytes())
    decision = tmp_path / "decision.json"
    decision.write_bytes(
        json_bytes(
            {
                **template,
                "approve": True,
                "review_sha256": digest(review),
                "source_sha256": digest(source_before),
                "evidence_sha256": digest(evidence_before),
            }
        )
    )
    args = [
        "adopt-ams-review",
        "--review",
        str(screened),
        "--decision",
        str(decision),
        "--output",
        str(adopted),
        "--derive",
    ]
    assert main(args) == 0
    with pytest.raises(SystemExit) as exc:
        main(args)
    assert exc.value.code == 2
    assert source.read_bytes() == source_before
    assert evidence.read_bytes() == evidence_before
    register = _read((adopted / "adoption.json").read_bytes())
    assert register["unresolved_flag_count"] == 0
    rows = _records(register)
    assert rows[2003]["resulting_kind"] == "excluded"
    assert rows[2005]["value"] == "120"
    assert rows[2005]["resulting_value"] == "180.00"
    assert rows[2005]["approved_peak_date"] == "2005-02-09"
    assert rows[2010]["final_disposition"] == "retain"
    assert rows[2010]["resulting_value"] == "500"
    adjusted = adopted / "likelihood-source.json"
    for label, path, count in (("original", source, 11), ("adjusted", adjusted, 10)):
        _fit_example(tmp_path, label, path, count)


def _fit_example(directory: Path, label: str, source: Path, expected_informative: int) -> None:
    raw = source.read_bytes()
    parsed = parse_exposure_source(raw, digest(raw))
    assert parsed.declared_year_count == 13
    assert parsed.informative_year_count == expected_informative
    logs = [
        log(float(row.value) / 100)
        for row in parsed.observations
        if row.value is not None and row.kind == ObservationKind.EXACT
    ]
    settings = _read((EXAMPLES / "low-flow-fit-settings-template.json").read_bytes())
    proposal = cast(dict[str, object], settings["proposal"])
    proposal["means"] = [fsum(logs) / (len(logs) + 1)]
    settings["source_sha256"] = digest(raw)
    file = directory / f"{label}.json"
    file.write_bytes(json_bytes(settings))
    inputs = ["--ams", str(source), "--settings", str(file)]
    assert main(["validate", *inputs]) == 0
    target = directory / label
    assert main(["fit", *inputs, "--output", str(target)]) == 0
    assert (target / "results.json").is_file()


def test_shared_boundary_event_cannot_be_approved_twice() -> None:
    source = b"Year,AMS\n2001,12\n2002,11\n2003,10\n"
    left: dict[str, object] = {
        "year": 2001,
        "peak_date": "2001-06-30",
        "event_id": "one flood",
        "evidence_refs": ["hydrograph"],
    }
    right: dict[str, object] = {
        "year": 2002,
        "peak_date": "2001-07-01",
        "event_id": "one flood",
        "evidence_refs": ["hydrograph"],
    }
    evidence = _evidence(left, right)
    review = calculate_review(source, evidence).report()
    first = _disposition(2001, "retain", ("hydrograph",))
    second = _disposition(2002, "retain", ("hydrograph",))
    for derive in (False, True):
        with pytest.raises(ValueError, match="same documented flood"):
            prepare_adoption(source, evidence, review, _decision(review, first, second), derive=derive)
    partial = _decision(review, first)
    report, _, _ = prepare_adoption(source, evidence, review, partial, derive=False)
    assert _read(report)["unresolved_flag_count"] == 1
    with pytest.raises(ValueError, match="same documented flood"):
        prepare_adoption(source, evidence, review, partial, derive=True)
    exclude = _disposition(2002, "exclude", ("hydrograph",))
    _, derived, _ = prepare_adoption(source, evidence, review, _decision(review, first, exclude), derive=True)
    assert derived is not None
    assert parse_exposure_source(derived, digest(derived)).informative_year_count == 2
    correct = _disposition(2002, "correct", ("independent peak",), corrected_discharge="9")
    for event in ("one flood", "another flood"):
        replacement = {"reference": "independent peak", "peak_date": "2002-01-15", "event_id": event, "discharge": "9"}
        evidence = _evidence(left, {**right, "verified_maximum": replacement})
        review = calculate_review(source, evidence).report()
        decision = _decision(review, first, correct)
        if event == "one flood":
            with pytest.raises(ValueError, match="same documented flood"):
                prepare_adoption(source, evidence, review, decision, derive=True)
        else:
            _, derived, _ = prepare_adoption(source, evidence, review, decision, derive=True)
            assert derived is not None
            assert parse_exposure_source(derived, digest(derived)).informative_year_count == 3

    del left["peak_date"], right["peak_date"]
    evidence = _evidence(left, right)
    review = calculate_review(source, evidence).report()
    assert _statuses(_records(_read(review))[2001])["boundary_dependency"] == "verified_problem"
    prepare_adoption(source, evidence, review, _decision(review, first, exclude), derive=True)


def test_derivative_does_not_reuse_an_obsolete_plot_population() -> None:
    source = (EXAMPLES / "classified-censor-ranks.json").read_bytes()
    evidence = _evidence(
        {"year": 2000, "value_status": "invalid", "evidence_refs": ["instrument log"]},
        water_year_start="01-01",
        water_year_label="start",
    )
    review = calculate_review(source, evidence).report()
    action = _disposition(2000, "exclude", ("instrument log",), source_row_id="annual-2000")
    report, derived, _ = prepare_adoption(source, evidence, review, _decision(review, action), derive=True)
    assert derived is not None
    assert _read(derived)["plotting"] is None
    assert _read(report)["source_plotting_omitted"] is True
    assert parse_exposure_source(derived, digest(derived)).informative_year_count == 5
