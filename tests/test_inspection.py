"""Read annual evidence as supplied, without assigning a missing year, mark or threshold."""

import json
from hashlib import sha256
from typing import cast

import pytest

from ffa_methods.deterministic_workflow import calculate_from_bytes, validate_from_bytes
from ffa_methods.discovery import example_pairs
from ffa_methods.guidance import read_examples
from ffa_methods.inspection import inspect_source, render_inspection
from ffa_methods.report_schema import (
    ARR_POSITIVE_THRESHOLD_SCHEMA,
    ARR_THRESHOLD_SCHEMA,
    DETERMINISTIC_SCHEMAS,
    MARKED_FAMILY_SCHEMA,
    MARKED_GUMBEL_SCHEMA,
    MARKED_HISTORY_SCHEMA,
    ORDINARY_SCHEMA,
    SELECTED_SCHEMA,
    WORKFLOWS,
)


def test_exact_csv_preserves_bytes_and_omitted_years() -> None:
    raw = b'\xef\xbb\xbf"Year","AMS"\r\n2004,4\r\n2001,2\r\n2000,1\r\n'
    report = inspect_source(raw)
    assert report["source_sha256"] == sha256(raw).hexdigest()
    assert report["year_range"] == [2000, 2004]
    assert report["gap_ranges"] == [[2002, 2003]]
    assert report["annual_counts"] == {"exact": 3}
    assert report["discharge_unit"] is None
    assert report["year_definition"] is None
    assert report["declared_year_count"] == report["informative_year_count"] == 3
    assert not set(DETERMINISTIC_SCHEMAS).intersection(cast(list[str], report["candidate_workflows"]))
    assert sha256(raw).hexdigest() in render_inspection(report)


def test_explicit_zeros_and_empty_cells_cannot_be_assigned_an_observation_law() -> None:
    report = inspect_source(b"Year,AMS\n2000,1\n2001,0\n2002,\n")
    assert report["candidate_workflows"] == []
    assert report["annual_counts"] == {"exact": 1, "reported_zero_unverified": 1, "missing": 1}
    assert report["informative_year_count"] is None


@pytest.mark.parametrize(("count", "selected"), [(2, False), (19, False), (20, True), (60, True), (61, False)])
def test_selected_h_record_limits(count: int, *, selected: bool) -> None:
    rows = "".join(f"{year},{year - 1999}\n" for year in range(2000, 2000 + count))
    report = inspect_source(("Year,AMS\n" + rows).encode())
    candidates = cast(list[str], report["candidate_workflows"])
    assert ORDINARY_SCHEMA in candidates
    assert (SELECTED_SCHEMA in candidates) is selected


def test_exposure_periods_are_not_added_again_for_the_known_peaks() -> None:
    report = inspect_source(read_examples()["classified-exposure.json"])
    assert report["discharge_unit"] == "m3/s"
    assert report["year_definition"] == "calendar year"
    assert report["annual_counts"] == {"exact": 4}
    assert report["declared_year_count"] == report["informative_year_count"] == 10
    assert report["gap_ranges"] == [[1996, 1999]]
    group, historical = cast(list[dict[str, object]], report["periods"])
    assert group["count_at_or_below"] == 2
    assert historical["dated_peak_count"] == historical["count_above"] == 1
    assert historical["threshold"] == 10.0


def test_marked_history_keeps_undated_peaks_unassigned() -> None:
    raw = read_examples()["marked-history.json"]
    report = inspect_source(raw)
    assert report["candidate_workflows"] == [MARKED_HISTORY_SCHEMA, MARKED_FAMILY_SCHEMA, MARKED_GUMBEL_SCHEMA]
    assert report["gap_ranges"] == [[1995, 1999]]
    assert report["declared_year_count"] == 7
    (period,) = cast(list[dict[str, object]], report["periods"])
    assert period["undated_peak_count"] == 2
    assert period["count_only"] == 1
    assert period["count_above"] == 4
    with pytest.raises(ValueError, match="above threshold"):
        inspect_source(raw.replace(b'"15.00"', b'"5"'))


def test_classified_exact_years_allow_an_explicit_fixed_threshold_probability() -> None:
    report = inspect_source(b"Year,Kind,Value,Lower,Upper\n2000,exact,1,,\n2001,exact,2,,")
    candidates = cast(list[str], report["candidate_workflows"])
    assert ARR_THRESHOLD_SCHEMA in candidates
    assert ARR_POSITIVE_THRESHOLD_SCHEMA in candidates
    assert not set(DETERMINISTIC_SCHEMAS).intersection(candidates)


def test_thresholds_remain_explicit_and_separate_from_omissions() -> None:
    files = read_examples()
    report = inspect_source(files["bayesian-positive-threshold-ams.csv"])
    assert report["candidate_workflows"] == [ARR_POSITIVE_THRESHOLD_SCHEMA]
    assert report["annual_counts"] == {"exact": 3, "excluded": 1, "missing": 1, "at_or_below_zero_threshold": 2}
    assert report["declared_year_count"] == 7
    assert report["informative_year_count"] == 5
    other = inspect_source(files["bayesian-zero-threshold-ams.csv"])
    assert set(cast(list[str], other["candidate_workflows"])) == {ARR_POSITIVE_THRESHOLD_SCHEMA, ARR_THRESHOLD_SCHEMA}


@pytest.mark.parametrize(
    "raw",
    [
        b"",
        b"Year,AMS\n2000,1\n2000,2",
        b"Year,Kind,Value,Lower,Upper\n",
        b"Year,Kind,Value,Lower,Upper\n2000,exact,1,,\n2000,excluded,,,",
        b"Year,Kind,Value,Lower,Upper\n2000,missing,1,,",
        b"Year,Kind,Value,Lower,Upper\n2000,interval_censored,,1,1",
        b'{"schema_version":"ffa-fit/2"}',
        b'{"schema_version":"ffa-classified-exposure/1","annual":[],"annual":[]}',
    ],
)
def test_invalid_source_refused(raw: bytes) -> None:
    with pytest.raises(ValueError, match=r"CSV|year|missing|censor|JSON|duplicate"):
        inspect_source(raw)


def test_all_bundled_fit_sources_retain_their_workflow_as_a_candidate() -> None:
    files = read_examples()
    seen: set[str] = set()
    for source, settings in example_pairs(files, None, None):
        report = inspect_source(files[source])
        assert json.loads(json.dumps(report, allow_nan=False)) == report
        schema: str = json.loads(files[settings])["schema_version"]
        assert schema in cast(list[str], report["candidate_workflows"])
        seen.add(schema)
    assert seen == {s.schema for s in WORKFLOWS}


@pytest.mark.parametrize("flow", ["1e-999", "1e999"])
def test_inspection_and_exact_fits_refuse_unrepresentable_flow(flow: str) -> None:
    raw = f"Year,AMS\n2000,1\n2001,{flow}\n2002,2\n".encode()
    report = inspect_source(raw)
    assert report["candidate_workflows"] == []
    assert "An exact flow is outside the positive binary64 range." in cast(list[str], report["warnings"])
    files = read_examples()
    for settings in ("ordinary-settings.json", "bayesian-fixed-settings.json"):
        with pytest.raises(ValueError, match=r"nonfinite/underflowed|positive finite binary64"):
            validate_from_bytes(raw, files[settings])


@pytest.mark.parametrize("retained", ["0", "-1"])
def test_classified_excluded_value_remains_subject_to_the_route(retained: str) -> None:
    raw = (
        "Year,Kind,Value,Lower,Upper\n"
        "2000,exact,10,,\n"
        "2003,left_censored,12,,12\n"
        f"2004,excluded,{retained},,\n"
        "2005,missing,,,\n"
    ).encode()
    files = read_examples()
    report = inspect_source(raw)
    candidates = cast(list[str], report["candidate_workflows"])
    for settings, admitted in ("bayesian-censored-settings.json", False), ("bayesian-shape-settings.json", True):
        document: dict[str, object] = json.loads(files[settings])
        assert (document["schema_version"] in candidates) == admitted
        if admitted:
            assert validate_from_bytes(raw, files[settings]) == (4, 2)
        else:
            with pytest.raises(ValueError, match="strictly positive finite binary64 values"):
                validate_from_bytes(raw, files[settings])
    assert report["gap_ranges"] == [[2001, 2002]]
    assert report["annual_counts"] == {"exact": 1, "excluded": 1, "missing": 1, "left_censored": 1}


@pytest.mark.parametrize(
    ("source", "settings"),
    [("ordinary-ams.csv", "ordinary-settings.json"), ("bayesian-fixed-ams.csv", "bayesian-fixed-settings.json")],
)
def test_fit_preserves_the_supplied_physical_unit(source: str, settings: str) -> None:
    files = read_examples()
    document: dict[str, object] = json.loads(files[settings])
    document["discharge_unit"] = " m3/S "
    result, metadata = calculate_from_bytes(files[source], json.dumps(document).encode())
    assert metadata["discharge_unit"] == " m3/S "
    assert any(point.unit == " m3/S " for point in result.values)
