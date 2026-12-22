"""Synthetic controls only. Keep the actual hydrometric records external."""

import hashlib
import math
from pathlib import Path

import pytest
from scipy.stats import genextreme

from scripts import compare_published_gev as audit
from scripts.wp04_operational_audit import Run, fixed_settings, points, run_case
from scripts.wp04_operational_reference import regular_record


def test_verify_order_and_both_line_encodings(tmp_path: Path) -> None:
    data = b"1,2,3\n4,5\n"
    path = tmp_path / "input.csv"
    identity = hashlib.sha256(data).hexdigest()
    path.write_bytes(data.replace(b"\n", b"\r\n"))
    assert audit.read_table(path, identity) == ((1, 2, 3), (4, 5))
    for invalid in (b"", b"1,3,2\n4,5\n", data * 2, b"1" * 1025):
        path.write_bytes(invalid)
        with pytest.raises(ValueError, match="unverified"):
            audit.read_table(path, identity)


@pytest.mark.parametrize("h", [0, 4])
def test_independent_point_checks_and_probability_identity(tmp_path: Path, h: int) -> None:
    record = regular_record(36)
    settings = fixed_settings(False)
    settings.update(lh_shift=h, non_exceedance_probabilities=list(audit.LEVELS))
    run = run_case(tmp_path / "fit", record, settings, mode="warm")
    assert run.report is not None
    reference = audit.independent(record, h)
    targets = {"shape_k": round(reference["shape_k"], 2), "q1pct": round(reference["q1pct"]) + 1.0}
    result = audit.score(run, record, h, targets, (2, 0))
    assert result["printed_mismatches"] == ["q1pct"]
    assert result["independent_mismatches"] == []
    if h == 0:
        approx = audit.hosking_diagnostic(record)
        uk = audit.score(run, record, h, approx, (3, 4, 7, 4, 4, 5))
        assert uk["quadratic_diagnostic_mismatches"] == []
        assert uk["printed_mismatches"]
    row = points(run.report)[0]
    row["value"] = 1000.0
    assert audit.score(run, record, h, targets, (2, 0))["independent_mismatches"] == ["q10pct"]
    row["input_non_exceedance_probability"] = 0.1
    with pytest.raises(ValueError, match="quantile identity"):
        audit.score(run, record, h, targets, (2, 0))


def test_refusals_and_errors_are_separate() -> None:
    for status, category in [(1, "execution_error"), (2, "refusal")]:
        assert audit.score(Run(status, 0.0, "", None), (), 0, {}, ()) == {"status": category}


@pytest.mark.parametrize(("h", "k"), [(0, -167497149 / 2662000000), (4, 1158867146029 / 2367967251600)])
def test_arr_cubic_is_separate_from_exact_fit(tmp_path: Path, h: int, k: float) -> None:
    # Squared ranks give exact L-skew 253/1210 and LH-skew (253/54)/(737/14).
    # Evaluate ARR Table 3.2.5 over these rationals, then check the flow with SciPy.
    record = tuple(float(i * i) for i in range(1, 22))
    fit = audit.wang_diagnostic(record, h)
    assert math.isclose(fit["shape_k"], k, abs_tol=1e-13, rel_tol=0)
    expected = float(genextreme.isf(0.01, k, loc=fit["location"], scale=fit["scale"]))
    assert math.isclose(fit["q1pct"], expected, rel_tol=1e-12)
    settings = fixed_settings(False)
    settings.update(lh_shift=h, non_exceedance_probabilities=list(audit.LEVELS))
    run = run_case(tmp_path / "fit", record, settings, mode="warm")
    result = audit.score(run, record, h, {"shape_k": k}, (6,))
    assert result["cubic_diagnostic_mismatches"] == []
    assert result["printed_mismatches"] == ["shape_k"]
    assert result["independent_mismatches"] == []
