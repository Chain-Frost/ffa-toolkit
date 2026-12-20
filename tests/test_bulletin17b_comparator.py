"""Synthetic controls only. Published transcriptions stay outside the repository."""

import hashlib
import math
from dataclasses import replace
from pathlib import Path

import pytest
from scipy.stats import pearson3

from scripts import compare_bulletin17b as audit


def synthetic_row() -> audit.Coordinate:
    # Synthetic probability off the source grid, with independent SciPy Pearson III evaluation.
    aep = 0.125
    factor = float(pearson3.ppf(1 - aep, 0.7))
    log_flow = 3.3684 + 0.2456 * factor
    return audit.Coordinate(aep, round(factor, 5), round(log_flow, 4), float(f"{10**log_flow:.3g}"))


def test_synthetic_coordinate_and_separate_column_failures() -> None:
    row = synthetic_row()
    receipt = audit.compare((row,))
    assert all(receipt[key] == 0 for key in ("factor", "log_flow", "flow", "aep", "execution_errors"))
    bad_log = replace(row, log_flow=row.log_flow + 0.0002)
    bad_flow = replace(row, flow=2 * row.flow)
    bad_factor = replace(row, factor=row.factor + 0.00002)
    counts = audit.compare((bad_log, bad_flow, bad_factor, row))
    assert counts["rows"] == 4
    assert counts["execution_errors"] == 0
    assert counts["factor"] == counts["log_flow"] == counts["flow"] == counts["aep"] == 1


def test_reversed_probability_and_execution_error_do_not_mask_following_rows() -> None:
    row = synthetic_row()
    counts = audit.compare((replace(row, aep=math.nan), replace(row, aep=1 - row.aep), row))
    assert counts["rows"] == 3
    assert counts["execution_errors"] == 1
    assert counts["factor"] == counts["log_flow"] == counts["flow"] == counts["aep"] == 1


def test_transcription_identity_before_parsing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    synthetic = b"0.123,0.20000,3.0000,1000\n"
    path = tmp_path / "external.csv"
    path.write_bytes(synthetic.replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="unverified"):
        audit.read_table(path)
    monkeypatch.setattr(audit, "TABLE_SHA256", hashlib.sha256(synthetic).hexdigest())
    assert audit.read_table(path) == (audit.Coordinate(0.123, 0.2, 3, 1000),)
    for payload in (b"", synthetic * 2, synthetic.replace(b"1000", b"1001"), b"x" * 1025):
        path.write_bytes(payload)
        with pytest.raises(ValueError, match=r"unverified|unexpected"):
            audit.read_table(path)
