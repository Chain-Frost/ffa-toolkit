"""Control cases for the external posterior audit. No third-party station data."""

from decimal import Decimal
from pathlib import Path

import pytest

from scripts import audit_albert_posterior as audit


def test_estimated_scale_posterior_and_wrong_predictive_cdf(monkeypatch: pytest.MonkeyPatch) -> None:
    values = [Decimal(i) for i in range(1, 51)]
    result = audit.check(values)
    assert result["checks"] == 16
    assert result["outside_budget"] == 0
    original = audit.conditional_probability

    def shifted(logs: list[float], q: float, f: float, *, predictive: bool) -> tuple[float, float]:
        value, error = original(logs, q, f, predictive=predictive)
        return (value - 0.0001 if predictive else value), error

    monkeypatch.setattr(audit, "conditional_probability", shifted)
    assert audit.check(values)["outside_budget"] == 4


def test_reject_altered_record(tmp_path: Path) -> None:
    (tmp_path / "albert.csv").write_bytes(b"12,15,16\n")
    with pytest.raises(ValueError, match="unverified ARR"):
        audit.records(tmp_path)
