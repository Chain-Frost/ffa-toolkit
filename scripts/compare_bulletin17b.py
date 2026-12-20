"""Compare Toolkit's fixed LP3 law with Bulletin 17B, Example 1, Table 12-3.

See docs/external-evidence.md for the external input format and numerical scope.
"""

import argparse
import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path

from ffa_methods.distributions import LogCoordinates, LogPearsonIII

TABLE_SHA256 = "17355a4d1d96423ea4bdb3f82e5a60b93c0f5ea20db8e4f568d75516401ca92c"
MEAN = 3.3684
SD = 0.2456
SKEW = 0.7
K_RADIUS = 0.5e-5
LOG_RADIUS = 0.5e-4 + SD * K_RADIUS


@dataclass(frozen=True)
class Coordinate:
    aep: float
    factor: float
    log_flow: float
    flow: float


def read_table(path: Path) -> tuple[Coordinate, ...]:
    """Accept only a complete, ordered, externally prepared transcription."""
    with path.open("rb") as stream:
        payload = stream.read(1025)
    if len(payload) > 1024:
        message = "unexpected input size"
        raise ValueError(message)
    canonical = payload.replace(b"\r\n", b"\n")
    if hashlib.sha256(canonical).hexdigest() != TABLE_SHA256:
        message = "unverified Table 12-3 transcription"
        raise ValueError(message)
    return tuple(Coordinate(*map(float, line.split(","))) for line in canonical.decode("ascii").splitlines())


def compare_coordinate(model: LogPearsonIII, row: Coordinate) -> dict[str, bool]:
    """Check printed values and bracket the inverse on the source discharge scale."""
    flow = model.isf(row.aep)
    log_flow = math.log10(flow)
    factor = (log_flow - MEAN) / SD
    # Three significant digits in discharge, potentially after rounding log10 Q and K.
    half_step = 0.5 * 10 ** (math.floor(math.log10(row.flow)) - 2)
    lower = (row.flow - half_step) * 10 ** (-LOG_RADIUS)
    upper = (row.flow + half_step) * 10**LOG_RADIUS
    # Source-only diagnostics. Keep both separate from the original Step 4 checks.
    mean_from_sum = 80.84043 / 24
    sd_from_sum = math.sqrt(1.38750 / 23)
    return {
        "source_display_log": abs(MEAN + SD * row.factor - row.log_flow) <= LOG_RADIUS,
        "source_sums_log": abs(mean_from_sum + sd_from_sum * row.factor - row.log_flow)
        <= 0.5e-4 + sd_from_sum * K_RADIUS,
        "factor": abs(factor - row.factor) <= K_RADIUS,
        "log_flow": abs(log_flow - row.log_flow) <= LOG_RADIUS,
        "flow": lower <= flow <= upper,
        "aep": model.sf(upper) <= row.aep <= model.sf(lower),
    }


def compare(rows: tuple[Coordinate, ...]) -> dict[str, int]:
    """Count mismatches independently by column over the entire source cohort."""
    model = LogPearsonIII(LogCoordinates(MEAN, math.log(SD), base=10.0), skew=SKEW)
    counts = {"rows": len(rows), "execution_errors": 0}
    counts.update(dict.fromkeys(("factor", "log_flow", "flow", "aep", "source_display_log", "source_sums_log"), 0))
    for row in rows:
        try:
            checks = compare_coordinate(model, row)
        except (ArithmeticError, ValueError, RuntimeError):
            counts["execution_errors"] += 1
            continue
        for name, matched in checks.items():
            counts[name] += int(not matched)
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("transcription", type=Path)
    args = parser.parse_args()
    try:
        rows = read_table(args.transcription)
    except (OSError, ValueError):
        parser.error("Missing or unverified input. See docs/external-evidence.md.")
    counts = compare(rows)
    print(json.dumps(counts, sort_keys=True))
    return int(any(counts[key] for key in ("execution_errors", "factor", "log_flow", "flow", "aep")))


if __name__ == "__main__":
    raise SystemExit(main())
