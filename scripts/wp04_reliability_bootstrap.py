"""Execute indexed Stage D workloads against the installed wheel. See the frozen WP04 protocol."""

import argparse
import json
from collections.abc import Callable, Iterator
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from random import Random
from typing import Literal, cast
from unittest.mock import patch

from ffa_methods.estimators.parametric_bootstrap import BootstrapAttempt, BootstrapRefit, BootstrapSettings, Quantile
from scripts.wp04_operational_audit import (
    Json,
    bootstrap_audit,
    bootstrap_ledger,
    metadata,
    points,
    read_json,
    report_settings,
    run_case,
    settings_selected,
    with_bootstrap,
    write_json,
)
from scripts.wp04_operational_checks import prefix_endpoints, refusal_category
from scripts.wp04_operational_reference import arr_quantile, endpoint_reference, synthetic_record

SEED = 2026123100
CELLS = ((20, 0.45), (60, -0.6))
AttemptResult = tuple[BootstrapAttempt, tuple[float, ...] | None]
Refit = Callable[[tuple[float, ...]], Quantile | BootstrapRefit]
Attempt = Callable[[Quantile, Refit, tuple[float, ...], tuple[float, ...]], AttemptResult]


@dataclass(frozen=True)
class Work:
    path: Path
    record: tuple[float, ...]
    seed: int
    count: int
    truth: float


def workloads(root: Path) -> Iterator[Work]:
    for cell, (n, shape) in enumerate(CELLS):
        rng = Random(2026124100 + cell)  # noqa: S311  # Frozen independent outer stream.
        for index in range(100):
            record = synthetic_record(rng, n, shape)
            for count in (48, 200) if index < 20 else (48,):
                yield Work(
                    root / f"n{n}-{index:03d}-b{count}",
                    record,
                    2026124200 + 100 * cell + index,
                    count,
                    arr_quantile(0.9, shape),
                )


class Journal:
    """Persist the installed kernel's actual return at each index, before interval gates run."""

    def __init__(self, work: Work, original: Attempt) -> None:
        self.work = work
        self.original = original
        self.rows: list[Json] = []

    def attempt(
        self, generate: Quantile, refit: Refit, uniforms: tuple[float, ...], probabilities: tuple[float, ...]
    ) -> AttemptResult:
        index = len(self.rows)
        path = self.work.path / f"attempt-{index:03d}.json"
        uniform_hash = sha256(",".join(value.hex() for value in uniforms).encode("ascii")).hexdigest()
        row: Json
        if path.exists():
            row = read_json(path)
            if row["uniform_sha256"] != uniform_hash or row["index"] != index:
                msg = f"stored attempt stream mismatch at {path}"
                raise ValueError(msg)
            attempt = BootstrapAttempt(
                cast(int | None, row["selected_h"]),
                cast(Literal["generation", "refit", "quantiles"] | None, row["failure_stage"]),
                cast(str | None, row["failure_reason"]),
            )
            values = cast(list[float] | None, row["quantiles"])
            result = attempt, None if values is None else tuple(values)
        else:
            result = self.original(generate, refit, uniforms, probabilities)
            row = {"index": index, "uniform_sha256": uniform_hash, **asdict(result[0]), "quantiles": result[1]}
            # Only fully written attempts enter the resume set.
            tmp = path.with_suffix(".partial")
            tmp.write_text(json.dumps(row, allow_nan=False), encoding="utf-8")
            tmp.replace(path)
        self.rows.append(row)
        return result


def check_gate(work: Work, journal: Journal, report: Json, audit: Json) -> None:
    settings = report_settings(report)
    errors = cast(list[str], audit["errors"])
    installed = bootstrap_ledger(report)
    logged = [{k: row[k] for k in ("failure_stage", "failure_reason", "selected_h")} for row in journal.rows]
    if installed != logged or len(logged) != work.count:
        errors.append("indexed attempts differ from installed report")
    draws = [cast(list[float], row["quantiles"])[0] for row in journal.rows if row["quantiles"] is not None]
    audited = prefix_endpoints(draws, BootstrapSettings(work.count, work.seed, 0.8, 0.0, 1.0))
    gate = settings.get("bootstrap_refusal_code") or settings["bootstrap_status"]
    if gate != audited["status"]:
        errors.append("independent publication gate mismatch")
    if len(draws) == work.count:
        tail = (1 - 0.8) / 2
        audit["reference_brackets"] = [endpoint_reference(draws, p) for p in (tail, 1 - tail)]
    if gate == "completed":
        limits = [cast(float, point["value"]) for point in points(report)[1:]]
        audit["covers_true"] = limits[0] <= work.truth <= limits[1]
        brackets = cast(list[tuple[float, float, float]], audit["reference_brackets"])
        from_report = {str(row["name"]): row["value"] for row in cast(list[Json], report["diagnostics"])}
        for side, limit, (point, lower, upper) in zip(("lower", "upper"), limits, brackets, strict=True):
            if abs(point - limit) > 1e-8 or (lower, upper) != tuple(
                from_report[f"bootstrap_f=0.9_{side}_mc_{bound}"] for bound in ("lower", "upper")
            ):
                errors.append(f"{side} independent endpoint mismatch")


def execute(work: Work) -> None:
    work.path.mkdir(exist_ok=True)
    config = with_bootstrap(settings_selected(SEED), work.count, seed=work.seed)
    binding = {"values": [v.hex() for v in work.record], "config": config, "true_quantile": work.truth}
    descriptor = work.path / "input.json"
    if descriptor.exists():
        if read_json(descriptor) != binding:
            msg = f"resume binding mismatch at {descriptor}"
            raise ValueError(msg)
    else:
        write_json(descriptor, binding)
    result = work.path / "audit.json"
    if result.is_file():
        return
    module = import_module("ffa_methods.estimators.parametric_bootstrap")
    journal = Journal(work, cast(Attempt, module._run_attempt))  # noqa: SLF001  # Capture values discarded by CLI.
    invocation = work.path / f"cli-{len(list(work.path.glob('cli-*'))):02d}"
    with patch.object(module, "_run_attempt", journal.attempt):
        run = run_case(invocation, work.record, config, mode="warm")
    audit = bootstrap_audit(run, work.count, 1.0)
    audit.update(invocation=invocation.name, true_quantile=work.truth, covers_true=None, seconds=run.seconds)
    if run.report is None:
        if refusal_category(run.stderr) == "other":
            cast(list[str], audit["errors"]).append("unclassified outer refusal")
    elif audit["status"] != "no_pass":
        check_gate(work, journal, run.report, audit)
    partial = result.with_suffix(".tmp")
    partial.write_text(json.dumps(audit, indent=2, allow_nan=False), encoding="utf-8")
    partial.replace(result)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--hardware-notes", type=Path, required=True)
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--workers", type=int, required=True)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if root.is_relative_to(Path.cwd()):
        parser.error("use external evidence storage")
    info = metadata(args.wheel, args.source_sha, args.hardware_notes)
    info.update(workers=args.workers, runner_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    root.mkdir(exist_ok=True)
    receipt = root / "metadata.json"
    if receipt.exists():
        prior = read_json(receipt)
        for key in ("wheel_sha256", "module", "python", "numpy", "scipy", "runner_sha256", "source_sha", "threads"):
            if prior[key] != info[key]:
                msg = f"resume provenance changed for {key}"
                raise ValueError(msg)
    else:
        write_json(receipt, info)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for _ in pool.map(execute, workloads(root)):
            pass


if __name__ == "__main__":
    main()
