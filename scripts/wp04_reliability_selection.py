"""Run installed Stage C selection and isolated bootstrap profiles from the authenticated Stage A records."""

import argparse
import json
import sys
import tracemalloc
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from hashlib import sha256
from itertools import islice
from pathlib import Path
from typing import cast
from zipfile import ZipFile

from scripts.wp04_operational_audit import (
    CUTOFFS,
    Json,
    Run,
    bootstrap_audit,
    metadata,
    read_json,
    run_case,
    score_installed,
    settings_selected,
    with_bootstrap,
    write_json,
)
from scripts.wp04_operational_checks import candidate_errors, independent_score

if sys.platform == "win32":
    import ctypes
    from ctypes import wintypes

    class ProcessMemoryCounters(ctypes.Structure):
        _fields_ = [
            ("cb", wintypes.DWORD),
            ("page_faults", wintypes.DWORD),
            ("peak_working_set", ctypes.c_size_t),
            ("working_set", ctypes.c_size_t),
            ("quota_peak_paged", ctypes.c_size_t),
            ("quota_paged", ctypes.c_size_t),
            ("quota_peak_nonpaged", ctypes.c_size_t),
            ("quota_nonpaged", ctypes.c_size_t),
            ("pagefile", ctypes.c_size_t),
            ("peak_pagefile", ctypes.c_size_t),
        ]

    def peak_resident_bytes() -> int:
        counters = ProcessMemoryCounters()
        counters.cb = ctypes.sizeof(counters)
        query = ctypes.WinDLL("psapi", use_last_error=True).GetProcessMemoryInfo
        query.argtypes = (wintypes.HANDLE, ctypes.POINTER(ProcessMemoryCounters), wintypes.DWORD)
        query.restype = wintypes.BOOL
        if not query(wintypes.HANDLE(-1), ctypes.byref(counters), counters.cb):
            raise ctypes.WinError(ctypes.get_last_error())
        return int(counters.peak_working_set)
else:
    import resource

    def peak_resident_bytes() -> int:
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return int(rss) if sys.platform == "darwin" else int(rss) * 1024


ARCHIVE = "35d3ecc68b087ef040c539d0c8043be6a6d91c384616747f98cbcb943cac2b47"
MANIFEST = "62bf867d023ab7fa23925013f0298606bf30dea9adcf77201c3a9d499d1f9c56"
SEEDS = (2026123100, 2026123101)
SHAPES = (-0.8, -0.6, 0.45, 0.6)


@dataclass(frozen=True)
class Record:
    n: int
    shape: float
    cell: str
    index: int
    values: tuple[float, ...]
    pattern: str
    fits: Json


def verify_members(z: ZipFile) -> None:
    manifest = z.read("manifest.json")
    keys = cast(dict[str, str], json.loads(manifest))
    if (
        sha256(manifest).hexdigest() != MANIFEST
        or set(z.namelist()) != set(keys) | {"manifest.json"}
        or len(z.namelist()) != 58
    ):
        msg = "Stage A/B member manifest mismatch"
        raise ValueError(msg)
    for member, digest in keys.items():
        if sha256(z.read(member)).hexdigest() != digest:
            raise ValueError(member)


def load_records(path: Path) -> list[Record]:
    if sha256(path.read_bytes()).hexdigest() != ARCHIVE:
        msg = "unexpected Stage A/B archive"
        raise ValueError(msg)
    records: list[Record] = []
    with ZipFile(path) as z:
        verify_members(z)
        fit_rows: list[Json] = [json.loads(line) for line in z.read("fit-audit/fits.jsonl").splitlines()]
        fits = {(row["cell"], row["index"]): row for row in fit_rows}
        for n in (20, 30, 60):
            for j, shape in enumerate(SHAPES):
                seed = 2026121100 + 10 * n + j
                cell = f"n{n}-seed{seed}"
                summary = json.loads(z.read(f"stage-a/{cell}-summary.json"))
                if (summary["n"], summary["k"], summary["seed"]) != (n, shape, seed):
                    raise ValueError(cell)
                with z.open(f"stage-a/{cell}.jsonl") as stream:
                    for index, line in enumerate(islice(stream, 100)):
                        row = json.loads(line)
                        values = tuple(float.fromhex(v) for v in row["record"])
                        fit = fits[cell, index]
                        if index != row["index"] or len(values) != n or row["pattern"] != fit["reference"]:
                            msg = f"retained record binding failed at {cell}/{index}"
                            raise ValueError(msg)
                        records.append(Record(n, shape, cell, index, values, row["pattern"], fit))
    if len(records) != 1200:
        msg = "missing retained Stage A record"
        raise ValueError(msg)
    return records


def recovered(path: Path) -> Run:
    end = read_json(path / "finished.json")
    report = path / "report/results.json"
    return Run(
        cast(int, end["status"]),
        cast(float, end["seconds"]),
        (path / "stderr.txt").read_text(encoding="utf-8"),
        read_json(report) if report.is_file() else None,
    )


def audit_selection(case: Path, record: Record, seed: int, cutoff: float, run: Run) -> None:
    actual, errors = score_installed(run, record.values, cutoff)
    if (actual.category == "domain") != (record.pattern != "00000"):
        errors.append("installed domain disposition differs from retained fitted pattern")
    if record.index < 3:
        expected, rows = independent_score(record.values, seed, cutoff)
        errors.extend(candidate_errors(rows))
        if expected != actual:
            errors.append("independent decision replay mismatch")
        replay = case / "independent.json"
        if not replay.exists():
            write_json(replay, {"score": asdict(expected), "candidates": rows})
    write_json(case / "audit.json", {"score": asdict(actual), "errors": errors})


def selection(task: tuple[Path, Record]) -> None:
    root, record = task
    base = root / f"{record.cell}-{record.index:03d}"
    base.mkdir(exist_ok=True)
    receipt = base / "record.json"
    if not receipt.exists():
        write_json(receipt, asdict(record))
    elif read_json(receipt) != json.loads(json.dumps(asdict(record))):
        raise ValueError(receipt)
    for seed in SEEDS:
        for cutoff in CUTOFFS:
            case = base / f"{seed}-{cutoff}"
            if (case / "audit.json").is_file():
                continue
            if (case / "finished.json").is_file():
                run = recovered(case)
            else:
                if case.exists():
                    case.rename(base / f"{case.name}-partial-{len(list(base.glob(f'{case.name}-partial-*')))}")
                run = run_case(case, record.values, settings_selected(seed, cutoff), mode="warm")
            audit_selection(case, record, seed, cutoff, run)


def profile(task: tuple[Path, Record, int, str]) -> None:
    root, record, count, mode = task
    path = root / f"n{record.n}-b{count}-{mode}"
    config = with_bootstrap(settings_selected(SEEDS[0]), count, seed=2026124200 + record.n)
    if mode == "profile":
        tracemalloc.start()
    run = run_case(path, record.values, config, mode=mode)
    peak = tracemalloc.get_traced_memory()[1] if mode == "profile" else None
    audit = bootstrap_audit(run, count, 1.0)
    write_json(
        path / "audit.json",
        {
            **audit,
            "traced_peak_bytes": peak,
            "peak_resident_bytes": peak_resident_bytes(),
            "stage_a_cell": record.cell,
            "index": record.index,
        },
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("selection", "profile"))
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--hardware-notes", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if root.is_relative_to(Path.cwd()):
        parser.error("use external storage")
    records = load_records(args.archive)
    info = metadata(args.wheel, args.source_sha, args.hardware_notes)
    info.update(
        archive_sha256=ARCHIVE,
        manifest_sha256=MANIFEST,
        workers=args.workers,
        runner_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        stage=args.stage,
    )
    root.mkdir(exist_ok=True)
    path = root / "metadata.json"
    if path.exists():
        prior = read_json(path)
        if any(
            info[k] != prior[k]
            for k in (
                "source_sha",
                "runner_sha256",
                "python",
                "numpy",
                "scipy",
                "wheel_sha256",
                "archive_sha256",
                "stage",
            )
        ):
            msg = "resume provenance mismatch"
            raise ValueError(msg)
    else:
        write_json(path, info)
    if args.stage == "selection":
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for _ in pool.map(selection, ((root, r) for r in records)):
                pass
    else:
        with ProcessPoolExecutor(max_workers=1, max_tasks_per_child=1) as pool:
            for record in records:
                if record.index == 0 and record.n in (20, 60) and record.shape == -0.6:
                    for count in (24, 48):
                        for mode in ("warm", "profile"):
                            pool.submit(profile, (root, record, count, mode)).result()


if __name__ == "__main__":
    main()
