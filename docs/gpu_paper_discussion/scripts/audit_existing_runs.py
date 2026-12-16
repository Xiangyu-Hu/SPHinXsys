#!/usr/bin/env python3
"""Offline audit of GPU-paper historical runs (R5 M0).

Scans docs/gpu_paper_discussion/results/*/runs/* and emits:
  historical_run_audit.csv
  invalid_runs.csv
  missing_run_assets.csv
  run_registry.csv

Does not modify run directories.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

QUANTITY_STATIC_HINTS = {
    "x_front",
    "vmax",
    "rho_dev_max",
    "mechanical_energy",
    "heat_transfer_internal",
    "heat_transfer_external",
    "heat_balance_residual",
}


def is_nonfinite(text: str) -> bool:
    s = str(text).strip().lower()
    if s in {"", "nan", "-nan", "inf", "-inf", "+inf"}:
        return s != ""
    try:
        v = float(s)
    except ValueError:
        return False
    return math.isnan(v) or math.isinf(v)


def read_csv_rows(path: Path) -> List[Dict[str, str]]:
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def read_json(path: Path) -> Optional[Dict[str, Any]]:
    if not path.is_file() or path.stat().st_size == 0:
        return None
    try:
        return json.loads(path.read_text())
    except Exception:
        return None


def parse_run_id(run_id: str) -> Dict[str, str]:
    out = {
        "case_guess": "",
        "level_guess": "",
        "backend_declared": "",
        "precision_declared": "",
        "mode_guess": "",
    }
    m = re.match(r"^(A\d+|B\d+|C\d+)", run_id)
    if m:
        out["case_guess"] = m.group(1)
    m = re.search(r"_L(\d+)_", run_id)
    if m:
        out["level_guess"] = f"L{m.group(1)}"
    if "gpu_fp32" in run_id:
        out["backend_declared"] = "gpu"
        out["precision_declared"] = "fp32"
    elif "cpu_fp64" in run_id:
        out["backend_declared"] = "cpu"
        out["precision_declared"] = "fp64"
    elif "cpu_fp32" in run_id:
        out["backend_declared"] = "cpu"
        out["precision_declared"] = "fp32"
    for mode in ("benchmark", "validate", "smoke", "relax", "showcase"):
        if f"_{mode}_" in f"_{run_id}_" or run_id.endswith(f"_{mode}") or f"_{mode}_r" in run_id:
            out["mode_guess"] = mode
            break
    return out


def count_probe_issues(probes: List[Dict[str, str]]) -> Tuple[int, Dict[str, int], List[str]]:
    nan_n = 0
    nan_by_q: Dict[str, int] = defaultdict(int)
    static_flags: List[str] = []
    if not probes:
        return 0, {}, []
    if "quantity" in probes[0] and "value" in probes[0]:
        by_q: Dict[str, List[str]] = defaultdict(list)
        for row in probes:
            q = row.get("quantity", "")
            v = row.get("value", "")
            by_q[q].append(v)
            if is_nonfinite(v):
                nan_n += 1
                nan_by_q[q] += 1
        for q, vals in by_q.items():
            if q in QUANTITY_STATIC_HINTS and len(vals) >= 5:
                uniq = set(vals)
                if len(uniq) == 1:
                    static_flags.append(f"{q}={vals[0]}")
                elif q.startswith("heat_transfer") or q == "heat_balance_residual":
                    try:
                        if all(float(x) == 0.0 for x in vals):
                            static_flags.append(f"{q}=all0")
                    except ValueError:
                        pass
    else:
        for row in probes:
            for v in row.values():
                if is_nonfinite(v):
                    nan_n += 1
    return nan_n, dict(nan_by_q), static_flags


def log_exit_code(log_path: Path) -> str:
    if not log_path.is_file():
        return ""
    # Read tail only
    try:
        data = log_path.read_bytes()
    except OSError:
        return ""
    tail = data[-8192:].decode("utf-8", errors="replace")
    m = re.findall(r"EXIT:(-?\d+)", tail)
    return m[-1] if m else ""


def classify(row: Dict[str, str]) -> str:
    reasons = row.get("invalid_reasons", "")
    if "backend_mismatch" in reasons:
        return "backend_mismatch"
    if "probe_nonfinite" in reasons:
        return "physics_failed"
    if "static_motion_diag" in reasons or "heat_flux_all_zero" in reasons:
        return "diagnostics_invalid"
    if row.get("mode_guess") == "smoke":
        return "smoke_only"
    if row.get("has_run_summary") != "1" and row.get("log_exit") == "":
        return "revision_unknown"
    if row.get("status") in {"ok", "OK", "success"} and not reasons:
        return "accepted_for_scope"
    if reasons:
        return "diagnostics_invalid"
    return "postprocess_pending"


def audit_one(run_dir: Path, results_root: Path, logs_root: Path) -> Dict[str, str]:
    run_id = run_dir.name
    case_dir = run_dir.parent.parent.name
    parsed = parse_run_id(run_id)

    summary_rows = read_csv_rows(run_dir / "run_summary.csv")
    summary = summary_rows[0] if summary_rows else {}
    breakdown_rows = read_csv_rows(run_dir / "runtime_breakdown.csv")
    breakdown = breakdown_rows[0] if breakdown_rows else {}
    manifest = read_json(run_dir / "run_manifest.json") or {}
    exit_json = read_json(run_dir / "exit_status.json") or {}
    probes = read_csv_rows(run_dir / "probes.csv")
    nan_n, nan_by_q, static_flags = count_probe_issues(probes)

    log_path = logs_root / f"gp_{run_id}.log"
    log_exit = log_exit_code(log_path)

    backend_recorded = str(
        manifest.get("backend")
        or breakdown.get("backend")
        or summary.get("backend")
        or ""
    )
    device_recorded = str(
        manifest.get("device_name")
        or breakdown.get("device_name")
        or summary.get("device_name")
        or ""
    )
    sycl_backend = str(manifest.get("sycl_backend") or breakdown.get("sycl_backend") or "")

    reasons: List[str] = []
    declared = parsed["backend_declared"]
    if declared == "cpu" and (
        backend_recorded.lower() in {"cuda", "gpu", "hip", "level_zero", "opencl"}
        or "rtx" in device_recorded.lower()
        or "geforce" in device_recorded.lower()
        or "nvidia" in device_recorded.lower()
    ):
        reasons.append("backend_mismatch")
    if declared == "gpu" and backend_recorded.lower() in {"host", "cpu", "tbb", "openmp"}:
        reasons.append("backend_mismatch")
    if nan_n > 0:
        reasons.append(f"probe_nonfinite:{nan_n}")
    # motion-like static diagnostics on GPU validate/benchmark
    motion_static = [s for s in static_flags if s.startswith(("x_front=", "vmax=", "rho_dev_max="))]
    if parsed["backend_declared"] == "gpu" and motion_static:
        # mass-only constant is OK; vmax/x_front frozen is suspicious
        if any(s.startswith("vmax=") or s.startswith("x_front=") for s in motion_static):
            reasons.append("static_motion_diag:" + "|".join(motion_static))
    heat_static = [s for s in static_flags if "heat_transfer" in s or "heat_balance" in s]
    if heat_static and all("0" in s for s in heat_static):
        reasons.append("heat_flux_all_zero")

    has_vtp = any(run_dir.rglob("*.vtp"))
    has_summary = "1" if summary else "0"
    has_log = "1" if log_path.is_file() else "0"
    status = str(summary.get("status") or exit_json.get("status") or "")

    row = {
        "run_id": run_id,
        "case_dir": case_dir,
        "case_guess": parsed["case_guess"],
        "level_guess": parsed["level_guess"],
        "mode_guess": parsed["mode_guess"],
        "backend_declared": declared,
        "precision_declared": parsed["precision_declared"],
        "backend_recorded": backend_recorded,
        "sycl_backend_recorded": sycl_backend,
        "device_recorded": device_recorded,
        "sizeof_Real": str(manifest.get("sizeof_Real") or breakdown.get("sizeof_Real") or ""),
        "status": status,
        "actual_t_end": str(summary.get("actual_t_end") or ""),
        "wall_solver_s": str(summary.get("wall_solver_s") or ""),
        "log_exit": log_exit,
        "has_run_summary": has_summary,
        "has_run_manifest": "1" if manifest else "0",
        "has_probes": "1" if probes else "0",
        "has_log": has_log,
        "has_vtp": "1" if has_vtp else "0",
        "probe_rows": str(len(probes)),
        "probe_nonfinite_n": str(nan_n),
        "probe_nonfinite_by_quantity": json.dumps(nan_by_q, ensure_ascii=False),
        "static_diag_flags": ";".join(static_flags),
        "invalid_reasons": ";".join(reasons),
        "run_dir": str(run_dir.relative_to(results_root.parent)),
        "git_commit_manifest": str(manifest.get("git_commit") or ""),
        "compiler_version": str(manifest.get("compiler_version") or ""),
    }
    row["reuse_class"] = classify(row)
    return row


def write_csv(path: Path, rows: List[Dict[str, str]], fieldnames: Iterable[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(fieldnames))
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--results-root",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "results",
    )
    ap.add_argument(
        "--logs-root",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "logs",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "review_R5_20261113",
    )
    args = ap.parse_args()

    run_dirs: List[Path] = []
    for case in sorted(args.results_root.glob("*/runs")):
        run_dirs.extend(sorted(p for p in case.iterdir() if p.is_dir()))

    rows = [audit_one(d, args.results_root, args.logs_root) for d in run_dirs]
    fields = list(rows[0].keys()) if rows else [
        "run_id",
        "reuse_class",
        "invalid_reasons",
    ]

    write_csv(args.out_dir / "historical_run_audit.csv", rows, fields)
    invalid = [r for r in rows if r["invalid_reasons"]]
    write_csv(args.out_dir / "invalid_runs.csv", invalid, fields)
    missing = [
        r
        for r in rows
        if r["has_run_summary"] != "1" or r["has_log"] != "1" or r["log_exit"] == ""
    ]
    write_csv(args.out_dir / "missing_run_assets.csv", missing, fields)
    write_csv(args.out_dir / "run_registry.csv", rows, fields)
    # accepted alias required by taskbook naming
    accepted = [r for r in rows if r["reuse_class"] == "accepted_for_scope"]
    write_csv(args.out_dir / "accepted_run_registry.csv", accepted, fields)

    # Forced regression checks
    forced = {
        "B2_L3_cpu_fp32_benchmark_r01": "probe_nonfinite",
        "C1_case8_cpu_fp32_dp0p0012_benchmark_r01": "backend_mismatch",
    }
    by_id = {r["run_id"]: r for r in rows}
    print(f"audited_runs={len(rows)} invalid={len(invalid)} missing_assets={len(missing)}")
    for rid, needle in forced.items():
        r = by_id.get(rid)
        ok = r is not None and needle in r["invalid_reasons"]
        print(f"forced[{rid}] -> {ok} reasons={r['invalid_reasons'] if r else 'MISSING'}")
    # A4/B2 static motion should be flagged
    for rid in ("A4_L3_gpu_fp32_validate_r01", "B2_L3_gpu_fp32_benchmark_r01"):
        r = by_id.get(rid)
        print(
            f"static_check[{rid}] -> reasons={r['invalid_reasons'] if r else 'MISSING'} "
            f"flags={r['static_diag_flags'] if r else ''}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
