#!/usr/bin/env python3
"""Validate a single GPU-paper run directory (R5 M1 / E03).

Checks:
  - exit code / exit_status.json
  - run_manifest backend vs declared cpu/gpu in run_id
  - probe CSV finite values + optional static-quantity flags
  - required asset presence

Exit codes:
  0 = pass
  1 = physical / identity failure
  2 = usage / IO error
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

STATIC_HINTS = {
    "x_front",
    "vmax",
    "rho_dev_max",
    "mechanical_energy",
    "heat_transfer_internal",
    "heat_transfer_external",
    "heat_balance_residual",
}


def is_nonfinite(text: Any) -> bool:
    s = str(text).strip().lower()
    if s in {"nan", "-nan", "inf", "-inf", "+inf"}:
        return True
    if s == "":
        return False
    try:
        v = float(s)
    except ValueError:
        return False
    return math.isnan(v) or math.isinf(v)


def read_json(path: Path) -> Optional[Dict[str, Any]]:
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text())
    except Exception:
        return None


def parse_declared_backend(run_id: str) -> str:
    if "gpu_fp32" in run_id or "gpu_fp64" in run_id:
        return "gpu"
    if "cpu_fp32" in run_id or "cpu_fp64" in run_id:
        return "cpu"
    return ""


def manifest_backend_bucket(manifest: Dict[str, Any]) -> str:
    raw = str(
        manifest.get("backend")
        or manifest.get("sycl_backend")
        or manifest.get("device_backend")
        or ""
    ).lower()
    name = str(manifest.get("device_name") or "").lower()
    if any(k in raw for k in ("cuda", "gpu", "sycl_gpu", "nvptx")):
        return "gpu"
    if "cpu" in raw or "host" in raw or "tbb" in raw:
        return "cpu"
    if "rtx" in name or "geforce" in name or "nvidia" in name:
        return "gpu"
    return raw or "unknown"


def load_probe_rows(run_dir: Path) -> List[Dict[str, str]]:
    for name in ("probes.csv", "probe_history.csv", "diagnostics.csv"):
        p = run_dir / name
        if not p.is_file() or p.stat().st_size == 0:
            continue
        with p.open(newline="") as f:
            rows = list(csv.DictReader(f))
        if rows:
            return rows
    return []


def scan_nonfinite(rows: List[Dict[str, str]]) -> Tuple[int, Dict[str, int]]:
    nan_n = 0
    by_q: Dict[str, int] = defaultdict(int)
    if not rows:
        return 0, {}
    value_keys = [k for k in rows[0].keys() if k.lower() in {"value", "val", "quantity_value"}]
    if not value_keys and "value" in rows[0]:
        value_keys = ["value"]
    qkey = "quantity" if "quantity" in rows[0] else None
    for row in rows:
        for vk in value_keys or ["value"]:
            if vk not in row:
                continue
            if is_nonfinite(row[vk]):
                nan_n += 1
                q = row.get(qkey or "", vk)
                by_q[q] += 1
    return nan_n, dict(by_q)


def static_quantities(rows: List[Dict[str, str]], min_points: int = 3) -> List[str]:
    if not rows or "quantity" not in rows[0] or "value" not in rows[0]:
        return []
    by_q: Dict[str, List[float]] = defaultdict(list)
    for row in rows:
        q = row.get("quantity", "")
        if q not in STATIC_HINTS:
            continue
        try:
            by_q[q].append(float(row["value"]))
        except Exception:
            continue
    out = []
    for q, vals in by_q.items():
        if len(vals) < min_points:
            continue
        if max(vals) - min(vals) == 0.0:
            out.append(q)
    return sorted(out)


def find_exit_code(run_dir: Path, log_hint: Optional[Path]) -> Tuple[Optional[int], str]:
    st = read_json(run_dir / "exit_status.json")
    if st and "exit_code" in st:
        try:
            return int(st["exit_code"]), "exit_status.json"
        except Exception:
            pass
    for cand in [log_hint] if log_hint else []:
        if cand and cand.is_file():
            text = cand.read_text(errors="ignore")
            m = re.findall(r"EXIT:(-?\d+)", text)
            if m:
                return int(m[-1]), str(cand)
    # sibling logs often named gp_<run_id>.log
    logs_dir = run_dir.parents[2] / "logs" if len(run_dir.parents) >= 3 else None
    if logs_dir and logs_dir.is_dir():
        matches = sorted(logs_dir.glob(f"*{run_dir.name}*.log"))
        for cand in matches:
            text = cand.read_text(errors="ignore")
            m = re.findall(r"EXIT:(-?\d+)", text)
            if m:
                return int(m[-1]), str(cand)
    return None, ""


def validate_one(run_dir: Path, log: Optional[Path] = None) -> Dict[str, Any]:
    run_id = run_dir.name
    report: Dict[str, Any] = {
        "run_id": run_id,
        "run_dir": str(run_dir),
        "ok": True,
        "failures": [],
        "warnings": [],
    }
    if not run_dir.is_dir():
        report["ok"] = False
        report["failures"].append("run_dir_missing")
        return report

    declared = parse_declared_backend(run_id)
    manifest = read_json(run_dir / "run_manifest.json") or {}
    actual = manifest_backend_bucket(manifest) if manifest else "missing"
    report["declared_backend"] = declared
    report["actual_backend"] = actual
    report["device_name"] = manifest.get("device_name")
    report["sizeof_Real"] = manifest.get("sizeof_Real")

    if not manifest:
        report["failures"].append("missing_run_manifest")
    elif declared and actual not in ("unknown",) and declared != actual:
        report["failures"].append(f"identity_mismatch:declared_{declared}_actual_{actual}")

    exit_code, exit_src = find_exit_code(run_dir, log)
    report["exit_code"] = exit_code
    report["exit_source"] = exit_src
    if exit_code is None:
        report["warnings"].append("exit_code_unknown")
    elif exit_code != 0:
        report["failures"].append(f"nonzero_exit:{exit_code}")

    rows = load_probe_rows(run_dir)
    nan_n, by_q = scan_nonfinite(rows)
    report["probe_rows"] = len(rows)
    report["probe_nonfinite"] = nan_n
    report["probe_nonfinite_by_quantity"] = by_q
    if nan_n > 0:
        report["failures"].append(f"probe_nonfinite:{nan_n}")

    static = static_quantities(rows)
    report["static_quantities"] = static
    # Static motion diagnostics are warnings for historical GPU E01; fail only if
    # explicitly required via --fail-static.
    if static:
        report["warnings"].append("static_quantities:" + "|".join(static))

    for req in ("run_manifest.json",):
        if not (run_dir / req).is_file():
            if f"missing_{req}" not in report["failures"]:
                report["failures"].append(f"missing_{req}")

    report["ok"] = len(report["failures"]) == 0
    return report


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run_dir", type=Path, help="path to results/<case>/runs/<run_id>")
    ap.add_argument("--log", type=Path, default=None)
    ap.add_argument("--json-out", type=Path, default=None)
    ap.add_argument("--fail-static", action="store_true",
                    help="treat fully-static motion diagnostics as failure")
    args = ap.parse_args()

    report = validate_one(args.run_dir.resolve(), args.log)
    if args.fail_static and report.get("static_quantities"):
        report["failures"].append(
            "static_quantities:" + "|".join(report["static_quantities"])
        )
        report["ok"] = False

    text = json.dumps(report, indent=2, ensure_ascii=False)
    print(text)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n")

    if not args.run_dir.is_dir():
        return 2
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
