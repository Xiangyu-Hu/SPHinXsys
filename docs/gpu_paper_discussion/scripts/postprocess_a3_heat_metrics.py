#!/usr/bin/env python3
"""Summarize A3 heat flux + temperature-change probes (pseudo-time).

Usage: python3 postprocess_a3_heat_metrics.py <run_dir>
Writes heat_metrics.json. Does not invent COMSOL L2D/Uf.
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path


def series(rows, quantity):
    out = []
    for r in rows:
        if r.get("quantity") == quantity:
            out.append((float(r["physical_time_s"]), float(r["value"])))
    out.sort()
    return out


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    run_dir = Path(sys.argv[1])
    rows = list(csv.DictReader((run_dir / "probes.csv").open()))
    qi = series(rows, "heat_transfer_internal")
    qe = series(rows, "heat_transfer_external")
    qb = series(rows, "heat_balance_residual")
    dL2 = series(rows, "temp_change_L2")
    dLinf = series(rows, "temp_change_Linf")
    phi = [float(r["value"]) for r in rows if r.get("quantity") == "Phi"]

    def last(s):
        return s[-1][1] if s else None

    out = {
        "run_dir": str(run_dir),
        "coordinate": "pseudo_time",
        "heat_internal_last": last(qi),
        "heat_external_last": last(qe),
        "heat_balance_residual_last": last(qb),
        "heat_flux_nonzero": bool(qi and qe and (abs(qi[-1][1]) > 0 or abs(qe[-1][1]) > 0)),
        "temp_change_L2_last": last(dL2),
        "temp_change_Linf_last": last(dLinf),
        "Phi_min": min(phi) if phi else None,
        "Phi_max": max(phi) if phi else None,
        "n_probe_rows": len(rows),
        "note": "COMSOL L2D/Uf not computed here; heat fluxes are Average-proxy measured",
    }
    # finite check
    for k in ("heat_internal_last", "heat_external_last", "heat_balance_residual_last"):
        v = out[k]
        out[k + "_finite"] = v is not None and math.isfinite(v)
    path = run_dir / "heat_metrics.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
