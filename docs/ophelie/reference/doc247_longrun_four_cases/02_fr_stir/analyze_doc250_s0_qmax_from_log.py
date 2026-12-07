#!/usr/bin/env python3
"""Parse Doc250 [ophelie][doc250][Qmax] lines (raw EM, fig10-correct OFF) vs 6.64e6 ±10%."""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

Q_REF = 6.64e6
P_REF = 60000.0
RE = re.compile(
    r"\[ophelie\]\[doc250\]\[Qmax\]\s+"
    r"stage=(?P<stage>\S+)\s+"
    r"fig10_correct=(?P<fig10>\d+)\s+"
    r"P_W=(?P<P_W>[0-9.eE+-]+)\s+"
    r"Qmax_Wm3=(?P<Qmax>[0-9.eE+-]+)\s+"
    r"C_Q=(?P<C_Q>[0-9.eE+-]+)\s+"
    r"r_m=(?P<r_m>[0-9.eE+-]+)\s+"
    r"z_m=(?P<z_m>[0-9.eE+-]+)\s+"
    r"r_over_R=(?P<rR>[0-9.eE+-]+)\s+"
    r"z_over_H=(?P<zH>[0-9.eE+-]+)\s+"
    r"err_vs_6\.64e6=(?P<err>[0-9.eE+-]+)"
)
RE_T_BEFORE = re.compile(
    r"\[ophelie\]\[doc250\]\[init-T-before-EM\]\s+path=(?P<path>\S+).*?"
    r"T_particle=\[(?P<Tmin>[0-9.eE+-]+),(?P<Tmax>[0-9.eE+-]+)\].*?"
    r"sigma_mode=(?P<sigma_mode>\S+)"
)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--log", required=True)
    ap.add_argument("--out-json", default="")
    ap.add_argument("--tol", type=float, default=0.10)
    args = ap.parse_args()

    text = Path(args.log).read_text(errors="replace")
    t_m = RE_T_BEFORE.search(text)
    hits = [m.groupdict() for m in RE.finditer(text)]
    rows = []
    for i, h in enumerate(hits):
        q = float(h["Qmax"])
        p = float(h["P_W"])
        err = abs(q - Q_REF) / Q_REF
        rows.append(
            {
                "i": i,
                "stage": h["stage"],
                "fig10_correct": int(h["fig10"]),
                "P_W": p,
                "Qmax_Wm3": q,
                "C_Q": float(h["C_Q"]),
                "r_m": float(h["r_m"]),
                "z_m": float(h["z_m"]),
                "r_over_R": float(h["rR"]),
                "z_over_H": float(h["zH"]),
                "err_Qmax": err,
                "PASS_10PCT": err <= args.tol,
                "in_band": (Q_REF * (1 - args.tol)) <= q <= (Q_REF * (1 + args.tol)),
                "P_rel_err": abs(p - P_REF) / P_REF if P_REF else float("nan"),
            }
        )

    summary = {
        "comparison_scope": "S0_frozen_T_raw_EM_60kW_fig10_off",
        "Q_ref_Wm3": Q_REF,
        "P_ref_W": P_REF,
        "C_Q_ref": Q_REF / P_REF,
        "tol": args.tol,
        "init_T_before_EM": (
            {
                "path": t_m.group("path"),
                "Tmin": float(t_m.group("Tmin")),
                "Tmax": float(t_m.group("Tmax")),
                "sigma_mode": t_m.group("sigma_mode"),
            }
            if t_m
            else None
        ),
        "n_samples": len(rows),
        "first": rows[0] if rows else None,
        "last": rows[-1] if rows else None,
        "all_pass_10pct": bool(rows) and all(r["PASS_10PCT"] for r in rows),
        "any_pass_10pct": any(r["PASS_10PCT"] for r in rows) if rows else False,
        "note": "Qmax is on EM glass particles after 60 kW calibrate; fig10-correct must be 0 for S0.",
        "samples": rows,
    }

    band_lo, band_hi = Q_REF * (1 - args.tol), Q_REF * (1 + args.tol)
    print(f"n_Qmax_lines={len(rows)}  Q_ref={Q_REF:.3e}  band=[{band_lo:.3e},{band_hi:.3e}]")
    if t_m:
        print(
            f"init-T-before-EM: T=[{t_m.group('Tmin')},{t_m.group('Tmax')}] "
            f"sigma_mode={t_m.group('sigma_mode')}"
        )
    else:
        print("WARNING: no [doc250][init-T-before-EM] line — rebuild may be stale or no --init-T-rz-csv")
    if not rows:
        print("NO [doc250][Qmax] lines — rebuild french_stirring_em with Doc250 Qmax export")
        if args.out_json:
            Path(args.out_json).write_text(json.dumps(summary, indent=2) + "\n")
        return 2
    for r in rows:
        print(
            f"  [{r['i']}] stage={r['stage']} fig10={r['fig10_correct']} "
            f"P={r['P_W']:.1f} Qmax={r['Qmax_Wm3']:.4e} err={100 * r['err_Qmax']:.2f}% "
            f"C_Q={r['C_Q']:.3f} r/R={r['r_over_R']:.3f} z/H={r['z_over_H']:.3f} "
            f"PASS={r['PASS_10PCT']}"
        )
    print(f"ALL_PASS_10PCT={summary['all_pass_10pct']}  ANY_PASS={summary['any_pass_10pct']}")
    primary = [r for r in rows if r["stage"] == "em_particles"]
    if primary:
        summary["primary_em_particles"] = primary[0]
        summary["all_pass_10pct_em_particles"] = all(r["PASS_10PCT"] for r in primary)
        print(
            f"PRIMARY em_particles: Qmax={primary[0]['Qmax_Wm3']:.4e} "
            f"err={100 * primary[0]['err_Qmax']:.2f}% PASS={primary[0]['PASS_10PCT']}"
        )
    if args.out_json:
        Path(args.out_json).write_text(json.dumps(summary, indent=2) + "\n")
        print(f"[wrote] {args.out_json}")
    if any(r["fig10_correct"] != 0 for r in rows):
        print("FAIL: fig10_correct!=0 on a Doc250 Qmax line — S0 must run without --fig10-q-correct")
        return 1
    # Gate on 3D EM particle peak when present; axi line is diagnostic only.
    gate_rows = primary if primary else rows
    return 0 if gate_rows and all(r["PASS_10PCT"] for r in gate_rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
