#!/usr/bin/env python3
"""P1 ref-integral-1: B = μ0/(4π) Σ J V × r_hat / r^2 from exported coil_source_particles.csv."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

MU0 = 4.0e-7 * math.pi


def load_sources(path: Path):
    rows = list(csv.DictReader(path.open()))
    src = []
    for r in rows:
        src.append(
            {
                "x": float(r["x_m"]),
                "y": float(r["y_m"]),
                "z": float(r["z_m"]),
                "V": float(r["V_m3"]),
                "Jx": float(r["Jx_re"]),
                "Jy": float(r["Jy_re"]),
                "Jz": float(r["Jz_re"]),
            }
        )
    return src


def load_probes(path: Path):
    rows = list(csv.DictReader(path.open()))
    out = []
    for r in rows:
        out.append(
            {
                "x_mm": float(r["x_mm"]),
                "x": float(r["x_mm"]) * 1e-3,
                "y": float(r["y_mm"]) * 1e-3,
                "z": float(r["z_mm"]) * 1e-3,
                "vac_mT": 1e3 * float(r["Bz_real_T"]) if "Bz_real_T" in r else float(r.get("our_Bz_real_mT", 0.0)),
            }
        )
    return out


def bz_at(src, px, py, pz, soft=1e-4):
    bz = 0.0
    for s in src:
        rx, ry, rz = px - s["x"], py - s["y"], pz - s["z"]
        r2 = rx * rx + ry * ry + rz * rz
        r = math.sqrt(r2)
        if r < soft:
            continue
        # (J × r)_z = Jx*ry - Jy*rx
        cz = s["Jx"] * ry - s["Jy"] * rx
        bz += (MU0 / (4.0 * math.pi)) * s["V"] * cz / (r2 * r)
    return bz


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coil-csv", type=Path, required=True)
    ap.add_argument("--probe-csv", type=Path, required=True)
    ap.add_argument("--out-csv", type=Path, required=True)
    ap.add_argument("--soft-m", type=float, default=1e-4, help="skip sources closer than this")
    args = ap.parse_args()

    src = load_sources(args.coil_csv)
    probes = load_probes(args.probe_csv)
    rows, bs, vac = [], [], []
    for p in probes:
        b = bz_at(src, p["x"], p["y"], p["z"], args.soft_m)
        bs_mT = 1e3 * b
        rows.append(
            {
                "x_mm": p["x_mm"],
                "Bz_BS_particle_mT": bs_mT,
                "Bz_vacuum_aphi_mT": p["vac_mT"],
                "diff_mT": p["vac_mT"] - bs_mT,
            }
        )
        bs.append(bs_mT)
        vac.append(p["vac_mT"])

    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    num = sum((a - b) ** 2 for a, b in zip(vac, bs))
    den = sum(b * b for b in bs)
    rel = math.sqrt(num / den) if den else float("nan")
    i_eff = sum(math.hypot(s["Jx"], s["Jy"], s["Jz"]) * s["V"] for s in src)
    print(f"sources={len(src)} probes={len(probes)} approx_sum_|J|V={i_eff:.4g} A·m")
    print(f"wrote {args.out_csv}")
    print(
        f"vac vs particle-BS: L2_rel={100 * rel:.2f}%  "
        f"peak_BS={max(bs, key=abs):.3f}  peak_vac={max(vac, key=abs):.3f}"
    )


if __name__ == "__main__":
    main()
