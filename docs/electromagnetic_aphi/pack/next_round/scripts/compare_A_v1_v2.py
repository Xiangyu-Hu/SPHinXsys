#!/usr/bin/env python3
"""A-V1 / A-V2: vacuum SPH B vs particle Biot–Savart Bz (real), both TEAM7 lines."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

MU0 = 4.0e-7 * math.pi


def load_coil(path: Path):
    src = []
    with path.open() as f:
        for r in csv.DictReader(f):
            src.append(
                (
                    float(r["x_m"]),
                    float(r["y_m"]),
                    float(r["z_m"]),
                    float(r["V_m3"]),
                    float(r["Jx_re"]),
                    float(r["Jy_re"]),
                    float(r["Jz_re"]),
                )
            )
    return src


def load_probe(path: Path):
    rows = []
    with path.open() as f:
        for r in csv.DictReader(f):
            x_mm = float(r["x_mm"])
            y = float(r["y_mm"]) * 1e-3
            z = float(r["z_mm"]) * 1e-3
            if "our_Bz_real_mT" in r:
                sph = float(r["our_Bz_real_mT"])
            elif "Bz_real_T" in r:
                sph = 1e3 * float(r["Bz_real_T"])
            else:
                sph = float(r.get("vac_mT", 0.0))
            rows.append((x_mm, x_mm * 1e-3, y, z, sph))
    return rows


def bz_bs(src, px, py, pz, soft=1e-4):
    acc = 0.0
    pref = MU0 / (4.0 * math.pi)
    for x, y, z, v, jx, jy, jz in src:
        rx, ry, rz = px - x, py - y, pz - z
        r2 = rx * rx + ry * ry + rz * rz
        r = math.sqrt(r2)
        if r < soft:
            continue
        acc += pref * v * (jx * ry - jy * rx) / (r2 * r)
    return acc


def l2(a, b):
    num = sum((x - y) ** 2 for x, y in zip(a, b))
    den = sum(y * y for y in b)
    return math.sqrt(num / den) if den else float("nan")


def line_block(src, probes, soft):
    sph, bs = [], []
    rows = []
    for x_mm, x, y, z, sph_mT in probes:
        bs_mT = 1e3 * bz_bs(src, x, y, z, soft)
        sph.append(sph_mT)
        bs.append(bs_mT)
        rows.append((x_mm, sph_mT, bs_mT, sph_mT - bs_mT))
    return {
        "L2": l2(sph, bs),
        "peak_sph": max(sph, key=abs) if sph else float("nan"),
        "peak_bs": max(bs, key=abs) if bs else float("nan"),
        "n": len(probes),
        "rows": rows,
    }


def write_rows(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x_mm", "Bz_sph_mT", "Bz_BS_mT", "diff_mT"])
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--coil-csv", type=Path, required=True)
    ap.add_argument("--a1-sph", type=Path, required=True)
    ap.add_argument("--a2-sph", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--label", default="A-V1")
    ap.add_argument("--soft-m", type=float, default=1e-4)
    args = ap.parse_args()

    src = load_coil(args.coil_csv)
    a1 = line_block(src, load_probe(args.a1_sph), args.soft_m)
    a2 = line_block(src, load_probe(args.a2_sph), args.soft_m)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_rows(args.out_dir / f"{args.label}_A1_vs_BS.csv", a1["rows"])
    write_rows(args.out_dir / f"{args.label}_A2_vs_BS.csv", a2["rows"])
    four = max(a1["L2"], a2["L2"])
    text = (
        f"label={args.label} coil_n={len(src)}\n"
        f"A1 vs particle-BS L2={a1['L2']:.6f} n={a1['n']} peak_sph={a1['peak_sph']:.4f} peak_bs={a1['peak_bs']:.4f}\n"
        f"A2 vs particle-BS L2={a2['L2']:.6f} n={a2['n']} peak_sph={a2['peak_sph']:.4f} peak_bs={a2['peak_bs']:.4f}\n"
        f"max_of_two_lines={four:.6f}\n"
    )
    (args.out_dir / f"{args.label}_summary.txt").write_text(text)
    print(text, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
