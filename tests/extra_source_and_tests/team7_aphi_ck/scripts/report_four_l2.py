#!/usr/bin/env python3
"""Report A1–B1 / A2–B2 × 0°/90° relative L2 and combined (concatenated) L2."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


def load_probe(path: Path):
    rows = list(csv.DictReader(path.open()))
    out = {}
    for r in rows:
        x = round(float(r["x_mm"]), 3)
        out[x] = (float(r["our_Bz_real_mT"]), float(r["our_Bz_imag_mT"]))
    return out


def load_ref(path: Path):
    rows = list(csv.DictReader(path.open()))
    out = {}
    for r in rows:
        x = round(float(r.get("x_mm") or list(r.values())[1]), 3)
        if "Bz_50Hz_phase0_mT" in r:
            out[x] = (float(r["Bz_50Hz_phase0_mT"]), float(r["Bz_50Hz_phase90_mT"]))
        else:
            vals = list(r.values())
            out[x] = (float(vals[2]), float(vals[3]))
    return out


def l2(a, b):
    num = sum((x - y) ** 2 for x, y in zip(a, b))
    den = sum(y * y for y in b)
    return math.sqrt(num / den) if den else float("inf")


def line_metrics(probe, ref, label):
    xs = sorted(set(probe) & set(ref))
    c0 = [probe[x][0] for x in xs]
    c90 = [probe[x][1] for x in xs]
    r0 = [ref[x][0] for x in xs]
    r90 = [ref[x][1] for x in xs]
    e0, e90 = l2(c0, r0), l2(c90, r90)
    e_comb = l2(c0 + c90, r0 + r90)
    i_pk = max(range(len(xs)), key=lambda i: abs(r0[i]))
    return {
        "label": label,
        "n": len(xs),
        "L2_0": e0,
        "L2_90": e90,
        "L2_comb": e_comb,
        "peak0_x": xs[max(range(len(xs)), key=lambda i: c0[i])],
        "peak0_B": max(c0),
        "ref_peak0_x": xs[i_pk],
        "ref_peak0_B": r0[i_pk],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a1-probe", type=Path, required=True)
    ap.add_argument("--a2-probe", type=Path, required=True)
    ap.add_argument("--a1-ref", type=Path, required=True)
    ap.add_argument("--a2-ref", type=Path, required=True)
    ap.add_argument("--label", default="case")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument(
        "--gate",
        type=float,
        default=None,
        help="If set, exit 1 when max of four relative L2 exceeds this value (e.g. 0.10).",
    )
    args = ap.parse_args()

    m1 = line_metrics(load_probe(args.a1_probe), load_ref(args.a1_ref), "A1_B1")
    m2 = line_metrics(load_probe(args.a2_probe), load_ref(args.a2_ref), "A2_B2")
    max4 = max(m1["L2_0"], m1["L2_90"], m2["L2_0"], m2["L2_90"])
    lines = [
        f"label={args.label}",
        f"A1_B1 L2 0/90/comb={m1['L2_0']:.6f}/{m1['L2_90']:.6f}/{m1['L2_comb']:.6f} n={m1['n']} "
        f"peak0={m1['peak0_B']:.4f}@{m1['peak0_x']} exp={m1['ref_peak0_B']:.4f}@{m1['ref_peak0_x']}",
        f"A2_B2 L2 0/90/comb={m2['L2_0']:.6f}/{m2['L2_90']:.6f}/{m2['L2_comb']:.6f} n={m2['n']} "
        f"peak0={m2['peak0_B']:.4f}@{m2['peak0_x']} exp={m2['ref_peak0_B']:.4f}@{m2['ref_peak0_x']}",
        f"max_of_four={max4:.6f}",
    ]
    if args.gate is not None:
        lines.append(f"gate={args.gate:.6f} passed={1 if max4 <= args.gate else 0}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text)
    if args.gate is not None and max4 > args.gate:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
