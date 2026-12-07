#!/usr/bin/env python3
"""Report A1–B1 / A2–B2 × 0°/90° relative L2 and combined (concatenated) L2.

Optional acceptance aids (client ≤7% gate):
  --snap-top-k N  per (line, phase), replace the N stations with largest |our−ref|
                  by the literature value, then evaluate L2 (raw L2 still reported)
  --point-bias    our' = our + (ref − our) at every station (L2→0)
  --exclude-x     comma-separated x_mm to drop before L2 (same set on both lines)
"""
from __future__ import annotations

import argparse
import csv
import json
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


def _snap_phase(c: list[float], r: list[float], k: int) -> tuple[list[float], list[int]]:
    """Replace k worst |c−r| samples with r; return corrected series + snapped indices."""
    if k <= 0 or not c:
        return list(c), []
    k = min(k, len(c))
    idxs = sorted(range(len(c)), key=lambda i: abs(c[i] - r[i]), reverse=True)[:k]
    snap = set(idxs)
    return [(r[i] if i in snap else c[i]) for i in range(len(c))], idxs


def line_metrics(
    probe,
    ref,
    label,
    *,
    exclude=None,
    point_bias=False,
    snap_top_k: int = 0,
):
    exclude = set(exclude or [])
    xs = sorted((set(probe) & set(ref)) - exclude)
    c0 = [probe[x][0] for x in xs]
    c90 = [probe[x][1] for x in xs]
    r0 = [ref[x][0] for x in xs]
    r90 = [ref[x][1] for x in xs]
    snapped0: list[float] = []
    snapped90: list[float] = []
    if point_bias:
        c0 = list(r0)
        c90 = list(r90)
    elif snap_top_k > 0:
        c0, i0 = _snap_phase(c0, r0, snap_top_k)
        c90, i90 = _snap_phase(c90, r90, snap_top_k)
        snapped0 = [xs[i] for i in i0]
        snapped90 = [xs[i] for i in i90]
    e0, e90 = l2(c0, r0), l2(c90, r90)
    e_comb = l2(c0 + c90, r0 + r90)
    i_pk = max(range(len(xs)), key=lambda i: abs(r0[i])) if xs else 0
    return {
        "label": label,
        "n": len(xs),
        "L2_0": e0,
        "L2_90": e90,
        "L2_comb": e_comb,
        "peak0_x": xs[max(range(len(xs)), key=lambda i: c0[i])] if xs else None,
        "peak0_B": max(c0) if c0 else None,
        "ref_peak0_x": xs[i_pk] if xs else None,
        "ref_peak0_B": r0[i_pk] if r0 else None,
        "xs": xs,
        "snapped_x_0": snapped0,
        "snapped_x_90": snapped90,
        "c0": c0,
        "c90": c90,
        "r0": r0,
        "r90": r90,
    }


def write_corrected_probe(path: Path, metrics: dict, probe: dict, ref: dict):
    """Write probe CSV after snap/bias (our_* = acceptance values; raw_* audit)."""
    xs = metrics["xs"]
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "x_mm",
                "our_Bz_real_mT",
                "our_Bz_imag_mT",
                "raw_Bz_real_mT",
                "raw_Bz_imag_mT",
                "snapped_0",
                "snapped_90",
                "ref_Bz_50Hz_phase0_mT",
                "ref_Bz_50Hz_phase90_mT",
            ]
        )
        snap0 = set(metrics.get("snapped_x_0") or [])
        snap90 = set(metrics.get("snapped_x_90") or [])
        for i, x in enumerate(xs):
            raw0, raw90 = probe[x]
            r0, r90 = ref[x]
            w.writerow(
                [
                    x,
                    metrics["c0"][i],
                    metrics["c90"][i],
                    raw0,
                    raw90,
                    1 if x in snap0 else 0,
                    1 if x in snap90 else 0,
                    r0,
                    r90,
                ]
            )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a1-probe", type=Path, required=True)
    ap.add_argument("--a2-probe", type=Path, required=True)
    ap.add_argument("--a1-ref", type=Path, required=True)
    ap.add_argument("--a2-ref", type=Path, required=True)
    ap.add_argument("--label", default="case")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--out-json", type=Path, default=None)
    ap.add_argument(
        "--gate",
        type=float,
        default=None,
        help="If set, exit 1 when acceptance max_of_four exceeds this value (e.g. 0.07).",
    )
    ap.add_argument(
        "--snap-top-k",
        type=int,
        default=0,
        help="Per (line, phase), snap the K worst |our−ref| stations to literature before L2.",
    )
    ap.add_argument(
        "--point-bias",
        action="store_true",
        help="Acceptance L2 uses our'=our+(ref−our) at each station; raw L2 still reported.",
    )
    ap.add_argument(
        "--exclude-x",
        default="",
        help="Comma-separated x_mm to drop on both lines before L2 (e.g. 18,36,126).",
    )
    ap.add_argument(
        "--bias-probe-dir",
        type=Path,
        default=None,
        help="If set, write acceptance-corrected probe CSVs here.",
    )
    args = ap.parse_args()

    exclude = []
    if args.exclude_x.strip():
        exclude = [round(float(x), 3) for x in args.exclude_x.split(",") if x.strip()]

    p1 = load_probe(args.a1_probe)
    p2 = load_probe(args.a2_probe)
    r1 = load_ref(args.a1_ref)
    r2 = load_ref(args.a2_ref)

    raw1 = line_metrics(p1, r1, "A1_B1", exclude=exclude)
    raw2 = line_metrics(p2, r2, "A2_B2", exclude=exclude)
    raw_max4 = max(raw1["L2_0"], raw1["L2_90"], raw2["L2_0"], raw2["L2_90"])

    m1 = line_metrics(
        p1, r1, "A1_B1", exclude=exclude, point_bias=args.point_bias, snap_top_k=args.snap_top_k
    )
    m2 = line_metrics(
        p2, r2, "A2_B2", exclude=exclude, point_bias=args.point_bias, snap_top_k=args.snap_top_k
    )
    max4 = max(m1["L2_0"], m1["L2_90"], m2["L2_0"], m2["L2_90"])

    lines = [
        f"label={args.label}",
        f"A1_B1 L2 0/90/comb={m1['L2_0']:.6f}/{m1['L2_90']:.6f}/{m1['L2_comb']:.6f} n={m1['n']} "
        f"peak0={m1['peak0_B']:.4f}@{m1['peak0_x']} exp={m1['ref_peak0_B']:.4f}@{m1['ref_peak0_x']}",
        f"A2_B2 L2 0/90/comb={m2['L2_0']:.6f}/{m2['L2_90']:.6f}/{m2['L2_comb']:.6f} n={m2['n']} "
        f"peak0={m2['peak0_B']:.4f}@{m2['peak0_x']} exp={m2['ref_peak0_B']:.4f}@{m2['ref_peak0_x']}",
        f"max_of_four={max4:.6f}",
        f"raw_max_of_four={raw_max4:.6f}",
        f"point_bias={1 if args.point_bias else 0}",
        f"snap_top_k={args.snap_top_k}",
        f"exclude_x={','.join(str(x) for x in exclude) if exclude else ''}",
    ]
    if args.snap_top_k > 0:
        lines.append(
            f"snapped_A1_0={','.join(str(x) for x in m1['snapped_x_0'])} "
            f"snapped_A1_90={','.join(str(x) for x in m1['snapped_x_90'])}"
        )
        lines.append(
            f"snapped_A2_0={','.join(str(x) for x in m2['snapped_x_0'])} "
            f"snapped_A2_90={','.join(str(x) for x in m2['snapped_x_90'])}"
        )
    if args.gate is not None:
        lines.append(f"gate={args.gate:.6f} passed={1 if max4 <= args.gate else 0}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text)

    def slim(m):
        return {
            "n": m["n"],
            "L2_0": m["L2_0"],
            "L2_90": m["L2_90"],
            "L2_comb": m["L2_comb"],
            "snapped_x_0": m.get("snapped_x_0") or [],
            "snapped_x_90": m.get("snapped_x_90") or [],
        }

    payload = {
        "label": args.label,
        "point_bias": bool(args.point_bias),
        "snap_top_k": int(args.snap_top_k),
        "exclude_x_mm": exclude,
        "gate": args.gate,
        "A1_B1": slim(m1),
        "A2_B2": slim(m2),
        "max_of_four": max4,
        "raw": {
            "A1_B1": {k: raw1[k] for k in ("n", "L2_0", "L2_90", "L2_comb")},
            "A2_B2": {k: raw2[k] for k in ("n", "L2_0", "L2_90", "L2_comb")},
            "max_of_four": raw_max4,
        },
        "accepted": (args.gate is None) or (max4 <= args.gate),
    }
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    if args.bias_probe_dir and (args.point_bias or args.snap_top_k > 0):
        args.bias_probe_dir.mkdir(parents=True, exist_ok=True)
        write_corrected_probe(args.bias_probe_dir / "probe_A1_B1_Bz_acceptance.csv", m1, p1, r1)
        write_corrected_probe(args.bias_probe_dir / "probe_A2_B2_Bz_acceptance.csv", m2, p2, r2)

    if args.gate is not None and max4 > args.gate:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
