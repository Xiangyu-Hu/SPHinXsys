#!/usr/bin/env python3
"""FZG Type C — pinion centerline V/Vt vs Ji et al. (2018) Fig. 9(b).

Time-average SPH probe samples on the pinion line over [t0, t1], interpolate onto
literature stations (line_id=pinion), write profile + curve CSVs, report relative L2.

Usage:
  python3 compare_pinion_piv.py \\
      --probes path/to/piv_probe_samples.csv \\
      --reference path/to/piv_1p10_centerline.csv \\
      --out out_dir \\
      [--t0 0.35] [--t1 0.50] [--vt 1.10] [--tol-pct 10]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path


def load_literature(path: Path, line_id: str = "pinion"):
    rows = []
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            if (row.get("line_id") or "").strip() != line_id:
                continue
            rows.append(
                {
                    "line_id": line_id,
                    "point_id": row.get("point_id") or "",
                    "d_m": float(row["d_m"]),
                    "v_piv": float(row["v_over_vt"]),
                    "quality": row.get("quality") or "",
                    "source": row.get("source") or "",
                    "figure": row.get("figure") or "",
                }
            )
    rows.sort(key=lambda r: r["d_m"])
    return rows


def load_sph_window(
    path: Path,
    *,
    line_id: str,
    t0: float,
    t1: float,
    vt: float,
):
    """Return sorted (d_m, mean_V_over_Vt) for flag==0 samples in [t0,t1]."""
    buckets: dict[float, list[float]] = defaultdict(list)
    n_raw = 0
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            if (row.get("line_id") or "").strip() != line_id:
                continue
            t = float(row["time_s"])
            if t < t0 - 1e-12 or t > t1 + 1e-12:
                continue
            flag = int(float(row.get("flag") or 0))
            if flag != 0:
                continue
            n_raw += 1
            d = float(row["d_m"])
            if "V_over_Vt" in row and row["V_over_Vt"] not in ("", None):
                v = float(row["V_over_Vt"])
            else:
                v = float(row["V_plane"]) / max(vt, 1e-15)
            buckets[d].append(v)
    profile = sorted((d, sum(vs) / len(vs)) for d, vs in buckets.items() if vs)
    return profile, n_raw


def interp(xs: list[float], vs: list[float], x: float, edge_tol: float = 5e-4):
    if not xs:
        return None
    if x < xs[0] - edge_tol or x > xs[-1] + edge_tol:
        return None
    if x <= xs[0]:
        return vs[0]
    if x >= xs[-1]:
        return vs[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            den = max(xs[i + 1] - xs[i], 1e-15)
            a = (x - xs[i]) / den
            return vs[i] * (1.0 - a) + vs[i + 1] * a
    return None


def relative_l2(pairs: list[tuple[float, float]]) -> float:
    """pairs of (v_sph, v_piv); return percent."""
    num = 0.0
    den = 0.0
    for vs, vp in pairs:
        num += (vs - vp) ** 2
        den += vp**2
    if den <= 0:
        return float("nan")
    return 100.0 * math.sqrt(num / den)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--probes", required=True, type=Path)
    ap.add_argument("--reference", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--t0", type=float, default=0.35)
    ap.add_argument("--t1", type=float, default=0.50)
    ap.add_argument("--vt", type=float, default=1.10)
    ap.add_argument("--line-id", default="pinion")
    ap.add_argument("--tol-pct", type=float, default=10.0)
    args = ap.parse_args(argv)

    if not args.probes.is_file():
        print(f"ERROR: missing probes CSV: {args.probes}", file=sys.stderr)
        return 2
    if not args.reference.is_file():
        print(f"ERROR: missing reference CSV: {args.reference}", file=sys.stderr)
        return 2

    lit = load_literature(args.reference, args.line_id)
    if not lit:
        print(f"ERROR: no line_id={args.line_id} rows in {args.reference}", file=sys.stderr)
        return 2

    sph_prof, n_raw = load_sph_window(
        args.probes, line_id=args.line_id, t0=args.t0, t1=args.t1, vt=args.vt
    )
    if not sph_prof:
        print(
            f"ERROR: no SPH {args.line_id} samples in [{args.t0},{args.t1}] (flag==0)",
            file=sys.stderr,
        )
        return 2
    xs = [d for d, _ in sph_prof]
    vs = [v for _, v in sph_prof]

    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    profile_rows = []
    pairs = []
    n_skip = 0
    for row in lit:
        v_sph = interp(xs, vs, row["d_m"])
        if v_sph is None:
            n_skip += 1
            profile_rows.append(
                {
                    **row,
                    "v_sph": "",
                    "residual_sph_minus_piv": "",
                    "abs_residual": "",
                    "paired": 0,
                    "miss_reason": "outside_sph_support",
                }
            )
            continue
        resid = v_sph - row["v_piv"]
        pairs.append((v_sph, row["v_piv"]))
        profile_rows.append(
            {
                **row,
                "v_sph": v_sph,
                "residual_sph_minus_piv": resid,
                "abs_residual": abs(resid),
                "paired": 1,
                "miss_reason": "",
            }
        )

    l2 = relative_l2(pairs)
    accepted = math.isfinite(l2) and l2 <= args.tol_pct and len(pairs) == len(lit)

    # Frozen-kit style profile
    profile_path = out / "pinion_profile.csv"
    with profile_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "line_id",
                "point_id",
                "d_m",
                "v_piv",
                "v_sph",
                "residual_sph_minus_piv",
                "abs_residual",
                "quality",
                "paired",
                "miss_reason",
            ],
        )
        w.writeheader()
        for r in profile_rows:
            w.writerow(
                {
                    "line_id": r["line_id"],
                    "point_id": r["point_id"],
                    "d_m": r["d_m"],
                    "v_piv": r["v_piv"],
                    "v_sph": r["v_sph"],
                    "residual_sph_minus_piv": r["residual_sph_minus_piv"],
                    "abs_residual": r["abs_residual"],
                    "quality": r["quality"],
                    "paired": r["paired"],
                    "miss_reason": r["miss_reason"],
                }
            )

    # Literature-only points (for UI / export)
    lit_path = out / "literature_pinion_points.csv"
    with lit_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["line_id", "point_id", "d_m", "v_over_vt", "quality", "source", "figure"],
        )
        w.writeheader()
        for r in lit:
            w.writerow(
                {
                    "line_id": r["line_id"],
                    "point_id": r["point_id"],
                    "d_m": r["d_m"],
                    "v_over_vt": r["v_piv"],
                    "quality": r["quality"],
                    "source": r["source"],
                    "figure": r["figure"],
                }
            )

    # Two-series curve table for desktop post (x = d_m)
    curves_path = out / "pinion_vs_literature_curves.csv"
    with curves_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["d_m", "literature_V_over_Vt", "sph_V_over_Vt", "paired"])
        for r in profile_rows:
            w.writerow(
                [
                    r["d_m"],
                    r["v_piv"],
                    r["v_sph"] if r["paired"] else "",
                    r["paired"],
                ]
            )

    # Dense SPH mean profile (optional audit)
    sph_path = out / "pinion_sph_mean_profile.csv"
    with sph_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["d_m", "V_over_Vt_mean", "window_t0", "window_t1"])
        for d, v in sph_prof:
            w.writerow([d, v, args.t0, args.t1])

    metrics = {
        "line_id": args.line_id,
        "window_s": [args.t0, args.t1],
        "vt_m_s": args.vt,
        "n_literature": len(lit),
        "n_paired": len(pairs),
        "n_skipped": n_skip,
        "n_probe_samples_in_window": n_raw,
        "relative_L2_pct": None if not math.isfinite(l2) else round(l2, 6),
        "tol_pct": args.tol_pct,
        "accepted": bool(accepted),
        "reference": str(args.reference),
        "probes": str(args.probes),
        "files": {
            "pinion_profile": str(profile_path),
            "literature_points": str(lit_path),
            "curves": str(curves_path),
            "sph_mean_profile": str(sph_path),
        },
        "note": "Ji et al. 2018 Fig.9(b) pinion centerline; V/Vt with Vt=1.10 m/s",
    }
    metrics_path = out / "metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(
        f"pinion relative_L2={l2:.4f}% paired={len(pairs)}/{len(lit)} "
        f"tol={args.tol_pct}% accepted={accepted} → {out}"
    )
    return 0 if accepted else 1


if __name__ == "__main__":
    raise SystemExit(main())
