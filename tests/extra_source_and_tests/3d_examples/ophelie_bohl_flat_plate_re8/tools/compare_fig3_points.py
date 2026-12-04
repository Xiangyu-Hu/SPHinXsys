#!/usr/bin/env python3
"""R4 acceptance: match Fig.3 by phase_phi + point_id (no cross-gap fill / no abs).

Usage:
  python3 compare_fig3_points.py reference/fig3_re8_reference.csv \\
      sph_fig3_phase_0_k3.csv,sph_fig3_phase_1_k3.csv,... out_dir \\
      [--k-prev sph_..._k2.csv,...]   # optional period-change vs previous half-turn
"""
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path


RW = 0.0693
NEAR_CUT = 0.45
PASS_L2 = 10.0


def load_exp(path: Path):
    rows = []
    with path.open() as f:
        for r in csv.DictReader(f):
            if not r.get("point_id"):
                continue
            rows.append(
                {
                    "point_id": r["point_id"].strip(),
                    "phase_phi": float(r["phase_phi"]),
                    "x_over_rw": float(r["x_over_rw"]),
                    "v_exp": float(r["v_theta_over_vw"]),
                    "x_m": float(r.get("x_m") or float(r["x_over_rw"]) * RW),
                }
            )
    return rows


def load_sph_stations(path: Path):
    xs, vs, flags = [], [], []
    meta = {"phase_phi": None, "theta_rad": None}
    with path.open() as f:
        for r in csv.DictReader(f):
            if meta["phase_phi"] is None:
                meta["phase_phi"] = float(r["phase_phi"])
                meta["theta_rad"] = float(r.get("theta_rad") or "nan")
            xs.append(float(r["x_over_rw"]))
            vs.append(float(r["v_theta_over_vw"]))
            flags.append(int(float(r.get("flag", 0))))
    return xs, vs, flags, meta


def sph_at_x(xs, vs, flags, x, max_gap=0.06):
    """Linear interp only inside a contiguous flag==0 segment. No extrapolation."""
    valid_idx = [i for i, f in enumerate(flags) if f == 0]
    if not valid_idx:
        return None, "no_valid_sph"
    # exact / nearest if very close
    best = min(valid_idx, key=lambda i: abs(xs[i] - x))
    if abs(xs[best] - x) <= 1e-4:
        return vs[best], "exact_station"
    # bracket within one contiguous valid run
    lo = None
    hi = None
    for i in valid_idx:
        if xs[i] <= x:
            lo = i
        if xs[i] >= x and hi is None:
            hi = i
            break
    if lo is None or hi is None:
        return None, "outside_valid_span"
    if hi == lo:
        return vs[lo], "exact_station"
    # ensure every station between lo..hi is valid (no hole)
    for j in range(lo, hi + 1):
        if flags[j] != 0:
            return None, "cross_invalid_gap"
    if xs[hi] - xs[lo] > max_gap:
        return None, "bracket_too_wide"
    t = (x - xs[lo]) / max(xs[hi] - xs[lo], 1e-15)
    return vs[lo] * (1 - t) + vs[hi] * t, "interp_contiguous"


def rel_l2(pairs):
    num = den = 0.0
    for ve, vs in pairs:
        num += (vs - ve) ** 2
        den += ve**2
    if den <= 0 or not pairs:
        return math.nan
    return 100.0 * math.sqrt(num / den)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("reference")
    ap.add_argument("sph_csv_list", help="comma-separated SPH phase CSVs (one per φ)")
    ap.add_argument("out_dir")
    ap.add_argument("--k-prev", default="", help="optional previous-half-turn CSVs, same order")
    args = ap.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    exp = load_exp(Path(args.reference))
    sph_paths = [Path(p) for p in args.sph_csv_list.split(",") if p]
    prev_paths = [Path(p) for p in args.k_prev.split(",") if p] if args.k_prev else []

    sph_by_phi = {}
    for p in sph_paths:
        xs, vs, flags, meta = load_sph_stations(p)
        sph_by_phi[meta["phase_phi"]] = (xs, vs, flags, meta, p.name)

    prev_by_phi = {}
    for p in prev_paths:
        xs, vs, flags, meta = load_sph_stations(p)
        prev_by_phi[meta["phase_phi"]] = (xs, vs, flags, meta, p.name)

    point_rows = []
    for e in exp:
        phi = e["phase_phi"]
        # nearest SPH file phi key
        if phi not in sph_by_phi:
            phi_key = min(sph_by_phi.keys(), key=lambda q: abs(q - phi))
        else:
            phi_key = phi
        xs, vs, flags, meta, fname = sph_by_phi[phi_key]
        v_sph, status = sph_at_x(xs, vs, flags, e["x_over_rw"])
        v_prev = None
        if phi_key in prev_by_phi:
            px, pv, pf, _, _ = prev_by_phi[phi_key]
            v_prev, _ = sph_at_x(px, pv, pf, e["x_over_rw"])
        row = {
            "point_id": e["point_id"],
            "phase_phi": e["phase_phi"],
            "x_over_rw": e["x_over_rw"],
            "x_m": e["x_m"],
            "v_exp": e["v_exp"],
            "v_sph": "" if v_sph is None else f"{v_sph:.10g}",
            "residual": "" if v_sph is None else f"{(v_sph - e['v_exp']):.10g}",
            "match_status": status if v_sph is not None else f"unmatched:{status}",
            "segment": "near" if e["x_over_rw"] < NEAR_CUT else "far",
            "v_sph_prev": "" if v_prev is None else f"{v_prev:.10g}",
            "period_delta": ""
            if (v_sph is None or v_prev is None)
            else f"{(v_sph - v_prev):.10g}",
            "sph_file": fname,
            "theta_rad": meta["theta_rad"],
        }
        point_rows.append(row)

    with (out / "fig3_points.csv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "point_id",
                "phase_phi",
                "x_over_rw",
                "x_m",
                "v_exp",
                "v_sph",
                "residual",
                "match_status",
                "segment",
                "v_sph_prev",
                "period_delta",
                "sph_file",
                "theta_rad",
            ],
        )
        w.writeheader()
        w.writerows(point_rows)

    # phase summaries
    by_phi = defaultdict(list)
    for r in point_rows:
        by_phi[r["phase_phi"]].append(r)

    sum_rows = []
    all_pass = True
    for phi in sorted(by_phi):
        rows = by_phi[phi]
        matched = [r for r in rows if r["v_sph"] != ""]
        pairs = [(float(r["v_exp"]), float(r["v_sph"])) for r in matched]
        near = [(float(r["v_exp"]), float(r["v_sph"])) for r in matched if r["segment"] == "near"]
        far = [(float(r["v_exp"]), float(r["v_sph"])) for r in matched if r["segment"] == "far"]
        l2 = rel_l2(pairs)
        l2_near = rel_l2(near)
        l2_far = rel_l2(far)
        # outer residual share of SSE
        sse = sum((float(r["v_sph"]) - float(r["v_exp"])) ** 2 for r in matched)
        sse_far = sum(
            (float(r["v_sph"]) - float(r["v_exp"])) ** 2 for r in matched if r["segment"] == "far"
        )
        far_share = 100.0 * sse_far / sse if sse > 0 else math.nan
        period_pairs = [
            (float(r["v_sph_prev"]), float(r["v_sph"]))
            for r in matched
            if r["v_sph_prev"] != ""
        ]
        period_l2 = rel_l2(period_pairs) if period_pairs else math.nan
        cover = len(matched)
        ok = cover == 17 and math.isfinite(l2) and l2 <= PASS_L2
        if not ok:
            all_pass = False
        verdict = "PASS" if ok else ("INCOMPLETE" if cover < 17 else "FAIL")
        print(
            f"phi={phi}: L2={l2:.3f}% near={l2_near:.3f}% far={l2_far:.3f}% "
            f"cover={cover}/17 far_SSE_share={far_share:.1f}% period_L2={period_l2:.3f}% -> {verdict}"
        )
        sum_rows.append(
            {
                "phase_phi": phi,
                "n_matched": cover,
                "n_total": 17,
                "coverage_pct": 100.0 * cover / 17,
                "L2_pct": l2,
                "L2_near_pct": l2_near,
                "L2_far_pct": l2_far,
                "far_SSE_share_pct": far_share,
                "period_L2_pct": period_l2,
                "verdict": verdict,
            }
        )

    with (out / "fig3_phase_summary.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sum_rows[0].keys()))
        w.writeheader()
        w.writerows(sum_rows)

    print(f"All phases PASS (17/17 and L2<={PASS_L2}%): {all_pass}")
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
