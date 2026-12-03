#!/usr/bin/env python3
"""
Independent second-order check for interior viscous operator (no walls).

Does NOT need SPHinXsys. Inputs:
  - data/metrics.csv  (preferred; E already volume-weighted), or
  - data/particles_dp*.csv  (recompute E from a_visc_x vs analytic)

Also runs a synthetic Δp² sequence to verify the order formula itself.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path


def observed_order(e0: float, e1: float, dp0: float, dp1: float) -> float:
    if e0 <= 0 or e1 <= 0 or dp0 <= dp1:
        return float("nan")
    return math.log(e0 / e1) / math.log(dp0 / dp1)


def fit_slope(dps: list[float], errs: list[float]) -> float:
    pairs = [(d, e) for d, e in zip(dps, errs) if e > 0 and math.isfinite(e)]
    if len(pairs) < 2:
        return float("nan")
    xs = [math.log(d) for d, _ in pairs]
    ys = [math.log(e) for _, e in pairs]
    n = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = n * sxx - sx * sx
    return (n * sxy - sx * sy) / den if abs(den) > 1e-30 else float("nan")


def self_check_order_formula() -> None:
    """Artificial E = C * dp^2 must recover order 2."""
    dps = [0.05, 0.025, 0.0125]
    C = 7.0
    errs = [C * d * d for d in dps]
    p01 = observed_order(errs[0], errs[1], dps[0], dps[1])
    p12 = observed_order(errs[1], errs[2], dps[1], dps[2])
    fit = fit_slope(dps, errs)
    print("=== self-check (E ∝ Δp²) ===")
    print(f"p_20_40={p01:.6f}  p_40_80={p12:.6f}  fit={fit:.6f}")
    if abs(p01 - 2.0) > 1e-9 or abs(p12 - 2.0) > 1e-9 or abs(fit - 2.0) > 1e-9:
        raise SystemExit("self-check FAILED: order formula does not recover 2")
    print("self-check OK\n")


def e_from_particles(path: Path) -> float:
    rows = list(csv.DictReader(path.open(newline="", encoding="utf-8-sig")))
    num = den = 0.0
    for r in rows:
        v = float(r["volume"])
        a = float(r["a_visc_x"])
        ae = float(r["a_visc_exact_x"])
        da = a - ae
        num += v * da * da
        den += v * ae * ae
    if den <= 0:
        return float("nan")
    return math.sqrt(num / den)


def load_from_metrics(path: Path) -> list[dict]:
    rows = list(csv.DictReader(path.open(newline="", encoding="utf-8-sig")))
    by = {int(float(r["dp_div"])): r for r in rows}
    return [by[k] for k in sorted(by)]


def load_from_particles(data_dir: Path) -> list[dict]:
    out = []
    for p in sorted(data_dir.glob("particles_dp*.csv")):
        # particles_dp20.csv
        n = int(p.stem.split("dp")[-1])
        dp = 1.0 / n  # H=1
        E = e_from_particles(p)
        out.append({"dp_div": str(n), "dp_m": str(dp), "E_avisc_volume": str(E)})
    return out


def report(rows: list[dict]) -> None:
    print("=== measured viscous acceleration error ===")
    print("dp_div\tdp\tE_avisc_volume\tp_to_next")
    dps, errs = [], []
    for i, r in enumerate(rows):
        e = float(r["E_avisc_volume"])
        dp = float(r["dp_m"])
        dps.append(dp)
        errs.append(e)
        p = float("nan")
        if i + 1 < len(rows):
            p = observed_order(e, float(rows[i + 1]["E_avisc_volume"]), dp, float(rows[i + 1]["dp_m"]))
        print(f"{r['dp_div']}\t{dp:.6e}\t{e:.6e}\t{p}")
    fit = fit_slope(dps, errs)
    print(f"fit_slope_logE_vs_logdp={fit}")
    print()
    print("Interpretation (this package only):")
    print("  fit ≈ 2  →  second-order spatial accuracy of the tested viscous operator.")
    print("  Scope: dual-periodic sine shear, no solid walls (interior operator only).")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--data-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "data",
        help="directory with metrics.csv and/or particles_dp*.csv",
    )
    ap.add_argument(
        "--from-particles",
        action="store_true",
        help="recompute E from particles_dp*.csv instead of metrics.csv",
    )
    args = ap.parse_args()
    self_check_order_formula()

    metrics = args.data_dir / "metrics.csv"
    if args.from_particles or not metrics.exists():
        rows = load_from_particles(args.data_dir)
        if not rows:
            print(f"no particles_dp*.csv under {args.data_dir}", file=sys.stderr)
            return 2
        print(f"(E recomputed from particles under {args.data_dir})\n")
    else:
        rows = load_from_metrics(metrics)
        print(f"(E taken from {metrics})\n")

    report(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
