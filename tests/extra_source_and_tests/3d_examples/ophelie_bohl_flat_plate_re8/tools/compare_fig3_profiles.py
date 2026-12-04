#!/usr/bin/env python3
"""Compare SPH phase-ray CSVs to digitized Bohl Fig.3 Re=8 diamonds.

Usage:
  # vs experiment (no extrapolation outside SPH support)
  python3 compare_fig3_profiles.py reference/fig3_re8_reference.csv \\
      path/to/sph_fig3_phase_0.csv[,phase_1.csv,...] out_dir

  # half-turn period stability (SPH vs SPH)
  python3 compare_fig3_profiles.py --period \\
      path/to/sph_fig3_phase_0_k1.csv,path/to/sph_fig3_phase_0_k2.csv[,...] out_dir
"""
from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path


def load_exp(path: Path):
    by = defaultdict(list)
    with path.open() as f:
        for row in csv.DictReader(f):
            if not row.get("phase_phi"):
                continue
            phi = float(row["phase_phi"])
            x = float(row["x_over_rw"])
            v = float(row["v_theta_over_vw"])
            by[phi].append((x, v))
    for phi in by:
        by[phi].sort()
    return by


def load_sph(path: Path):
    xs, vs = [], []
    n_flag = defaultdict(int)
    with path.open() as f:
        for row in csv.DictReader(f):
            flag = int(float(row.get("flag", 0)))
            n_flag[flag] += 1
            if flag != 0:
                continue
            xs.append(float(row["x_over_rw"]))
            vs.append(float(row["v_theta_over_vw"]))
    return xs, vs, dict(n_flag)


def interp_no_extrap(xs, vs, x, tol=0.03):
    """Linear interp; None if x is outside SPH support (with small edge tol)."""
    if not xs:
        return None
    if x < xs[0] - tol or x > xs[-1] + tol:
        return None
    if x <= xs[0]:
        return vs[0]
    if x >= xs[-1]:
        return vs[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            t = (x - xs[i]) / max(xs[i + 1] - xs[i], 1e-15)
            return vs[i] * (1 - t) + vs[i + 1] * t
    return None


def rel_l2(ref_pts, sph_xs, sph_vs):
    num = 0.0
    den = 0.0
    n = 0
    skipped = 0
    for x, ve in ref_pts:
        vs = interp_no_extrap(sph_xs, sph_vs, x)
        if vs is None:
            skipped += 1
            continue
        num += (vs - ve) ** 2
        den += ve**2
        n += 1
    if den <= 0 or n == 0:
        return math.nan, n, skipped
    return 100.0 * math.sqrt(num / den), n, skipped


def read_phi(path: Path) -> float:
    with path.open() as f:
        return float(next(csv.DictReader(f))["phase_phi"])


def compare_vs_exp(exp_path: Path, sph_list: list[Path], out: Path) -> int:
    if not exp_path.exists() or exp_path.stat().st_size < 32:
        print(f"ERROR: missing or empty digitized reference: {exp_path}", file=sys.stderr)
        return 3
    exp = load_exp(exp_path)
    rows = []
    for sph_path in sph_list:
        xs, vs, n_flag = load_sph(sph_path)
        phi = read_phi(sph_path)
        if phi not in exp:
            phi = min(exp.keys(), key=lambda p: abs(p - phi))
        l2, n, skipped = rel_l2(exp[phi], xs, vs)
        n_exp = len(exp[phi])
        cov = 100.0 * n / max(n_exp, 1)
        near = sum(1 for x, _ in exp[phi] if x < 0.45)
        near_hit = sum(
            1 for x, _ in exp[phi] if x < 0.45 and interp_no_extrap(xs, vs, x) is not None
        )
        rows.append((phi, n, skipped, cov, near_hit, near, l2, sph_path.name, n_flag.get(0, 0), n_flag.get(2, 0)))
        print(
            f"phi={phi}: L2={l2:.3f}% n_matched={n}/{n_exp} cover={cov:.1f}% "
            f"near_x<0.45={near_hit}/{near} sph_ok={n_flag.get(0, 0)} solid={n_flag.get(2, 0)} "
            f"file={sph_path.name}"
        )
    with (out / "fig3_l2_summary.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "phase_phi",
                "n_matched",
                "n_skipped",
                "coverage_pct",
                "near_matched",
                "near_total",
                "relative_L2_pct",
                "sph_file",
                "sph_flag0",
                "sph_flag2",
            ]
        )
        w.writerows(rows)
    ok = all(math.isfinite(r[6]) and r[6] <= 10.0 and r[3] >= 80.0 for r in rows)
    print(f"All phases L2<=10% and cover>=80%: {ok}")
    return 0 if ok else 1


def compare_period(pairs_or_list: list[Path], out: Path) -> int:
    """Pair consecutive files with same phase_phi (k1 vs k2, ...)."""
    by_phi: dict[float, list[Path]] = defaultdict(list)
    for p in pairs_or_list:
        by_phi[read_phi(p)].append(p)
    rows = []
    for phi, paths in sorted(by_phi.items()):
        paths = sorted(paths, key=lambda p: p.name)
        if len(paths) < 2:
            print(f"phi={phi}: need >=2 period samples, got {len(paths)}")
            continue
        for a, b in zip(paths, paths[1:]):
            xs_a, vs_a, _ = load_sph(a)
            xs_b, vs_b, _ = load_sph(b)
            # use denser of the two as ref stations
            ref = list(zip(xs_a, vs_a)) if len(xs_a) >= len(xs_b) else list(zip(xs_b, vs_b))
            other_xs, other_vs = (xs_b, vs_b) if len(xs_a) >= len(xs_b) else (xs_a, vs_a)
            l2, n, skipped = rel_l2(ref, other_xs, other_vs)
            rows.append((phi, n, skipped, l2, a.name, b.name))
            print(f"phi={phi}: period L2={l2:.3f}% n={n} skip={skipped} {a.name} vs {b.name}")
    with (out / "fig3_period_l2_summary.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["phase_phi", "n_matched", "n_skipped", "relative_L2_pct", "file_a", "file_b"])
        w.writerows(rows)
    if not rows:
        return 2
    ok = all(math.isfinite(r[3]) and r[3] <= 5.0 for r in rows)
    print(f"All adjacent half-turns L2<=5%: {ok}")
    return 0 if ok else 1


def main():
    argv = sys.argv[1:]
    if not argv:
        print(__doc__)
        return 2
    if argv[0] == "--period":
        if len(argv) < 3:
            print(__doc__)
            return 2
        sph_list = [Path(p) for p in argv[1].split(",")]
        out = Path(argv[2])
        out.mkdir(parents=True, exist_ok=True)
        return compare_period(sph_list, out)
    if len(argv) < 3:
        print(__doc__)
        return 2
    exp_path = Path(argv[0])
    sph_list = [Path(p) for p in argv[1].split(",")]
    out = Path(argv[2])
    out.mkdir(parents=True, exist_ok=True)
    return compare_vs_exp(exp_path, sph_list, out)


if __name__ == "__main__":
    raise SystemExit(main())
