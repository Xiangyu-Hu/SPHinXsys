#!/usr/bin/env python3
"""P1 ref-integral-2: finite-section racetrack volume current Biot–Savart on probe line.

Geometry (SI, TEAM7 diagram defaults):
  - Centerline: rounded rectangle from coil AABB inset by R_c=(R_out+R_in)/2
  - Cross-section: rectangle radial×axial = (R_out-R_in) × H_coil, uniform J along tangent
  - NI = 2742 A·turns (peak phasor convention of A–φ cases)

Convergence: refine (n_path, n_radial, n_axial); stop when probe L2 change ≤0.5% or report.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

MU0 = 4.0e-7 * math.pi


def closed_polyline(pts):
    s = 0.0
    for i in range(len(pts)):
        a, b = pts[i], pts[(i + 1) % len(pts)]
        s += math.dist(a, b)
    return s


def build_centerline(x_min, x_max, y_min, y_max, z_c, R_c, n_seg):
    xL, xR = x_min + R_c, x_max - R_c
    yB, yT = y_min + R_c, y_max - R_c
    pts = []

    def line(a, b):
        for k in range(n_seg):
            s = k / float(n_seg)
            pts.append((a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s, z_c))

    def arc(cx, cy, a0, a1):
        for k in range(n_seg):
            s = k / float(n_seg)
            a = a0 + (a1 - a0) * s
            pts.append((cx + R_c * math.cos(a), cy + R_c * math.sin(a), z_c))

    line((xL, y_min, z_c), (xR, y_min, z_c))
    arc(xR, yB, -math.pi / 2, 0.0)
    line((x_max, yB, z_c), (x_max, yT, z_c))
    arc(xR, yT, 0.0, math.pi / 2)
    line((xR, y_max, z_c), (xL, y_max, z_c))
    arc(xL, yT, math.pi / 2, math.pi)
    line((x_min, yT, z_c), (x_min, yB, z_c))
    arc(xL, yB, math.pi, 1.5 * math.pi)
    return pts


def sample_volume_sources(centerline, R_in, R_out, H, NI, n_radial, n_axial):
    """Uniform J = NI / A along tangent; A=(R_out-R_in)*H."""
    A = (R_out - R_in) * H
    Jmag = NI / A
    n = len(centerline)
    src = []
    # path segment volumes via trapezoid of cross-section samples
    for i in range(n):
        a = centerline[i]
        b = centerline[(i + 1) % n]
        dl = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
        ds = math.dist(a, b)
        if ds < 1e-12:
            continue
        tx, ty, tz = dl[0] / ds, dl[1] / ds, dl[2] / ds
        # radial in xy: from local center toward mid point projected — use outward normal in plane
        mid = (0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2]))
        # approximate track center in xy as midpoint of AABB — caller passes; use mid direction from (cx,cy)
        # Here use in-plane normal perpendicular to tangent: (-ty, tx)
        nx, ny = -ty, tx
        nn = math.hypot(nx, ny) + 1e-30
        nx, ny = nx / nn, ny / nn
        for ir in range(n_radial):
            # radial offset from centerline: span [-(R_out-R_c), +(R_c-R_in)] with R_c mid
            # simpler: sample across thickness w=R_out-R_in centered on centerline
            fr = (ir + 0.5) / n_radial - 0.5
            dr = fr * (R_out - R_in)
            for iz in range(n_axial):
                fz = (iz + 0.5) / n_axial - 0.5
                dz = fz * H
                V = (ds / 1.0) * ((R_out - R_in) / n_radial) * (H / n_axial)
                # ds already segment length; one sample per segment cell
                px = mid[0] + nx * dr
                py = mid[1] + ny * dr
                pz = mid[2] + dz
                src.append((px, py, pz, V, Jmag * tx, Jmag * ty, Jmag * tz))
    return src, A, Jmag


def bz_sum(src, px, py, pz, soft=1e-4):
    bz = 0.0
    for x, y, z, V, Jx, Jy, Jz in src:
        rx, ry, rz = px - x, py - y, pz - z
        r2 = rx * rx + ry * ry + rz * rz
        r = math.sqrt(r2)
        if r < soft:
            continue
        cz = Jx * ry - Jy * rx
        bz += (MU0 / (4.0 * math.pi)) * V * cz / (r2 * r)
    return bz


def eval_probes(src, probes):
    return [1e3 * bz_sum(src, p["x"], p["y"], p["z"]) for p in probes]


def l2(a, b):
    num = sum((x - y) ** 2 for x, y in zip(a, b))
    den = sum(y * y for y in b)
    return math.sqrt(num / den) if den else float("inf")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe-csv", type=Path, required=True, help="vacuum or total probe CSV")
    ap.add_argument("--out-csv", type=Path, required=True)
    ap.add_argument("--NI", type=float, default=2742.0)
    ap.add_argument("--R-out", type=float, default=0.050)
    ap.add_argument("--R-in", type=float, default=0.025)
    ap.add_argument("--H", type=float, default=0.100, help="coil axial height [m]")
    ap.add_argument("--coil-xmin", type=float, default=0.0957)
    ap.add_argument("--coil-xmax", type=float, default=0.2911)
    ap.add_argument("--coil-ymin", type=float, default=0.0015)
    ap.add_argument("--coil-ymax", type=float, default=0.1970)
    ap.add_argument("--coil-zmin", type=float, default=0.0504)
    ap.add_argument("--coil-zmax", type=float, default=0.1471)
    ap.add_argument("--n-path", type=int, default=48)
    ap.add_argument("--n-radial", type=int, default=4)
    ap.add_argument("--n-axial", type=int, default=4)
    ap.add_argument("--refine-check", action="store_true", help="also run finer quad and report ΔL2")
    args = ap.parse_args()

    R_c = 0.5 * (args.R_out + args.R_in)
    z_c = 0.5 * (args.coil_zmin + args.coil_zmax)
    # If H not matching AABB height, prefer AABB
    H = args.coil_zmax - args.coil_zmin if abs(args.H - 0.1) < 1e-9 else args.H
    H = args.coil_zmax - args.coil_zmin

    probes_raw = list(csv.DictReader(args.probe_csv.open()))
    probes = []
    for r in probes_raw:
        vac = 1e3 * float(r["Bz_real_T"]) if "Bz_real_T" in r else float(r.get("our_Bz_real_mT", 0.0))
        probes.append(
            {
                "x_mm": float(r["x_mm"]),
                "x": float(r["x_mm"]) * 1e-3,
                "y": float(r["y_mm"]) * 1e-3,
                "z": float(r["z_mm"]) * 1e-3,
                "vac_mT": vac,
            }
        )

    def run(n_path, n_rad, n_ax):
        cl = build_centerline(
            args.coil_xmin, args.coil_xmax, args.coil_ymin, args.coil_ymax, z_c, R_c, n_path
        )
        src, A, Jmag = sample_volume_sources(cl, args.R_in, args.R_out, H, args.NI, n_rad, n_ax)
        bs = eval_probes(src, probes)
        return src, A, Jmag, closed_polyline(cl), bs

    src, A, Jmag, plen, bs = run(args.n_path, args.n_radial, args.n_axial)
    vac = [p["vac_mT"] for p in probes]
    print(
        f"finite-section: path_len={plen:.4f}m A={A:.6f}m^2 J={Jmag:.4e}A/m^2 "
        f"n_src={len(src)} n_path={args.n_path} n_r={args.n_radial} n_z={args.n_axial}"
    )

    if args.refine_check:
        _, _, _, _, bs2 = run(args.n_path * 2, args.n_radial * 2, args.n_axial * 2)
        d = l2(bs2, bs)
        print(f"refine ΔL2(coarse vs fine BS)={100 * d:.3f}%  (target ≤0.5%)")

    rows = []
    for p, b in zip(probes, bs):
        rows.append(
            {
                "x_mm": p["x_mm"],
                "Bz_BS_finite_mT": b,
                "Bz_vacuum_aphi_mT": p["vac_mT"],
                "diff_mT": p["vac_mT"] - b,
            }
        )
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    rel = l2(vac, bs)
    print(f"wrote {args.out_csv}")
    print(
        f"vac vs finite-BS: L2_rel={100 * rel:.2f}%  "
        f"peak_BS={max(bs, key=abs):.3f}  peak_vac={max(vac, key=abs):.3f}"
    )


if __name__ == "__main__":
    main()
