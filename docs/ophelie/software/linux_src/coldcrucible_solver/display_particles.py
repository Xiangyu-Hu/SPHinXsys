"""Generate display-only particle VTPs from client STL (coil / water-cooled wall).

These are NOT SPH solver particles. Thin CAD shells often only have vertices on
edges (e.g. top/bottom rings); sampling vertices alone looks like false rings.
We therefore sample triangle *surfaces* at a dedicated display spacing.
"""

from __future__ import annotations

import math
import struct
from pathlib import Path
from typing import Any


def _read_binary_stl_triangles(
    path: Path, max_tris: int = 500000
) -> list[tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]]]:
    data = path.read_bytes()
    tris: list[tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]]] = []
    if data[:5].lower() == b"solid" and b"\x00" not in data[:80]:
        cur: list[tuple[float, float, float]] = []
        for line in data.decode("utf-8", errors="ignore").splitlines():
            parts = line.strip().split()
            if len(parts) >= 4 and parts[0] == "vertex":
                cur.append((float(parts[1]), float(parts[2]), float(parts[3])))
                if len(cur) == 3:
                    tris.append((cur[0], cur[1], cur[2]))
                    cur = []
                    if len(tris) >= max_tris:
                        break
        return tris
    n = struct.unpack_from("<I", data, 80)[0]
    n = min(n, max_tris)
    off = 84
    for _ in range(n):
        vals = struct.unpack_from("<12fH", data, off)
        off += 50
        tris.append(
            (
                (vals[3], vals[4], vals[5]),
                (vals[6], vals[7], vals[8]),
                (vals[9], vals[10], vals[11]),
            )
        )
    return tris


def _cad_mm_to_solver_m_point(
    x: float, y: float, z: float, cx: float, y0: float, cz: float
) -> tuple[float, float, float]:
    X = (x - cx) * 0.001
    Y = (y - y0) * 0.001
    Z = (z - cz) * 0.001
    return (X, -Z, Y)


def _tri_bounds(
    tris: list[tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]]],
) -> tuple[float, float, float, float, float, float]:
    xs, ys, zs = [], [], []
    for a, b, c in tris:
        for p in (a, b, c):
            xs.append(p[0])
            ys.append(p[1])
            zs.append(p[2])
    return min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)


def _tri_area(a: tuple[float, float, float], b: tuple[float, float, float], c: tuple[float, float, float]) -> float:
    ab = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
    ac = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
    cx = ab[1] * ac[2] - ab[2] * ac[1]
    cy = ab[2] * ac[0] - ab[0] * ac[2]
    cz = ab[0] * ac[1] - ab[1] * ac[0]
    return 0.5 * math.sqrt(cx * cx + cy * cy + cz * cz)


def _sample_triangle_surface(
    tris: list[tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]]],
    spacing_mm: float,
    *,
    max_points: int = 35000,
) -> list[tuple[float, float, float]]:
    """Uniform-ish surface samples in CAD mm space.

    Uses area-weighted triangle pick + barycentric jitter, with deterministic
    seeding from triangle index so thin extruded walls (only rim vertices) still
    get points on the face interiors.
    """
    if not tris:
        return []
    spacing_mm = max(0.2, float(spacing_mm))
    areas = [_tri_area(a, b, c) for a, b, c in tris]
    total_area = sum(areas)
    if total_area <= 0:
        # fallback: unique vertices
        seen = set()
        out = []
        for a, b, c in tris:
            for p in (a, b, c):
                key = (round(p[0], 4), round(p[1], 4), round(p[2], 4))
                if key not in seen:
                    seen.add(key)
                    out.append(p)
        return out

    target = int(max(50, min(max_points, total_area / (spacing_mm * spacing_mm))))

    def _elen(p, q):
        return math.sqrt((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2)

    def _bary(a, b, c, u, v):
        if u + v > 1.0:
            u, v = 1.0 - u, 1.0 - v
        w = 1.0 - u - v
        return (
            w * a[0] + u * b[0] + v * c[0],
            w * a[1] + u * b[1] + v * c[1],
            w * a[2] + u * b[2] + v * c[2],
        )

    # Pass 1: every triangle gets a centroid — guarantees full azimuth coverage
    # (important for cold-crucible shells that are only rim-vertex meshes).
    out: list[tuple[float, float, float]] = []
    for a, b, c in tris:
        out.append(((a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0, (a[2] + b[2] + c[2]) / 3.0))

    # Pass 2: edge + interior samples proportional to area (no early exit by triangle order)
    for i, ((a, b, c), area) in enumerate(zip(tris, areas)):
        if area <= 0:
            continue
        n_local = max(0, int(round(target * (area / total_area))) - 1)
        for (p, q) in ((a, b), (b, c), (c, a)):
            el = _elen(p, q)
            n_edge = max(1, int(math.ceil(el / max(spacing_mm, 1e-6))))
            # subsample long edges so a few huge triangles cannot dominate
            step = max(1, n_edge // 8)
            for s in range(0, n_edge + 1, step):
                t = s / n_edge
                out.append((p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t, p[2] + (q[2] - p[2]) * t))
        for k in range(1, n_local + 1):
            u = ((i * 12.9898 + k * 78.233) % 1000) / 1000.0
            v = ((i * 4.1415 + k * 37.719) % 1000) / 1000.0
            out.append(_bary(a, b, c, u, v))

    # Voxel-grid unique at ~0.75*spacing
    cell = max(0.15, 0.75 * spacing_mm)
    uniq = {}
    for p in out:
        key = (int(round(p[0] / cell)), int(round(p[1] / cell)), int(round(p[2] / cell)))
        uniq[key] = p
    pts = list(uniq.values())
    if len(pts) > max_points:
        # Evenly subsample in (atan2, z) space so slits are only real CAD slits
        # CAD mm still: use x,z for angle, y for height
        keyed = [(math.atan2(p[2], p[0]), p[1], p) for p in pts]
        keyed.sort()
        step = len(keyed) / float(max_points)
        pts = [keyed[int(i * step)][2] for i in range(max_points)]
    return pts


def write_vtp(path: Path, points: list[tuple[float, float, float]], arrays: dict[str, list[float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    n = len(points)
    lines = [
        '<?xml version="1.0"?>',
        '<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">',
        " <PolyData>",
        f'  <Piece NumberOfPoints="{n}" NumberOfVerts="{n}">',
        "   <Points>",
        '    <DataArray type="Float32" NumberOfComponents="3" format="ascii">',
    ]
    for x, y, z in points:
        lines.append(f"     {x:.8g} {y:.8g} {z:.8g}")
    lines += [
        "    </DataArray>",
        "   </Points>",
        "   <Verts>",
        '    <DataArray type="Int32" Name="connectivity" format="ascii">',
        "     " + " ".join(str(i) for i in range(n)),
        "    </DataArray>",
        '    <DataArray type="Int32" Name="offsets" format="ascii">',
        "     " + " ".join(str(i + 1) for i in range(n)),
        "    </DataArray>",
        "   </Verts>",
        "   <PointData>",
    ]
    for name, vals in arrays.items():
        lines.append(f'    <DataArray type="Float32" Name="{name}" format="ascii">')
        lines.append("     " + " ".join(f"{float(v):.8g}" for v in vals))
        lines.append("    </DataArray>")
    lines += [
        "   </PointData>",
        "  </Piece>",
        " </PolyData>",
        "</VTKFile>",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def _display_spacing_mm(case: dict[str, Any], role: str) -> float:
    num = case.get("numerics") or {}
    if role == "coil":
        v = num.get("display_dp_coil_m")
        if v is not None:
            return max(0.2, float(v) * 1000.0)
    if role == "cooling_pipes":
        v = num.get("display_dp_cooling_m")
        if v is not None:
            return max(0.2, float(v) * 1000.0)
    # thin display bodies: default finer than melt dp (mm)
    melt_dp = float(num.get("dp_m") or 0.005) * 1000.0
    return max(0.8, min(2.5, 0.35 * melt_dp if melt_dp > 0 else 1.5))


def _cluster_rings_by_z(points: list[tuple[float, float, float]], n_rings: int = 4) -> list[int]:
    if not points:
        return []
    zs = sorted(p[2] for p in points)
    labels = []
    for p in points:
        z = p[2]
        bin_id = 0
        for i in range(1, n_rings):
            q = zs[int((i / n_rings) * (len(zs) - 1))]
            if z >= q:
                bin_id = i
        labels.append(bin_id + 1)
    return labels


def generate_display_body(
    stl_path: Path,
    out_vtp: Path,
    *,
    role: str,
    case: dict[str, Any],
    target_points: int | None = None,  # kept for API compat; spacing-driven now
) -> dict[str, Any]:
    del target_points  # spacing controls density
    tris = _read_binary_stl_triangles(stl_path)
    if not tris:
        raise RuntimeError(f"empty STL: {stl_path}")
    xmin, xmax, ymin, ymax, zmin, zmax = _tri_bounds(tris)
    cx = 0.5 * (xmin + xmax)
    cz = 0.5 * (zmin + zmax)
    y0 = ymin
    spacing_mm = _display_spacing_mm(case, role)
    raw_pts = _sample_triangle_surface(tris, spacing_mm)
    pts = [_cad_mm_to_solver_m_point(p[0], p[1], p[2], cx, y0, cz) for p in raw_pts]
    n = len(pts)
    heating = case.get("heating") or {}
    freq = float(heating.get("frequency_Hz") or case.get("frequency_hz") or 1.0e5)
    current = float(heating.get("coil_current_A") or 0.0)
    power = float(heating.get("melt_absorbed_power_W") or heating.get("generator_input_power_W") or 0.0)

    arrays: dict[str, list[float]] = {
        "DisplayOnly": [1.0] * n,
        "Frequency_Hz": [freq] * n,
        "CoilCurrent_A": [current] * n,
        "MeltAbsorbedPower_W": [power] * n,
        "DisplaySpacing_mm": [spacing_mm] * n,
    }
    if role == "coil":
        rings = _cluster_rings_by_z(pts, 4)
        arrays["CoilRingId"] = [float(r) for r in rings]
        arrays["RoleId"] = [1.0] * n
        arrays["Radius_m"] = [math.hypot(p[0], p[1]) for p in pts]
        arrays["Height_m"] = [p[2] for p in pts]
        n_turns = float(heating.get("coil_turns") or heating.get("n_turns") or max(rings or [1]))
        arrays["CoilTurns"] = [n_turns] * n
    elif role == "cooling_pipes":
        arrays["RoleId"] = [2.0] * n
        arrays["Radius_m"] = [math.hypot(p[0], p[1]) for p in pts]
        arrays["Height_m"] = [p[2] for p in pts]
    else:
        arrays["RoleId"] = [0.0] * n

    write_vtp(out_vtp, pts, arrays)
    z_span = (max(p[2] for p in pts) - min(p[2] for p in pts)) if pts else 0.0
    return {
        "body": out_vtp.stem,
        "file": out_vtp.name,
        "role": role,
        "n_points": n,
        "display_only": True,
        "display_dp_mm": spacing_mm,
        "z_span_m": z_span,
        "bytes": out_vtp.stat().st_size,
        "mapped_fields": list(arrays.keys()),
        "sampling": "triangle_surface",
        "note": "display-only; thin STL faces are surface-sampled (not vertex-only)",
    }
