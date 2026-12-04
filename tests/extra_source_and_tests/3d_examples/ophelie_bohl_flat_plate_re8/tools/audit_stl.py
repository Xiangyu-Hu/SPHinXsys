#!/usr/bin/env python3
"""Audit the three Bohl preview meshes, including exported binary-STL instances."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

RADIUS = 0.0693
OUTER_RADIUS = 0.0741
LIQUID_Z = 0.1775
RIM_Z = 0.190
FLOOR_BOTTOM = -0.0048
PLATE_BOTTOM = 0.006
PLATE_TOP = 0.1825
PLATE_HALF_SPAN = 0.0299
PLATE_HALF_THICKNESS = 0.0007
TOL_M = 1e-6

EXPECTED = {
    "tank_open_wall_m.stl": (
        (-OUTER_RADIUS, -OUTER_RADIUS, FLOOR_BOTTOM),
        (OUTER_RADIUS, OUTER_RADIUS, RIM_Z),
        math.pi * (OUTER_RADIUS**2 * (RIM_Z - FLOOR_BOTTOM) - RADIUS**2 * RIM_Z),
    ),
    "fluid_cavity_before_rotor_cut_m.stl": (
        (-RADIUS, -RADIUS, 0.0), (RADIUS, RADIUS, LIQUID_Z), math.pi * RADIUS**2 * LIQUID_Z,
    ),
    "rotor_flat_plate_draft_m.stl": (
        (-PLATE_HALF_SPAN, -PLATE_HALF_THICKNESS, PLATE_BOTTOM),
        (PLATE_HALF_SPAN, PLATE_HALF_THICKNESS, PLATE_TOP),
        4 * PLATE_HALF_SPAN * PLATE_HALF_THICKNESS * (PLATE_TOP - PLATE_BOTTOM),
    ),
}


def audit(path, expected):
    raw = path.read_bytes()
    count = struct.unpack_from("<I", raw, 80)[0]
    if count == 0 or len(raw) != 84 + 50 * count:
        raise ValueError(f"{path.name}: invalid binary STL length")
    edges = Counter()
    directed = Counter()
    vertices = set()
    volume_times_six = 0.0
    top_faces = 0
    for record in struct.iter_unpack("<12fH", raw[84:]):
        a, b, c = (tuple(record[i:i+3]) for i in (3, 6, 9))
        if not all(map(math.isfinite, record[:-1])):
            raise ValueError(f"{path.name}: nonfinite triangle")
        area_vector = (
            (b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]),
            (b[2]-a[2])*(c[0]-a[0])-(b[0]-a[0])*(c[2]-a[2]),
            (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]),
        )
        if math.hypot(*area_vector) == 0:
            raise ValueError(f"{path.name}: degenerate triangle")
        volume_times_six += sum(q * n for q, n in zip(a, area_vector))
        vertices.update((a, b, c))
        for u, v in ((a, b), (b, c), (c, a)):
            edges[tuple(sorted((u, v)))] += 1
            directed[u, v] += 1
        if all(abs(p[2] - RIM_Z) < TOL_M for p in (a, b, c)):
            if min(math.hypot(p[0], p[1]) for p in (a, b, c)) < RADIUS - TOL_M:
                top_faces += 1
    lo = tuple(min(p[i] for p in vertices) for i in range(3))
    hi = tuple(max(p[i] for p in vertices) for i in range(3))
    volume = volume_times_six / 6
    expected_lo, expected_hi, expected_vol = expected
    checks = {
        "bounds": max(abs(u-v) for u,v in zip(lo+hi, expected_lo+expected_hi)) <= TOL_M,
        "closed_oriented": all(n == 2 and directed[a,b] == directed[b,a] == 1 for (a,b), n in edges.items()),
        "volume": math.isclose(volume, expected_vol, rel_tol=0.002),
    }
    if path.name == "tank_open_wall_m.stl":
        inner = [math.hypot(x,y) for x,y,z in vertices if abs(z-RIM_Z) < TOL_M]
        checks["open_rim_inner_radius"] = bool(inner) and abs(min(inner) - RADIUS) <= TOL_M and top_faces == 0
        checks["wet_floor_ring"] = any(abs(z) < TOL_M and abs(math.hypot(x,y)-RADIUS) < TOL_M for x,y,z in vertices)
    return {"file":path.name, "sha256":hashlib.sha256(raw).hexdigest(), "triangles":count,
            "min_m":lo, "max_m":hi, "signed_volume_m3":volume, "checks":checks, "pass":all(checks.values())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stl_dir", type=Path, nargs="?", default=Path(__file__).resolve().parent / "stl")
    args = parser.parse_args()
    results = []
    for name, expected in EXPECTED.items():
        try:
            results.append(audit(args.stl_dir / name, expected))
        except (OSError, ValueError, struct.error) as exc:
            results.append({"file":name, "error":str(exc), "pass":False})
    print(json.dumps(results, indent=2, allow_nan=False))
    return 0 if all(item["pass"] for item in results) else 1


if __name__ == "__main__":
    sys.exit(main())
