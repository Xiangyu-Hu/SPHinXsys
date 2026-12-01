#!/usr/bin/env python3
"""Convert Rushton Si1000 CAD STLs (mm, +Y up) to solver metres (+Z up).

Origin: vessel axis at CAD (cx, 0, cz) with outer-bottom y=0.
Map: (x,y,z)_cad_mm -> ((x-cx), -(z-cz), (y-0)) * 1e-3
Also merges shaft+impeller into one rotor STL for rigid drive.
"""
from __future__ import annotations

import argparse
import struct
from pathlib import Path

# Measured from client CAD vessel STL AABB
CAD_CX_MM = 40.650466561317444
CAD_CZ_MM = 40.650466561317444
CAD_OY_MM = 0.0


def cad_mm_to_solver_m(p: tuple[float, float, float]) -> tuple[float, float, float]:
    x = (p[0] - CAD_CX_MM) * 1.0e-3
    y = (p[1] - CAD_OY_MM) * 1.0e-3
    z = (p[2] - CAD_CZ_MM) * 1.0e-3
    return (x, -z, y)


def cad_n_to_solver(n: tuple[float, float, float]) -> tuple[float, float, float]:
    sx, sy, sz = (n[0], -n[2], n[1])
    norm = (sx * sx + sy * sy + sz * sz) ** 0.5
    if norm <= 0.0:
        return (0.0, 0.0, 1.0)
    return (sx / norm, sy / norm, sz / norm)


def read_binary_stl(path: Path):
    data = path.read_bytes()
    if len(data) < 84:
        raise ValueError(f"too small: {path}")
    (count,) = struct.unpack_from("<I", data, 80)
    expect = 84 + count * 50
    if abs(expect - len(data)) > 100:
        raise ValueError(f"not binary STL or corrupt: {path} len={len(data)} expect~{expect}")
    facets = []
    off = 84
    for _ in range(count):
        vals = struct.unpack_from("<12fH", data, off)
        facets.append(vals)
        off += 50
    return data[:80], facets


def write_binary_stl(path: Path, header: bytes, facets) -> dict:
    lo = [float("inf")] * 3
    hi = [float("-inf")] * 3
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as f:
        f.write(header[:80].ljust(80, b"\0"))
        f.write(struct.pack("<I", len(facets)))
        for v in facets:
            n = cad_n_to_solver(v[0:3])
            verts = [cad_mm_to_solver_m(v[3 + 3 * k : 6 + 3 * k]) for k in range(3)]  # type: ignore[index]
            for p in verts:
                for d in range(3):
                    lo[d] = min(lo[d], p[d])
                    hi[d] = max(hi[d], p[d])
            f.write(struct.pack("<12fH", *n, *verts[0], *verts[1], *verts[2], v[12]))
    return {"triangles": len(facets), "aabb_min": tuple(lo), "aabb_max": tuple(hi)}


def convert_one(src: Path, dst: Path) -> dict:
    header, facets = read_binary_stl(src)
    info = write_binary_stl(dst, header, facets)
    print(f"{src.name} -> {dst}")
    print(f"  triangles={info['triangles']} aabb_m min={info['aabb_min']} max={info['aabb_max']}")
    return info


def merge_convert(srcs: list[Path], dst: Path) -> dict:
    all_facets = []
    header = b"rushton_rotor_merged"
    for src in srcs:
        h, facets = read_binary_stl(src)
        header = h
        all_facets.extend(facets)
    info = write_binary_stl(dst, header, all_facets)
    print(f"MERGE {[s.name for s in srcs]} -> {dst}")
    print(f"  triangles={info['triangles']} aabb_m min={info['aabb_min']} max={info['aabb_max']}")
    return info


def main() -> None:
    here = Path(__file__).resolve().parent
    # Default output: sibling glass_relax/data (runtime STLs for the case).
    default_out = here.parents[1] / "test_3d_ophelie_rushton_si1000_glass_relax" / "data"
    ap = argparse.ArgumentParser()
    ap.add_argument("--cad-dir", type=Path, default=here / "cad_mm")
    ap.add_argument("--out-dir", type=Path, default=default_out)
    args = ap.parse_args()

    # English filenames under cad_mm/ (legacy Chinese CAD exports renamed).
    mapping = {
        "vessel_wall_m.stl": "vessel_wall.stl",
        "impeller_m.stl": "impeller.stl",
        "shaft_m.stl": "shaft.stl",
    }
    for dst_name, src_name in mapping.items():
        src = args.cad_dir / src_name
        if not src.is_file():
            raise SystemExit(f"missing {src}")
        convert_one(src, args.out_dir / dst_name)

    # Do not emit rotor_impeller_shaft_m.stl — that incomplete merge was retired.
    # Production rotor: convert execution_3stl_mm/rotor_union.stl → rotor_union_m.stl if present.
    union_mm = here / "execution_3stl_mm" / "rotor_union.stl"
    if union_mm.is_file():
        convert_one(union_mm, args.out_dir / "rotor_union_m.stl")
        print(f"wrote {args.out_dir / 'rotor_union_m.stl'}")
    else:
        print("skip rotor_union convert (missing execution_3stl_mm/rotor_union.stl)")


if __name__ == "__main__":
    main()
