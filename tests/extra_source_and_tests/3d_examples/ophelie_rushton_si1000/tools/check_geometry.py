"""Check the three packaged binary STL inputs in the original millimetre coordinates."""

from collections import Counter
from math import isclose, isfinite
from pathlib import Path
from struct import Struct, unpack_from


GEOMETRY = Path(__file__).resolve().parents[1] / "geometry" / "execution_3stl_mm"
TRIANGLE = Struct("<12fH")
EXPECTED_Y = {
    "tank_with_baffles.stl": (0.0, 80.5),
    "fluid_cavity_before_rotor_cut.stl": (0.1, 80.4),
    "rotor_union.stl": (24.1495, 80.4),
}


def inspect_stl(path):
    data = path.read_bytes()
    if len(data) < 84:
        raise ValueError(f"{path.name}: truncated STL header")
    count = unpack_from("<I", data, 80)[0]
    if count == 0 or len(data) != 84 + count * TRIANGLE.size:
        raise ValueError(f"{path.name}: invalid binary STL triangle count")
    edges = Counter()
    vertices = set()
    planes = Counter()
    for triangle in TRIANGLE.iter_unpack(data[84:]):
        points = tuple(tuple(round(value, 6) for value in triangle[i:i + 3]) for i in (3, 6, 9))
        if not all(isfinite(value) for point in points for value in point) or len(set(points)) != 3:
            raise ValueError(f"{path.name}: invalid triangle vertices")
        vertices.update(points)
        for a, b in zip(points, points[1:] + points[:1]):
            edges[tuple(sorted((a, b)))] += 1
        heights = [point[1] for point in points]
        if max(heights) - min(heights) < 1e-5:
            planes[round(heights[0], 4)] += 1
    if set(edges.values()) != {2}:
        raise ValueError(f"{path.name}: at least one mesh edge does not have exactly two incident triangles")
    bounds = tuple((min(values), max(values)) for values in zip(*vertices))
    return count, bounds, planes


def main():
    for name, expected in EXPECTED_Y.items():
        count, bounds, planes = inspect_stl(GEOMETRY / name)
        if not all(isclose(actual, target, abs_tol=0.002) for actual, target in zip(bounds[1], expected)):
            raise ValueError(f"{name}: unexpected Y bounds {bounds[1]}, expected {expected} mm")
        if any(abs(sum(bounds[axis])) > 0.02 for axis in (0, 2)):
            raise ValueError(f"{name}: unexpected horizontal centre {bounds}")
        if name.startswith("fluid_cavity"):
            if not all(round(height, 4) in planes for height in expected):
                raise ValueError(f"{name}: missing bottom or top plane")
            if not all(isclose(bounds[axis][1] - bounds[axis][0], 80.3, abs_tol=0.02) for axis in (0, 2)):
                raise ValueError(f"{name}: unexpected horizontal diameter")
        print(f"{name}: {count} triangles, X/Y/Z bounds (mm) {bounds}")
    print("Geometry preflight passed. Check wall selections and particle placement in the solver.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        raise SystemExit(str(error))
