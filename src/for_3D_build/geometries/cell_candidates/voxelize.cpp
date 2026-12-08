#include "voxelize.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace cell_detail {
namespace {

double dot(Vec3 a, Vec3 b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec3 cross(Vec3 a, Vec3 b) {
    return make_vec3(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]);
}

bool separated(double p0, double p1, double p2, double radius) {
    double lower = p0;
    double upper = p0;
    if (p1 < lower) {
        lower = p1;
    }
    if (p1 > upper) {
        upper = p1;
    }
    if (p2 < lower) {
        lower = p2;
    }
    if (p2 > upper) {
        upper = p2;
    }
    return lower > radius || upper < -radius;
}

bool edge_separates(Vec3 v0, Vec3 v1, Vec3 v2, Vec3 edge, Vec3 half) {
    if (separated(v0[2] * edge[1] - v0[1] * edge[2], v1[2] * edge[1] - v1[1] * edge[2],
                  v2[2] * edge[1] - v2[1] * edge[2], half[1] * std::abs(edge[2]) + half[2] * std::abs(edge[1]))) {
        return true;
    }
    if (separated(v0[0] * edge[2] - v0[2] * edge[0], v1[0] * edge[2] - v1[2] * edge[0],
                  v2[0] * edge[2] - v2[2] * edge[0], half[0] * std::abs(edge[2]) + half[2] * std::abs(edge[0]))) {
        return true;
    }
    if (separated(v0[1] * edge[0] - v0[0] * edge[1], v1[1] * edge[0] - v1[0] * edge[1],
                  v2[1] * edge[0] - v2[0] * edge[1], half[0] * std::abs(edge[1]) + half[1] * std::abs(edge[0]))) {
        return true;
    }
    return false;
}

double axis_min(double a, double b, double c) {
    double value = a;
    if (b < value) {
        value = b;
    }
    if (c < value) {
        value = c;
    }
    return value;
}

double axis_max(double a, double b, double c) {
    double value = a;
    if (b > value) {
        value = b;
    }
    if (c > value) {
        value = c;
    }
    return value;
}

// 闭合相交：只有严格分离才算不相交，贴在面上仍算相交。
bool triangle_hits_cell(Vec3 a, Vec3 b, Vec3 c, Vec3 box_min, Vec3 box_max) {
    const Vec3 center = (box_min + box_max) * 0.5;
    const Vec3 half = (box_max - box_min) * 0.5;
    a = a - center;
    b = b - center;
    c = c - center;
    const Vec3 edge_ab = b - a;
    const Vec3 edge_bc = c - b;
    const Vec3 edge_ca = a - c;
    if (edge_separates(a, b, c, edge_ab, half) || edge_separates(a, b, c, edge_bc, half) ||
        edge_separates(a, b, c, edge_ca, half)) {
        return false;
    }
    if (axis_max(a[0], b[0], c[0]) < -half[0] || axis_min(a[0], b[0], c[0]) > half[0]) {
        return false;
    }
    if (axis_max(a[1], b[1], c[1]) < -half[1] || axis_min(a[1], b[1], c[1]) > half[1]) {
        return false;
    }
    if (axis_max(a[2], b[2], c[2]) < -half[2] || axis_min(a[2], b[2], c[2]) > half[2]) {
        return false;
    }
    const Vec3 normal = cross(edge_ab, edge_bc);
    const double projection = dot(normal, a);
    const double radius = half[0] * std::abs(normal[0]) + half[1] * std::abs(normal[1]) + half[2] * std::abs(normal[2]);
    return !(std::abs(projection) > radius);
}

void sort_unique(std::vector<int> &ids) {
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
}

} // namespace

EigenCandidates voxelize(const Mesh &mesh, const Grid &grid) {
    EigenCandidates candidates;
    candidates.grid = grid;
    const std::size_t cell_number = grid.cell_number();
    candidates.is_seed.assign(cell_number, 0);
    candidates.triangles.assign(cell_number, {});
    const double spacing = grid.grid_spacing;
    const double pad = 1e-8 * spacing;

    for (std::size_t triangle_index = 0; triangle_index < mesh.faces.size(); ++triangle_index) {
        const std::array<int, 3> &face = mesh.faces[triangle_index];
        const Vec3 vertex[3] = {mesh.vertices[static_cast<std::size_t>(face[0])],
                                mesh.vertices[static_cast<std::size_t>(face[1])],
                                mesh.vertices[static_cast<std::size_t>(face[2])]};
        double lower[3] = {vertex[0][0], vertex[0][1], vertex[0][2]};
        double upper[3] = {vertex[0][0], vertex[0][1], vertex[0][2]};
        for (int point = 1; point < 3; ++point) {
            for (int axis = 0; axis < 3; ++axis) {
                lower[axis] = std::min(lower[axis], vertex[point][axis]);
                upper[axis] = std::max(upper[axis], vertex[point][axis]);
            }
        }
        int index_min[3];
        int index_max[3];
        for (int axis = 0; axis < 3; ++axis) {
            const double origin = grid.mesh_lower[axis];
            index_min[axis] = static_cast<int>(std::ceil((lower[axis] - pad - origin) / spacing)) - 1;
            index_max[axis] = static_cast<int>(std::floor((upper[axis] + pad - origin) / spacing));
            index_min[axis] = std::max(0, index_min[axis]);
            index_max[axis] = std::min(grid.cell_count[axis] - 1, index_max[axis]);
        }
        if (index_min[0] > index_max[0] || index_min[1] > index_max[1] || index_min[2] > index_max[2]) {
            continue;
        }
        for (int ix = index_min[0]; ix <= index_max[0]; ++ix) {
            for (int iy = index_min[1]; iy <= index_max[1]; ++iy) {
                for (int iz = index_min[2]; iz <= index_max[2]; ++iz) {
                    const Vec3 box_min = cell_lower_corner(grid, ix, iy, iz);
                    const Vec3 box_max = box_min + make_vec3(spacing, spacing, spacing);
                    if (!triangle_hits_cell(vertex[0], vertex[1], vertex[2], box_min, box_max)) {
                        continue;
                    }
                    const std::size_t cell = grid.linear_cell(ix, iy, iz);
                    candidates.triangles[cell].push_back(static_cast<int>(triangle_index));
                    candidates.is_seed[cell] = 1;
                }
            }
        }
    }

    for (std::size_t cell = 0; cell < cell_number; ++cell) {
        if (candidates.is_seed[cell]) {
            sort_unique(candidates.triangles[cell]);
        }
    }
    return candidates;
}

} // namespace cell_detail
