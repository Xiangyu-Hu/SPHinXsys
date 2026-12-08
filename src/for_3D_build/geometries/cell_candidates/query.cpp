#include "query.h"

#include <map>
#include <stdexcept>
#include <vector>

namespace cell_detail {

std::size_t coarse_linear_cell(const QueryCandidates &candidates, const Vec3 &point) {
    int ix = 0;
    int iy = 0;
    int iz = 0;
    cell_from_position(candidates.grid, point, ix, iy, iz);
    return candidates.grid.linear_cell(ix, iy, iz);
}

const std::vector<int> &candidate_triangles(const QueryCandidates &candidates, const Vec3 &point) {
    return candidates.triangles.at(coarse_linear_cell(candidates, point));
}

double signed_phi_on_triangles(const Mesh &mesh, const PseudonormalField &field, const std::vector<int> &triangles,
                               const Vec3 &point) {
    if (triangles.empty()) {
        throw std::runtime_error("查询点所在的最粗层格子没有候选三角形");
    }
    double best2 = 0.0;
    int best = -1;
    TriangleFeature feature = TriangleFeature::Face;
    bool found = false;
    for (const int triangle : triangles) {
        const std::array<int, 3> &face = mesh.faces[static_cast<std::size_t>(triangle)];
        const TriangleHit hit =
            closest_on_triangle(point, mesh.vertices[static_cast<std::size_t>(face[0])],
                                mesh.vertices[static_cast<std::size_t>(face[1])],
                                mesh.vertices[static_cast<std::size_t>(face[2])]);
        if (!found || hit.dist2 < best2) {
            found = true;
            best2 = hit.dist2;
            best = triangle;
            feature = hit.feature;
        }
    }
    return signed_distance_from_hit(field, mesh, point, best, feature, best2);
}

void signed_phi_grouped(const Mesh &mesh, const PseudonormalField &field, const QueryCandidates &candidates,
                        const Vec3 *points, double *phi, std::size_t count, std::uint64_t &queries) {
    std::map<std::size_t, std::vector<std::size_t>> groups;
    for (std::size_t index = 0; index < count; ++index) {
        groups[coarse_linear_cell(candidates, points[index])].push_back(index);
    }
    for (const auto &group : groups) {
        const std::vector<int> &triangles = candidates.triangles.at(group.first);
        for (const std::size_t index : group.second) {
            phi[index] = signed_phi_on_triangles(mesh, field, triangles, points[index]);
            ++queries;
        }
    }
}

} // namespace cell_detail
