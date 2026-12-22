#pragma once

#include "cell_detail_classify.hpp"
#include "cell_detail_point_triangle.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace cell_detail {

// 一个核心格子实际检查过的偏移。空位置也记在 checked 里，供版本 B 继承。
struct CoreCoverage {
    std::vector<int> seeds;
    std::vector<CellOffset> checked;
};

// 最粗层查询候选。triangles 在内部包策略填完之后对所有层只读。
struct QueryCandidates {
    Grid grid;
    std::vector<std::vector<int>> triangles;
    std::vector<CoreCoverage> coverage;
};

inline void sort_unique_ids(std::vector<int> &ids) {
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
}

inline std::vector<int> seeds_along_offsets(const EigenCandidates &eigen, int ix, int iy, int iz,
                                            const std::vector<CellOffset> &offsets, std::vector<CellOffset> *checked) {
    const Grid &grid = eigen.grid;
    std::vector<int> seeds;
    for (const CellOffset &offset : offsets) {
        const int nx = ix + offset.dx;
        const int ny = iy + offset.dy;
        const int nz = iz + offset.dz;
        if (!grid.contains_cell(nx, ny, nz)) {
            continue;
        }
        if (checked != nullptr) {
            checked->push_back(offset);
        }
        const std::size_t cell = grid.linear_cell(nx, ny, nz);
        if (eigen.is_seed[cell]) {
            seeds.push_back(static_cast<int>(cell));
        }
    }
    sort_unique_ids(seeds);
    return seeds;
}

inline std::vector<int> triangles_from_seeds(const EigenCandidates &eigen, const std::vector<int> &seeds) {
    std::vector<int> triangles;
    for (const int seed : seeds) {
        const std::vector<int> &ids = eigen.triangles[static_cast<std::size_t>(seed)];
        triangles.insert(triangles.end(), ids.begin(), ids.end());
    }
    sort_unique_ids(triangles);
    return triangles;
}

inline double min_triangle_distance2(const Mesh &mesh, const std::vector<int> &triangles, const Vec3 &point) {
    double best2 = std::numeric_limits<double>::infinity();
    for (const int triangle : triangles) {
        const std::array<int, 3> &face = mesh.faces[static_cast<std::size_t>(triangle)];
        const TriangleHit hit = closest_on_triangle(point, mesh.vertices[static_cast<std::size_t>(face[0])],
                                                    mesh.vertices[static_cast<std::size_t>(face[1])],
                                                    mesh.vertices[static_cast<std::size_t>(face[2])]);
        if (hit.dist2 < best2) {
            best2 = hit.dist2;
        }
    }
    return best2;
}

// 种子用区域 I，其余核心用区域 III。内部包留给另一个槽。
void gather_core_queries(const EigenCandidates &eigen, const CoreClassification &cores, const SearchRegions &regions,
                         QueryCandidates &query);

} // namespace cell_detail
