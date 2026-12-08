#include "core_c2.h"

#include "gather.h"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace cell_detail {
namespace {

template <typename Visit>
void for_each_cell(const Grid &grid, const Visit &visit) {
    for (int ix = 0; ix < grid.cell_count[0]; ++ix) {
        for (int iy = 0; iy < grid.cell_count[1]; ++iy) {
            for (int iz = 0; iz < grid.cell_count[2]; ++iz) {
                visit(ix, iy, iz);
            }
        }
    }
}

bool neighbor_is_core(const Grid &grid, const std::vector<char> &is_core, int ix, int iy, int iz) {
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                if (dx == 0 && dy == 0 && dz == 0) {
                    continue;
                }
                const int nx = ix + dx;
                const int ny = iy + dy;
                const int nz = iz + dz;
                if (grid.contains_cell(nx, ny, nz) && is_core[grid.linear_cell(nx, ny, nz)]) {
                    return true;
                }
            }
        }
    }
    return false;
}

} // namespace

CoreClassification CoreC2::classify(const Mesh &mesh, const EigenCandidates &eigen,
                                    const SearchRegions &regions) const {
    const Grid &grid = eigen.grid;
    const double threshold2 = grid.grid_spacing * grid.grid_spacing;
    const std::size_t cell_number = grid.cell_number();
    CoreClassification cores;
    cores.is_core = eigen.is_seed;
    cores.center_distance.assign(cell_number, std::numeric_limits<double>::infinity());

    for_each_cell(grid, [&](int ix, int iy, int iz) {
        const std::size_t cell = grid.linear_cell(ix, iy, iz);
        if (eigen.is_seed[cell]) {
            return;
        }
        ++cores.center_queries;
        const std::vector<int> seeds = seeds_along_offsets(eigen, ix, iy, iz, regions.region_ii, nullptr);
        const double best2 = min_triangle_distance2(mesh, triangles_from_seeds(eigen, seeds), cell_center(grid, ix, iy, iz));
        if (best2 < threshold2) {
            cores.is_core[cell] = 1;
            cores.center_distance[cell] = std::sqrt(best2);
        }
    });
    return cores;
}

void expand_inner_ring(const Grid &grid, CoreClassification &cores) {
    cores.is_inner.assign(grid.cell_number(), 0);
    for_each_cell(grid, [&](int ix, int iy, int iz) {
        const std::size_t cell = grid.linear_cell(ix, iy, iz);
        if (!cores.is_core[cell] && neighbor_is_core(grid, cores.is_core, ix, iy, iz)) {
            cores.is_inner[cell] = 1;
        }
    });
}

void fill_seed_distance_bounds(const Mesh &mesh, const EigenCandidates &eigen, CoreClassification &cores) {
    const Grid &grid = eigen.grid;
        if (cores.center_distance.size() != grid.cell_number()) {
        cores.center_distance.assign(grid.cell_number(), std::numeric_limits<double>::infinity());
    }
    for_each_cell(grid, [&](int ix, int iy, int iz) {
        const std::size_t cell = grid.linear_cell(ix, iy, iz);
        if (!eigen.is_seed[cell]) {
            return;
        }
        const double best2 = min_triangle_distance2(mesh, eigen.triangles[cell], cell_center(grid, ix, iy, iz));
        if (!std::isfinite(best2)) {
            throw std::runtime_error("种子没有候选三角形");
        }
        cores.center_distance[cell] = std::sqrt(best2);
    });
}

} // namespace cell_detail
