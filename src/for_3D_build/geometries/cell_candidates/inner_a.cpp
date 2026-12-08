#include "inner_a.h"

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

InnerFillStats record_inner_lists(const CoreClassification &cores, QueryCandidates &query) {
    InnerFillStats stats;
    const std::size_t cell_number = query.triangles.size();
    for (std::size_t cell = 0; cell < cell_number; ++cell) {
        if (!cores.is_inner[cell]) {
            continue;
        }
        const int count = static_cast<int>(query.triangles[cell].size());
        stats.triangles += static_cast<std::uint64_t>(count);
        if (count > stats.max_triangles) {
            stats.max_triangles = count;
        }
    }
    return stats;
}

} // namespace

InnerFillStats InnerA::fill(const Mesh &, const EigenCandidates &eigen, const CoreClassification &cores,
                            const SearchRegions &regions, QueryCandidates &query) const {
    const Grid &grid = eigen.grid;
    for_each_cell(grid, [&](int ix, int iy, int iz) {
        const std::size_t cell = grid.linear_cell(ix, iy, iz);
        if (!cores.is_inner[cell]) {
            return;
        }
        const std::vector<int> seeds = seeds_along_offsets(eigen, ix, iy, iz, regions.region_iv, nullptr);
        query.triangles[cell] = triangles_from_seeds(eigen, seeds);
    });
    return record_inner_lists(cores, query);
}

} // namespace cell_detail
