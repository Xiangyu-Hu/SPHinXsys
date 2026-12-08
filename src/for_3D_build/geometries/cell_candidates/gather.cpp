#include "gather.h"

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

} // namespace

void gather_core_queries(const EigenCandidates &eigen, const CoreClassification &cores, const SearchRegions &regions,
                         QueryCandidates &query) {
    const Grid &grid = eigen.grid;
    query.grid = grid;
    query.triangles.assign(grid.cell_number(), {});
    query.coverage.assign(grid.cell_number(), {});
    for_each_cell(grid, [&](int ix, int iy, int iz) {
        const std::size_t cell = grid.linear_cell(ix, iy, iz);
        const std::vector<CellOffset> *offsets = nullptr;
        if (eigen.is_seed[cell]) {
            offsets = &regions.region_i;
        } else if (cores.is_core[cell]) {
            offsets = &regions.region_iii;
        }
        if (offsets == nullptr) {
            return;
        }
        CoreCoverage &coverage = query.coverage[cell];
        coverage.seeds = seeds_along_offsets(eigen, ix, iy, iz, *offsets, &coverage.checked);
        query.triangles[cell] = triangles_from_seeds(eigen, coverage.seeds);
    });
}

} // namespace cell_detail
