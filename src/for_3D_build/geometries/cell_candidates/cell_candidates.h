#pragma once

#include "base_geometry.h"

#include <array>
#include <memory>

namespace SPH
{

/**
 * @class CellCandidateSet
 * @brief Coarse-grid triangle lists for the narrow-band level set.
 * The grid is the SPH coarsest mesh: same origin, spacing and cell counts.
 */
class CellCandidateSet : public CoarseCellCandidates
{
  public:
    CellCandidateSet();
    ~CellCandidateSet() override;

    void build(const StdVec<std::array<Real, 3>> &vertices, const StdVec<std::array<int, 3>> &faces,
               const Vecd &mesh_lower, Real grid_spacing, const Arrayi &all_cells, bool use_device);

    Real signedDistance(const Vecd &point) const override;
    bool isCoarseCore(const Arrayi &cell_index) const override;
    bool prefersBatch() const override;
    void queryBatch(const Vecd *points, Real *phi, std::size_t count) const override;
    void queryCenters(const Vecd *points, Real *phi, std::size_t count) const override;

  private:
    struct Storage;
    std::unique_ptr<Storage> storage_;

    void buildHost(const StdVec<std::array<Real, 3>> &vertices, const StdVec<std::array<int, 3>> &faces,
                   const Vecd &mesh_lower, Real grid_spacing, const Arrayi &all_cells);
    void queryDevice(const Vecd *points, Real *phi, std::size_t count, bool tiled) const;
};

} // namespace SPH
