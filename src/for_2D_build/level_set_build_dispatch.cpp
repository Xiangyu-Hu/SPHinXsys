#include "level_set_build_dispatch.h"

#include "base_geometry.h"
#include "sparse_mesh_field.h"

namespace SPH
{
void collectLevelGridDescs(SparseMeshField<4> &mesh_field, std::vector<LevelGridDesc> &levels)
{
    levels.clear();
    for (UnsignedInt level = 0; level < mesh_field.ResolutionLevels(); ++level)
    {
        auto &mesh = mesh_field.getMesh(level);
        LevelGridDesc desc;
        desc.level = static_cast<int>(level);
        desc.grid_spacing = mesh.GridSpacing();
        desc.data_spacing = mesh.DataSpacing();
        desc.buffer_width = static_cast<int>(mesh.BufferWidth());
        desc.boundary_packages = static_cast<int>(mesh_field.NumBoundaryPackages());
        Arrayi cells = mesh.AllCells();
        desc.all_cells[0] = cells[0];
        desc.all_cells[1] = cells[1];
        desc.all_cells[2] = 1;
        desc.mesh_lower[0] = mesh.MeshLowerBound()[0];
        desc.mesh_lower[1] = mesh.MeshLowerBound()[1];
        desc.mesh_lower[2] = 0;
        levels.push_back(desc);
    }
}

HostCoarseLevelView extractCoarseLevelView(SparseMeshField<4> &, UnsignedInt)
{
    throw LevelSetBuildError(LevelSetBuildErrorCode::UnsupportedShape,
                             "Adaptive GPU Level Set is not available in 2D.");
}

void validateHostLevelSetBand(const HostLevelSetBand &, const std::vector<LevelGridDesc> &)
{
    throw LevelSetBuildError(LevelSetBuildErrorCode::UnsupportedShape,
                             "Adaptive GPU Level Set is not available in 2D.");
}

HostLevelSetBand buildAdaptiveGpuLevelSetBand(
    Shape &, const std::vector<LevelGridDesc> &, const HostCoarseLevelView *)
{
    throw LevelSetBuildError(LevelSetBuildErrorCode::UnsupportedShape,
                             "Adaptive GPU Level Set requires a 3D triangle mesh.");
}
} // namespace SPH
