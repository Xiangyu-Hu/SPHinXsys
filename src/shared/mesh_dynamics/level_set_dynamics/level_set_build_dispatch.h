#ifndef LEVEL_SET_BUILD_DISPATCH_H
#define LEVEL_SET_BUILD_DISPATCH_H

#include "level_set_build.h"
#include "sparse_mesh_field.h"

namespace SPH
{
class Shape;

HostLevelSetBand buildAdaptiveGpuLevelSetBand(
    Shape &shape, const std::vector<LevelGridDesc> &levels,
    const HostCoarseLevelView *external_coarse);

void collectLevelGridDescs(SparseMeshField<4> &mesh_field, std::vector<LevelGridDesc> &levels);
HostCoarseLevelView extractCoarseLevelView(SparseMeshField<4> &mesh_field, UnsignedInt coarse_level);
void validateHostLevelSetBand(const HostLevelSetBand &band, const std::vector<LevelGridDesc> &levels);
} // namespace SPH
#endif
