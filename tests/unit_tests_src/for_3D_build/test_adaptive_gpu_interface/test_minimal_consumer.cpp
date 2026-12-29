#include "geometric_shape.h"
#include "level_set_build.h"
#include "sphinxsys.h"
#include "triangle_mesh_shape.h"

#include <iostream>

using namespace SPH;

int main()
{
    BoundingBoxd bounds(Vec3d(-1.0, -1.0, -1.0), Vec3d(1.0, 1.0, 1.0));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, std::make_shared<GeometricShapeBox>(Transform(Vec3d::Zero()), Vec3d(0.4, 0.4, 0.4), "Box"));
    LevelSetShape &level_set = body.defineBodyLevelSetShape();
    Real phi = level_set.getLevelSet().probeSignedDistance(Vec3d::Zero());
    std::cout << "minimal_consumer_phi=" << phi << "\n";
    if (phi >= 0.0)
        return 1;

    RealBody brick(system, std::make_shared<TriangleMeshShapeBrick>(Vec3d(0.4, 0.4, 0.4), 1, Vec3d::Zero(), "Brick"));
    try
    {
        LevelSetShape &gpu = brick.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
        Real gpu_phi = gpu.getLevelSet().probeSignedDistance(Vec3d::Zero());
        std::cout << "minimal_consumer_gpu_phi=" << gpu_phi << "\n";
        return gpu_phi < 0.0 ? 0 : 1;
    }
    catch (const LevelSetBuildError &error)
    {
        std::cout << "minimal_consumer_gpu=" << levelSetBuildErrorCodeName(error.code()) << "\n";
#ifdef SPHINXSYS_HAS_ADAPTIVE_GPU
        return error.code() == LevelSetBuildErrorCode::NoDevice ? 0 : 1;
#else
        return error.code() == LevelSetBuildErrorCode::NotCompiled ? 0 : 1;
#endif
    }
}
