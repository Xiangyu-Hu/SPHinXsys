#include "level_set_build.h"
#include "sphinxsys.h"
#include "triangle_mesh_shape.h"

#include <iostream>

#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
#include "adaptive_gpu_api.h"
#include "adaptive_gpu_test_hook.h"
#include "kokkos_external_session.h"
#endif

using namespace SPH;

int build_once()
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "Brick"));
    LevelSetShape &shape = body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    return shape.getLevelSet().probeSignedDistance(Vec3d::Zero()) < 0.0 ? 0 : 1;
}

int main()
{
#ifndef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
    try
    {
        build_once();
        return 1;
    }
    catch (const LevelSetBuildError &error)
    {
        return error.code() == LevelSetBuildErrorCode::NotCompiled ? 0 : 1;
    }
#else
    adaptive_gpu_test::kokkos_external_initialize();
    if (build_once() != 0 || build_once() != 0)
    {
        std::cerr << "external runtime builds failed\n";
        return 1;
    }
    auto stats = adaptive_gpu::runtime_stats();
    adaptive_gpu::runtime_shutdown_owned();
    if (!adaptive_gpu_test::kokkos_external_is_initialized())
    {
        std::cerr << "backend finalized an externally owned Kokkos runtime\n";
        return 1;
    }
    int sum = adaptive_gpu_test::kokkos_external_reduce_sum();
    std::cout << "initialize_count=" << stats.initialize_count << "\n";
    std::cout << "borrowed_external=" << stats.borrowed_external << "\n";
    std::cout << "finalize_count=" << adaptive_gpu::runtime_stats().finalize_count << "\n";
    std::cout << "external_sum=" << sum << "\n";
    adaptive_gpu_test::kokkos_external_finalize();
    try
    {
        build_once();
        std::cerr << "build after external finalize should fail\n";
        return 1;
    }
    catch (const LevelSetBuildError &error)
    {
        if (error.code() != LevelSetBuildErrorCode::RuntimeFinalized)
        {
            std::cerr << "unexpected post-finalize error\n";
            return 1;
        }
    }
    return (stats.initialize_count == 0 && stats.borrowed_external == 1 && sum == 28) ? 0 : 1;
#endif
}
