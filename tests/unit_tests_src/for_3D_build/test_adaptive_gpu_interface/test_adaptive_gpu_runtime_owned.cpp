#include "geometric_shape.h"
#include "level_set_build.h"
#include "sphinxsys.h"
#include "triangle_mesh_shape.h"

#include <iostream>

#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
#include "adaptive_gpu_api.h"
#include "adaptive_gpu_test_hook.h"
#endif

using namespace SPH;

int fail(const std::string &msg)
{
    std::cerr << msg << "\n";
    return 1;
}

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
        return fail("OFF build should reject GPU request");
    }
    catch (const LevelSetBuildError &error)
    {
        return error.code() == LevelSetBuildErrorCode::NotCompiled ? 0 : 1;
    }
#else
    try
    {
        if (build_once() != 0)
            return fail("first owned build failed");
    }
    catch (const LevelSetBuildError &error)
    {
        return fail(std::string("first owned build failed: ") + error.what());
    }
    auto after_first = adaptive_gpu::runtime_stats();
    if (build_once() != 0)
        return fail("second owned build failed");
    auto after_second = adaptive_gpu::runtime_stats();
    if (after_second.initialize_count != 1)
        return fail("owned runtime initialized more than once");
    if (after_second.acquire_count < after_first.acquire_count + 1)
        return fail("second build did not acquire runtime");

    bool failed = false;
    try
    {
        BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
        SPHSystem system(bounds, 0.25);
        RealBody body(system, std::make_shared<GeometricShapeBox>(Transform(Vec3d::Zero()), Vec3d(0.4, 0.4, 0.4), "Box"));
        body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    }
    catch (const LevelSetBuildError &)
    {
        failed = true;
    }
    if (!failed)
        return fail("unsupported shape did not throw");

    if (build_once() != 0)
        return fail("retry after failure failed");

    adaptive_gpu::runtime_shutdown_owned();
    auto done = adaptive_gpu::runtime_stats();
    std::cout << "initialize_count=" << done.initialize_count << "\n";
    std::cout << "finalize_count=" << done.finalize_count << "\n";
    std::cout << "acquire_count=" << done.acquire_count << "\n";
    std::cout << "release_count=" << done.release_count << "\n";
    std::cout << "finalized=" << done.finalized << "\n";
    if (done.finalize_count != 1 || done.finalized != 1)
        return fail("owned runtime was not finalized once");

    try
    {
        build_once();
        return fail("build after finalize should fail");
    }
    catch (const LevelSetBuildError &error)
    {
        if (error.code() != LevelSetBuildErrorCode::RuntimeFinalized)
            return fail("unexpected post-finalize error");
    }
    return 0;
#endif
}
