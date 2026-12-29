#include "adaptive_gpu_api.h"
#include "adaptive_gpu_test_hook.h"
#include "adaptation.h"
#include "geometric_shape.h"
#include "level_set_build.h"
#include "level_set_build_dispatch.h"
#include "sphinxsys.h"
#include "triangle_mesh_shape.h"

#include <iostream>
#include <string>

using namespace SPH;

namespace
{
SharedPtr<TriangleMeshShapeBrick> make_brick()
{
    return makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "Brick");
}

adaptive_gpu::MeshView mesh_view(TriangleMeshShape &mesh, std::vector<double> &xyz, std::vector<int> &faces)
{
    auto &vertices = mesh.getVertices();
    auto &tris = mesh.getFaces();
    xyz.resize(vertices.size() * 3);
    faces.resize(tris.size() * 3);
    for (size_t i = 0; i < vertices.size(); ++i)
    {
        xyz[3 * i] = static_cast<double>(vertices[i][0]);
        xyz[3 * i + 1] = static_cast<double>(vertices[i][1]);
        xyz[3 * i + 2] = static_cast<double>(vertices[i][2]);
    }
    for (size_t i = 0; i < tris.size(); ++i)
    {
        faces[3 * i] = tris[i][0];
        faces[3 * i + 1] = tris[i][1];
        faces[3 * i + 2] = tris[i][2];
    }
    adaptive_gpu::MeshView view;
    view.vertices = xyz.data();
    view.vertex_count = static_cast<int>(vertices.size());
    view.faces = faces.data();
    view.triangle_count = static_cast<int>(tris.size());
    return view;
}

adaptive_gpu::GridDesc to_grid(const LevelGridDesc &in)
{
    adaptive_gpu::GridDesc g;
    g.level = in.level;
    g.mesh_lower[0] = in.mesh_lower[0];
    g.mesh_lower[1] = in.mesh_lower[1];
    g.mesh_lower[2] = in.mesh_lower[2];
    g.grid_spacing = in.grid_spacing;
    g.data_spacing = in.data_spacing;
    g.buffer_width = in.buffer_width;
    g.all_cells[0] = in.all_cells[0];
    g.all_cells[1] = in.all_cells[1];
    g.all_cells[2] = in.all_cells[2];
    g.boundary_packages = in.boundary_packages;
    return g;
}

int run_gpu_shape()
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, make_brick());
    body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    return 0;
}

void log_point(int point, const char *hit, const char *code, const adaptive_gpu::AllocLedger &before,
               const adaptive_gpu::AllocLedger &after, bool unpublished, bool retry_ok)
{
    std::cout << "fail_inject point=" << point << " hit=" << hit << " code=" << code
              << " live_blocks_before=" << before.live_blocks << " live_bytes_before=" << before.live_bytes
              << " live_blocks_after=" << after.live_blocks << " live_bytes_after=" << after.live_bytes
              << " output_unpublished=" << (unpublished ? 1 : 0) << " retry_ok=" << (retry_ok ? 1 : 0) << "\n";
}
} // namespace

int main()
{
#ifndef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
    std::cerr << "fail_inject requires SPHINXSYS_USE_ADAPTIVE_GPU=ON\n";
    return 1;
#else
    int fails = 0;
    for (int point : {1, 3, 4})
    {
        adaptive_gpu::alloc_ledger_reset();
        adaptive_gpu::set_production_fail_inject(point);
        auto before = adaptive_gpu::alloc_ledger();
        bool unpublished = true;
        std::string code = "none";
        std::string hit = "miss";
        try
        {
            run_gpu_shape();
            unpublished = false;
        }
        catch (const LevelSetBuildError &error)
        {
            code = error.what();
            if (std::string(error.what()).find("injected fail") != std::string::npos)
                hit = "hit";
        }
        catch (const std::exception &error)
        {
            code = error.what();
            if (std::string(error.what()).find("injected fail") != std::string::npos)
                hit = "hit";
        }
        auto after = adaptive_gpu::alloc_ledger();
        adaptive_gpu::set_production_fail_inject(0);
        bool retry_ok = false;
        try
        {
            run_gpu_shape();
            retry_ok = true;
        }
        catch (const std::exception &error)
        {
            std::cerr << "retry failed point=" << point << " " << error.what() << "\n";
        }
        log_point(point, hit.c_str(), code.c_str(), before, after, unpublished, retry_ok);
        if (hit != "hit" || !unpublished || !retry_ok)
            ++fails;
    }

    {
        BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
        SPHSystem system(bounds, 0.25);
        auto brick = make_brick();
        RealBody body(system, brick);
        LevelSetShape &shape = body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
        std::vector<LevelGridDesc> levels;
        collectLevelGridDescs(shape.getLevelSet(), levels);
        HostCoarseLevelView host_coarse = extractCoarseLevelView(shape.getLevelSet(), 0);
        std::vector<double> xyz;
        std::vector<int> faces;
        adaptive_gpu::MeshView view = mesh_view(*brick, xyz, faces);
        adaptive_gpu::GridDesc grid = to_grid(levels[0]);
        adaptive_gpu::CoarseView coarse;
        coarse.grid = to_grid(host_coarse.grid);
        coarse.cell_package_index.assign(host_coarse.cell_package_index.begin(), host_coarse.cell_package_index.end());
        coarse.package_role = host_coarse.package_role;
        coarse.package_phi.assign(host_coarse.package_phi.begin(), host_coarse.package_phi.end());

        adaptive_gpu::alloc_ledger_reset();
        adaptive_gpu::set_production_fail_inject(2);
        auto before = adaptive_gpu::alloc_ledger();
        adaptive_gpu::HostBand out;
        adaptive_gpu::Status status = adaptive_gpu::build(view, &grid, 1, &coarse, out);
        auto after = adaptive_gpu::alloc_ledger();
        bool unpublished = out.levels.empty();
        bool hit = !status.ok() && status.message.find("injected fail") != std::string::npos;
        adaptive_gpu::set_production_fail_inject(0);
        adaptive_gpu::HostBand retry;
        adaptive_gpu::Status retry_status = adaptive_gpu::build(view, &grid, 1, &coarse, retry);
        bool retry_ok = retry_status.ok() && !retry.levels.empty();
        log_point(2, hit ? "hit" : "miss", status.message.c_str(), before, after, unpublished, retry_ok);
        if (!hit || !unpublished || !retry_ok)
            ++fails;
    }

    adaptive_gpu::prepare_trace_reset();
    {
        BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
        SPHSystem system(bounds, 0.25);
        RealBody body(system, make_brick());
        body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    }
    auto one = adaptive_gpu::prepare_trace();
    std::cout << "observe default_gpu public_builds=" << one.public_builds
              << " table_prepares=" << one.table_prepares << " tree_prepares=" << one.tree_prepares
              << " tree_h=" << one.last_tree_h << "\n";
    adaptive_gpu::prepare_trace_reset();
    {
        BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
        SPHSystem system(bounds, 0.25);
        RealBody body(system, make_brick());
        body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 3);
        body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    }
    auto four = adaptive_gpu::prepare_trace();
    std::cout << "observe four_level public_builds=" << four.public_builds
              << " table_prepares=" << four.table_prepares << " tree_prepares=" << four.tree_prepares
              << " tree_h=" << four.last_tree_h << "\n";
    return fails;
#endif
}
