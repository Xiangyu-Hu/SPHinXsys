#include "adaptive_gpu_api.h"
#include "adaptive_gpu_runtime.cuh"
#include "adaptive_gpu_validate.h"

#include "impl/device_memory.hpp"
#include "impl/host_band.hpp"
#include "impl/build_diag.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{
namespace
{
Mesh mesh_from_view(const MeshView &view)
{
    Mesh mesh;
    mesh.vertices.resize(static_cast<size_t>(view.vertex_count));
    mesh.faces.resize(static_cast<size_t>(view.triangle_count));
    mesh.lower = make_vec3(view.vertices[0], view.vertices[1], view.vertices[2]);
    mesh.upper = mesh.lower;
    for (int i = 0; i < view.vertex_count; ++i)
    {
        mesh.vertices[static_cast<size_t>(i)] =
            make_vec3(view.vertices[3 * i], view.vertices[3 * i + 1], view.vertices[3 * i + 2]);
        for (int a = 0; a < 3; ++a)
        {
            mesh.lower[a] = std::min(mesh.lower[a], mesh.vertices[static_cast<size_t>(i)][a]);
            mesh.upper[a] = std::max(mesh.upper[a], mesh.vertices[static_cast<size_t>(i)][a]);
        }
    }
    for (int i = 0; i < view.triangle_count; ++i)
    {
        mesh.faces[static_cast<size_t>(i)] = {view.faces[3 * i], view.faces[3 * i + 1], view.faces[3 * i + 2]};
    }
    return mesh;
}

FrameworkGrid to_framework_grid(const GridDesc &grid)
{
    FrameworkGrid out;
    out.level = grid.level;
    out.mesh_lower[0] = grid.mesh_lower[0];
    out.mesh_lower[1] = grid.mesh_lower[1];
    out.mesh_lower[2] = grid.mesh_lower[2];
    out.grid_spacing = grid.grid_spacing;
    out.data_spacing = grid.data_spacing;
    out.buffer_width = grid.buffer_width;
    out.all_cells[0] = grid.all_cells[0];
    out.all_cells[1] = grid.all_cells[1];
    out.all_cells[2] = grid.all_cells[2];
    return out;
}

void fill_host_band(const DeviceHostBand &src, const GridDesc *levels, HostBand &out)
{
    out.levels.resize(src.levels.size());
    for (size_t i = 0; i < src.levels.size(); ++i)
    {
        const auto &in = src.levels[i];
        LevelResult &level = out.levels[i];
        level.grid = levels[i];
        level.cell_far_sign = in.cell_far_sign;
        for (const auto &pkg : in.packages)
        {
            ActivePackage host;
            host.cell[0] = pkg.cell[0];
            host.cell[1] = pkg.cell[1];
            host.cell[2] = pkg.cell[2];
            host.role = pkg.role;
            for (int s = 0; s < 64; ++s)
            {
                host.phi[s] = pkg.phi[s];
                host.near_id[s] = pkg.near_id[s];
            }
            level.packages.push_back(host);
        }
        level.coarse_state_for_finer.grid = levels[i];
        level.coarse_state_for_finer.cell_package_index = in.coarse_cell_package_index;
        level.coarse_state_for_finer.package_role = in.coarse_package_role;
        level.coarse_state_for_finer.package_phi = in.coarse_package_phi;
    }
}
} // namespace

Status build(const MeshView &mesh, const GridDesc *levels, int level_count,
             const CoarseView *external_coarse, HostBand &out)
{
    out = {};
    if (mesh.vertex_count <= 0 || mesh.triangle_count <= 0 || mesh.vertices == nullptr || mesh.faces == nullptr)
    {
        return {StatusCode::InvalidInput, "Mesh view is empty."};
    }
    if (levels == nullptr || level_count <= 0)
    {
        return {StatusCode::InvalidInput, "Level descriptions are missing."};
    }
    for (int i = 0; i < level_count; ++i)
    {
        Status grid = validate_grid_desc(levels[i], i);
        if (!grid.ok())
            return grid;
    }
    if (external_coarse != nullptr)
    {
        Status coarse = validate_coarse_view(*external_coarse, "external_coarse");
        if (!coarse.ok())
            return coarse;
    }

    Status acquired = runtime_acquire();
    if (!acquired.ok())
        return acquired;
    struct RuntimeGuard
    {
        ~RuntimeGuard() { runtime_release(); }
    } runtime_guard;
    detail::on_public_build();
    host_band_stats_reset();

    BandResident resident{};
    struct ResidentGuard
    {
        BandResident *resident = nullptr;
        ~ResidentGuard()
        {
            if (resident != nullptr)
            {
                free_band_resident(*resident);
            }
        }
    } resident_guard{&resident};
    BandBuildReport report;
    std::string err;
    Mesh lab_mesh = mesh_from_view(mesh);
    if (!prepare_center_bvh(lab_mesh, resident, report, err))
    {
        return {StatusCode::BuildFailed, err};
    }
    SourceGrid source;
    source.origin = lab_mesh.lower;
    source.h = external_coarse != nullptr ? external_coarse->grid.grid_spacing : levels[0].grid_spacing;
    constexpr int kInitialMaxPkg = 1024;
    if (!prepare_adaptive_tree(lab_mesh, source, kInitialMaxPkg, resident, report, err))
    {
        return {StatusCode::BuildFailed, err};
    }

    std::vector<FrameworkGrid> grids(static_cast<size_t>(level_count));
    for (int i = 0; i < level_count; ++i)
        grids[static_cast<size_t>(i)] = to_framework_grid(levels[i]);

    HostCoarse coarse_storage;
    const HostCoarse *coarse_ptr = nullptr;
    if (external_coarse != nullptr)
    {
        coarse_storage.grid = to_framework_grid(external_coarse->grid);
        coarse_storage.cell_package_index = external_coarse->cell_package_index.data();
        coarse_storage.map_length = static_cast<int>(external_coarse->cell_package_index.size());
        coarse_storage.package_role = external_coarse->package_role.data();
        coarse_storage.package_count = static_cast<int>(external_coarse->package_role.size());
        coarse_storage.package_phi = external_coarse->package_phi.data();
        coarse_storage.phi_length = static_cast<int>(external_coarse->package_phi.size());
        coarse_ptr = &coarse_storage;
    }

    DeviceHostBand built;
    const bool ok = build_host_band(
        resident, lab_mesh, grids.data(), level_count, coarse_ptr, built, report, err);
    if (!ok)
    {
        out = {};
        return {StatusCode::BuildFailed, err};
    }
    fill_host_band(built, levels, out);
    Status checked = validate_host_band(out, levels, level_count, external_coarse);
    if (!checked.ok())
    {
        out = {};
        return checked;
    }
    return {};
}
} // namespace adaptive_gpu
} // namespace SPH
