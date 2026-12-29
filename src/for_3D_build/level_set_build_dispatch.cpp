#include "level_set_build_dispatch.h"

#include "base_geometry.h"
#include "sparse_mesh_field.h"
#include "triangle_mesh_shape.h"

#include <cmath>
#include <string>
#include <unordered_set>

#if defined(SPHINXSYS_HAS_ADAPTIVE_GPU)
#include "adaptive_gpu_api.h"
#include "adaptive_gpu_validate.h"
#endif

namespace SPH
{
#if defined(SPHINXSYS_HAS_ADAPTIVE_GPU)
namespace
{
LevelSetBuildErrorCode mapCode(adaptive_gpu::StatusCode code)
{
    switch (code)
    {
    case adaptive_gpu::StatusCode::NotImplemented:
        return LevelSetBuildErrorCode::NotImplemented;
    case adaptive_gpu::StatusCode::NoDevice:
        return LevelSetBuildErrorCode::NoDevice;
    case adaptive_gpu::StatusCode::InvalidInput:
        return LevelSetBuildErrorCode::InvalidInput;
    case adaptive_gpu::StatusCode::CoarseStateMissing:
        return LevelSetBuildErrorCode::CoarseStateMissing;
    case adaptive_gpu::StatusCode::RuntimeFinalized:
        return LevelSetBuildErrorCode::RuntimeFinalized;
    default:
        return LevelSetBuildErrorCode::BuildFailed;
    }
}

TriangleMeshShape *unwrapTriangleMesh(Shape &shape)
{
    if (auto *mesh = dynamic_cast<TriangleMeshShape *>(&shape))
    {
        return mesh;
    }
    if (auto *complex = dynamic_cast<BinaryShapes *>(&shape))
    {
        Shape *sub = nullptr;
        GeometricOps op = GeometricOps::add;
        if (complex->tryGetSingleSubShape(sub, op) && op == GeometricOps::add)
        {
            return dynamic_cast<TriangleMeshShape *>(sub);
        }
    }
    return nullptr;
}
} // namespace
#endif

void collectLevelGridDescs(SparseMeshField<4> &mesh_field, std::vector<LevelGridDesc> &levels)
{
    levels.clear();
    for (UnsignedInt level = 0; level < mesh_field.ResolutionLevels(); ++level)
    {
        auto &mesh = mesh_field.getMesh(level);
        LevelGridDesc desc;
        desc.level = static_cast<int>(level);
        Vecd lower = mesh.MeshLowerBound();
        desc.mesh_lower[0] = lower[0];
        desc.mesh_lower[1] = lower[1];
        desc.mesh_lower[2] = lower[2];
        desc.grid_spacing = mesh.GridSpacing();
        desc.data_spacing = mesh.DataSpacing();
        desc.buffer_width = static_cast<int>(mesh.BufferWidth());
        desc.boundary_packages = static_cast<int>(mesh_field.NumBoundaryPackages());
        Arrayi cells = mesh.AllCells();
        desc.all_cells[0] = cells[0];
        desc.all_cells[1] = cells[1];
        desc.all_cells[2] = cells[2];
        levels.push_back(desc);
    }
}

HostCoarseLevelView extractCoarseLevelView(SparseMeshField<4> &mesh_field, UnsignedInt coarse_level)
{
    HostCoarseLevelView view;
    std::vector<LevelGridDesc> levels;
    collectLevelGridDescs(mesh_field, levels);
    view.grid = levels[coarse_level];
    auto &mesh = mesh_field.getMesh(coarse_level);
    UnsignedInt n = mesh.NumberOfCells();
    UnsignedInt cell_offset = mesh.LinearCellIndex(Arrayi::Zero());
    auto *cell_pkg = mesh_field.getCellPackageIndex().Data();
    view.cell_package_index.resize(n);
    auto *pkg_type = mesh_field.getPackageType().Data();
    auto *phi = mesh_field.getPackageVariable<Real>("LevelSet")->Data();
    UnsignedInt begin = mesh_field.getNumPackageOffsets()[coarse_level];
    UnsignedInt end = mesh_field.getNumPackageOffsets()[coarse_level + 1];
    UnsignedInt boundary_offset = mesh_field.NumBoundaryPackages() * coarse_level;
    UnsignedInt occupied = end - begin;
    for (UnsignedInt i = 0; i < n; ++i)
    {
        UnsignedInt global = cell_pkg[cell_offset + i];
        if (global == boundary_offset)
            view.cell_package_index[i] = 0;
        else if (global == boundary_offset + 1)
            view.cell_package_index[i] = 1;
        else if (global >= begin && global < end)
            view.cell_package_index[i] = 2 + (global - begin);
        else
            throw LevelSetBuildError(LevelSetBuildErrorCode::InvalidInput,
                                     "Coarse cell maps to an illegal package index.");
    }
    UnsignedInt local_count = 2 + occupied;
    view.package_role.assign(local_count, 1);
    view.package_phi.assign(static_cast<size_t>(local_count) * 64, 0.0);
    view.package_role[0] = 0;
    view.package_role[1] = 1;
    auto copy_pkg = [&](UnsignedInt local, UnsignedInt global, int role)
    {
        view.package_role[local] = role;
        for (int ix = 0; ix < 4; ++ix)
            for (int iy = 0; iy < 4; ++iy)
                for (int iz = 0; iz < 4; ++iz)
                {
                    Arrayi data(ix, iy, iz);
                    view.package_phi[static_cast<size_t>(local) * 64 + ix * 16 + iy * 4 + iz] = phi[global](data);
                }
    };
    copy_pkg(0, boundary_offset, 0);
    copy_pkg(1, boundary_offset + 1, 1);
    for (UnsignedInt i = 0; i < occupied; ++i)
    {
        UnsignedInt global = begin + i;
        copy_pkg(2 + i, global, pkg_type[global] == 1 ? 3 : 2);
    }
    return view;
}

void validateHostLevelSetBand(const HostLevelSetBand &band, const std::vector<LevelGridDesc> &levels)
{
    if (band.levels.size() != levels.size())
    {
        throw LevelSetBuildError(LevelSetBuildErrorCode::BuildFailed, "Host band level count mismatch.");
    }
    for (size_t l = 0; l < levels.size(); ++l)
    {
        const auto &desc = levels[l];
        const auto &level = band.levels[l];
        int n = desc.all_cells[0] * desc.all_cells[1] * desc.all_cells[2];
        if (static_cast<int>(level.cell_far_sign.size()) != n)
        {
            throw LevelSetBuildError(LevelSetBuildErrorCode::BuildFailed, "Host band cell count mismatch.");
        }
        std::unordered_set<int> seen;
        for (const auto &pkg : level.packages)
        {
            if (pkg.cell[0] < 0 || pkg.cell[1] < 0 || pkg.cell[2] < 0 ||
                pkg.cell[0] >= desc.all_cells[0] || pkg.cell[1] >= desc.all_cells[1] || pkg.cell[2] >= desc.all_cells[2])
            {
                throw LevelSetBuildError(LevelSetBuildErrorCode::BuildFailed, "Host package cell is out of range.");
            }
            int id = (pkg.cell[0] * desc.all_cells[1] + pkg.cell[1]) * desc.all_cells[2] + pkg.cell[2];
            if (!seen.insert(id).second)
            {
                throw LevelSetBuildError(LevelSetBuildErrorCode::BuildFailed, "Duplicate host package cell.");
            }
            if (pkg.role != HostPackageRole::Core && pkg.role != HostPackageRole::Inner)
            {
                throw LevelSetBuildError(LevelSetBuildErrorCode::BuildFailed, "Host package role is not Core or Inner.");
            }
            for (int s = 0; s < 64; ++s)
            {
                if (!std::isfinite(pkg.phi[s]))
                {
                    throw LevelSetBuildError(LevelSetBuildErrorCode::BuildFailed, "Host package phi is not finite.");
                }
            }
        }
        if (l + 1 < levels.size())
        {
            if (level.coarse_state_for_finer.cell_package_index.size() != static_cast<size_t>(n) ||
                level.coarse_state_for_finer.package_phi.empty())
            {
                throw LevelSetBuildError(LevelSetBuildErrorCode::CoarseStateMissing,
                                         "Coarse state for the next level is incomplete.");
            }
        }
    }
}

HostLevelSetBand buildAdaptiveGpuLevelSetBand(
    Shape &shape, const std::vector<LevelGridDesc> &levels,
    const HostCoarseLevelView *external_coarse)
{
#if !defined(SPHINXSYS_HAS_ADAPTIVE_GPU)
    (void)shape;
    (void)levels;
    (void)external_coarse;
    throw LevelSetBuildError(LevelSetBuildErrorCode::NotCompiled,
                             "Adaptive GPU backend was not compiled. Reconfigure with SPHINXSYS_USE_ADAPTIVE_GPU=ON.");
#else
    TriangleMeshShape *mesh = unwrapTriangleMesh(shape);
    if (mesh == nullptr)
    {
        throw LevelSetBuildError(LevelSetBuildErrorCode::UnsupportedShape,
                                 "Adaptive GPU Level Set requires a triangle mesh or a ComplexShape with one added triangle mesh.");
    }
    auto &vertices = mesh->getVertices();
    auto &faces = mesh->getFaces();
    std::vector<double> xyz(vertices.size() * 3);
    std::vector<int> faces_flat(faces.size() * 3);
    for (size_t i = 0; i < vertices.size(); ++i)
    {
        xyz[3 * i] = static_cast<double>(vertices[i][0]);
        xyz[3 * i + 1] = static_cast<double>(vertices[i][1]);
        xyz[3 * i + 2] = static_cast<double>(vertices[i][2]);
    }
    for (size_t i = 0; i < faces.size(); ++i)
    {
        faces_flat[3 * i] = faces[i][0];
        faces_flat[3 * i + 1] = faces[i][1];
        faces_flat[3 * i + 2] = faces[i][2];
    }
    adaptive_gpu::MeshView view;
    view.vertices = xyz.data();
    view.vertex_count = static_cast<int>(vertices.size());
    view.faces = faces_flat.data();
    view.triangle_count = static_cast<int>(faces.size());

    std::vector<adaptive_gpu::GridDesc> grids(levels.size());
    for (size_t i = 0; i < levels.size(); ++i)
    {
        grids[i].level = levels[i].level;
        grids[i].mesh_lower[0] = levels[i].mesh_lower[0];
        grids[i].mesh_lower[1] = levels[i].mesh_lower[1];
        grids[i].mesh_lower[2] = levels[i].mesh_lower[2];
        grids[i].grid_spacing = levels[i].grid_spacing;
        grids[i].data_spacing = levels[i].data_spacing;
        grids[i].buffer_width = levels[i].buffer_width;
        grids[i].all_cells[0] = levels[i].all_cells[0];
        grids[i].all_cells[1] = levels[i].all_cells[1];
        grids[i].all_cells[2] = levels[i].all_cells[2];
        grids[i].boundary_packages = levels[i].boundary_packages;
    }

    adaptive_gpu::CoarseView coarse_storage;
    const adaptive_gpu::CoarseView *coarse_ptr = nullptr;
    if (external_coarse != nullptr)
    {
        coarse_storage.grid.level = external_coarse->grid.level;
        coarse_storage.cell_package_index.assign(external_coarse->cell_package_index.begin(),
                                                 external_coarse->cell_package_index.end());
        coarse_storage.package_role = external_coarse->package_role;
        coarse_storage.package_phi.assign(external_coarse->package_phi.begin(), external_coarse->package_phi.end());
        coarse_storage.grid.mesh_lower[0] = external_coarse->grid.mesh_lower[0];
        coarse_storage.grid.mesh_lower[1] = external_coarse->grid.mesh_lower[1];
        coarse_storage.grid.mesh_lower[2] = external_coarse->grid.mesh_lower[2];
        coarse_storage.grid.grid_spacing = external_coarse->grid.grid_spacing;
        coarse_storage.grid.data_spacing = external_coarse->grid.data_spacing;
        coarse_storage.grid.buffer_width = external_coarse->grid.buffer_width;
        coarse_storage.grid.all_cells[0] = external_coarse->grid.all_cells[0];
        coarse_storage.grid.all_cells[1] = external_coarse->grid.all_cells[1];
        coarse_storage.grid.all_cells[2] = external_coarse->grid.all_cells[2];
        coarse_ptr = &coarse_storage;
        adaptive_gpu::Status coarse_status =
            adaptive_gpu::validate_coarse_view(*coarse_ptr, "external_coarse");
        if (!coarse_status.ok())
        {
            throw LevelSetBuildError(mapCode(coarse_status.code),
                                     std::string(coarse_status.message) + " site=" +
                                         adaptive_gpu::last_check_site());
        }
    }

    adaptive_gpu::HostBand out;
    adaptive_gpu::Status status = adaptive_gpu::build(
        view, grids.data(), static_cast<int>(grids.size()), coarse_ptr, out);
    if (!status.ok())
    {
        throw LevelSetBuildError(mapCode(status.code), status.message);
    }
    adaptive_gpu::Status raw = adaptive_gpu::validate_host_band(
        out, grids.data(), static_cast<int>(grids.size()), coarse_ptr);
    if (!raw.ok())
    {
        throw LevelSetBuildError(mapCode(raw.code),
                                 std::string(raw.message) + " site=" + adaptive_gpu::last_check_site());
    }

    HostLevelSetBand band;
    for (size_t i = 0; i < out.levels.size(); ++i)
    {
        const auto &src = out.levels[i];
        HostLevelResult level;
        level.grid = levels[i];
        level.cell_far_sign = src.cell_far_sign;
        for (const auto &sp : src.packages)
        {
            HostActivePackage pkg;
            pkg.cell[0] = sp.cell[0];
            pkg.cell[1] = sp.cell[1];
            pkg.cell[2] = sp.cell[2];
            if (sp.role == 3)
                pkg.role = HostPackageRole::Core;
            else if (sp.role == 2)
                pkg.role = HostPackageRole::Inner;
            else
                throw LevelSetBuildError(LevelSetBuildErrorCode::InvalidInput,
                                         "Active package role is not Inner or Core.");
            for (int s = 0; s < 64; ++s)
            {
                pkg.phi[s] = static_cast<Real>(sp.phi[s]);
                pkg.near_id[s] = sp.near_id[s];
            }
            level.packages.push_back(pkg);
        }
        level.coarse_state_for_finer.grid = level.grid;
        level.coarse_state_for_finer.cell_package_index.assign(
            src.coarse_state_for_finer.cell_package_index.begin(),
            src.coarse_state_for_finer.cell_package_index.end());
        level.coarse_state_for_finer.package_role = src.coarse_state_for_finer.package_role;
        level.coarse_state_for_finer.package_phi.assign(
            src.coarse_state_for_finer.package_phi.begin(),
            src.coarse_state_for_finer.package_phi.end());
        band.levels.push_back(std::move(level));
    }
    validateHostLevelSetBand(band, levels);
    return band;
#endif
}
} // namespace SPH
