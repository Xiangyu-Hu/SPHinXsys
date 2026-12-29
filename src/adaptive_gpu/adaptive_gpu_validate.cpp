#include "adaptive_gpu_validate.h"

#include <cmath>
#include <limits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{
namespace
{
const char *g_site = "none";

Status fail(StatusCode code, const char *site, const char *message)
{
    g_site = site;
    return {code, message};
}

bool mul_overflow(size_t a, size_t b, size_t &out)
{
    if (a != 0 && b > std::numeric_limits<size_t>::max() / a)
        return true;
    out = a * b;
    return false;
}

bool cell_count(const GridDesc &grid, size_t &n)
{
    if (grid.all_cells[0] <= 0 || grid.all_cells[1] <= 0 || grid.all_cells[2] <= 0)
        return false;
    size_t xy = 0;
    if (mul_overflow(static_cast<size_t>(grid.all_cells[0]), static_cast<size_t>(grid.all_cells[1]), xy))
        return false;
    if (mul_overflow(xy, static_cast<size_t>(grid.all_cells[2]), n))
        return false;
    return n <= static_cast<size_t>(std::numeric_limits<int>::max());
}

bool finite_origin(const GridDesc &grid)
{
    return std::isfinite(grid.mesh_lower[0]) && std::isfinite(grid.mesh_lower[1]) &&
           std::isfinite(grid.mesh_lower[2]);
}

bool same_spacing(double a, double b)
{
    return std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= 1.0e-12;
}

bool same_grid(const GridDesc &a, const GridDesc &b)
{
    return a.level == b.level && a.all_cells[0] == b.all_cells[0] && a.all_cells[1] == b.all_cells[1] &&
           a.all_cells[2] == b.all_cells[2] && a.buffer_width == b.buffer_width &&
           a.boundary_packages == b.boundary_packages && same_spacing(a.grid_spacing, b.grid_spacing) &&
           same_spacing(a.data_spacing, b.data_spacing) && finite_origin(a) && finite_origin(b) &&
           std::abs(a.mesh_lower[0] - b.mesh_lower[0]) <= 1.0e-12 &&
           std::abs(a.mesh_lower[1] - b.mesh_lower[1]) <= 1.0e-12 &&
           std::abs(a.mesh_lower[2] - b.mesh_lower[2]) <= 1.0e-12;
}

size_t linear_cell(const GridDesc &grid, int ix, int iy, int iz)
{
    return (static_cast<size_t>(ix) * static_cast<size_t>(grid.all_cells[1]) + static_cast<size_t>(iy)) *
               static_cast<size_t>(grid.all_cells[2]) +
           static_cast<size_t>(iz);
}

Status validate_coarse_ownership(const CoarseView &coarse, const char *site)
{
    std::vector<int> owners(coarse.package_role.size(), 0);
    for (unsigned pkg : coarse.cell_package_index)
    {
        if (pkg >= coarse.package_role.size())
            return fail(StatusCode::InvalidInput, site, "Coarse cell maps to an out-of-range package.");
        if (pkg <= 1)
        {
            if (coarse.package_role[pkg] != static_cast<int>(pkg))
                return fail(StatusCode::InvalidInput, site, "Far-field cell does not map to the matching reserved package.");
            continue;
        }
        owners[pkg] += 1;
        if (owners[pkg] > 1)
            return fail(StatusCode::InvalidInput, site, "Occupied coarse package is owned by more than one cell.");
        if (coarse.package_role[pkg] != 2 && coarse.package_role[pkg] != 3)
            return fail(StatusCode::InvalidInput, site, "Occupied coarse cell does not map to an Inner or Core package.");
    }
    for (size_t p = 2; p < owners.size(); ++p)
    {
        if (owners[p] != 1)
            return fail(StatusCode::InvalidInput, site, "Occupied coarse package is missing a unique cell owner.");
    }
    return {};
}

Status validate_internal_coarse_against_level(const LevelResult &level, const char *site)
{
    const CoarseView &coarse = level.coarse_state_for_finer;
    size_t n = 0;
    cell_count(level.grid, n);
    if (level.cell_far_sign.size() != n || coarse.cell_package_index.size() != n)
        return fail(StatusCode::InvalidInput, site, "Same-level far markers and coarse map lengths differ.");

    std::unordered_map<size_t, const ActivePackage *> by_cell;
    for (const auto &pkg : level.packages)
        by_cell[linear_cell(level.grid, pkg.cell[0], pkg.cell[1], pkg.cell[2])] = &pkg;

    for (size_t c = 0; c < n; ++c)
    {
        const int sign = level.cell_far_sign[c];
        const unsigned pkg = coarse.cell_package_index[c];
        if (sign == -1)
        {
            if (pkg != 0)
                return fail(StatusCode::InvalidInput, site, "Far-inside cell must map to reserved package 0.");
            continue;
        }
        if (sign == 1)
        {
            if (pkg != 1)
                return fail(StatusCode::InvalidInput, site, "Far-outside cell must map to reserved package 1.");
            continue;
        }
        if (sign != 0)
            return fail(StatusCode::InvalidInput, site, "Far-field marker is not -1, 0 or 1.");
        if (pkg < 2)
            return fail(StatusCode::InvalidInput, site, "Occupied cell maps to a reserved far-field package.");
        auto found = by_cell.find(c);
        if (found == by_cell.end())
            return fail(StatusCode::InvalidInput, site, "Occupied coarse cell has no matching active package.");
        const ActivePackage &active = *found->second;
        if (coarse.package_role[pkg] != active.role)
            return fail(StatusCode::InvalidInput, site, "Coarse package role does not match the active package at this cell.");
        for (int s = 0; s < 64; ++s)
        {
            if (coarse.package_phi[static_cast<size_t>(pkg) * 64 + static_cast<size_t>(s)] != active.phi[s])
                return fail(StatusCode::InvalidInput, site, "Coarse package phi does not match the active package at this cell.");
        }
    }
    return {};
}
} // namespace

const char *last_check_site()
{
    return g_site;
}

Status validate_grid_desc(const GridDesc &grid, int expected_level)
{
    if (grid.level < 0)
        return fail(StatusCode::InvalidInput, "grid.level", "Level number is negative.");
    if (grid.level != expected_level)
        return fail(StatusCode::InvalidInput, "grid.level", "Level number is out of order or out of range.");
    size_t n = 0;
    if (!cell_count(grid, n))
        return fail(StatusCode::InvalidInput, "grid.all_cells", "Grid cell count is invalid or overflows.");
    if (!finite_origin(grid))
        return fail(StatusCode::InvalidInput, "grid.mesh_lower", "Grid origin is not finite.");
    if (!std::isfinite(grid.grid_spacing) || !std::isfinite(grid.data_spacing) ||
        !(grid.grid_spacing > 0.0) || !(grid.data_spacing > 0.0) || grid.buffer_width <= 0)
        return fail(StatusCode::InvalidInput, "grid.spacing", "Grid spacing or buffer width is invalid.");
    return {};
}

Status validate_coarse_view(const CoarseView &coarse, const char *site)
{
    Status grid = validate_grid_desc(coarse.grid, coarse.grid.level);
    if (!grid.ok())
        return grid;
    size_t n = 0;
    cell_count(coarse.grid, n);
    if (coarse.cell_package_index.size() != n)
        return fail(StatusCode::CoarseStateMissing, site, "Coarse cell-package map length mismatch.");
    if (coarse.package_role.size() < 2)
        return fail(StatusCode::CoarseStateMissing, site, "Coarse reserved packages are missing.");
    size_t phi_len = 0;
    if (mul_overflow(coarse.package_role.size(), size_t(64), phi_len) || coarse.package_phi.size() != phi_len)
        return fail(StatusCode::InvalidInput, site, "Coarse phi length is not package_count * 64.");
    if (coarse.package_role[0] != 0 || coarse.package_role[1] != 1)
        return fail(StatusCode::InvalidInput, site, "Coarse reserved package roles must be far-inside and far-outside.");
    for (size_t p = 2; p < coarse.package_role.size(); ++p)
    {
        if (coarse.package_role[p] != 2 && coarse.package_role[p] != 3)
            return fail(StatusCode::InvalidInput, site, "Coarse occupied package role is not Inner or Core.");
    }
    for (double value : coarse.package_phi)
    {
        if (!std::isfinite(value))
            return fail(StatusCode::InvalidInput, site, "Coarse phi is not finite.");
    }
    return validate_coarse_ownership(coarse, site);
}

Status validate_host_band(const HostBand &band, const GridDesc *levels, int level_count,
                          const CoarseView *external_coarse)
{
    g_site = "host_band";
    if (levels == nullptr || level_count <= 0)
        return fail(StatusCode::InvalidInput, "request.levels", "Level descriptions are missing.");
    if (static_cast<int>(band.levels.size()) != level_count)
        return fail(StatusCode::InvalidInput, "band.level_count", "Host band level count mismatch.");
    if (external_coarse != nullptr)
    {
        Status coarse = validate_coarse_view(*external_coarse, "external_coarse");
        if (!coarse.ok())
            return coarse;
    }

    for (int i = 0; i < level_count; ++i)
    {
        Status req = validate_grid_desc(levels[i], i);
        if (!req.ok())
            return req;
        const LevelResult &level = band.levels[static_cast<size_t>(i)];
        Status got = validate_grid_desc(level.grid, i);
        if (!got.ok())
            return got;
        if (!same_grid(level.grid, levels[i]))
            return fail(StatusCode::InvalidInput, "band.grid", "Returned grid description does not match the request.");

        size_t n = 0;
        cell_count(levels[i], n);
        if (level.cell_far_sign.size() != n)
            return fail(StatusCode::InvalidInput, "band.cell_far_sign", "Far-field marker length mismatch.");

        std::unordered_set<size_t> occupied;
        for (const auto &pkg : level.packages)
        {
            if (pkg.role != 2 && pkg.role != 3)
                return fail(StatusCode::InvalidInput, "band.package.role", "Active package role is not Inner or Core.");
            if (pkg.cell[0] < 0 || pkg.cell[1] < 0 || pkg.cell[2] < 0 ||
                pkg.cell[0] >= levels[i].all_cells[0] || pkg.cell[1] >= levels[i].all_cells[1] ||
                pkg.cell[2] >= levels[i].all_cells[2])
                return fail(StatusCode::InvalidInput, "band.package.cell", "Active package cell is out of range.");
            size_t id = linear_cell(levels[i], pkg.cell[0], pkg.cell[1], pkg.cell[2]);
            if (!occupied.insert(id).second)
                return fail(StatusCode::InvalidInput, "band.package.cell", "Duplicate active package cell.");
            if (level.cell_far_sign[id] != 0)
                return fail(StatusCode::InvalidInput, "band.cell_far_sign", "Occupied cell is not marked 0.");
            for (int s = 0; s < 64; ++s)
            {
                if (!std::isfinite(pkg.phi[s]))
                    return fail(StatusCode::InvalidInput, "band.package.phi", "Active package phi is not finite.");
            }
        }
        for (size_t c = 0; c < n; ++c)
        {
            int sign = level.cell_far_sign[c];
            if (sign != -1 && sign != 0 && sign != 1)
                return fail(StatusCode::InvalidInput, "band.cell_far_sign", "Far-field marker is not -1, 0 or 1.");
            bool is_occupied = occupied.find(c) != occupied.end();
            if (is_occupied != (sign == 0))
                return fail(StatusCode::InvalidInput, "band.cell_far_sign", "Far-field marker does not match occupied cells.");
        }

        const bool has_coarse = !level.coarse_state_for_finer.cell_package_index.empty() ||
                                !level.coarse_state_for_finer.package_role.empty() ||
                                !level.coarse_state_for_finer.package_phi.empty();
        if (has_coarse || i + 1 < level_count)
        {
            Status coarse = validate_coarse_view(level.coarse_state_for_finer,
                                                 i + 1 < level_count ? "internal_coarse" : "level_coarse");
            if (!coarse.ok())
                return coarse;
            if (!same_grid(level.coarse_state_for_finer.grid, levels[i]))
                return fail(StatusCode::InvalidInput, "internal_coarse.grid", "Internal coarse grid does not match this level.");
            Status consistent = validate_internal_coarse_against_level(
                level, i + 1 < level_count ? "internal_coarse.same_level" : "level_coarse.same_level");
            if (!consistent.ok())
                return consistent;
        }
    }
    g_site = "ok";
    return {};
}
} // namespace adaptive_gpu
} // namespace SPH
