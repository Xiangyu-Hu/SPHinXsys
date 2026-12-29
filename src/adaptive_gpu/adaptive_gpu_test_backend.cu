#include "adaptive_gpu_test_hook.h"
#include "adaptive_gpu_runtime.cuh"
#include "adaptive_gpu_validate.h"
#include "impl/host_band.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{
namespace
{
TestProducerMode g_mode = TestProducerMode::Disabled;

int cell_count(const GridDesc &g)
{
    return g.all_cells[0] * g.all_cells[1] * g.all_cells[2];
}

int linear_cell(const GridDesc &g, int ix, int iy, int iz)
{
    return (ix * g.all_cells[1] + iy) * g.all_cells[2] + iz;
}

void cell_center(const GridDesc &g, int ix, int iy, int iz, double &x, double &y, double &z)
{
    x = g.mesh_lower[0] + (static_cast<double>(ix) + 0.5) * g.grid_spacing;
    y = g.mesh_lower[1] + (static_cast<double>(iy) + 0.5) * g.grid_spacing;
    z = g.mesh_lower[2] + (static_cast<double>(iz) + 0.5) * g.grid_spacing;
}

void data_position(const GridDesc &g, int ix, int iy, int iz, int dx, int dy, int dz,
                   double &x, double &y, double &z)
{
    x = g.mesh_lower[0] + static_cast<double>(ix) * g.grid_spacing + (static_cast<double>(dx) + 0.5) * g.data_spacing;
    y = g.mesh_lower[1] + static_cast<double>(iy) * g.grid_spacing + (static_cast<double>(dy) + 0.5) * g.data_spacing;
    z = g.mesh_lower[2] + static_cast<double>(iz) * g.grid_spacing + (static_cast<double>(dz) + 0.5) * g.data_spacing;
}

double cube_sdf(double x, double y, double z)
{
    const double hx = 0.5, hy = 0.5, hz = 0.5;
    double qx = std::abs(x) - hx;
    double qy = std::abs(y) - hy;
    double qz = std::abs(z) - hz;
    double ox = std::max(qx, 0.0), oy = std::max(qy, 0.0), oz = std::max(qz, 0.0);
    double outside = std::sqrt(ox * ox + oy * oy + oz * oz);
    double inside = std::min(std::max(qx, std::max(qy, qz)), 0.0);
    return outside + inside;
}

double encode_phi(double sdf, int level, int slot)
{
    double mag = 1.0e-3 * static_cast<double>(level + 1) + 1.0e-5 * static_cast<double>(slot);
    return sdf >= 0.0 ? sdf + mag : sdf - mag;
}

__global__ void k_fill_phi(const double *xyz, int n, double *phi)
{
    int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i >= n)
        return;
    double x = xyz[3 * i], y = xyz[3 * i + 1], z = xyz[3 * i + 2];
    double hx = 0.5, hy = 0.5, hz = 0.5;
    double qx = fabs(x) - hx, qy = fabs(y) - hy, qz = fabs(z) - hz;
    double ox = fmax(qx, 0.0), oy = fmax(qy, 0.0), oz = fmax(qz, 0.0);
    double outside = sqrt(ox * ox + oy * oy + oz * oz);
    double inside = fmin(fmax(qx, fmax(qy, qz)), 0.0);
    phi[i] = outside + inside;
}

__device__ double probe_coarse(const GridDesc &g, const unsigned *cell_pkg, const int *roles,
                               const double *pkg_phi, int pkg_count, double x, double y, double z)
{
    int ix = static_cast<int>(floor((x - g.mesh_lower[0]) / g.grid_spacing));
    int iy = static_cast<int>(floor((y - g.mesh_lower[1]) / g.grid_spacing));
    int iz = static_cast<int>(floor((z - g.mesh_lower[2]) / g.grid_spacing));
    ix = max(0, min(g.all_cells[0] - 1, ix));
    iy = max(0, min(g.all_cells[1] - 1, iy));
    iz = max(0, min(g.all_cells[2] - 1, iz));
    int cell = (ix * g.all_cells[1] + iy) * g.all_cells[2] + iz;
    unsigned pkg = cell_pkg[cell];
    if (pkg >= static_cast<unsigned>(pkg_count))
        return nan("");
    int role = roles[pkg];
    if (role == 0 || role == 1)
        return pkg_phi[pkg * 64];
    double origin_x = g.mesh_lower[0] + ix * g.grid_spacing + 0.5 * g.data_spacing;
    double origin_y = g.mesh_lower[1] + iy * g.grid_spacing + 0.5 * g.data_spacing;
    double origin_z = g.mesh_lower[2] + iz * g.grid_spacing + 0.5 * g.data_spacing;
    int dx = max(0, min(3, static_cast<int>(rint((x - origin_x) / g.data_spacing))));
    int dy = max(0, min(3, static_cast<int>(rint((y - origin_y) / g.data_spacing))));
    int dz = max(0, min(3, static_cast<int>(rint((z - origin_z) / g.data_spacing))));
    return pkg_phi[pkg * 64 + dx * 16 + dy * 4 + dz];
}

__global__ void k_far_from_coarse(GridDesc fine, GridDesc coarse, const unsigned *cell_pkg,
                                  const int *roles, const double *pkg_phi, int pkg_count,
                                  int *far_sign)
{
    int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    int n = fine.all_cells[0] * fine.all_cells[1] * fine.all_cells[2];
    if (cell >= n)
        return;
    int plane = fine.all_cells[1] * fine.all_cells[2];
    int ix = cell / plane;
    int rem = cell - ix * plane;
    int iy = rem / fine.all_cells[2];
    int iz = rem - iy * fine.all_cells[2];
    double x = fine.mesh_lower[0] + (ix + 0.5) * fine.grid_spacing;
    double y = fine.mesh_lower[1] + (iy + 0.5) * fine.grid_spacing;
    double z = fine.mesh_lower[2] + (iz + 0.5) * fine.grid_spacing;
    double phi = probe_coarse(coarse, cell_pkg, roles, pkg_phi, pkg_count, x, y, z);
    if (!isfinite(phi))
        far_sign[cell] = 0;
    else
        far_sign[cell] = phi < 0.0 ? -1 : 1;
}

Status cuda_ok(cudaError_t rc, const char *what)
{
    if (rc != cudaSuccess)
    {
        size_t free_b = 0, total_b = 0;
        cudaMemGetInfo(&free_b, &total_b);
        return {StatusCode::BuildFailed, std::string(what) + ": " + cudaGetErrorString(rc) +
                                             " free=" + std::to_string(free_b) +
                                             " total=" + std::to_string(total_b)};
    }
    return {};
}

void free_all(int *d_far, unsigned *d_pkg, int *d_role, double *d_phi, double *d_xyz)
{
    cudaFree(d_far);
    cudaFree(d_pkg);
    cudaFree(d_role);
    cudaFree(d_phi);
    cudaFree(d_xyz);
}

Status fill_level_cube(const GridDesc &grid, const CoarseView *coarse, LevelResult &level)
{
    level = {};
    level.grid = grid;
    const int n = cell_count(grid);
    level.cell_far_sign.assign(static_cast<size_t>(n), 1);

    int *d_far = nullptr;
    unsigned *d_pkg = nullptr;
    int *d_role = nullptr;
    double *d_cphi = nullptr;
    Status st = cuda_ok(cudaMalloc(&d_far, sizeof(int) * static_cast<size_t>(n)), "alloc far");
    if (!st.ok())
        return st;

    if (grid.level == 0 && coarse == nullptr)
    {
        std::vector<int> host_far(static_cast<size_t>(n), 1);
        for (int ix = 0; ix < grid.all_cells[0]; ++ix)
            for (int iy = 0; iy < grid.all_cells[1]; ++iy)
                for (int iz = 0; iz < grid.all_cells[2]; ++iz)
                {
                    double x, y, z;
                    cell_center(grid, ix, iy, iz, x, y, z);
                    host_far[static_cast<size_t>(linear_cell(grid, ix, iy, iz))] = cube_sdf(x, y, z) < 0.0 ? -1 : 1;
                }
        st = cuda_ok(cudaMemcpy(d_far, host_far.data(), sizeof(int) * static_cast<size_t>(n), cudaMemcpyHostToDevice), "h2d far0");
        if (!st.ok())
        {
            free_all(d_far, d_pkg, d_role, d_cphi, nullptr);
            return st;
        }
    }
    else
    {
        if (coarse == nullptr)
        {
            free_all(d_far, d_pkg, d_role, d_cphi, nullptr);
            return {StatusCode::CoarseStateMissing, "Fine level requires coarse cell-package, role and phi."};
        }
        Status coarse_ok = validate_coarse_view(*coarse, grid.level == 0 ? "external_coarse" : "internal_coarse");
        if (!coarse_ok.ok())
        {
            free_all(d_far, d_pkg, d_role, d_cphi, nullptr);
            return coarse_ok;
        }
        int pkg_count = static_cast<int>(coarse->package_role.size());
        st = cuda_ok(cudaMalloc(&d_pkg, sizeof(unsigned) * coarse->cell_package_index.size()), "alloc coarse pkg");
        if (st.ok())
            st = cuda_ok(cudaMalloc(&d_role, sizeof(int) * coarse->package_role.size()), "alloc coarse role");
        if (st.ok())
            st = cuda_ok(cudaMalloc(&d_cphi, sizeof(double) * coarse->package_phi.size()), "alloc coarse phi");
        if (st.ok())
            st = cuda_ok(cudaMemcpy(d_pkg, coarse->cell_package_index.data(),
                                    sizeof(unsigned) * coarse->cell_package_index.size(), cudaMemcpyHostToDevice),
                         "h2d coarse pkg");
        if (st.ok())
            st = cuda_ok(cudaMemcpy(d_role, coarse->package_role.data(),
                                    sizeof(int) * coarse->package_role.size(), cudaMemcpyHostToDevice),
                         "h2d coarse role");
        if (st.ok())
            st = cuda_ok(cudaMemcpy(d_cphi, coarse->package_phi.data(),
                                    sizeof(double) * coarse->package_phi.size(), cudaMemcpyHostToDevice),
                         "h2d coarse phi");
        if (!st.ok())
        {
            free_all(d_far, d_pkg, d_role, d_cphi, nullptr);
            return st;
        }
        int blocks = (n + 255) / 256;
        k_far_from_coarse<<<blocks, 256>>>(grid, coarse->grid, d_pkg, d_role, d_cphi, pkg_count, d_far);
        st = cuda_ok(cudaGetLastError(), "launch far_from_coarse");
        if (st.ok())
            st = cuda_ok(cudaDeviceSynchronize(), "sync far_from_coarse");
        cudaFree(d_pkg);
        cudaFree(d_role);
        cudaFree(d_cphi);
        d_pkg = nullptr;
        d_role = nullptr;
        d_cphi = nullptr;
        if (!st.ok())
        {
            cudaFree(d_far);
            return st;
        }
    }

    std::vector<int> host_far(static_cast<size_t>(n));
    st = cuda_ok(cudaMemcpy(host_far.data(), d_far, sizeof(int) * static_cast<size_t>(n), cudaMemcpyDeviceToHost), "d2h far");
    cudaFree(d_far);
    if (!st.ok())
        return st;
    level.cell_far_sign = host_far;

    std::vector<int> occupied(static_cast<size_t>(n), 0);
    for (int ix = 0; ix < grid.all_cells[0]; ++ix)
        for (int iy = 0; iy < grid.all_cells[1]; ++iy)
            for (int iz = 0; iz < grid.all_cells[2]; ++iz)
            {
                double x, y, z;
                cell_center(grid, ix, iy, iz, x, y, z);
                double phi = cube_sdf(x, y, z);
                if (std::abs(phi) < grid.grid_spacing)
                    occupied[static_cast<size_t>(linear_cell(grid, ix, iy, iz))] = 1;
            }
    std::vector<int> inner = occupied;
    for (int ix = 0; ix < grid.all_cells[0]; ++ix)
        for (int iy = 0; iy < grid.all_cells[1]; ++iy)
            for (int iz = 0; iz < grid.all_cells[2]; ++iz)
            {
                int id = linear_cell(grid, ix, iy, iz);
                if (occupied[static_cast<size_t>(id)])
                    continue;
                bool near = false;
                for (int dx = -1; dx <= 1 && !near; ++dx)
                    for (int dy = -1; dy <= 1 && !near; ++dy)
                        for (int dz = -1; dz <= 1 && !near; ++dz)
                        {
                            int jx = ix + dx, jy = iy + dy, jz = iz + dz;
                            if (jx < 0 || jy < 0 || jz < 0 || jx >= grid.all_cells[0] || jy >= grid.all_cells[1] || jz >= grid.all_cells[2])
                                continue;
                            if (occupied[static_cast<size_t>(linear_cell(grid, jx, jy, jz))])
                                near = true;
                        }
                if (near)
                    inner[static_cast<size_t>(id)] = 2;
            }

    std::vector<ActivePackage> packages;
    for (int ix = 0; ix < grid.all_cells[0]; ++ix)
        for (int iy = 0; iy < grid.all_cells[1]; ++iy)
            for (int iz = 0; iz < grid.all_cells[2]; ++iz)
            {
                int id = linear_cell(grid, ix, iy, iz);
                int mark = occupied[static_cast<size_t>(id)] ? 1 : inner[static_cast<size_t>(id)];
                if (mark == 0)
                    continue;
                ActivePackage pkg;
                pkg.cell[0] = ix;
                pkg.cell[1] = iy;
                pkg.cell[2] = iz;
                pkg.role = mark == 1 ? 3 : 2;
                std::vector<double> xyz(64 * 3), phi(64);
                for (int dx = 0; dx < 4; ++dx)
                    for (int dy = 0; dy < 4; ++dy)
                        for (int dz = 0; dz < 4; ++dz)
                        {
                            int slot = dx * 16 + dy * 4 + dz;
                            double x, y, z;
                            data_position(grid, ix, iy, iz, dx, dy, dz, x, y, z);
                            xyz[3 * slot] = x;
                            xyz[3 * slot + 1] = y;
                            xyz[3 * slot + 2] = z;
                        }
                double *d_xyz = nullptr, *d_phi = nullptr;
                st = cuda_ok(cudaMalloc(&d_xyz, sizeof(double) * xyz.size()), "alloc xyz");
                if (st.ok())
                    st = cuda_ok(cudaMalloc(&d_phi, sizeof(double) * 64), "alloc phi");
                if (st.ok())
                    st = cuda_ok(cudaMemcpy(d_xyz, xyz.data(), sizeof(double) * xyz.size(), cudaMemcpyHostToDevice), "h2d xyz");
                if (st.ok())
                {
                    cudaGetLastError();
                    k_fill_phi<<<1, 64>>>(d_xyz, 64, d_phi);
                    cudaError_t launch_rc = cudaGetLastError();
                    cudaError_t sync_rc = cudaDeviceSynchronize();
                    if (launch_rc != cudaSuccess)
                        st = cuda_ok(launch_rc, "launch fill_phi");
                    else
                        st = cuda_ok(sync_rc, "sync fill_phi");
                }
                if (st.ok())
                    st = cuda_ok(cudaDeviceSynchronize(), "sync fill_phi");
                if (st.ok())
                    st = cuda_ok(cudaMemcpy(phi.data(), d_phi, sizeof(double) * 64, cudaMemcpyDeviceToHost), "d2h phi");
                cudaFree(d_xyz);
                cudaFree(d_phi);
                if (!st.ok())
                    return st;
                for (int s = 0; s < 64; ++s)
                {
                    pkg.phi[s] = encode_phi(phi[static_cast<size_t>(s)], grid.level, s);
                    pkg.near_id[s] = pkg.phi[s] < 0.0 ? -2 : 2;
                }
                packages.push_back(pkg);
                level.cell_far_sign[static_cast<size_t>(id)] = 0;
            }

    level.packages = packages;

    const int pkg_count = 2 + static_cast<int>(packages.size());
    level.coarse_state_for_finer.grid = grid;
    level.coarse_state_for_finer.cell_package_index.assign(static_cast<size_t>(n), 1);
    level.coarse_state_for_finer.package_role.assign(static_cast<size_t>(pkg_count), 1);
    level.coarse_state_for_finer.package_phi.assign(static_cast<size_t>(pkg_count) * 64, 0.0);
    double far = grid.grid_spacing * grid.buffer_width;
    double tag = 0.001 * static_cast<double>(grid.level + 1);
    level.coarse_state_for_finer.package_role[0] = 0;
    level.coarse_state_for_finer.package_role[1] = 1;
    for (int s = 0; s < 64; ++s)
    {
        level.coarse_state_for_finer.package_phi[s] = -far - tag;
        level.coarse_state_for_finer.package_phi[64 + s] = far + tag;
    }
    for (int i = 0; i < n; ++i)
    {
        if (level.cell_far_sign[static_cast<size_t>(i)] < 0)
            level.coarse_state_for_finer.cell_package_index[static_cast<size_t>(i)] = 0;
        else
            level.coarse_state_for_finer.cell_package_index[static_cast<size_t>(i)] = 1;
    }
    for (size_t p = 0; p < packages.size(); ++p)
    {
        const auto &pkg = packages[p];
        int id = linear_cell(grid, pkg.cell[0], pkg.cell[1], pkg.cell[2]);
        unsigned mapped = static_cast<unsigned>(p + 2);
        level.coarse_state_for_finer.cell_package_index[static_cast<size_t>(id)] = mapped;
        level.coarse_state_for_finer.package_role[p + 2] = pkg.role;
        for (int s = 0; s < 64; ++s)
            level.coarse_state_for_finer.package_phi[(p + 2) * 64 + static_cast<size_t>(s)] = pkg.phi[s];
    }
    return {};
}

Status fill_level_layout(const GridDesc &grid, LevelResult &level)
{
    level = {};
    level.grid = grid;
    int n = cell_count(grid);
    level.cell_far_sign.assign(static_cast<size_t>(n), 1);
    if (n < 2)
        return {StatusCode::InvalidInput, "layout grid too small"};
    if (grid.all_cells[1] < 3 || grid.all_cells[2] < 3)
        return {StatusCode::InvalidInput, "layout grid needs at least 3 cells on y and z"};
    int cells[4][3] = {{1, 2, 2}, {1, 2, 1}, {1, 1, 2}, {1, 1, 1}};
    int roles[4] = {2, 3, 2, 3};
    for (int k = 0; k < 4; ++k)
    {
        ActivePackage pkg;
        pkg.cell[0] = cells[k][0];
        pkg.cell[1] = cells[k][1];
        pkg.cell[2] = cells[k][2];
        pkg.role = roles[k];
        for (int s = 0; s < 64; ++s)
        {
            pkg.phi[s] = 1000.0 * (k + 1) + s;
            pkg.near_id[s] = 2;
        }
        int id = linear_cell(grid, pkg.cell[0], pkg.cell[1], pkg.cell[2]);
        level.cell_far_sign[static_cast<size_t>(id)] = 0;
        level.packages.push_back(pkg);
    }
    int pkg_count = 2 + static_cast<int>(level.packages.size());
    level.coarse_state_for_finer.grid = grid;
    level.coarse_state_for_finer.cell_package_index.assign(static_cast<size_t>(n), 1);
    level.coarse_state_for_finer.package_role = {0, 1};
    double far = grid.grid_spacing * grid.buffer_width;
    double tag = 0.001 * static_cast<double>(grid.level + 1);
    level.coarse_state_for_finer.package_phi.assign(static_cast<size_t>(pkg_count) * 64, far + tag);
    for (int s = 0; s < 64; ++s)
        level.coarse_state_for_finer.package_phi[s] = -far - tag;
    for (size_t p = 0; p < level.packages.size(); ++p)
    {
        auto &pkg = level.packages[p];
        int id = linear_cell(grid, pkg.cell[0], pkg.cell[1], pkg.cell[2]);
        level.coarse_state_for_finer.package_role.push_back(pkg.role);
        level.coarse_state_for_finer.cell_package_index[static_cast<size_t>(id)] = static_cast<unsigned>(p + 2);
        for (int s = 0; s < 64; ++s)
            level.coarse_state_for_finer.package_phi[(p + 2) * 64 + s] = pkg.phi[s];
    }
    return {};
}

void corrupt_legal_band(HostBand &band, TestProducerMode mode)
{
    if (band.levels.empty())
        return;
    if (mode == TestProducerMode::MissingCoarse && band.levels.size() > 1)
        band.levels[0].coarse_state_for_finer.cell_package_index.clear();
    else if (mode == TestProducerMode::BrokenFarMap && band.levels.size() > 1 &&
             !band.levels[0].coarse_state_for_finer.cell_package_index.empty())
        band.levels[0].coarse_state_for_finer.cell_package_index[0] = 999999u;
    else if (mode == TestProducerMode::NegativeLevel)
        band.levels[0].grid.level = -1;
    else if (mode == TestProducerMode::TooLargeLevel)
        band.levels.back().grid.level = static_cast<int>(band.levels.size()) + 3;
    else if (mode == TestProducerMode::WrongOrder && band.levels.size() > 1)
        std::swap(band.levels[0].grid.level, band.levels[1].grid.level);
    else if (mode == TestProducerMode::BadRole && !band.levels[0].packages.empty())
        band.levels[0].packages[0].role = 9;
    else if (mode == TestProducerMode::TruncatedPhi)
        band.levels[0].coarse_state_for_finer.package_phi.resize(
            band.levels[0].coarse_state_for_finer.package_phi.size() > 8
                ? band.levels[0].coarse_state_for_finer.package_phi.size() - 8
                : 0);
    else if (mode == TestProducerMode::FarInsideToOutside)
    {
        bool mutated = false;
        for (auto &level : band.levels)
        {
            if (level.coarse_state_for_finer.cell_package_index.empty())
                continue;
            for (size_t i = 0; i < level.cell_far_sign.size(); ++i)
            {
                if (level.cell_far_sign[i] < 0)
                {
                    level.coarse_state_for_finer.cell_package_index[i] = 1;
                    mutated = true;
                    break;
                }
            }
            if (mutated)
                break;
        }
        if (!mutated && !band.levels[0].coarse_state_for_finer.cell_package_index.empty())
        {
            for (size_t i = 0; i < band.levels[0].cell_far_sign.size(); ++i)
            {
                if (band.levels[0].cell_far_sign[i] > 0)
                {
                    band.levels[0].coarse_state_for_finer.cell_package_index[i] = 0;
                    break;
                }
            }
        }
    }
    else if ((mode == TestProducerMode::SwapActiveIndex || mode == TestProducerMode::SameRoleWrongPackage) &&
             band.levels[0].packages.size() >= 2)
    {
        int a = -1, b = -1;
        for (size_t i = 0; i < band.levels[0].packages.size(); ++i)
        {
            for (size_t j = i + 1; j < band.levels[0].packages.size(); ++j)
            {
                bool same_role = band.levels[0].packages[i].role == band.levels[0].packages[j].role;
                if (mode == TestProducerMode::SameRoleWrongPackage ? same_role : true)
                {
                    a = static_cast<int>(i);
                    b = static_cast<int>(j);
                    break;
                }
            }
            if (a >= 0)
                break;
        }
        if (a >= 0)
        {
            auto cell_id = [&](int p) {
                const auto &pkg = band.levels[0].packages[static_cast<size_t>(p)];
                return (pkg.cell[0] * band.levels[0].grid.all_cells[1] + pkg.cell[1]) * band.levels[0].grid.all_cells[2] +
                       pkg.cell[2];
            };
            std::swap(band.levels[0].coarse_state_for_finer.cell_package_index[static_cast<size_t>(cell_id(a))],
                      band.levels[0].coarse_state_for_finer.cell_package_index[static_cast<size_t>(cell_id(b))]);
        }
    }
    else if (mode == TestProducerMode::ShiftedLevelOrigin)
        band.levels[0].grid.mesh_lower[0] += 100.0;
    else if (mode == TestProducerMode::ShiftedCoarseOrigin)
        band.levels[0].coarse_state_for_finer.grid.mesh_lower[0] += 100.0;
}
} // namespace

void set_test_producer_mode(TestProducerMode mode)
{
    g_mode = mode;
}

TestProducerMode test_producer_mode()
{
    return g_mode;
}

Status test_backend_build(const MeshView &, const GridDesc *levels, int level_count,
                          const CoarseView *external_coarse, HostBand &out)
{
    out = {};
    Status acquired = runtime_acquire();
    if (!acquired.ok())
        return acquired;

    TestProducerMode mode = test_producer_mode();
    if (mode == TestProducerMode::FailAfterAlloc)
    {
        void *tmp = nullptr;
        cudaError_t rc = cudaMalloc(&tmp, std::numeric_limits<size_t>::max());
        if (rc == cudaSuccess)
            cudaFree(tmp);
        runtime_release();
        if (rc != cudaSuccess)
            return {StatusCode::BuildFailed, "CUDA allocation failed after an oversized request."};
        return {StatusCode::BuildFailed, "Oversized CUDA allocation unexpectedly succeeded."};
    }

    const CoarseView *coarse = external_coarse;
    for (int i = 0; i < level_count; ++i)
    {
        LevelResult level;
        Status st;
        if (mode == TestProducerMode::LayoutScramble)
            st = fill_level_layout(levels[i], level);
        else
            st = fill_level_cube(levels[i], coarse, level);
        if (!st.ok())
        {
            runtime_release();
            out = {};
            return st;
        }
        out.levels.push_back(std::move(level));
        coarse = &out.levels.back().coarse_state_for_finer;
    }

    corrupt_legal_band(out, mode);
    Status checked = validate_host_band(out, levels, level_count, external_coarse);
    runtime_release();
    if (!checked.ok())
    {
        out = {};
        return {checked.code, checked.message + " site=" + last_check_site()};
    }
    return {};
}
} // namespace adaptive_gpu
} // namespace SPH
