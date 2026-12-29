#include "device_packages.cuh"

#include "device_check.cuh"

#include <thrust/device_ptr.h>
#include <thrust/scan.h>

namespace SPH
{
namespace adaptive_gpu
{
namespace {

constexpr int kFarInside = 0;
constexpr int kFarOutside = 1;
constexpr int kInner = 2;
constexpr int kCore = 3;

int scanned_total(const int *flags, const int *scan, int count) {
    if (count < 1) {
        return 0;
    }
    int last_flag = 0;
    int last_scan = 0;
    check_cuda(cudaMemcpy(&last_flag, flags + (count - 1), sizeof(int), cudaMemcpyDeviceToHost), "读扫描标志");
    check_cuda(cudaMemcpy(&last_scan, scan + (count - 1), sizeof(int), cudaMemcpyDeviceToHost), "读扫描前缀");
    return last_scan + last_flag;
}

void exclusive_scan(const int *flags, int *scan, int count) {
    thrust::exclusive_scan(thrust::device_ptr<const int>(flags), thrust::device_ptr<const int>(flags) + count,
                           thrust::device_ptr<int>(scan));
}

__device__ int linear_cell(DeviceGrid grid, int ix, int iy, int iz) {
    return ix * grid.ny * grid.nz + iy * grid.nz + iz;
}

__device__ bool contains_cell(DeviceGrid grid, int ix, int iy, int iz) {
    return ix >= 0 && iy >= 0 && iz >= 0 && ix < grid.nx && iy < grid.ny && iz < grid.nz;
}

__device__ void cell_from_index(DeviceGrid grid, int cell, int &ix, int &iy, int &iz) {
    const int plane = grid.ny * grid.nz;
    ix = cell / plane;
    const int remainder = cell - ix * plane;
    iy = remainder / grid.nz;
    iz = remainder - iy * grid.nz;
}

__device__ void cell_from_position(DeviceGrid grid, float x, float y, float z, int &ix, int &iy, int &iz) {
    const int raw_x = static_cast<int>(floorf((x - grid.lower_x) / grid.grid_spacing));
    const int raw_y = static_cast<int>(floorf((y - grid.lower_y) / grid.grid_spacing));
    const int raw_z = static_cast<int>(floorf((z - grid.lower_z) / grid.grid_spacing));
    ix = max(0, min(grid.nx - 1, raw_x));
    iy = max(0, min(grid.ny - 1, raw_y));
    iz = max(0, min(grid.nz - 1, raw_z));
}

__device__ float probe_phi(const DeviceLevel &coarse, float x, float y, float z) {
    int ix = 0;
    int iy = 0;
    int iz = 0;
    cell_from_position(coarse.grid, x, y, z, ix, iy, iz);
    const int cell = linear_cell(coarse.grid, ix, iy, iz);
    const unsigned int package = coarse.cell_package_index[cell];
    const int role = coarse.package_role[package];
    if (role == kFarInside || role == kFarOutside) {
        return coarse.phi[package * 64];
    }
    const float origin_x =
        coarse.grid.lower_x + static_cast<float>(ix) * coarse.grid.grid_spacing + 0.5f * coarse.grid.data_spacing;
    const float origin_y =
        coarse.grid.lower_y + static_cast<float>(iy) * coarse.grid.grid_spacing + 0.5f * coarse.grid.data_spacing;
    const float origin_z =
        coarse.grid.lower_z + static_cast<float>(iz) * coarse.grid.grid_spacing + 0.5f * coarse.grid.data_spacing;
    const int dix = max(0, min(3, static_cast<int>(rintf((x - origin_x) / coarse.grid.data_spacing))));
    const int diy = max(0, min(3, static_cast<int>(rintf((y - origin_y) / coarse.grid.data_spacing))));
    const int diz = max(0, min(3, static_cast<int>(rintf((z - origin_z) / coarse.grid.data_spacing))));
    return coarse.phi[package * 64 + dix * 16 + diy * 4 + diz];
}

__device__ bool coarse_cell_is_core(const DeviceLevel &coarse, float x, float y, float z) {
    int ix = 0;
    int iy = 0;
    int iz = 0;
    cell_from_position(coarse.grid, x, y, z, ix, iy, iz);
    const unsigned int package = coarse.cell_package_index[linear_cell(coarse.grid, ix, iy, iz)];
    return coarse.package_role[package] == kCore;
}

__global__ void classify_from_coarse_kernel(DeviceLevel coarse, DeviceGrid grid, std::uint32_t *package_index,
                                           int *contain, int *needs_query) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    const int cell_number = grid.nx * grid.ny * grid.nz;
    if (cell >= cell_number) {
        return;
    }
    int ix = 0;
    int iy = 0;
    int iz = 0;
    cell_from_index(grid, cell, ix, iy, iz);
    const float x = grid.lower_x + (static_cast<float>(ix) + 0.5f) * grid.grid_spacing;
    const float y = grid.lower_y + (static_cast<float>(iy) + 0.5f) * grid.grid_spacing;
    const float z = grid.lower_z + (static_cast<float>(iz) + 0.5f) * grid.grid_spacing;
    const float coarse_phi = probe_phi(coarse, x, y, z);
    package_index[cell] = coarse_phi < 0.0f ? 0u : 1u;
    const float far_distance = grid.grid_spacing * 2.0f;
    if (fabsf(coarse_phi) > far_distance) {
        contain[cell] = coarse_phi < 0.0f ? -1 : 1;
    }
    needs_query[cell] = coarse_cell_is_core(coarse, x, y, z) ? 1 : 0;
}

__global__ void fill_identity_kernel(int *cells, int count) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (cell < count) {
        cells[cell] = cell;
    }
}

__global__ void fill_ones_kernel(int *values, int count) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (cell < count) {
        values[cell] = 1;
    }
}

__global__ void scatter_selected_kernel(const int *flags, const int *scan, int *selected, int count) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (cell < count && flags[cell]) {
        selected[scan[cell]] = cell;
    }
}

__global__ void mark_core_kernel(const int *needs_query, const float *center_phi, float grid_spacing, int *is_core,
                                 int count) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (cell >= count) {
        return;
    }
    is_core[cell] = needs_query[cell] && fabsf(center_phi[cell]) < grid_spacing ? 1 : 0;
}

__global__ void mark_inner_kernel(DeviceGrid grid, const int *is_core, int *is_inner) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    const int count = grid.nx * grid.ny * grid.nz;
    if (cell >= count) {
        return;
    }
    is_inner[cell] = 0;
    if (is_core[cell]) {
        return;
    }
    int ix = 0;
    int iy = 0;
    int iz = 0;
    cell_from_index(grid, cell, ix, iy, iz);
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                if (dx == 0 && dy == 0 && dz == 0) {
                    continue;
                }
                const int nx = ix + dx;
                const int ny = iy + dy;
                const int nz = iz + dz;
                if (contains_cell(grid, nx, ny, nz) && is_core[linear_cell(grid, nx, ny, nz)]) {
                    is_inner[cell] = 1;
                    return;
                }
            }
        }
    }
}

__global__ void assign_package_kernel(DeviceGrid grid, const int *is_core, const int *core_scan, int core_count,
                                      const int *is_inner, const int *inner_scan, int *cell_x, int *cell_y, int *cell_z,
                                      int *role, std::uint32_t *package_index) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    const int count = grid.nx * grid.ny * grid.nz;
    if (cell >= count) {
        return;
    }
    int package = -1;
    int package_role = kInner;
    if (is_core[cell]) {
        package = 2 + core_scan[cell];
        package_role = kCore;
    } else if (is_inner[cell]) {
        package = 2 + core_count + inner_scan[cell];
        package_role = kInner;
    }
    if (package < 0) {
        return;
    }
    int ix = 0;
    int iy = 0;
    int iz = 0;
    cell_from_index(grid, cell, ix, iy, iz);
    cell_x[package] = ix;
    cell_y[package] = iy;
    cell_z[package] = iz;
    role[package] = package_role;
    package_index[cell] = static_cast<std::uint32_t>(package);
}

__global__ void initialize_far_kernel(float far_distance, float *phi, int *near_interface, std::uint32_t *neighborhood,
                                     int *cell_x, int *cell_y, int *cell_z, int *role) {
    const int package = static_cast<int>(threadIdx.x);
    if (package > 1) {
        return;
    }
    const float value = package == 0 ? -far_distance : far_distance;
    const int near_id = package == 0 ? -2 : 2;
    cell_x[package] = -1;
    cell_y[package] = -1;
    cell_z[package] = -1;
    role[package] = package == 0 ? kFarInside : kFarOutside;
    for (int data = 0; data < 64; ++data) {
        phi[package * 64 + data] = value;
        near_interface[package * 64 + data] = near_id;
    }
    for (int slot = 0; slot < 27; ++slot) {
        neighborhood[package * 27 + slot] = static_cast<std::uint32_t>(package);
    }
}

int launch_count(int count) {
    return (count + 255) / 256;
}

} // namespace

int select_cell_queries(const DeviceLevel *coarse, DeviceLevel &level, int *&queried_cells, int *&needs_query) {
    const int count = level.cell_number;
    check_cuda(cudaMalloc(&needs_query, static_cast<std::size_t>(count) * sizeof(int)), "分配询问标记");
    if (coarse == nullptr) {
        check_cuda(cudaMalloc(&queried_cells, static_cast<std::size_t>(count) * sizeof(int)), "分配询问格子");
        fill_identity_kernel<<<launch_count(count), 256>>>(queried_cells, count);
        fill_ones_kernel<<<launch_count(count), 256>>>(needs_query, count);
        check_cuda(cudaGetLastError(), "填充全部格子");
        return count;
    }

    classify_from_coarse_kernel<<<launch_count(count), 256>>>(*coarse, level.grid, level.cell_package_index,
                                                             level.cell_contain_id, needs_query);
    check_cuda(cudaGetLastError(), "按粗层筛选格子");
    int *scan = nullptr;
    check_cuda(cudaMalloc(&scan, static_cast<std::size_t>(count) * sizeof(int)), "分配询问扫描");
    exclusive_scan(needs_query, scan, count);
    const int selected = scanned_total(needs_query, scan, count);
    if (selected > 0) {
        check_cuda(cudaMalloc(&queried_cells, static_cast<std::size_t>(selected) * sizeof(int)), "分配询问格子");
        scatter_selected_kernel<<<launch_count(count), 256>>>(needs_query, scan, queried_cells, count);
        check_cuda(cudaGetLastError(), "收集要问的格子");
    }
    cudaFree(scan);
    return selected;
}

void build_packages(DeviceLevel &level, const int *needs_query, const float *center_phi) {
    const int count = level.cell_number;
    int *is_core = nullptr;
    int *is_inner = nullptr;
    int *core_scan = nullptr;
    int *inner_scan = nullptr;
    check_cuda(cudaMalloc(&is_core, static_cast<std::size_t>(count) * sizeof(int)), "分配核心标记");
    check_cuda(cudaMalloc(&is_inner, static_cast<std::size_t>(count) * sizeof(int)), "分配内部标记");
    check_cuda(cudaMalloc(&core_scan, static_cast<std::size_t>(count) * sizeof(int)), "分配核心扫描");
    check_cuda(cudaMalloc(&inner_scan, static_cast<std::size_t>(count) * sizeof(int)), "分配内部扫描");

    mark_core_kernel<<<launch_count(count), 256>>>(needs_query, center_phi, level.grid.grid_spacing, is_core, count);
    check_cuda(cudaGetLastError(), "标记核心包");
    mark_inner_kernel<<<launch_count(count), 256>>>(level.grid, is_core, is_inner);
    check_cuda(cudaGetLastError(), "标记内部包");
    exclusive_scan(is_core, core_scan, count);
    exclusive_scan(is_inner, inner_scan, count);
    level.core_packages = scanned_total(is_core, core_scan, count);
    level.inner_packages = scanned_total(is_inner, inner_scan, count);
    level.package_count = 2 + level.core_packages + level.inner_packages;

    const std::size_t packages = static_cast<std::size_t>(level.package_count);
    check_cuda(cudaMalloc(&level.package_cell_x, packages * sizeof(int)), "分配包坐标 x");
    check_cuda(cudaMalloc(&level.package_cell_y, packages * sizeof(int)), "分配包坐标 y");
    check_cuda(cudaMalloc(&level.package_cell_z, packages * sizeof(int)), "分配包坐标 z");
    check_cuda(cudaMalloc(&level.package_role, packages * sizeof(int)), "分配包角色");
    check_cuda(cudaMalloc(&level.phi, packages * 64 * sizeof(float)), "分配 phi");
    check_cuda(cudaMalloc(&level.near_interface, packages * 64 * sizeof(int)), "分配 near_interface");
    check_cuda(cudaMalloc(&level.neighborhood, packages * 27 * sizeof(std::uint32_t)), "分配邻域");

    const float far_distance = level.grid.grid_spacing * 2.0f;
    initialize_far_kernel<<<1, 2>>>(far_distance, level.phi, level.near_interface, level.neighborhood,
                                    level.package_cell_x, level.package_cell_y, level.package_cell_z,
                                    level.package_role);
    check_cuda(cudaGetLastError(), "初始化远场包");
    assign_package_kernel<<<launch_count(count), 256>>>(
        level.grid, is_core, core_scan, level.core_packages, is_inner, inner_scan, level.package_cell_x,
        level.package_cell_y, level.package_cell_z, level.package_role, level.cell_package_index);
    check_cuda(cudaGetLastError(), "写入包下标");

    cudaFree(is_core);
    cudaFree(is_inner);
    cudaFree(core_scan);
    cudaFree(inner_scan);
}

} // namespace adaptive_gpu
} // namespace SPH
