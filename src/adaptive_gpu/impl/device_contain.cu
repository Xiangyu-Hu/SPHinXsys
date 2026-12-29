#include "device_contain.cuh"

#include "device_check.cuh"

namespace SPH
{
namespace adaptive_gpu
{
namespace {

__device__ void cell_from_index(DeviceGrid grid, int cell, int &ix, int &iy, int &iz) {
    const int plane = grid.ny * grid.nz;
    ix = cell / plane;
    const int remainder = cell - ix * plane;
    iy = remainder / grid.nz;
    iz = remainder - iy * grid.nz;
}

__device__ int linear_cell(DeviceGrid grid, int ix, int iy, int iz) {
    return ix * grid.ny * grid.nz + iy * grid.nz + iz;
}

__device__ bool contains_cell(DeviceGrid grid, int ix, int iy, int iz) {
    return ix >= 0 && iy >= 0 && iz >= 0 && ix < grid.nx && iy < grid.ny && iz < grid.nz;
}

__global__ void package_contain_kernel(DeviceGrid grid, const int *cell_x, const int *cell_y, const int *cell_z,
                                       const float *phi, int package_count, int *contain) {
    const int package = 2 + static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (package >= package_count) {
        return;
    }
    const float phi0 = phi[package * 64];
    int value = phi0 > 0.0f ? 1 : -1;
    for (int data = 0; data < 64; ++data) {
        if (phi[package * 64 + data] * phi0 < 0.0f) {
            value = 0;
            break;
        }
    }
    const int cell = linear_cell(grid, cell_x[package], cell_y[package], cell_z[package]);
    contain[cell] = value;
}

__global__ void diffuse_kernel(DeviceGrid grid, const int *contain, const std::uint32_t *package_index, int *next_contain,
                               std::uint32_t *next_package, int *changed) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    const int count = grid.nx * grid.ny * grid.nz;
    if (cell >= count) {
        return;
    }
    next_contain[cell] = contain[cell];
    next_package[cell] = package_index[cell];
    if (contain[cell] != 2) {
        return;
    }
    int ix = 0;
    int iy = 0;
    int iz = 0;
    cell_from_index(grid, cell, ix, iy, iz);
    bool touches_inside = false;
    bool touches_outside = false;
    for (int dx = -1; dx <= 1 && !touches_inside; ++dx) {
        for (int dy = -1; dy <= 1 && !touches_inside; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                const int nx = ix + dx;
                const int ny = iy + dy;
                const int nz = iz + dz;
                if (!contains_cell(grid, nx, ny, nz)) {
                    continue;
                }
                const int neighbor = contain[linear_cell(grid, nx, ny, nz)];
                if (neighbor == -1) {
                    touches_inside = true;
                    break;
                }
                if (neighbor == 1) {
                    touches_outside = true;
                }
            }
        }
    }
    if (touches_inside) {
        next_contain[cell] = -1;
        next_package[cell] = 0;
        atomicExch(changed, 1);
    } else if (touches_outside) {
        next_contain[cell] = 1;
        next_package[cell] = 1;
        atomicExch(changed, 1);
    }
}

} // namespace

void write_package_contain(DeviceLevel &level) {
    const int band_packages = level.package_count - 2;
    if (band_packages < 1) {
        return;
    }
    const int blocks = (band_packages + 255) / 256;
    package_contain_kernel<<<blocks, 256>>>(level.grid, level.package_cell_x, level.package_cell_y, level.package_cell_z,
                                            level.phi, level.package_count, level.cell_contain_id);
    check_cuda(cudaGetLastError(), "包内变号");
}

void diffuse_contain(DeviceLevel &level) {
    const int count = level.cell_number;
    int *next_contain = nullptr;
    std::uint32_t *next_package = nullptr;
    int *changed = nullptr;
    check_cuda(cudaMalloc(&next_contain, static_cast<std::size_t>(count) * sizeof(int)), "分配扩散号");
    check_cuda(cudaMalloc(&next_package, static_cast<std::size_t>(count) * sizeof(std::uint32_t)), "分配扩散包");
    check_cuda(cudaMalloc(&changed, sizeof(int)), "分配扩散标志");
    const int blocks = (count + 255) / 256;
    for (int round = 0; round < count; ++round) {
        check_cuda(cudaMemset(changed, 0, sizeof(int)), "清扩散标志");
        diffuse_kernel<<<blocks, 256>>>(level.grid, level.cell_contain_id, level.cell_package_index, next_contain,
                                        next_package, changed);
        check_cuda(cudaGetLastError(), "号扩散");
        int host_changed = 0;
        check_cuda(cudaMemcpy(&host_changed, changed, sizeof(int), cudaMemcpyDeviceToHost), "读扩散标志");
        std::swap(level.cell_contain_id, next_contain);
        std::swap(level.cell_package_index, next_package);
        if (host_changed == 0) {
            break;
        }
    }
    cudaFree(next_contain);
    cudaFree(next_package);
    cudaFree(changed);
}

} // namespace adaptive_gpu
} // namespace SPH
