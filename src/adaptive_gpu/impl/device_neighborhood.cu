#include "device_neighborhood.cuh"

#include "device_check.cuh"

namespace SPH
{
namespace adaptive_gpu
{
namespace {

__device__ int linear_cell(DeviceGrid grid, int ix, int iy, int iz) {
    return ix * grid.ny * grid.nz + iy * grid.nz + iz;
}

__device__ bool contains_cell(DeviceGrid grid, int ix, int iy, int iz) {
    return ix >= 0 && iy >= 0 && iz >= 0 && ix < grid.nx && iy < grid.ny && iz < grid.nz;
}

__global__ void neighborhood_kernel(DeviceGrid grid, const int *cell_x, const int *cell_y, const int *cell_z,
                                    const std::uint32_t *package_index, int package_count, std::uint32_t *neighborhood) {
    const int package = 2 + static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (package >= package_count) {
        return;
    }
    const int cx = cell_x[package];
    const int cy = cell_y[package];
    const int cz = cell_z[package];
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                std::uint32_t neighbor = 1u;
                const int nx = cx + dx;
                const int ny = cy + dy;
                const int nz = cz + dz;
                if (contains_cell(grid, nx, ny, nz)) {
                    neighbor = package_index[linear_cell(grid, nx, ny, nz)];
                }
                const int slot = (dx + 1) * 9 + (dy + 1) * 3 + (dz + 1);
                neighborhood[package * 27 + slot] = neighbor;
            }
        }
    }
}

} // namespace

void write_neighborhood(DeviceLevel &level) {
    const int band_packages = level.package_count - 2;
    if (band_packages < 1) {
        return;
    }
    const int blocks = (band_packages + 255) / 256;
    neighborhood_kernel<<<blocks, 256>>>(level.grid, level.package_cell_x, level.package_cell_y, level.package_cell_z,
                                         level.cell_package_index, level.package_count, level.neighborhood);
    check_cuda(cudaGetLastError(), "邻域");
}

} // namespace adaptive_gpu
} // namespace SPH
