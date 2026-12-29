#pragma once

#include "mesh.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace SPH
{
namespace adaptive_gpu
{

// 一个包在每个轴上有 4 个数据点，和 SPHInXsys 的 SparseMeshField<4> 相同。
inline constexpr int kPackageSize = 4;
inline constexpr int kDataPerPackage = kPackageSize * kPackageSize * kPackageSize;
inline constexpr int kNeighborhoodSize = 27;
// 网格外侧留出的包层数。远场距离 = grid_spacing * kBufferWidth。
inline constexpr int kBufferWidth = 2;

// 数据点在包内的下标。x 变化最慢，z 变化最快：ix * 16 + iy * 4 + iz。
inline int data_linear(int ix, int iy, int iz) {
    return ix * kPackageSize * kPackageSize + iy * kPackageSize + iz;
}

// 邻包在 3×3×3 里的槽位。dx、dy、dz 取 -1、0、1。
inline int neighborhood_slot(int dx, int dy, int dz) {
    return (dx + 1) * 9 + (dy + 1) * 3 + (dz + 1);
}

// 一层背景格。格子是包，不是数据点。
// mesh_lower 已经把 buffer 算进去，比 Mesh 的包围盒更靠外。
struct Grid {
    Vec3 mesh_lower{};
    double data_spacing = 0.0;
    double grid_spacing = 0.0;
    int cell_count[3]{};

    std::size_t cell_number() const {
        return static_cast<std::size_t>(cell_count[0]) * static_cast<std::size_t>(cell_count[1]) *
               static_cast<std::size_t>(cell_count[2]);
    }

    std::size_t linear_cell(int ix, int iy, int iz) const {
        return static_cast<std::size_t>(ix) * static_cast<std::size_t>(cell_count[1]) *
                   static_cast<std::size_t>(cell_count[2]) +
               static_cast<std::size_t>(iy) * static_cast<std::size_t>(cell_count[2]) +
               static_cast<std::size_t>(iz);
    }

    bool contains_cell(int ix, int iy, int iz) const {
        return ix >= 0 && iy >= 0 && iz >= 0 && ix < cell_count[0] && iy < cell_count[1] &&
               iz < cell_count[2];
    }
};

inline Grid make_grid(Vec3 lower, Vec3 upper, double data_spacing) {
    Grid grid;
    grid.data_spacing = data_spacing;
    grid.grid_spacing = data_spacing * static_cast<double>(kPackageSize);
    const double buffer = static_cast<double>(kBufferWidth) * grid.grid_spacing;
    grid.mesh_lower = lower - make_vec3(buffer, buffer, buffer);
    const Vec3 upper_with_buffer = upper + make_vec3(buffer, buffer, buffer);
    for (int axis = 0; axis < 3; ++axis) {
        const double extent = upper_with_buffer[axis] - grid.mesh_lower[axis];
        grid.cell_count[axis] = std::max(1, static_cast<int>(std::ceil(extent / grid.grid_spacing)));
    }
    return grid;
}

inline Vec3 cell_lower_corner(const Grid &grid, int ix, int iy, int iz) {
    return grid.mesh_lower + make_vec3(ix, iy, iz) * grid.grid_spacing;
}

inline Vec3 cell_center(const Grid &grid, int ix, int iy, int iz) {
    return cell_lower_corner(grid, ix, iy, iz) + make_vec3(1.0, 1.0, 1.0) * (0.5 * grid.grid_spacing);
}

// 数据点落在格子内部，距格子角点半个数据间距。
inline Vec3 data_position(const Grid &grid, int cell_x, int cell_y, int cell_z, int ix, int iy, int iz) {
    const Vec3 origin =
        cell_lower_corner(grid, cell_x, cell_y, cell_z) +
        make_vec3(1.0, 1.0, 1.0) * (0.5 * grid.data_spacing);
    return origin + make_vec3(ix, iy, iz) * grid.data_spacing;
}

inline void cell_from_position(const Grid &grid, const Vec3 &position, int &ix, int &iy, int &iz) {
    const int raw[3] = {
        static_cast<int>(std::floor((position[0] - grid.mesh_lower[0]) / grid.grid_spacing)),
        static_cast<int>(std::floor((position[1] - grid.mesh_lower[1]) / grid.grid_spacing)),
        static_cast<int>(std::floor((position[2] - grid.mesh_lower[2]) / grid.grid_spacing)),
    };
    const int indices[3] = {raw[0], raw[1], raw[2]};
    int *out[3] = {&ix, &iy, &iz};
    for (int axis = 0; axis < 3; ++axis) {
        *out[axis] = std::clamp(indices[axis], 0, grid.cell_count[axis] - 1);
    }
}

} // namespace adaptive_gpu
} // namespace SPH
