#pragma once

#include <cstdint>

namespace SPH
{
namespace adaptive_gpu
{

struct DeviceGrid {
    float lower_x = 0.0f;
    float lower_y = 0.0f;
    float lower_z = 0.0f;
    float data_spacing = 0.0f;
    float grid_spacing = 0.0f;
    int nx = 0;
    int ny = 0;
    int nz = 0;
};

struct DeviceLevel {
    DeviceGrid grid;
    std::uint32_t *cell_package_index = nullptr;
    int *cell_contain_id = nullptr;
    int *package_cell_x = nullptr;
    int *package_cell_y = nullptr;
    int *package_cell_z = nullptr;
    int *package_role = nullptr;
    float *phi = nullptr;
    int *near_interface = nullptr;
    std::uint32_t *neighborhood = nullptr;
    int package_count = 0;
    int cell_number = 0;
    int core_packages = 0;
    int inner_packages = 0;
    unsigned long long queries = 0;
};

} // namespace adaptive_gpu
} // namespace SPH
