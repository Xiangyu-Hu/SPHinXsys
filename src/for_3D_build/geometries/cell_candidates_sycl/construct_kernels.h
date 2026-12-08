#pragma once

#include "device_tables.h"
#include "cell_detail_grid.hpp"
#include "cell_detail_mesh.hpp"

#include <sycl/sycl.hpp>

#include <cstdint>
#include <vector>

namespace cell_detail {

struct CoarseCandidateSet {
    Grid grid;
    std::vector<char> is_seed;
    std::vector<char> is_core;
    std::vector<char> is_inner;
    std::vector<double> center_distance;
    std::vector<int> offsets;
    std::vector<int> triangle_ids;
};

struct DeviceCoarseCandidates {
    Grid grid;
    int cells = 0;
    int triangles = 0;
    int *offsets = nullptr;
    int *triangle_ids = nullptr;
    std::uint8_t *is_seed = nullptr;
    std::uint8_t *is_core = nullptr;
    std::uint8_t *is_inner = nullptr;
    double *center_distance = nullptr;
};

// V1、C2、A-adaptive 都在设备上。空种子会抛出。返回的指针由调用者释放。
DeviceCoarseCandidates construct_coarse_candidates(sycl::queue &queue, const Mesh &mesh, const Grid &grid);

void free_coarse_candidates(sycl::queue &queue, DeviceCoarseCandidates &built);

CoarseCandidateSet copy_coarse_candidates(sycl::queue &queue, const DeviceCoarseCandidates &built);

} // namespace cell_detail
