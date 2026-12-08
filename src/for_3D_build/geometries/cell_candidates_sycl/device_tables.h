#pragma once

#include "device_buffers.hpp"
#include "cell_detail_grid.hpp"
#include "pseudonormal.h"

#include <sycl/sycl.hpp>

#include <vector>

namespace cell_detail {

struct DeviceGeometry {
    SyclMesh mesh;
    SyclNormals normals;
    SyclCsr csr;
    SyclGrid coarse;
};

SyclGrid sycl_grid(const Grid &grid);

DeviceGeometry upload_geometry(sycl::queue &queue, const Mesh &mesh, const PseudonormalField &field, const Grid &grid,
                               const std::vector<int> &offsets, const std::vector<int> &triangle_ids);

// 只上传网格和伪法向。CandidateCSR 由调用者接上已在设备上的指针。
DeviceGeometry upload_surface(sycl::queue &queue, const Mesh &mesh, const PseudonormalField &field, const Grid &grid);

void free_geometry(sycl::queue &queue, DeviceGeometry &geometry);

} // namespace cell_detail
