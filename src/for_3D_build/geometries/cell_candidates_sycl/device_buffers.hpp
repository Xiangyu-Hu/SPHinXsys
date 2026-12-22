#pragma once

#include <cstdint>

namespace cell_detail {

enum class SyclQueryMode { Direct, Tiled };

struct SyclGrid {
    float lower_x = 0.0f;
    float lower_y = 0.0f;
    float lower_z = 0.0f;
    float data_spacing = 0.0f;
    float grid_spacing = 0.0f;
    int nx = 0;
    int ny = 0;
    int nz = 0;
};

struct SyclMesh {
    float *x = nullptr;
    float *y = nullptr;
    float *z = nullptr;
    int *i0 = nullptr;
    int *i1 = nullptr;
    int *i2 = nullptr;
    int vertices = 0;
    int triangles = 0;
};

struct SyclNormals {
    float *face_x = nullptr;
    float *face_y = nullptr;
    float *face_z = nullptr;
    float *edge_ab_x = nullptr;
    float *edge_ab_y = nullptr;
    float *edge_ab_z = nullptr;
    float *edge_bc_x = nullptr;
    float *edge_bc_y = nullptr;
    float *edge_bc_z = nullptr;
    float *edge_ca_x = nullptr;
    float *edge_ca_y = nullptr;
    float *edge_ca_z = nullptr;
    float *vertex_x = nullptr;
    float *vertex_y = nullptr;
    float *vertex_z = nullptr;
};

struct SyclCsr {
    int *offsets = nullptr;
    int *triangle_ids = nullptr;
    int cells = 0;
};

struct SyclLevel {
    SyclGrid grid;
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
};

struct QueryLaunch {
    SyclGrid coarse;
    SyclMesh mesh;
    SyclNormals normals;
    SyclCsr csr;
    int *empty_error = nullptr;
};

} // namespace cell_detail
