#pragma once

#include "mesh.hpp"
#include "pseudonormal.hpp"

namespace SPH
{
namespace adaptive_gpu
{

// 三角形顶点和三张伪法向。整个建带只上传一次。
struct DeviceTables {
    float *x = nullptr;
    float *y = nullptr;
    float *z = nullptr;
    int *i0 = nullptr;
    int *i1 = nullptr;
    int *i2 = nullptr;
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
    int triangles = 0;
    int vertices = 0;
};

void upload_tables(const Mesh &mesh, const PseudonormalField &field, DeviceTables &tables);
void free_tables(DeviceTables &tables);

} // namespace adaptive_gpu
} // namespace SPH
