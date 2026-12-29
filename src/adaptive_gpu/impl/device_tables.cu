#include "device_tables.cuh"

#include "build_diag.hpp"
#include "device_check.cuh"
#include "mesh.hpp"
#include "pseudonormal.hpp"

#include <chrono>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{
namespace {

void upload_floats(float *&device, const std::vector<float> &host, const char *step) {
    const auto t0 = std::chrono::steady_clock::now();
    const cudaError_t rc = cudaMalloc(&device, host.size() * sizeof(float));
    const double wait = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    build_diag_note_alloc("tables", "cudaMalloc", host.size() * sizeof(float), wait, static_cast<int>(rc), device);
    check_cuda(rc, step);
    const auto t1 = std::chrono::steady_clock::now();
    const cudaError_t cp = cudaMemcpy(device, host.data(), host.size() * sizeof(float), cudaMemcpyHostToDevice);
    build_diag_note_copy("H2D", host.size() * sizeof(float),
                         std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
    check_cuda(cp, step);
}

void upload_component(float *&device, const std::vector<Vec3> &source, int axis, const char *step) {
    std::vector<float> host(source.size());
    for (std::size_t index = 0; index < source.size(); ++index) {
        host[index] = static_cast<float>(source[index][axis]);
    }
    upload_floats(device, host, step);
}

} // namespace

void free_one(void *p) {
    const auto t0 = std::chrono::steady_clock::now();
    const cudaError_t rc = cudaFree(p);
    build_diag_note_free("tables", "cudaFree", 0, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                         static_cast<int>(rc), p);
}

void free_tables(DeviceTables &tables) {
    free_one(tables.x);
    free_one(tables.y);
    free_one(tables.z);
    free_one(tables.i0);
    free_one(tables.i1);
    free_one(tables.i2);
    free_one(tables.face_x);
    free_one(tables.face_y);
    free_one(tables.face_z);
    free_one(tables.edge_ab_x);
    free_one(tables.edge_ab_y);
    free_one(tables.edge_ab_z);
    free_one(tables.edge_bc_x);
    free_one(tables.edge_bc_y);
    free_one(tables.edge_bc_z);
    free_one(tables.edge_ca_x);
    free_one(tables.edge_ca_y);
    free_one(tables.edge_ca_z);
    free_one(tables.vertex_x);
    free_one(tables.vertex_y);
    free_one(tables.vertex_z);
    tables = {};
}

void upload_tables(const Mesh &mesh, const PseudonormalField &field, DeviceTables &tables) {
    tables.vertices = static_cast<int>(mesh.vertices.size());
    tables.triangles = static_cast<int>(mesh.faces.size());
    std::vector<float> x(mesh.vertices.size());
    std::vector<float> y(mesh.vertices.size());
    std::vector<float> z(mesh.vertices.size());
    for (std::size_t index = 0; index < mesh.vertices.size(); ++index) {
        x[index] = static_cast<float>(mesh.vertices[index][0]);
        y[index] = static_cast<float>(mesh.vertices[index][1]);
        z[index] = static_cast<float>(mesh.vertices[index][2]);
    }
    upload_floats(tables.x, x, "上传顶点 x");
    upload_floats(tables.y, y, "上传顶点 y");
    upload_floats(tables.z, z, "上传顶点 z");

    std::vector<int> i0(mesh.faces.size());
    std::vector<int> i1(mesh.faces.size());
    std::vector<int> i2(mesh.faces.size());
    for (std::size_t index = 0; index < mesh.faces.size(); ++index) {
        i0[index] = mesh.faces[index][0];
        i1[index] = mesh.faces[index][1];
        i2[index] = mesh.faces[index][2];
    }
    const std::size_t index_bytes = mesh.faces.size() * sizeof(int);
    auto malloc_note = [&](void **p, const char *step) {
        const auto t0 = std::chrono::steady_clock::now();
        const cudaError_t rc = cudaMalloc(p, index_bytes);
        build_diag_note_alloc("tables", "cudaMalloc", index_bytes,
                              std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                              static_cast<int>(rc), *p);
        check_cuda(rc, step);
    };
    malloc_note(reinterpret_cast<void **>(&tables.i0), "分配三角形 i0");
    malloc_note(reinterpret_cast<void **>(&tables.i1), "分配三角形 i1");
    malloc_note(reinterpret_cast<void **>(&tables.i2), "分配三角形 i2");
    check_cuda(cudaMemcpy(tables.i0, i0.data(), index_bytes, cudaMemcpyHostToDevice), "上传三角形 i0");
    check_cuda(cudaMemcpy(tables.i1, i1.data(), index_bytes, cudaMemcpyHostToDevice), "上传三角形 i1");
    check_cuda(cudaMemcpy(tables.i2, i2.data(), index_bytes, cudaMemcpyHostToDevice), "上传三角形 i2");
    build_diag_note_copy("H2D", index_bytes * 3, 0);

    upload_component(tables.face_x, field.face, 0, "上传面法向 x");
    upload_component(tables.face_y, field.face, 1, "上传面法向 y");
    upload_component(tables.face_z, field.face, 2, "上传面法向 z");
    upload_component(tables.edge_ab_x, field.edge_ab, 0, "上传边 AB x");
    upload_component(tables.edge_ab_y, field.edge_ab, 1, "上传边 AB y");
    upload_component(tables.edge_ab_z, field.edge_ab, 2, "上传边 AB z");
    upload_component(tables.edge_bc_x, field.edge_bc, 0, "上传边 BC x");
    upload_component(tables.edge_bc_y, field.edge_bc, 1, "上传边 BC y");
    upload_component(tables.edge_bc_z, field.edge_bc, 2, "上传边 BC z");
    upload_component(tables.edge_ca_x, field.edge_ca, 0, "上传边 CA x");
    upload_component(tables.edge_ca_y, field.edge_ca, 1, "上传边 CA y");
    upload_component(tables.edge_ca_z, field.edge_ca, 2, "上传边 CA z");
    upload_component(tables.vertex_x, field.vertex, 0, "上传顶点法向 x");
    upload_component(tables.vertex_y, field.vertex, 1, "上传顶点法向 y");
    upload_component(tables.vertex_z, field.vertex, 2, "上传顶点法向 z");
}

} // namespace adaptive_gpu
} // namespace SPH
