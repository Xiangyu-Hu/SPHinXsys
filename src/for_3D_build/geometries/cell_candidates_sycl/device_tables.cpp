#include "device_tables.h"

#include "device_alloc_stats.hpp"

#include <stdexcept>

namespace cell_detail {
namespace {

template <typename T>
T *device_copy(sycl::queue &queue, const T *source, std::size_t count) {
    if (count == 0) {
        return nullptr;
    }
    T *device = sycl::malloc_device<T>(count, queue);
    if (device == nullptr) {
        throw std::runtime_error("设备内存不足");
    }
    device_bytes_add(device, count * sizeof(T));
    queue.memcpy(device, source, count * sizeof(T)).wait();
    return device;
}

template <typename T>
void device_free(sycl::queue &queue, T *&pointer) {
    if (pointer != nullptr) {
        device_bytes_sub(pointer);
        sycl::free(pointer, queue);
        pointer = nullptr;
    }
}

std::vector<float> component(const std::vector<Vec3> &values, int axis) {
    std::vector<float> out(values.size());
    for (std::size_t index = 0; index < values.size(); ++index) {
        out[index] = static_cast<float>(values[index][axis]);
    }
    return out;
}

} // namespace

SyclGrid sycl_grid(const Grid &grid) {
    SyclGrid out;
    out.lower_x = static_cast<float>(grid.mesh_lower[0]);
    out.lower_y = static_cast<float>(grid.mesh_lower[1]);
    out.lower_z = static_cast<float>(grid.mesh_lower[2]);
    out.data_spacing = static_cast<float>(grid.data_spacing);
    out.grid_spacing = static_cast<float>(grid.grid_spacing);
    out.nx = grid.cell_count[0];
    out.ny = grid.cell_count[1];
    out.nz = grid.cell_count[2];
    return out;
}

DeviceGeometry upload_geometry(sycl::queue &queue, const Mesh &mesh, const PseudonormalField &field, const Grid &grid,
                               const std::vector<int> &offsets, const std::vector<int> &triangle_ids) {
    const std::vector<float> x = component(mesh.vertices, 0);
    const std::vector<float> y = component(mesh.vertices, 1);
    const std::vector<float> z = component(mesh.vertices, 2);
    std::vector<int> i0(mesh.faces.size());
    std::vector<int> i1(mesh.faces.size());
    std::vector<int> i2(mesh.faces.size());
    for (std::size_t face = 0; face < mesh.faces.size(); ++face) {
        i0[face] = mesh.faces[face][0];
        i1[face] = mesh.faces[face][1];
        i2[face] = mesh.faces[face][2];
    }
    const std::vector<float> face_x = component(field.face, 0);
    const std::vector<float> face_y = component(field.face, 1);
    const std::vector<float> face_z = component(field.face, 2);
    const std::vector<float> edge_ab_x = component(field.edge_ab, 0);
    const std::vector<float> edge_ab_y = component(field.edge_ab, 1);
    const std::vector<float> edge_ab_z = component(field.edge_ab, 2);
    const std::vector<float> edge_bc_x = component(field.edge_bc, 0);
    const std::vector<float> edge_bc_y = component(field.edge_bc, 1);
    const std::vector<float> edge_bc_z = component(field.edge_bc, 2);
    const std::vector<float> edge_ca_x = component(field.edge_ca, 0);
    const std::vector<float> edge_ca_y = component(field.edge_ca, 1);
    const std::vector<float> edge_ca_z = component(field.edge_ca, 2);
    const std::vector<float> vertex_x = component(field.vertex, 0);
    const std::vector<float> vertex_y = component(field.vertex, 1);
    const std::vector<float> vertex_z = component(field.vertex, 2);

    DeviceGeometry geometry;
    geometry.coarse = sycl_grid(grid);
    geometry.mesh.vertices = static_cast<int>(mesh.vertices.size());
    geometry.mesh.triangles = static_cast<int>(mesh.faces.size());
    geometry.mesh.x = device_copy(queue, x.data(), x.size());
    geometry.mesh.y = device_copy(queue, y.data(), y.size());
    geometry.mesh.z = device_copy(queue, z.data(), z.size());
    geometry.mesh.i0 = device_copy(queue, i0.data(), i0.size());
    geometry.mesh.i1 = device_copy(queue, i1.data(), i1.size());
    geometry.mesh.i2 = device_copy(queue, i2.data(), i2.size());
    geometry.normals.face_x = device_copy(queue, face_x.data(), face_x.size());
    geometry.normals.face_y = device_copy(queue, face_y.data(), face_y.size());
    geometry.normals.face_z = device_copy(queue, face_z.data(), face_z.size());
    geometry.normals.edge_ab_x = device_copy(queue, edge_ab_x.data(), edge_ab_x.size());
    geometry.normals.edge_ab_y = device_copy(queue, edge_ab_y.data(), edge_ab_y.size());
    geometry.normals.edge_ab_z = device_copy(queue, edge_ab_z.data(), edge_ab_z.size());
    geometry.normals.edge_bc_x = device_copy(queue, edge_bc_x.data(), edge_bc_x.size());
    geometry.normals.edge_bc_y = device_copy(queue, edge_bc_y.data(), edge_bc_y.size());
    geometry.normals.edge_bc_z = device_copy(queue, edge_bc_z.data(), edge_bc_z.size());
    geometry.normals.edge_ca_x = device_copy(queue, edge_ca_x.data(), edge_ca_x.size());
    geometry.normals.edge_ca_y = device_copy(queue, edge_ca_y.data(), edge_ca_y.size());
    geometry.normals.edge_ca_z = device_copy(queue, edge_ca_z.data(), edge_ca_z.size());
    geometry.normals.vertex_x = device_copy(queue, vertex_x.data(), vertex_x.size());
    geometry.normals.vertex_y = device_copy(queue, vertex_y.data(), vertex_y.size());
    geometry.normals.vertex_z = device_copy(queue, vertex_z.data(), vertex_z.size());
    geometry.csr.cells = static_cast<int>(grid.cell_number());
    geometry.csr.offsets = device_copy(queue, offsets.data(), offsets.size());
    geometry.csr.triangle_ids = device_copy(queue, triangle_ids.data(), triangle_ids.size());
    return geometry;
}

DeviceGeometry upload_surface(sycl::queue &queue, const Mesh &mesh, const PseudonormalField &field, const Grid &grid) {
    DeviceGeometry geometry = upload_geometry(queue, mesh, field, grid, {}, {});
    geometry.csr.cells = static_cast<int>(grid.cell_number());
    return geometry;
}

void free_geometry(sycl::queue &queue, DeviceGeometry &geometry) {
    device_free(queue, geometry.mesh.x);
    device_free(queue, geometry.mesh.y);
    device_free(queue, geometry.mesh.z);
    device_free(queue, geometry.mesh.i0);
    device_free(queue, geometry.mesh.i1);
    device_free(queue, geometry.mesh.i2);
    device_free(queue, geometry.normals.face_x);
    device_free(queue, geometry.normals.face_y);
    device_free(queue, geometry.normals.face_z);
    device_free(queue, geometry.normals.edge_ab_x);
    device_free(queue, geometry.normals.edge_ab_y);
    device_free(queue, geometry.normals.edge_ab_z);
    device_free(queue, geometry.normals.edge_bc_x);
    device_free(queue, geometry.normals.edge_bc_y);
    device_free(queue, geometry.normals.edge_bc_z);
    device_free(queue, geometry.normals.edge_ca_x);
    device_free(queue, geometry.normals.edge_ca_y);
    device_free(queue, geometry.normals.edge_ca_z);
    device_free(queue, geometry.normals.vertex_x);
    device_free(queue, geometry.normals.vertex_y);
    device_free(queue, geometry.normals.vertex_z);
    device_free(queue, geometry.csr.offsets);
    device_free(queue, geometry.csr.triangle_ids);
}

} // namespace cell_detail
