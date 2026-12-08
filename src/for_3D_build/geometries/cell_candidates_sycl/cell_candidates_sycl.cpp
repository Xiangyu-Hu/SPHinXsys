#include "cell_candidates_sycl.h"

#include "construct_kernels.h"
#include "device_alloc_stats.hpp"
#include "query_kernel.h"

#include <stdexcept>
#include <vector>

namespace SPH
{

struct CellCandidateDevice
{
    sycl::queue queue;
    cell_detail::DeviceGeometry geometry{};
    bool geometry_live = false;
};

namespace
{

cell_detail::Mesh make_mesh(const std::vector<std::array<double, 3>> &vertices,
                            const std::vector<std::array<int, 3>> &faces)
{
    cell_detail::Mesh mesh;
    mesh.vertices.reserve(vertices.size());
    for (const std::array<double, 3> &vertex : vertices)
    {
        mesh.vertices.push_back(cell_detail::make_vec3(vertex[0], vertex[1], vertex[2]));
    }
    mesh.faces = faces;
    if (!mesh.vertices.empty())
    {
        mesh.lower = mesh.vertices.front();
        mesh.upper = mesh.vertices.front();
        for (const cell_detail::Vec3 &vertex : mesh.vertices)
        {
            for (int axis = 0; axis < 3; ++axis)
            {
                if (vertex[axis] < mesh.lower[axis])
                {
                    mesh.lower[axis] = vertex[axis];
                }
                if (vertex[axis] > mesh.upper[axis])
                {
                    mesh.upper[axis] = vertex[axis];
                }
            }
        }
    }
    return mesh;
}

cell_detail::Grid make_sph_grid(const double mesh_lower[3], double grid_spacing, const int cell_count[3])
{
    cell_detail::Grid grid;
    grid.mesh_lower = cell_detail::make_vec3(mesh_lower[0], mesh_lower[1], mesh_lower[2]);
    grid.grid_spacing = grid_spacing;
    grid.data_spacing = grid_spacing / static_cast<double>(cell_detail::kPackageSize);
    grid.cell_count[0] = cell_count[0];
    grid.cell_count[1] = cell_count[1];
    grid.cell_count[2] = cell_count[2];
    return grid;
}

template <typename T>
T *device_alloc(sycl::queue &queue, std::size_t count)
{
    if (count == 0)
    {
        return nullptr;
    }
    T *pointer = sycl::malloc_device<T>(count, queue);
    if (pointer == nullptr)
    {
        throw std::runtime_error("设备内存不足");
    }
    cell_detail::device_bytes_add(pointer, count * sizeof(T));
    return pointer;
}

void device_release(sycl::queue &queue, void *pointer)
{
    if (pointer == nullptr)
    {
        return;
    }
    cell_detail::device_bytes_sub(pointer);
    sycl::free(pointer, queue);
}

cell_detail::QueryLaunch make_launch(const cell_detail::DeviceGeometry &geometry, int *empty_error)
{
    cell_detail::QueryLaunch launch;
    launch.coarse = geometry.coarse;
    launch.mesh = geometry.mesh;
    launch.normals = geometry.normals;
    launch.csr = geometry.csr;
    launch.empty_error = empty_error;
    return launch;
}

} // namespace

CellCandidateDevice *buildCellCandidateDevice(const std::vector<std::array<double, 3>> &vertices,
                                              const std::vector<std::array<int, 3>> &faces,
                                              const double mesh_lower[3], double grid_spacing,
                                              const int cell_count[3], CellCandidateTables &tables)
{
    if (!(grid_spacing > 0.0) || cell_count[0] < 1 || cell_count[1] < 1 || cell_count[2] < 1)
    {
        throw std::invalid_argument("最粗层网格间距和格子数必须为正");
    }
    const cell_detail::Mesh mesh = make_mesh(vertices, faces);
    const cell_detail::PseudonormalField field = cell_detail::build_pseudonormals(mesh);
    const cell_detail::Grid grid = make_sph_grid(mesh_lower, grid_spacing, cell_count);

    auto *session = new CellCandidateDevice{
        sycl::queue(sycl::gpu_selector_v, sycl::property_list{sycl::property::queue::in_order{}})};
    try
    {
        cell_detail::DeviceCoarseCandidates built =
            cell_detail::construct_coarse_candidates(session->queue, mesh, grid);
        const cell_detail::CoarseCandidateSet host = cell_detail::copy_coarse_candidates(session->queue, built);
        cell_detail::free_coarse_candidates(session->queue, built);
        bool any_seed = false;
        for (const char seed : host.is_seed)
        {
            if (seed != 0)
            {
                any_seed = true;
                break;
            }
        }
        if (!any_seed)
        {
            throw std::runtime_error("最粗层没有种子");
        }
        session->geometry =
            cell_detail::upload_geometry(session->queue, mesh, field, grid, host.offsets, host.triangle_ids);
        session->geometry_live = true;
        tables.is_seed = host.is_seed;
        tables.is_core = host.is_core;
        tables.offsets = host.offsets;
        tables.triangle_ids = host.triangle_ids;
        return session;
    }
    catch (...)
    {
        releaseCellCandidateDevice(session);
        throw;
    }
}

void queryCellCandidateDevice(CellCandidateDevice *device, const double *xyz, std::size_t count, float *phi,
                              bool tiled)
{
    if (device == nullptr || !device->geometry_live)
    {
        throw std::runtime_error("设备候选尚未构建");
    }
    if (count == 0)
    {
        return;
    }
    std::vector<float> px(count);
    std::vector<float> py(count);
    std::vector<float> pz(count);
    for (std::size_t index = 0; index < count; ++index)
    {
        px[index] = static_cast<float>(xyz[index * 3]);
        py[index] = static_cast<float>(xyz[index * 3 + 1]);
        pz[index] = static_cast<float>(xyz[index * 3 + 2]);
    }
    sycl::queue &queue = device->queue;
    float *device_x = device_alloc<float>(queue, count);
    float *device_y = device_alloc<float>(queue, count);
    float *device_z = device_alloc<float>(queue, count);
    float *device_phi = device_alloc<float>(queue, count);
    int *empty_error = device_alloc<int>(queue, 1);
    const int zero = 0;
    queue.memcpy(device_x, px.data(), count * sizeof(float));
    queue.memcpy(device_y, py.data(), count * sizeof(float));
    queue.memcpy(device_z, pz.data(), count * sizeof(float));
    queue.memcpy(empty_error, &zero, sizeof(int)).wait();
    try
    {
        cell_detail::launch_point_query(queue, tiled ? cell_detail::SyclQueryMode::Tiled : cell_detail::SyclQueryMode::Direct,
                                        make_launch(device->geometry, empty_error), device_x, device_y, device_z,
                                        static_cast<int>(count), device_phi);
        cell_detail::throw_if_empty(queue, empty_error);
        queue.memcpy(phi, device_phi, count * sizeof(float)).wait();
    }
    catch (...)
    {
        device_release(queue, device_x);
        device_release(queue, device_y);
        device_release(queue, device_z);
        device_release(queue, device_phi);
        device_release(queue, empty_error);
        throw;
    }
    device_release(queue, device_x);
    device_release(queue, device_y);
    device_release(queue, device_z);
    device_release(queue, device_phi);
    device_release(queue, empty_error);
}

void releaseCellCandidateDevice(CellCandidateDevice *device)
{
    if (device == nullptr)
    {
        return;
    }
    if (device->geometry_live)
    {
        cell_detail::free_geometry(device->queue, device->geometry);
        device->geometry_live = false;
    }
    delete device;
}

} // namespace SPH
