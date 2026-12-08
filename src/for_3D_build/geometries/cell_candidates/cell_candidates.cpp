#include "cell_candidates.h"

#include "cell_detail_classify.hpp"
#include "core_c2.h"
#include "gather.h"
#include "inner_a.h"
#include "pseudonormal.h"
#include "query.h"
#include "voxelize.h"

#include <stdexcept>
#include <utility>
#include <vector>

#ifdef SPHINXSYS_CELL_CANDIDATES_SYCL
#include "cell_candidates_sycl.h"
#endif

namespace SPH
{
namespace
{

cell_detail::Mesh makeMesh(const StdVec<std::array<Real, 3>> &vertices, const StdVec<std::array<int, 3>> &faces)
{
    cell_detail::Mesh mesh;
    mesh.vertices.reserve(vertices.size());
    for (const std::array<Real, 3> &vertex : vertices)
    {
        mesh.vertices.push_back(
            cell_detail::make_vec3(static_cast<double>(vertex[0]), static_cast<double>(vertex[1]),
                                   static_cast<double>(vertex[2])));
    }
    mesh.faces.reserve(faces.size());
    for (const std::array<int, 3> &face : faces)
    {
        mesh.faces.push_back(face);
    }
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

cell_detail::Grid makeGrid(const Vecd &mesh_lower, Real grid_spacing, const Arrayi &all_cells)
{
    cell_detail::Grid grid;
    grid.mesh_lower = cell_detail::make_vec3(static_cast<double>(mesh_lower[0]), static_cast<double>(mesh_lower[1]),
                                             static_cast<double>(mesh_lower[2]));
    grid.grid_spacing = static_cast<double>(grid_spacing);
    grid.data_spacing = grid.grid_spacing / static_cast<double>(cell_detail::kPackageSize);
    grid.cell_count[0] = all_cells[0];
    grid.cell_count[1] = all_cells[1];
    grid.cell_count[2] = all_cells[2];
    return grid;
}

void requireSeed(const std::vector<char> &is_seed)
{
    for (const char seed : is_seed)
    {
        if (seed != 0)
        {
            return;
        }
    }
    throw std::runtime_error("最粗层没有种子");
}

std::vector<double> packPoints(const Vecd *points, std::size_t count)
{
    std::vector<double> xyz(count * 3);
    for (std::size_t index = 0; index < count; ++index)
    {
        xyz[index * 3] = static_cast<double>(points[index][0]);
        xyz[index * 3 + 1] = static_cast<double>(points[index][1]);
        xyz[index * 3 + 2] = static_cast<double>(points[index][2]);
    }
    return xyz;
}

} // namespace

struct CellCandidateSet::Storage
{
    cell_detail::Mesh mesh;
    cell_detail::PseudonormalField field;
    cell_detail::Grid grid;
    std::vector<char> is_core;
    std::vector<int> offsets;
    std::vector<int> triangle_ids;
#ifdef SPHINXSYS_CELL_CANDIDATES_SYCL
    CellCandidateDevice *device = nullptr;
#endif
};

CellCandidateSet::CellCandidateSet() : storage_(std::make_unique<Storage>()) {}

CellCandidateSet::~CellCandidateSet()
{
#ifdef SPHINXSYS_CELL_CANDIDATES_SYCL
    if (storage_ != nullptr)
    {
        releaseCellCandidateDevice(storage_->device);
        storage_->device = nullptr;
    }
#endif
}

void CellCandidateSet::build(const StdVec<std::array<Real, 3>> &vertices, const StdVec<std::array<int, 3>> &faces,
                             const Vecd &mesh_lower, Real grid_spacing, const Arrayi &all_cells, bool use_device)
{
    if (use_device)
    {
#ifdef SPHINXSYS_CELL_CANDIDATES_SYCL
        if (!(grid_spacing > 0) || all_cells[0] < 1 || all_cells[1] < 1 || all_cells[2] < 1)
        {
            throw std::invalid_argument("最粗层网格间距和格子数必须为正");
        }
        storage_ = std::make_unique<Storage>();
        storage_->mesh = makeMesh(vertices, faces);
        storage_->field = cell_detail::build_pseudonormals(storage_->mesh);
        storage_->grid = makeGrid(mesh_lower, grid_spacing, all_cells);
        std::vector<std::array<double, 3>> vertices_d;
        vertices_d.reserve(storage_->mesh.vertices.size());
        for (const cell_detail::Vec3 &vertex : storage_->mesh.vertices)
        {
            vertices_d.push_back({vertex[0], vertex[1], vertex[2]});
        }
        const double lower[3] = {storage_->grid.mesh_lower[0], storage_->grid.mesh_lower[1],
                                 storage_->grid.mesh_lower[2]};
        const int counts[3] = {storage_->grid.cell_count[0], storage_->grid.cell_count[1],
                               storage_->grid.cell_count[2]};
        CellCandidateTables tables;
        storage_->device = buildCellCandidateDevice(vertices_d, storage_->mesh.faces, lower,
                                                    storage_->grid.grid_spacing, counts, tables);
        requireSeed(tables.is_seed);
        storage_->is_core = std::move(tables.is_core);
        storage_->offsets = std::move(tables.offsets);
        storage_->triangle_ids = std::move(tables.triangle_ids);
        return;
#else
        throw std::runtime_error("未打开 SPHINXSYS_CELL_CANDIDATES_SYCL，不能构建设备候选");
#endif
    }
    buildHost(vertices, faces, mesh_lower, grid_spacing, all_cells);
}

void CellCandidateSet::buildHost(const StdVec<std::array<Real, 3>> &vertices,
                                 const StdVec<std::array<int, 3>> &faces, const Vecd &mesh_lower, Real grid_spacing,
                                 const Arrayi &all_cells)
{
    if (!(grid_spacing > 0) || all_cells[0] < 1 || all_cells[1] < 1 || all_cells[2] < 1)
    {
        throw std::invalid_argument("最粗层网格间距和格子数必须为正");
    }
    storage_ = std::make_unique<Storage>();
    storage_->mesh = makeMesh(vertices, faces);
    storage_->field = cell_detail::build_pseudonormals(storage_->mesh);
    storage_->grid = makeGrid(mesh_lower, grid_spacing, all_cells);

    const cell_detail::SearchRegions regions = cell_detail::make_search_regions(1.0);
    const cell_detail::EigenCandidates eigen = cell_detail::voxelize(storage_->mesh, storage_->grid);
    requireSeed(eigen.is_seed);
    cell_detail::CoreClassification cores = cell_detail::CoreC2{}.classify(storage_->mesh, eigen, regions);
    cell_detail::fill_seed_distance_bounds(storage_->mesh, eigen, cores);
    cell_detail::QueryCandidates query;
    cell_detail::gather_core_queries(eigen, cores, regions, query);
    cell_detail::expand_inner_ring(storage_->grid, cores);
    cell_detail::InnerA{}.fill(storage_->mesh, eigen, cores, regions, query);

    const std::size_t cells = storage_->grid.cell_number();
    storage_->is_core = cores.is_core;
    storage_->offsets.assign(cells + 1, 0);
    for (std::size_t cell = 0; cell < cells; ++cell)
    {
        storage_->offsets[cell + 1] =
            storage_->offsets[cell] + static_cast<int>(query.triangles[cell].size());
    }
    storage_->triangle_ids.reserve(static_cast<std::size_t>(storage_->offsets.back()));
    for (const std::vector<int> &triangles : query.triangles)
    {
        storage_->triangle_ids.insert(storage_->triangle_ids.end(), triangles.begin(), triangles.end());
    }
}

Real CellCandidateSet::signedDistance(const Vecd &point) const
{
    const cell_detail::Vec3 probe =
        cell_detail::make_vec3(static_cast<double>(point[0]), static_cast<double>(point[1]),
                               static_cast<double>(point[2]));
    int ix = 0;
    int iy = 0;
    int iz = 0;
    cell_detail::cell_from_position(storage_->grid, probe, ix, iy, iz);
    const std::size_t cell = storage_->grid.linear_cell(ix, iy, iz);
    const int begin = storage_->offsets[cell];
    const int end = storage_->offsets[cell + 1];
    const std::vector<int> triangles(storage_->triangle_ids.begin() + begin, storage_->triangle_ids.begin() + end);
    return static_cast<Real>(
        cell_detail::signed_phi_on_triangles(storage_->mesh, storage_->field, triangles, probe));
}

bool CellCandidateSet::isCoarseCore(const Arrayi &cell_index) const
{
    if (cell_index[0] < 0 || cell_index[1] < 0 || cell_index[2] < 0 ||
        cell_index[0] >= storage_->grid.cell_count[0] || cell_index[1] >= storage_->grid.cell_count[1] ||
        cell_index[2] >= storage_->grid.cell_count[2])
    {
        return false;
    }
    const std::size_t cell = storage_->grid.linear_cell(cell_index[0], cell_index[1], cell_index[2]);
    return storage_->is_core[cell] != 0;
}

bool CellCandidateSet::prefersBatch() const
{
#ifdef SPHINXSYS_CELL_CANDIDATES_SYCL
    return storage_ != nullptr && storage_->device != nullptr;
#else
    return false;
#endif
}

void CellCandidateSet::queryDevice(const Vecd *points, Real *phi, std::size_t count, bool tiled) const
{
#ifdef SPHINXSYS_CELL_CANDIDATES_SYCL
    if (count == 0)
    {
        return;
    }
    const std::vector<double> xyz = packPoints(points, count);
    std::vector<float> device_phi(count);
    queryCellCandidateDevice(storage_->device, xyz.data(), count, device_phi.data(), tiled);
    for (std::size_t index = 0; index < count; ++index)
    {
        phi[index] = static_cast<Real>(device_phi[index]);
    }
#else
    (void)points;
    (void)phi;
    (void)count;
    (void)tiled;
#endif
}

void CellCandidateSet::queryBatch(const Vecd *points, Real *phi, std::size_t count) const
{
    if (prefersBatch())
    {
        queryDevice(points, phi, count, true);
        return;
    }
    for (std::size_t index = 0; index < count; ++index)
    {
        phi[index] = signedDistance(points[index]);
    }
}

void CellCandidateSet::queryCenters(const Vecd *points, Real *phi, std::size_t count) const
{
    if (prefersBatch())
    {
        queryDevice(points, phi, count, false);
        return;
    }
    queryBatch(points, phi, count);
}

} // namespace SPH
