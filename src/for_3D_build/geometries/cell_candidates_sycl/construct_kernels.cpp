#include "construct_kernels.h"

#include "device_alloc_stats.hpp"
#include "sycl_geometry.hpp"
#include "cell_detail_point_triangle.cuh"
#include "cell_detail_search_regions.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace cell_detail {
namespace {

struct DGrid {
    double ox = 0.0;
    double oy = 0.0;
    double oz = 0.0;
    double h = 0.0;
    int nx = 0;
    int ny = 0;
    int nz = 0;
};

struct OffsetList {
    const int *dx = nullptr;
    const int *dy = nullptr;
    const int *dz = nullptr;
    int count = 0;
};

struct DoubleMesh {
    const double *x = nullptr;
    const double *y = nullptr;
    const double *z = nullptr;
    const int *i0 = nullptr;
    const int *i1 = nullptr;
    const int *i2 = nullptr;
    int triangles = 0;
};

template <typename T>
T *alloc_n(sycl::queue &queue, std::size_t count) {
    if (count == 0) {
        return nullptr;
    }
    T *pointer = sycl::malloc_device<T>(count, queue);
    if (pointer == nullptr) {
        throw std::runtime_error("设备内存不足");
    }
    device_bytes_add(pointer, count * sizeof(T));
    return pointer;
}

void free_n(sycl::queue &queue, void *pointer) {
    if (pointer == nullptr) {
        return;
    }
    device_bytes_sub(pointer);
    sycl::free(pointer, queue);
}

template <typename Kernel>
void for_n(sycl::queue &queue, int count, Kernel kernel) {
    if (count <= 0) {
        return;
    }
    queue.parallel_for(sycl::range<1>(static_cast<std::size_t>(count)), [=](sycl::id<1> id) { kernel(static_cast<int>(id[0])); })
        .wait();
}

constexpr int kScanBlock = 256;

template <typename Flag>
void exclusive_scan(sycl::queue &queue, const Flag *input, int count, int *exclusive, int &total)
{
    total = 0;
    if (count <= 0)
    {
        return;
    }
    const auto max_group = queue.get_device().get_info<sycl::info::device::max_work_group_size>();
    if (max_group < static_cast<std::size_t>(kScanBlock))
    {
        throw std::runtime_error("设备的 work-group 小于 256");
    }
    const int blocks = (count + kScanBlock - 1) / kScanBlock;
    int *sums = sycl::malloc_device<int>(static_cast<std::size_t>(blocks), queue);
    if (sums == nullptr)
    {
        throw std::runtime_error("设备内存不足");
    }
    device_bytes_add(sums, static_cast<std::uint64_t>(blocks) * sizeof(int));
    queue.submit([&](sycl::handler &handler) {
            sycl::local_accessor<int, 1> local(kScanBlock, handler);
            handler.parallel_for(sycl::nd_range<1>(static_cast<std::size_t>(blocks * kScanBlock), kScanBlock),
                                 [=](sycl::nd_item<1> item) {
                                     const int lid = static_cast<int>(item.get_local_id(0));
                                     const int gid = static_cast<int>(item.get_global_id(0));
                                     const int value = gid < count ? static_cast<int>(input[gid]) : 0;
                                     local[lid] = value;
                                     item.barrier(sycl::access::fence_space::local_space);
                                     for (int offset = 1; offset < kScanBlock; offset <<= 1)
                                     {
                                         const int add = lid >= offset ? local[lid - offset] : 0;
                                         item.barrier(sycl::access::fence_space::local_space);
                                         local[lid] += add;
                                         item.barrier(sycl::access::fence_space::local_space);
                                     }
                                     if (gid < count)
                                     {
                                         exclusive[gid] = local[lid] - value;
                                     }
                                     if (lid == kScanBlock - 1)
                                     {
                                         sums[item.get_group(0)] = local[lid];
                                     }
                                 });
        })
        .wait();
    if (blocks == 1)
    {
        queue.memcpy(&total, sums, sizeof(int)).wait();
        device_bytes_sub(sums);
        sycl::free(sums, queue);
        return;
    }
    int *prefix = sycl::malloc_device<int>(static_cast<std::size_t>(blocks), queue);
    if (prefix == nullptr)
    {
        device_bytes_sub(sums);
        sycl::free(sums, queue);
        throw std::runtime_error("设备内存不足");
    }
    device_bytes_add(prefix, static_cast<std::uint64_t>(blocks) * sizeof(int));
    exclusive_scan<int>(queue, sums, blocks, prefix, total);
    for_n(queue, count, [=](int index) { exclusive[index] += prefix[index / kScanBlock]; });
    device_bytes_sub(prefix);
    sycl::free(prefix, queue);
    device_bytes_sub(sums);
    sycl::free(sums, queue);
}

void launch_scan_int(sycl::queue &queue, const int *input, int count, int *exclusive, int &total)
{
    exclusive_scan<int>(queue, input, count, exclusive, total);
}

void launch_inner_ring(sycl::queue &queue, SyclGrid grid, const std::uint8_t *is_core, std::uint8_t *is_inner,
                       int cell_number)
{
    queue.memset(is_inner, 0, static_cast<std::size_t>(cell_number)).wait();
    for_n(queue, cell_number, [=](int index) {
        if (is_core[index] != 0)
        {
            return;
        }
        int ix = 0;
        int iy = 0;
        int iz = 0;
        cell_coordinates(grid, index, ix, iy, iz);
        bool neighbor = false;
        for (int dx = -1; dx <= 1 && !neighbor; ++dx)
        {
            for (int dy = -1; dy <= 1 && !neighbor; ++dy)
            {
                for (int dz = -1; dz <= 1; ++dz)
                {
                    if (dx == 0 && dy == 0 && dz == 0)
                    {
                        continue;
                    }
                    const int nx = ix + dx;
                    const int ny = iy + dy;
                    const int nz = iz + dz;
                    if (cell_inside(grid, nx, ny, nz) && is_core[linear_cell(grid, nx, ny, nz)] != 0)
                    {
                        neighbor = true;
                        break;
                    }
                }
            }
        }
        if (neighbor)
        {
            is_inner[index] = 1;
        }
    });
}

DGrid dgrid_of(const Grid &grid) {
    DGrid out;
    out.ox = grid.mesh_lower[0];
    out.oy = grid.mesh_lower[1];
    out.oz = grid.mesh_lower[2];
    out.h = grid.grid_spacing;
    out.nx = grid.cell_count[0];
    out.ny = grid.cell_count[1];
    out.nz = grid.cell_count[2];
    return out;
}

int linear_of(DGrid grid, int ix, int iy, int iz) { return ix * grid.ny * grid.nz + iy * grid.nz + iz; }

void coordinates_of(DGrid grid, int cell, int &ix, int &iy, int &iz) {
    const int plane = grid.ny * grid.nz;
    ix = cell / plane;
    const int remainder = cell - ix * plane;
    iy = remainder / grid.nz;
    iz = remainder - iy * grid.nz;
}

bool inside(DGrid grid, int ix, int iy, int iz) {
    return ix >= 0 && iy >= 0 && iz >= 0 && ix < grid.nx && iy < grid.ny && iz < grid.nz;
}

double dmin(double a, double b) { return a < b ? a : b; }

double dmax(double a, double b) { return a > b ? a : b; }

bool separated(double p0, double p1, double p2, double radius) {
    const double lower = dmin(p0, dmin(p1, p2));
    const double upper = dmax(p0, dmax(p1, p2));
    return lower > radius || upper < -radius;
}

bool edge_separates(double ax, double ay, double az, double bx, double by, double bz, double cx, double cy, double cz,
                    double ex, double ey, double ez, double hx, double hy, double hz) {
    if (separated(az * ey - ay * ez, bz * ey - by * ez, cz * ey - cy * ez, hy * sycl::fabs(ez) + hz * sycl::fabs(ey))) {
        return true;
    }
    if (separated(ax * ez - az * ex, bx * ez - bz * ex, cx * ez - cz * ex, hx * sycl::fabs(ez) + hz * sycl::fabs(ex))) {
        return true;
    }
    if (separated(ay * ex - ax * ey, by * ex - bx * ey, cy * ex - cx * ey, hx * sycl::fabs(ey) + hy * sycl::fabs(ex))) {
        return true;
    }
    return false;
}

bool triangle_hits_cell(double ax, double ay, double az, double bx, double by, double bz, double cx, double cy, double cz,
                        double box_x, double box_y, double box_z, double h) {
    const double center_x = box_x + 0.5 * h;
    const double center_y = box_y + 0.5 * h;
    const double center_z = box_z + 0.5 * h;
    ax -= center_x;
    ay -= center_y;
    az -= center_z;
    bx -= center_x;
    by -= center_y;
    bz -= center_z;
    cx -= center_x;
    cy -= center_y;
    cz -= center_z;
    const double half = 0.5 * h;
    const double abx = bx - ax;
    const double aby = by - ay;
    const double abz = bz - az;
    const double bcx = cx - bx;
    const double bcy = cy - by;
    const double bcz = cz - bz;
    const double cax = ax - cx;
    const double cay = ay - cy;
    const double caz = az - cz;
    if (edge_separates(ax, ay, az, bx, by, bz, cx, cy, cz, abx, aby, abz, half, half, half) ||
        edge_separates(ax, ay, az, bx, by, bz, cx, cy, cz, bcx, bcy, bcz, half, half, half) ||
        edge_separates(ax, ay, az, bx, by, bz, cx, cy, cz, cax, cay, caz, half, half, half)) {
        return false;
    }
    if (dmax(ax, dmax(bx, cx)) < -half || dmin(ax, dmin(bx, cx)) > half) {
        return false;
    }
    if (dmax(ay, dmax(by, cy)) < -half || dmin(ay, dmin(by, cy)) > half) {
        return false;
    }
    if (dmax(az, dmax(bz, cz)) < -half || dmin(az, dmin(bz, cz)) > half) {
        return false;
    }
    const double nx = aby * bcz - abz * bcy;
    const double ny = abz * bcx - abx * bcz;
    const double nz = abx * bcy - aby * bcx;
    const double projection = nx * ax + ny * ay + nz * az;
    const double radius = half * (sycl::fabs(nx) + sycl::fabs(ny) + sycl::fabs(nz));
    return !(sycl::fabs(projection) > radius);
}

struct AabbRange {
    int x0 = 0;
    int x1 = -1;
    int y0 = 0;
    int y1 = -1;
    int z0 = 0;
    int z1 = -1;
    bool empty = true;
};

AabbRange triangle_range(DGrid grid, double ax, double ay, double az, double bx, double by, double bz, double cx,
                         double cy, double cz) {
    const double pad = 1e-8 * grid.h;
    const double lower[3] = {dmin(ax, dmin(bx, cx)), dmin(ay, dmin(by, cy)), dmin(az, dmin(bz, cz))};
    const double upper[3] = {dmax(ax, dmax(bx, cx)), dmax(ay, dmax(by, cy)), dmax(az, dmax(bz, cz))};
    const double origin[3] = {grid.ox, grid.oy, grid.oz};
    const int count[3] = {grid.nx, grid.ny, grid.nz};
    int index_min[3];
    int index_max[3];
    for (int axis = 0; axis < 3; ++axis) {
        index_min[axis] = static_cast<int>(sycl::ceil((lower[axis] - pad - origin[axis]) / grid.h)) - 1;
        index_max[axis] = static_cast<int>(sycl::floor((upper[axis] + pad - origin[axis]) / grid.h));
        if (index_min[axis] < 0) {
            index_min[axis] = 0;
        }
        if (index_max[axis] >= count[axis]) {
            index_max[axis] = count[axis] - 1;
        }
    }
    AabbRange range;
    range.x0 = index_min[0];
    range.x1 = index_max[0];
    range.y0 = index_min[1];
    range.y1 = index_max[1];
    range.z0 = index_min[2];
    range.z1 = index_max[2];
    range.empty = index_min[0] > index_max[0] || index_min[1] > index_max[1] || index_min[2] > index_max[2];
    return range;
}

void load_triangle(DoubleMesh mesh, int triangle, double &ax, double &ay, double &az, double &bx, double &by, double &bz,
                   double &cx, double &cy, double &cz) {
    const int a = mesh.i0[triangle];
    const int b = mesh.i1[triangle];
    const int c = mesh.i2[triangle];
    ax = mesh.x[a];
    ay = mesh.y[a];
    az = mesh.z[a];
    bx = mesh.x[b];
    by = mesh.y[b];
    bz = mesh.z[b];
    cx = mesh.x[c];
    cy = mesh.y[c];
    cz = mesh.z[c];
}

int count_hits(DGrid grid, DoubleMesh mesh, int triangle) {
    double ax = 0.0;
    double ay = 0.0;
    double az = 0.0;
    double bx = 0.0;
    double by = 0.0;
    double bz = 0.0;
    double cx = 0.0;
    double cy = 0.0;
    double cz = 0.0;
    load_triangle(mesh, triangle, ax, ay, az, bx, by, bz, cx, cy, cz);
    const AabbRange range = triangle_range(grid, ax, ay, az, bx, by, bz, cx, cy, cz);
    if (range.empty) {
        return 0;
    }
    int hits = 0;
    for (int ix = range.x0; ix <= range.x1; ++ix) {
        for (int iy = range.y0; iy <= range.y1; ++iy) {
            for (int iz = range.z0; iz <= range.z1; ++iz) {
                const double box_x = grid.ox + static_cast<double>(ix) * grid.h;
                const double box_y = grid.oy + static_cast<double>(iy) * grid.h;
                const double box_z = grid.oz + static_cast<double>(iz) * grid.h;
                if (triangle_hits_cell(ax, ay, az, bx, by, bz, cx, cy, cz, box_x, box_y, box_z, grid.h)) {
                    ++hits;
                }
            }
        }
    }
    return hits;
}

void bitonic_sort(sycl::queue &queue, std::uint64_t *keys, int pow2) {
    for (int span = 2; span <= pow2; span <<= 1) {
        for (int step = span >> 1; step > 0; step >>= 1) {
            queue
                .parallel_for(sycl::range<1>(static_cast<std::size_t>(pow2)),
                              [=](sycl::id<1> id) {
                                  const int index = static_cast<int>(id[0]);
                                  const int other = index ^ step;
                                  if (other <= index) {
                                      return;
                                  }
                                  const std::uint64_t left = keys[index];
                                  const std::uint64_t right = keys[other];
                                  const bool ascending = (index & span) == 0;
                                  if ((left > right) == ascending) {
                                      keys[index] = right;
                                      keys[other] = left;
                                  }
                              })
                .wait();
        }
    }
}

int keys_to_csr(sycl::queue &queue, std::uint64_t *keys, int count, int cells, int *&offsets, int *&ids) {
    offsets = alloc_n<int>(queue, static_cast<std::size_t>(cells) + 1);
    int *bucket = alloc_n<int>(queue, static_cast<std::size_t>(cells));
    queue.memset(bucket, 0, static_cast<std::size_t>(cells) * sizeof(int)).wait();
    queue.memset(offsets, 0, (static_cast<std::size_t>(cells) + 1) * sizeof(int)).wait();
    if (count <= 0) {
        free_n(queue, bucket);
        ids = nullptr;
        return 0;
    }
    int pow2 = 1;
    while (pow2 < count) {
        if (pow2 > 0x3fffffff) {
            throw std::runtime_error("待排序的候选对过多");
        }
        pow2 <<= 1;
    }
    std::uint64_t *padded = alloc_n<std::uint64_t>(queue, static_cast<std::size_t>(pow2));
    for_n(queue, pow2, [=](int index) { padded[index] = index < count ? keys[index] : ~std::uint64_t{0}; });
    bitonic_sort(queue, padded, pow2);

    int *head = alloc_n<int>(queue, static_cast<std::size_t>(count));
    for_n(queue, count, [=](int index) { head[index] = index == 0 || padded[index] != padded[index - 1] ? 1 : 0; });
    int *exclusive = alloc_n<int>(queue, static_cast<std::size_t>(count));
    int unique_count = 0;
    launch_scan_int(queue, head, count, exclusive, unique_count);
    std::uint64_t *unique = alloc_n<std::uint64_t>(queue, static_cast<std::size_t>(unique_count));
    for_n(queue, count, [=](int index) {
        if (head[index] != 0) {
            unique[exclusive[index]] = padded[index];
        }
    });
    free_n(queue, head);
    free_n(queue, exclusive);
    free_n(queue, padded);

    for_n(queue, unique_count, [=](int index) {
        const int cell = static_cast<int>(unique[index] >> 32);
        const bool first = index == 0 || static_cast<int>(unique[index - 1] >> 32) != cell;
        if (!first) {
            return;
        }
        int length = 1;
        while (index + length < unique_count && static_cast<int>(unique[index + length] >> 32) == cell) {
            ++length;
        }
        bucket[cell] = length;
    });
    int total = 0;
    launch_scan_int(queue, bucket, cells, offsets, total);
    queue.memcpy(offsets + cells, &total, sizeof(int)).wait();
    ids = alloc_n<int>(queue, static_cast<std::size_t>(total));
    for_n(queue, unique_count, [=](int index) {
        const int cell = static_cast<int>(unique[index] >> 32);
        const bool first = index == 0 || static_cast<int>(unique[index - 1] >> 32) != cell;
        if (!first) {
            return;
        }
        int length = 0;
        for (int cursor = index; cursor < unique_count && static_cast<int>(unique[cursor] >> 32) == cell; ++cursor) {
            ids[offsets[cell] + length] = static_cast<int>(unique[cursor]);
            ++length;
        }
    });
    free_n(queue, unique);
    free_n(queue, bucket);
    return total;
}

double distance2_at(DoubleMesh mesh, int triangle, double px, double py, double pz) {
    double ax = 0.0;
    double ay = 0.0;
    double az = 0.0;
    double bx = 0.0;
    double by = 0.0;
    double bz = 0.0;
    double cx = 0.0;
    double cy = 0.0;
    double cz = 0.0;
    load_triangle(mesh, triangle, ax, ay, az, bx, by, bz, cx, cy, cz);
    const Pt3<double> point{px, py, pz};
    const PtHit<double> hit = closest_feature(point, Pt3<double>{ax, ay, az}, Pt3<double>{bx, by, bz}, Pt3<double>{cx, cy, cz});
    return hit.dist2;
}

int box_gap2(int dx, int dy, int dz) {
    auto axis = [](int delta) {
        const int gap = delta < 0 ? -delta : delta;
        const int extra = gap - 1;
        return extra > 0 ? extra * extra : 0;
    };
    return axis(dx) + axis(dy) + axis(dz);
}

int gather_refs(DGrid grid, OffsetList list, const std::uint8_t *is_seed, const int *eigen_offsets, const int *eigen_ids,
                int cell, bool limit_clearance, double bound, std::uint64_t *dest, int dest_begin) {
    int ix = 0;
    int iy = 0;
    int iz = 0;
    coordinates_of(grid, cell, ix, iy, iz);
    const double limit2 = (bound / grid.h) * (bound / grid.h) + 1e-8;
    int written = 0;
    for (int offset = 0; offset < list.count; ++offset) {
        if (limit_clearance && static_cast<double>(box_gap2(list.dx[offset], list.dy[offset], list.dz[offset])) > limit2) {
            continue;
        }
        const int nx = ix + list.dx[offset];
        const int ny = iy + list.dy[offset];
        const int nz = iz + list.dz[offset];
        if (!inside(grid, nx, ny, nz)) {
            continue;
        }
        const int neighbor = linear_of(grid, nx, ny, nz);
        if (is_seed[neighbor] == 0) {
            continue;
        }
        for (int cursor = eigen_offsets[neighbor]; cursor < eigen_offsets[neighbor + 1]; ++cursor) {
            const std::uint64_t key = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(cell)) << 32) |
                                      static_cast<std::uint32_t>(eigen_ids[cursor]);
            if (dest != nullptr) {
                dest[dest_begin + written] = key;
            }
            ++written;
        }
    }
    return written;
}

double neighbor_bound(DGrid grid, const std::uint8_t *is_core, const double *center, int cell) {
    int ix = 0;
    int iy = 0;
    int iz = 0;
    coordinates_of(grid, cell, ix, iy, iz);
    double bound = 1.0 / 0.0;
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                if (dx == 0 && dy == 0 && dz == 0) {
                    continue;
                }
                const int nx = ix + dx;
                const int ny = iy + dy;
                const int nz = iz + dz;
                if (!inside(grid, nx, ny, nz)) {
                    continue;
                }
                const int neighbor = linear_of(grid, nx, ny, nz);
                if (is_core[neighbor] == 0) {
                    continue;
                }
                const int axes = (dx != 0 ? 1 : 0) + (dy != 0 ? 1 : 0) + (dz != 0 ? 1 : 0);
                const double reach = grid.h * sycl::sqrt(2.0 * static_cast<double>(axes) + 0.75);
                const double distance = center[neighbor] + reach;
                if (distance < bound) {
                    bound = distance;
                }
            }
        }
    }
    return bound;
}

OffsetList upload_offsets(sycl::queue &queue, const std::vector<CellOffset> &source, std::vector<int *> &owned) {
    std::vector<int> dx(source.size());
    std::vector<int> dy(source.size());
    std::vector<int> dz(source.size());
    for (std::size_t index = 0; index < source.size(); ++index) {
        dx[index] = source[index].dx;
        dy[index] = source[index].dy;
        dz[index] = source[index].dz;
    }
    OffsetList list;
    list.count = static_cast<int>(source.size());
    list.dx = alloc_n<int>(queue, dx.size());
    list.dy = alloc_n<int>(queue, dy.size());
    list.dz = alloc_n<int>(queue, dz.size());
    if (!dx.empty()) {
        queue.memcpy(const_cast<int *>(list.dx), dx.data(), dx.size() * sizeof(int));
        queue.memcpy(const_cast<int *>(list.dy), dy.data(), dy.size() * sizeof(int));
        queue.memcpy(const_cast<int *>(list.dz), dz.data(), dz.size() * sizeof(int)).wait();
    }
    owned.push_back(const_cast<int *>(list.dx));
    owned.push_back(const_cast<int *>(list.dy));
    owned.push_back(const_cast<int *>(list.dz));
    return list;
}

} // namespace

DeviceCoarseCandidates construct_coarse_candidates(sycl::queue &queue, const Mesh &mesh, const Grid &grid) {
    static bool printed = false;
    if (!printed) {
        std::cout << "cell_candidates X 1\n" << std::flush;
        printed = true;
    }
    if (mesh.faces.empty()) {
        throw std::invalid_argument("网格没有三角形");
    }
    const int cells = static_cast<int>(grid.cell_number());
    const int faces = static_cast<int>(mesh.faces.size());
    const DGrid coarse = dgrid_of(grid);

    std::vector<double> host_x(mesh.vertices.size());
    std::vector<double> host_y(mesh.vertices.size());
    std::vector<double> host_z(mesh.vertices.size());
    for (std::size_t index = 0; index < mesh.vertices.size(); ++index) {
        host_x[index] = mesh.vertices[index][0];
        host_y[index] = mesh.vertices[index][1];
        host_z[index] = mesh.vertices[index][2];
    }
    std::vector<int> host_i0(static_cast<std::size_t>(faces));
    std::vector<int> host_i1(static_cast<std::size_t>(faces));
    std::vector<int> host_i2(static_cast<std::size_t>(faces));
    for (int face = 0; face < faces; ++face) {
        host_i0[static_cast<std::size_t>(face)] = mesh.faces[static_cast<std::size_t>(face)][0];
        host_i1[static_cast<std::size_t>(face)] = mesh.faces[static_cast<std::size_t>(face)][1];
        host_i2[static_cast<std::size_t>(face)] = mesh.faces[static_cast<std::size_t>(face)][2];
    }
    DoubleMesh geometry;
    geometry.triangles = faces;
    geometry.x = alloc_n<double>(queue, host_x.size());
    geometry.y = alloc_n<double>(queue, host_y.size());
    geometry.z = alloc_n<double>(queue, host_z.size());
    geometry.i0 = alloc_n<int>(queue, host_i0.size());
    geometry.i1 = alloc_n<int>(queue, host_i1.size());
    geometry.i2 = alloc_n<int>(queue, host_i2.size());
    queue.memcpy(const_cast<double *>(geometry.x), host_x.data(), host_x.size() * sizeof(double));
    queue.memcpy(const_cast<double *>(geometry.y), host_y.data(), host_y.size() * sizeof(double));
    queue.memcpy(const_cast<double *>(geometry.z), host_z.data(), host_z.size() * sizeof(double));
    queue.memcpy(const_cast<int *>(geometry.i0), host_i0.data(), host_i0.size() * sizeof(int));
    queue.memcpy(const_cast<int *>(geometry.i1), host_i1.data(), host_i1.size() * sizeof(int));
    queue.memcpy(const_cast<int *>(geometry.i2), host_i2.data(), host_i2.size() * sizeof(int)).wait();

    int *hit_counts = alloc_n<int>(queue, static_cast<std::size_t>(faces));
    for_n(queue, faces, [=](int triangle) { hit_counts[triangle] = count_hits(coarse, geometry, triangle); });
    int *hit_offsets = alloc_n<int>(queue, static_cast<std::size_t>(faces));
    int pair_count = 0;
    launch_scan_int(queue, hit_counts, faces, hit_offsets, pair_count);
    std::uint64_t *pairs = alloc_n<std::uint64_t>(queue, static_cast<std::size_t>(pair_count));
    for_n(queue, faces, [=](int triangle) {
        double ax = 0.0;
        double ay = 0.0;
        double az = 0.0;
        double bx = 0.0;
        double by = 0.0;
        double bz = 0.0;
        double cx = 0.0;
        double cy = 0.0;
        double cz = 0.0;
        load_triangle(geometry, triangle, ax, ay, az, bx, by, bz, cx, cy, cz);
        const AabbRange range = triangle_range(coarse, ax, ay, az, bx, by, bz, cx, cy, cz);
        if (range.empty) {
            return;
        }
        int cursor = hit_offsets[triangle];
        for (int ix = range.x0; ix <= range.x1; ++ix) {
            for (int iy = range.y0; iy <= range.y1; ++iy) {
                for (int iz = range.z0; iz <= range.z1; ++iz) {
                    const double box_x = coarse.ox + static_cast<double>(ix) * coarse.h;
                    const double box_y = coarse.oy + static_cast<double>(iy) * coarse.h;
                    const double box_z = coarse.oz + static_cast<double>(iz) * coarse.h;
                    if (!triangle_hits_cell(ax, ay, az, bx, by, bz, cx, cy, cz, box_x, box_y, box_z, coarse.h)) {
                        continue;
                    }
                    const int cell = linear_of(coarse, ix, iy, iz);
                    pairs[cursor] = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(cell)) << 32) |
                                    static_cast<std::uint32_t>(triangle);
                    ++cursor;
                }
            }
        }
    });
    free_n(queue, hit_counts);
    free_n(queue, hit_offsets);

    DeviceCoarseCandidates built;
    built.grid = grid;
    built.cells = cells;
    int *eigen_offsets = nullptr;
    int *eigen_ids = nullptr;
    keys_to_csr(queue, pairs, pair_count, cells, eigen_offsets, eigen_ids);
    free_n(queue, pairs);

    built.is_seed = alloc_n<std::uint8_t>(queue, static_cast<std::size_t>(cells));
    built.is_core = alloc_n<std::uint8_t>(queue, static_cast<std::size_t>(cells));
    built.is_inner = alloc_n<std::uint8_t>(queue, static_cast<std::size_t>(cells));
    built.center_distance = alloc_n<double>(queue, static_cast<std::size_t>(cells));
    for_n(queue, cells, [=](int cell) {
        const bool seed = eigen_offsets[cell + 1] > eigen_offsets[cell];
        built.is_seed[cell] = seed ? 1 : 0;
        built.is_core[cell] = seed ? 1 : 0;
        built.center_distance[cell] = 1.0 / 0.0;
    });

    int *seed_error = alloc_n<int>(queue, 1);
    const int zero = 0;
    queue.memcpy(seed_error, &zero, sizeof(int)).wait();
    for_n(queue, cells, [=](int cell) {
        if (built.is_seed[cell] == 0) {
            return;
        }
        const int begin = eigen_offsets[cell];
        const int end = eigen_offsets[cell + 1];
        if (begin == end) {
            sycl::atomic_ref<int, sycl::memory_order::relaxed, sycl::memory_scope::device> flag(seed_error[0]);
            flag.store(1);
            return;
        }
        int ix = 0;
        int iy = 0;
        int iz = 0;
        coordinates_of(coarse, cell, ix, iy, iz);
        const double px = coarse.ox + (static_cast<double>(ix) + 0.5) * coarse.h;
        const double py = coarse.oy + (static_cast<double>(iy) + 0.5) * coarse.h;
        const double pz = coarse.oz + (static_cast<double>(iz) + 0.5) * coarse.h;
        double best2 = 1.0 / 0.0;
        for (int cursor = begin; cursor < end; ++cursor) {
            const double dist2 = distance2_at(geometry, eigen_ids[cursor], px, py, pz);
            if (dist2 < best2) {
                best2 = dist2;
            }
        }
        built.center_distance[cell] = sycl::sqrt(best2);
    });
    int host_error = 0;
    queue.memcpy(&host_error, seed_error, sizeof(int)).wait();
    free_n(queue, seed_error);
    if (host_error != 0) {
        throw std::runtime_error("种子的 EigenCSR 为空");
    }

    std::vector<int *> owned;
    const SearchRegions regions = make_search_regions(1.0);
    const OffsetList region_i = upload_offsets(queue, regions.region_i, owned);
    const OffsetList region_ii = upload_offsets(queue, regions.region_ii, owned);
    const OffsetList region_iii = upload_offsets(queue, regions.region_iii, owned);
    const OffsetList region_iv = upload_offsets(queue, regions.region_iv, owned);

    const double threshold2 = coarse.h * coarse.h;
    for_n(queue, cells, [=](int cell) {
        if (built.is_seed[cell] != 0) {
            return;
        }
        int ix = 0;
        int iy = 0;
        int iz = 0;
        coordinates_of(coarse, cell, ix, iy, iz);
        const double px = coarse.ox + (static_cast<double>(ix) + 0.5) * coarse.h;
        const double py = coarse.oy + (static_cast<double>(iy) + 0.5) * coarse.h;
        const double pz = coarse.oz + (static_cast<double>(iz) + 0.5) * coarse.h;
        double best2 = 1.0 / 0.0;
        for (int offset = 0; offset < region_ii.count; ++offset) {
            const int nx = ix + region_ii.dx[offset];
            const int ny = iy + region_ii.dy[offset];
            const int nz = iz + region_ii.dz[offset];
            if (!inside(coarse, nx, ny, nz)) {
                continue;
            }
            const int neighbor = linear_of(coarse, nx, ny, nz);
            if (built.is_seed[neighbor] == 0) {
                continue;
            }
            for (int cursor = eigen_offsets[neighbor]; cursor < eigen_offsets[neighbor + 1]; ++cursor) {
                const double dist2 = distance2_at(geometry, eigen_ids[cursor], px, py, pz);
                if (dist2 < best2) {
                    best2 = dist2;
                }
            }
        }
        if (best2 < threshold2) {
            built.is_core[cell] = 1;
            built.center_distance[cell] = sycl::sqrt(best2);
        }
    });

    launch_inner_ring(queue, sycl_grid(grid), built.is_core, built.is_inner, cells);

    int *core_refs = alloc_n<int>(queue, static_cast<std::size_t>(cells));
    int *inner_refs = alloc_n<int>(queue, static_cast<std::size_t>(cells));
    for_n(queue, cells, [=](int cell) {
        if (built.is_core[cell] == 0) {
            core_refs[cell] = 0;
            return;
        }
        const OffsetList list = built.is_seed[cell] != 0 ? region_i : region_iii;
        core_refs[cell] = gather_refs(coarse, list, built.is_seed, eigen_offsets, eigen_ids, cell, false, 0.0, nullptr, 0);
    });
    const double global_bound = coarse.h * (1.0 + 1.5 * sycl::sqrt(3.0));
    for_n(queue, cells, [=](int cell) {
        if (built.is_inner[cell] == 0) {
            inner_refs[cell] = 0;
            return;
        }
        double bound = neighbor_bound(coarse, built.is_core, built.center_distance, cell);
        if (global_bound < bound) {
            bound = global_bound;
        }
        inner_refs[cell] =
            gather_refs(coarse, region_iv, built.is_seed, eigen_offsets, eigen_ids, cell, true, bound, nullptr, 0);
    });
    int *ref_counts = alloc_n<int>(queue, static_cast<std::size_t>(cells));
    for_n(queue, cells, [=](int cell) { ref_counts[cell] = core_refs[cell] + inner_refs[cell]; });
    int *ref_offsets = alloc_n<int>(queue, static_cast<std::size_t>(cells));
    int reference_total = 0;
    launch_scan_int(queue, ref_counts, cells, ref_offsets, reference_total);
    std::uint64_t *references = alloc_n<std::uint64_t>(queue, static_cast<std::size_t>(reference_total));
    for_n(queue, cells, [=](int cell) {
        if (core_refs[cell] == 0) {
            return;
        }
        const OffsetList list = built.is_seed[cell] != 0 ? region_i : region_iii;
        gather_refs(coarse, list, built.is_seed, eigen_offsets, eigen_ids, cell, false, 0.0, references, ref_offsets[cell]);
    });
    for_n(queue, cells, [=](int cell) {
        if (inner_refs[cell] == 0) {
            return;
        }
        double bound = neighbor_bound(coarse, built.is_core, built.center_distance, cell);
        if (global_bound < bound) {
            bound = global_bound;
        }
        gather_refs(coarse, region_iv, built.is_seed, eigen_offsets, eigen_ids, cell, true, bound, references,
                    ref_offsets[cell] + core_refs[cell]);
    });
    free_n(queue, core_refs);
    free_n(queue, inner_refs);
    free_n(queue, ref_counts);
    free_n(queue, ref_offsets);
    free_n(queue, eigen_offsets);
    free_n(queue, eigen_ids);

    built.triangles = keys_to_csr(queue, references, reference_total, cells, built.offsets, built.triangle_ids);
    free_n(queue, references);
    for (int *pointer : owned) {
        free_n(queue, pointer);
    }
    free_n(queue, const_cast<double *>(geometry.x));
    free_n(queue, const_cast<double *>(geometry.y));
    free_n(queue, const_cast<double *>(geometry.z));
    free_n(queue, const_cast<int *>(geometry.i0));
    free_n(queue, const_cast<int *>(geometry.i1));
    free_n(queue, const_cast<int *>(geometry.i2));
    return built;
}

void free_coarse_candidates(sycl::queue &queue, DeviceCoarseCandidates &built) {
    free_n(queue, built.offsets);
    free_n(queue, built.triangle_ids);
    free_n(queue, built.is_seed);
    free_n(queue, built.is_core);
    free_n(queue, built.is_inner);
    free_n(queue, built.center_distance);
    built.offsets = nullptr;
    built.triangle_ids = nullptr;
    built.is_seed = nullptr;
    built.is_core = nullptr;
    built.is_inner = nullptr;
    built.center_distance = nullptr;
}

CoarseCandidateSet copy_coarse_candidates(sycl::queue &queue, const DeviceCoarseCandidates &built) {
    CoarseCandidateSet host;
    host.grid = built.grid;
    host.is_seed.resize(static_cast<std::size_t>(built.cells));
    host.is_core.resize(static_cast<std::size_t>(built.cells));
    host.is_inner.resize(static_cast<std::size_t>(built.cells));
    host.center_distance.resize(static_cast<std::size_t>(built.cells));
    host.offsets.resize(static_cast<std::size_t>(built.cells) + 1);
    host.triangle_ids.resize(static_cast<std::size_t>(built.triangles));
    std::vector<std::uint8_t> seed(host.is_seed.size());
    std::vector<std::uint8_t> core(host.is_core.size());
    std::vector<std::uint8_t> inner(host.is_inner.size());
    queue.memcpy(seed.data(), built.is_seed, seed.size());
    queue.memcpy(core.data(), built.is_core, core.size());
    queue.memcpy(inner.data(), built.is_inner, inner.size());
    queue.memcpy(host.center_distance.data(), built.center_distance, host.center_distance.size() * sizeof(double));
    queue.memcpy(host.offsets.data(), built.offsets, host.offsets.size() * sizeof(int));
    if (!host.triangle_ids.empty()) {
        queue.memcpy(host.triangle_ids.data(), built.triangle_ids, host.triangle_ids.size() * sizeof(int));
    }
    queue.wait();
    for (std::size_t index = 0; index < seed.size(); ++index) {
        host.is_seed[index] = seed[index] != 0 ? 1 : 0;
        host.is_core[index] = core[index] != 0 ? 1 : 0;
        host.is_inner[index] = inner[index] != 0 ? 1 : 0;
    }
    return host;
}

} // namespace cell_detail
