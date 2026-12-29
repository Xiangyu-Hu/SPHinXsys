#include "arborx_query.hpp"

#include "arborx_bvh.hpp"
#include "point_triangle.cuh"
#if defined(ARBORX_P0_COUNT)
#include "p0_diag.hpp"
__device__ P0AxPointRec *d_arborx_p0 = nullptr;
__device__ const int *d_arborx_perm = nullptr;
__device__ P1ConvRec *d_p1_conv = nullptr;
__device__ const float *d_p1_dstar = nullptr;
__device__ float d_p1_h = 0;
namespace SPH
{
namespace adaptive_gpu
{
void arborx_p0_publish() {
    P0AxPointRec *p = arborx_p0_host_ptr();
    const int *perm = arborx_p0_host_perm();
    cudaMemcpyToSymbol(d_arborx_p0, &p, sizeof(p));
    cudaMemcpyToSymbol(d_arborx_perm, &perm, sizeof(perm));
    P1ConvRec *c = p1_conv_host_ptr();
    const float *ds = p1_dstar_host_ptr();
    float h = p1_h_host();
    cudaMemcpyToSymbol(d_p1_conv, &c, sizeof(c));
    cudaMemcpyToSymbol(d_p1_dstar, &ds, sizeof(ds));
    cudaMemcpyToSymbol(d_p1_h, &h, sizeof(h));
}
} // namespace adaptive_gpu
} // namespace SPH
#endif

#include <ArborX.hpp>
#include <Kokkos_Core.hpp>

#include <cuda_runtime.h>

#include <chrono>
#include <stdexcept>

namespace SPH
{
namespace adaptive_gpu
{

using Point = ArborX::Point<3, float>;
using Triangle = ArborX::Triangle<3, float>;
using Value = ArborX::PairValueIndex<Triangle, unsigned>;
using Tree = ArborX::BVH<Kokkos::CudaSpace, Value>;

struct ArborxTree {
    Tree bvh;
};

namespace {

struct ExtractIndex {
    template <typename Query, typename Output>
    KOKKOS_FUNCTION void operator()(Query const &, Value const &value, Output const &out) const {
        out(value.index);
    }
};

KOKKOS_FUNCTION void load_normal(const DeviceTables &tables, int triangle, unsigned int feature, float &nx, float &ny,
                                 float &nz) {
    const int a = tables.i0[triangle];
    const int b = tables.i1[triangle];
    const int c = tables.i2[triangle];
    if (feature == 0) {
        nx = tables.vertex_x[a];
        ny = tables.vertex_y[a];
        nz = tables.vertex_z[a];
    } else if (feature == 1) {
        nx = tables.vertex_x[b];
        ny = tables.vertex_y[b];
        nz = tables.vertex_z[b];
    } else if (feature == 2) {
        nx = tables.vertex_x[c];
        ny = tables.vertex_y[c];
        nz = tables.vertex_z[c];
    } else if (feature == 3) {
        nx = tables.edge_ab_x[triangle];
        ny = tables.edge_ab_y[triangle];
        nz = tables.edge_ab_z[triangle];
    } else if (feature == 4) {
        nx = tables.edge_bc_x[triangle];
        ny = tables.edge_bc_y[triangle];
        nz = tables.edge_bc_z[triangle];
    } else if (feature == 5) {
        nx = tables.edge_ca_x[triangle];
        ny = tables.edge_ca_y[triangle];
        nz = tables.edge_ca_z[triangle];
    } else {
        nx = tables.face_x[triangle];
        ny = tables.face_y[triangle];
        nz = tables.face_z[triangle];
    }
}

KOKKOS_FUNCTION float signed_phi(const DeviceTables &tables, Point point, int triangle_index) {
    if (triangle_index < 0 || triangle_index >= tables.triangles) {
        return 0.0f;
    }
    const int a = tables.i0[triangle_index];
    const int b = tables.i1[triangle_index];
    const int c = tables.i2[triangle_index];
    const PtHit<float> hit = closest_feature(Pt3<float>{point[0], point[1], point[2]},
                                             Pt3<float>{tables.x[a], tables.y[a], tables.z[a]},
                                             Pt3<float>{tables.x[b], tables.y[b], tables.z[b]},
                                             Pt3<float>{tables.x[c], tables.y[c], tables.z[c]});
    if (!(hit.dist2 > 0.0f)) {
        return 0.0f;
    }
    float nx = 0.0f;
    float ny = 0.0f;
    float nz = 0.0f;
    load_normal(tables, triangle_index, static_cast<unsigned int>(hit.feature), nx, ny, nz);
    const float projection = (point[0] - hit.closest.x) * nx + (point[1] - hit.closest.y) * ny +
                             (point[2] - hit.closest.z) * nz;
    const float length = sqrtf(hit.dist2);
    return projection < 0.0f ? -length : length;
}

struct FillCells {
    DeviceGrid grid;
    const int *cell_ids;
    Kokkos::View<Point *, Kokkos::CudaSpace> points;

    KOKKOS_FUNCTION void operator()(int index) const {
        const int cell = cell_ids[index];
        const int plane = grid.ny * grid.nz;
        const int ix = cell / plane;
        const int remainder = cell - ix * plane;
        const int iy = remainder / grid.nz;
        const int iz = remainder - iy * grid.nz;
        points(index) = Point{grid.lower_x + (static_cast<float>(ix) + 0.5f) * grid.grid_spacing,
                              grid.lower_y + (static_cast<float>(iy) + 0.5f) * grid.grid_spacing,
                              grid.lower_z + (static_cast<float>(iz) + 0.5f) * grid.grid_spacing};
    }
};

struct FillData {
    DeviceGrid grid;
    const int *cell_x;
    const int *cell_y;
    const int *cell_z;
    int package_count;
    Kokkos::View<Point *, Kokkos::CudaSpace> points;

    KOKKOS_FUNCTION void operator()(int index) const {
        const int package = 2 + index / 64;
        const int local = index - (package - 2) * 64;
        const int ix = local / 16;
        const int iy = (local - ix * 16) / 4;
        const int iz = local - ix * 16 - iy * 4;
        const float origin_x =
            grid.lower_x + static_cast<float>(cell_x[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
        const float origin_y =
            grid.lower_y + static_cast<float>(cell_y[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
        const float origin_z =
            grid.lower_z + static_cast<float>(cell_z[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
        points(index) = Point{origin_x + static_cast<float>(ix) * grid.data_spacing,
                              origin_y + static_cast<float>(iy) * grid.data_spacing,
                              origin_z + static_cast<float>(iz) * grid.data_spacing};
    }
};

struct FillExplicit {
    const float *px;
    const float *py;
    const float *pz;
    Kokkos::View<Point *, Kokkos::CudaSpace> points;

    KOKKOS_FUNCTION void operator()(int index) const { points(index) = Point{px[index], py[index], pz[index]}; }
};

bool upload_explicit_points(const float *px, const float *py, const float *pz, int count,
                            Kokkos::View<Point *, Kokkos::CudaSpace> points) {
    float *dpx = nullptr;
    float *dpy = nullptr;
    float *dpz = nullptr;
    const std::size_t bytes = static_cast<std::size_t>(count) * sizeof(float);
    if (cudaMalloc(&dpx, bytes) != cudaSuccess || cudaMalloc(&dpy, bytes) != cudaSuccess ||
        cudaMalloc(&dpz, bytes) != cudaSuccess) {
        cudaFree(dpx);
        cudaFree(dpy);
        cudaFree(dpz);
        return false;
    }
    const bool copied = cudaMemcpy(dpx, px, bytes, cudaMemcpyHostToDevice) == cudaSuccess &&
                        cudaMemcpy(dpy, py, bytes, cudaMemcpyHostToDevice) == cudaSuccess &&
                        cudaMemcpy(dpz, pz, bytes, cudaMemcpyHostToDevice) == cudaSuccess;
    if (copied) {
        Kokkos::parallel_for("arborx_f685_fill_points", Kokkos::RangePolicy<Kokkos::Cuda>(0, count),
                             FillExplicit{dpx, dpy, dpz, points});
        Kokkos::fence("arborx_f685_fill_points");
    }
    cudaFree(dpx);
    cudaFree(dpy);
    cudaFree(dpz);
    return copied;
}

struct WriteCellPhi {
    DeviceTables tables;
    const int *cell_ids;
    Kokkos::View<Point *, Kokkos::CudaSpace> points;
    Kokkos::View<unsigned *, Kokkos::CudaSpace> indices;
    Kokkos::View<int *, Kokkos::CudaSpace> offsets;
    float *phi_at_cell;
    int *missing;
    unsigned *orig_at_cell = nullptr;

    KOKKOS_FUNCTION void operator()(int index) const {
        if (offsets(index + 1) != offsets(index) + 1) {
            *missing = 1;
            return;
        }
        const int triangle = static_cast<int>(indices(offsets(index)));
        phi_at_cell[cell_ids[index]] = signed_phi(tables, points(index), triangle);
        if (orig_at_cell != nullptr) {
            orig_at_cell[cell_ids[index]] =
                triangle >= 0 && triangle < tables.triangles ? static_cast<unsigned>(triangle) : 0xffffffffu;
        }
    }
};

struct WriteDataPhi {
    DeviceTables tables;
    Kokkos::View<Point *, Kokkos::CudaSpace> points;
    Kokkos::View<unsigned *, Kokkos::CudaSpace> indices;
    Kokkos::View<int *, Kokkos::CudaSpace> offsets;
    float *phi;
    int *near_interface;
    int *missing;

    KOKKOS_FUNCTION void operator()(int index) const {
        if (offsets(index + 1) != offsets(index) + 1) {
            *missing = 1;
            return;
        }
        const int package = 2 + index / 64;
        const int local = index - (package - 2) * 64;
        const float value = signed_phi(tables, points(index), static_cast<int>(indices(offsets(index))));
        phi[package * 64 + local] = value;
        near_interface[package * 64 + local] = value < 0.0f ? -2 : 2;
    }
};

struct WriteExplicitPhi {
    DeviceTables tables;
    Kokkos::View<Point *, Kokkos::CudaSpace> points;
    Kokkos::View<unsigned *, Kokkos::CudaSpace> indices;
    Kokkos::View<int *, Kokkos::CudaSpace> offsets;
    float *phi_out;
    int *missing;

    KOKKOS_FUNCTION void operator()(int index) const {
        if (offsets(index + 1) != offsets(index) + 1) {
            *missing = 1;
            return;
        }
        phi_out[index] = signed_phi(tables, points(index), static_cast<int>(indices(offsets(index))));
    }
};

Tree &tree_of(ArborxTree &tree) { return tree.bvh; }

template <typename Fill, typename Write>
void query_points(ArborxTree &tree, const DeviceTables &tables, int count, Fill fill, Write write) {
    cudaDeviceSynchronize();
#if defined(ARBORX_P0_COUNT)
    arborx_p0_publish();
#endif
    Kokkos::parallel_for("arborx_fill_points", Kokkos::RangePolicy<Kokkos::Cuda>(0, count), fill);
    Kokkos::View<unsigned *, Kokkos::CudaSpace> indices("arborx_indices", 0);
    Kokkos::View<int *, Kokkos::CudaSpace> offsets("arborx_offsets", 0);
    tree_of(tree).query(Kokkos::Cuda{}, ArborX::Experimental::make_nearest(fill.points, 1), ExtractIndex{}, indices,
                        offsets);
    Kokkos::View<int, Kokkos::CudaSpace> missing("arborx_missing");
    Kokkos::deep_copy(missing, 0);
    write.points = fill.points;
    write.indices = indices;
    write.offsets = offsets;
    write.tables = tables;
    write.missing = missing.data();
    Kokkos::parallel_for("arborx_sign", Kokkos::RangePolicy<Kokkos::Cuda>(0, count), write);
    Kokkos::fence();
    const auto host_missing = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, missing);
    if (host_missing() != 0) {
        throw std::runtime_error("ArborX nearest 没有为每个点返回一个三角形");
    }
}

} // namespace

void launch_arborx_cell_distances(ArborxTree &tree, const DeviceTables &tables, DeviceGrid grid, const int *cell_ids,
                                  int count, float *phi_at_cell) {
    if (count < 1) {
        return;
    }
    WriteCellPhi write{};
    write.cell_ids = cell_ids;
    write.phi_at_cell = phi_at_cell;
    Kokkos::View<Point *, Kokkos::CudaSpace> points("arborx_points", count);
    query_points(tree, tables, count, FillCells{grid, cell_ids, points}, write);
}

void launch_arborx_cell_hits(ArborxTree &tree, const DeviceTables &tables, DeviceGrid grid, const int *cell_ids,
                             int count, float *phi_at_cell, unsigned *orig_at_cell) {
    if (count < 1) {
        return;
    }
    WriteCellPhi write{};
    write.cell_ids = cell_ids;
    write.phi_at_cell = phi_at_cell;
    write.orig_at_cell = orig_at_cell;
    Kokkos::View<Point *, Kokkos::CudaSpace> points("arborx_points", count);
    query_points(tree, tables, count, FillCells{grid, cell_ids, points}, write);
}

void launch_arborx_data_distances(ArborxTree &tree, const DeviceTables &tables, DeviceGrid grid,
                                  const DeviceLevel &level) {
    const int count = (level.package_count - 2) * 64;
    if (count < 1) {
        return;
    }
    WriteDataPhi write{};
    write.phi = level.phi;
    write.near_interface = level.near_interface;
    Kokkos::View<Point *, Kokkos::CudaSpace> points("arborx_points", count);
    query_points(tree, tables, count,
                 FillData{grid, level.package_cell_x, level.package_cell_y, level.package_cell_z, level.package_count,
                          points},
                 write);
}

void launch_arborx_data_distances_stages(ArborxTree &tree, const DeviceTables &tables, DeviceGrid grid,
                                         const DeviceLevel &level, double *nearest_s, double *sign_s) {
    const int count = (level.package_count - 2) * 64;
    if (nearest_s) {
        *nearest_s = 0;
    }
    if (sign_s) {
        *sign_s = 0;
    }
    if (count < 1) {
        return;
    }
    using Clock = std::chrono::steady_clock;
    Kokkos::View<Point *, Kokkos::CudaSpace> points("arborx_points", count);
    FillData fill{grid, level.package_cell_x, level.package_cell_y, level.package_cell_z, level.package_count, points};
    cudaDeviceSynchronize();
    const auto t0 = Clock::now();
    Kokkos::parallel_for("arborx_fill_points", Kokkos::RangePolicy<Kokkos::Cuda>(0, count), fill);
    Kokkos::View<unsigned *, Kokkos::CudaSpace> indices("arborx_indices", 0);
    Kokkos::View<int *, Kokkos::CudaSpace> offsets("arborx_offsets", 0);
    tree_of(tree).query(Kokkos::Cuda{}, ArborX::Experimental::make_nearest(fill.points, 1), ExtractIndex{}, indices,
                        offsets);
    Kokkos::fence();
    if (nearest_s) {
        *nearest_s = std::chrono::duration<double>(Clock::now() - t0).count();
    }
    const auto t1 = Clock::now();
    WriteDataPhi write{};
    write.phi = level.phi;
    write.near_interface = level.near_interface;
    Kokkos::View<int, Kokkos::CudaSpace> missing("arborx_missing");
    Kokkos::deep_copy(missing, 0);
    write.points = fill.points;
    write.indices = indices;
    write.offsets = offsets;
    write.tables = tables;
    write.missing = missing.data();
    Kokkos::parallel_for("arborx_sign", Kokkos::RangePolicy<Kokkos::Cuda>(0, count), write);
    Kokkos::fence();
    const auto host_missing = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, missing);
    if (host_missing() != 0) {
        throw std::runtime_error("ArborX nearest 没有为每个点返回一个三角形");
    }
    if (sign_s) {
        *sign_s = std::chrono::duration<double>(Clock::now() - t1).count();
    }
}

void launch_arborx_explicit_distances(ArborxTree &tree, const DeviceTables &tables, const float *px, const float *py,
                                      const float *pz, int count, float *phi_out) {
    if (count < 1) {
        return;
    }
    WriteExplicitPhi write{};
    write.phi_out = phi_out;
    Kokkos::View<Point *, Kokkos::CudaSpace> points("arborx_points", count);
    query_points(tree, tables, count, FillExplicit{px, py, pz, points}, write);
}

struct ArborxQueryResidentImpl {
    Kokkos::View<Point *, Kokkos::CudaSpace> points;
    Kokkos::View<unsigned *, Kokkos::CudaSpace> indices;
    Kokkos::View<int *, Kokkos::CudaSpace> offsets;
    Kokkos::View<ArborxHit *, Kokkos::CudaSpace> hits;
    Kokkos::View<int, Kokkos::CudaSpace> missing;
};

struct WriteHits {
    DeviceTables tables;
    Kokkos::View<Point *, Kokkos::CudaSpace> points;
    Kokkos::View<unsigned *, Kokkos::CudaSpace> indices;
    Kokkos::View<int *, Kokkos::CudaSpace> offsets;
    Kokkos::View<ArborxHit *, Kokkos::CudaSpace> hits;
    int *missing;

    KOKKOS_FUNCTION void operator()(int index) const {
        ArborxHit hit{};
        if (offsets(index + 1) != offsets(index) + 1) {
            *missing = 1;
            hits(index) = hit;
            return;
        }
        const int triangle = static_cast<int>(indices(offsets(index)));
        if (triangle < 0 || triangle >= tables.triangles) {
            *missing = 1;
            hits(index) = hit;
            return;
        }
        const int a = tables.i0[triangle];
        const int b = tables.i1[triangle];
        const int c = tables.i2[triangle];
        const Point point = points(index);
        const PtHit<float> geom = closest_feature(Pt3<float>{point[0], point[1], point[2]},
                                                  Pt3<float>{tables.x[a], tables.y[a], tables.z[a]},
                                                  Pt3<float>{tables.x[b], tables.y[b], tables.z[b]},
                                                  Pt3<float>{tables.x[c], tables.y[c], tables.z[c]});
        hit.dist2 = geom.dist2;
        hit.orig_id = static_cast<unsigned>(triangle);
        hit.feature = static_cast<unsigned>(geom.feature);
        hits(index) = hit;
    }
};

bool arborx_query_resident_bind(ArborxQueryResident &res, const float *px, const float *py, const float *pz, int count) {
    arborx_query_resident_end(res);
    if (count < 1 || px == nullptr || py == nullptr || pz == nullptr) {
        return false;
    }
    auto *p = new ArborxQueryResidentImpl;
    p->points = Kokkos::View<Point *, Kokkos::CudaSpace>("arborx_f685_points", count);
    p->indices = Kokkos::View<unsigned *, Kokkos::CudaSpace>("arborx_f685_indices", 0);
    p->offsets = Kokkos::View<int *, Kokkos::CudaSpace>("arborx_f685_offsets", 0);
    p->hits = Kokkos::View<ArborxHit *, Kokkos::CudaSpace>("arborx_f685_hits", count);
    p->missing = Kokkos::View<int, Kokkos::CudaSpace>("arborx_f685_missing");
    if (!upload_explicit_points(px, py, pz, count, p->points)) {
        delete p;
        return false;
    }
    res.impl = p;
    res.count = count;
    return true;
}

bool arborx_query_nearest_hits(ArborxTree &tree, const DeviceTables &tables, ArborxQueryResident &res) {
    return arborx_query_nearest_hits_stages(tree, tables, res, nullptr, nullptr);
}

bool arborx_query_nearest_hits_stages(ArborxTree &tree, const DeviceTables &tables, ArborxQueryResident &res,
                                      double *nearest_s, double *hit_s) {
    auto *p = static_cast<ArborxQueryResidentImpl *>(res.impl);
    if (p == nullptr || res.count < 1) {
        return false;
    }
    cudaEvent_t e0 = nullptr, e1 = nullptr, e2 = nullptr;
    if (nearest_s || hit_s) {
        cudaEventCreate(&e0);
        cudaEventCreate(&e1);
        cudaEventCreate(&e2);
        cudaEventRecord(e0);
    }
    tree_of(tree).query(Kokkos::Cuda{}, ArborX::Experimental::make_nearest(p->points, 1), ExtractIndex{}, p->indices,
                        p->offsets);
    Kokkos::fence("arborx_f685_nearest");
    if (e1) {
        cudaEventRecord(e1);
    }
    Kokkos::deep_copy(p->missing, 0);
    WriteHits write{};
    write.tables = tables;
    write.points = p->points;
    write.indices = p->indices;
    write.offsets = p->offsets;
    write.hits = p->hits;
    write.missing = p->missing.data();
    Kokkos::parallel_for("arborx_f685_hits", Kokkos::RangePolicy<Kokkos::Cuda>(0, res.count), write);
    Kokkos::fence();
    if (e2) {
        cudaEventRecord(e2);
        cudaEventSynchronize(e2);
        float ms_n = 0, ms_h = 0;
        cudaEventElapsedTime(&ms_n, e0, e1);
        cudaEventElapsedTime(&ms_h, e1, e2);
        if (nearest_s) {
            *nearest_s = static_cast<double>(ms_n) * 1.0e-3;
        }
        if (hit_s) {
            *hit_s = static_cast<double>(ms_h) * 1.0e-3;
        }
        cudaEventDestroy(e0);
        cudaEventDestroy(e1);
        cudaEventDestroy(e2);
    }
    return true;
}

bool arborx_query_resident_download(ArborxQueryResident &res, ArborxHit *host_hits) {
    auto *p = static_cast<ArborxQueryResidentImpl *>(res.impl);
    if (p == nullptr || host_hits == nullptr || res.count < 1) {
        return false;
    }
    const auto host_missing = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, p->missing);
    if (host_missing() != 0) {
        return false;
    }
    auto host = Kokkos::create_mirror_view(p->hits);
    Kokkos::deep_copy(host, p->hits);
    for (int i = 0; i < res.count; ++i) {
        host_hits[i] = host(i);
    }
    return true;
}

void launch_fill_package_points(DeviceGrid grid, const DeviceLevel &level, float *qx, float *qy, float *qz) {
    const int count = (level.package_count - 2) * 64;
    if (count < 1) {
        return;
    }
    const int *cell_x = level.package_cell_x;
    const int *cell_y = level.package_cell_y;
    const int *cell_z = level.package_cell_z;
    Kokkos::parallel_for(
        "fill_package_points", Kokkos::RangePolicy<Kokkos::Cuda>(0, count), KOKKOS_LAMBDA(int index) {
            const int package = 2 + index / 64;
            const int local = index - (package - 2) * 64;
            const int ix = local / 16;
            const int iy = (local - ix * 16) / 4;
            const int iz = local - ix * 16 - iy * 4;
            const float origin_x =
                grid.lower_x + static_cast<float>(cell_x[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
            const float origin_y =
                grid.lower_y + static_cast<float>(cell_y[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
            const float origin_z =
                grid.lower_z + static_cast<float>(cell_z[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
            qx[index] = origin_x + static_cast<float>(ix) * grid.data_spacing;
            qy[index] = origin_y + static_cast<float>(iy) * grid.data_spacing;
            qz[index] = origin_z + static_cast<float>(iz) * grid.data_spacing;
        });
    Kokkos::fence();
}

void launch_signed_phi_from_orig(const DeviceTables &tables, const float *px, const float *py, const float *pz,
                                 const unsigned *orig, int count, float *phi_out, int *near_out, unsigned *feature_out) {
    if (count < 1) {
        return;
    }
    Kokkos::parallel_for(
        "signed_phi_from_orig", Kokkos::RangePolicy<Kokkos::Cuda>(0, count), KOKKOS_LAMBDA(int index) {
            Point point{px[index], py[index], pz[index]};
            const int triangle = static_cast<int>(orig[index]);
            float value = 0.0f;
            unsigned feature = 6;
            if (triangle >= 0 && triangle < tables.triangles) {
                const int a = tables.i0[triangle];
                const int b = tables.i1[triangle];
                const int c = tables.i2[triangle];
                const PtHit<float> hit = closest_feature(
                    Pt3<float>{point[0], point[1], point[2]}, Pt3<float>{tables.x[a], tables.y[a], tables.z[a]},
                    Pt3<float>{tables.x[b], tables.y[b], tables.z[b]}, Pt3<float>{tables.x[c], tables.y[c], tables.z[c]});
                feature = static_cast<unsigned>(hit.feature);
                value = signed_phi(tables, point, triangle);
            }
            phi_out[index] = value;
            if (near_out != nullptr) {
                near_out[index] = value < 0.0f ? -2 : 2;
            }
            if (feature_out != nullptr) {
                feature_out[index] = feature;
            }
        });
    Kokkos::fence();
}

void launch_signed_phi_from_hits(const DeviceTables &tables, const float *px, const float *py, const float *pz,
                                 const ArborxSignHit *hits, int count, float *phi_out, int *near_out,
                                 unsigned *feature_out) {
    if (count < 1) {
        return;
    }
    Kokkos::parallel_for(
        "signed_phi_from_hits", Kokkos::RangePolicy<Kokkos::Cuda>(0, count), KOKKOS_LAMBDA(int index) {
            Point point{px[index], py[index], pz[index]};
            const int triangle = static_cast<int>(hits[index].orig_id);
            float value = 0.0f;
            unsigned feature = 6;
            if (triangle >= 0 && triangle < tables.triangles) {
                const int a = tables.i0[triangle];
                const int b = tables.i1[triangle];
                const int c = tables.i2[triangle];
                const PtHit<float> hit = closest_feature(
                    Pt3<float>{point[0], point[1], point[2]}, Pt3<float>{tables.x[a], tables.y[a], tables.z[a]},
                    Pt3<float>{tables.x[b], tables.y[b], tables.z[b]}, Pt3<float>{tables.x[c], tables.y[c], tables.z[c]});
                feature = static_cast<unsigned>(hit.feature);
                value = signed_phi(tables, point, triangle);
            }
            phi_out[index] = value;
            if (near_out != nullptr) {
                near_out[index] = value < 0.0f ? -2 : 2;
            }
            if (feature_out != nullptr) {
                feature_out[index] = feature;
            }
        });
    Kokkos::fence();
}

int launch_count_invalid_hits(const ArborxSignHit *hits, int count, int triangles) {
    if (count < 1) {
        return 0;
    }
    Kokkos::View<int, Kokkos::CudaSpace> bad("invalid_hits");
    Kokkos::deep_copy(bad, 0);
    Kokkos::parallel_for(
        "count_invalid_hits", Kokkos::RangePolicy<Kokkos::Cuda>(0, count), KOKKOS_LAMBDA(int index) {
            const unsigned id = hits[index].orig_id;
            if (id == 0xffffffffu || id >= static_cast<unsigned>(triangles)) {
                Kokkos::atomic_add(&bad(), 1);
            }
        });
    Kokkos::fence();
    const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, bad);
    return host();
}

void arborx_query_resident_end(ArborxQueryResident &res) {
    auto *p = static_cast<ArborxQueryResidentImpl *>(res.impl);
    delete p;
    res.impl = nullptr;
    res.count = 0;
}

} // namespace adaptive_gpu
} // namespace SPH
