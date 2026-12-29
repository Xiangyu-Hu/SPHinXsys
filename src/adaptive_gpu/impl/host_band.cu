#include "host_band.hpp"
#include "device_memory.hpp"

#include "arborx_query.hpp"
#include "device_check.cuh"
#include "device_contain.cuh"
#include "device_neighborhood.cuh"
#include "device_packages.cuh"
#include "point_triangle.cuh"
#include "pseudonormal.hpp"
#include "numeric_guard.hpp"
#if defined(AGPU_P0_COUNT)
#include "p0_diag.hpp"
#endif
#if defined(AGPU_P0_NVTX)
#include <nvtx3/nvToolsExt.h>
#endif
#if defined(AGPU_P0_CPU) || defined(AGPU_P0_COUNT)
#include <cstdlib>
#include <fstream>
#endif
#if defined(AGPU_P0_CPU)
#include <cuda_runtime.h>
#endif

#include "build_diag.hpp"
#include "grid.hpp"

#include <thrust/device_ptr.h>
#include <thrust/scan.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{
namespace {

using Clock = std::chrono::steady_clock;

void free_level(DeviceLevel &level);

struct CudaMem
{
    void *p = nullptr;
    CudaMem() = default;
    CudaMem(const CudaMem &) = delete;
    CudaMem &operator=(const CudaMem &) = delete;
    CudaMem(CudaMem &&other) noexcept : p(other.p) { other.p = nullptr; }
    ~CudaMem() { SPH::adaptive_gpu::detail::device_free(p); }
    template <class T>
    T *get() const
    {
        return static_cast<T *>(p);
    }
};

struct DeviceLevelGuard
{
    DeviceLevel *level = nullptr;
    bool armed = true;
    explicit DeviceLevelGuard(DeviceLevel *in) : level(in) {}
    DeviceLevelGuard(const DeviceLevelGuard &) = delete;
    DeviceLevelGuard &operator=(const DeviceLevelGuard &) = delete;
    ~DeviceLevelGuard()
    {
        if (armed && level != nullptr)
        {
            free_level(*level);
        }
    }
    void dismiss() { armed = false; }
};

double elapsed(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

#if defined(AGPU_P0_NVTX)
struct NvtxRange {
    explicit NvtxRange(const char *name) { nvtxRangePushA(name); }
    ~NvtxRange() { nvtxRangePop(); }
};
#define P0_NVTX_CONCAT_INNER(a, b) a##b
#define P0_NVTX_CONCAT(a, b) P0_NVTX_CONCAT_INNER(a, b)
#define P0_NVTX(name) NvtxRange P0_NVTX_CONCAT(_p0_nvtx_, __LINE__)(name)
#else
#define P0_NVTX(name) ((void)0)
#endif

#if defined(AGPU_P0_CPU)
void p0_cpu_log(const char *path, int level, const char *stage, double seconds) {
    const char *dir = std::getenv("AGPU_P0_DIR");
    if (dir == nullptr) {
        return;
    }
    std::ofstream out(std::string(dir) + "/cpu_host.csv", std::ios::app);
    out << path << "," << level << "," << stage << "," << seconds << "\n";
}
#else
void p0_cpu_log(const char *, int, const char *, double) {}
#endif

#if defined(AGPU_P0_CPU)
struct P0CudaSpan {
    cudaEvent_t a{}, b{};
    P0CudaSpan() {
        cudaEventCreate(&a);
        cudaEventCreate(&b);
        cudaEventRecord(a);
    }
    float stop_ms() {
        cudaEventRecord(b);
        cudaEventSynchronize(b);
        float ms = 0;
        cudaEventElapsedTime(&ms, a, b);
        cudaEventDestroy(a);
        cudaEventDestroy(b);
        return ms;
    }
};
void p0_gpu_log(const char *path, int level, const char *stage, float ms) {
    p0_cpu_log(path, level, stage, static_cast<double>(ms) * 1e-3);
}
#else
struct P0CudaSpan {
    float stop_ms() { return 0; }
};
void p0_gpu_log(const char *, int, const char *, float) {}
#endif

#if defined(AGPU_P0_COUNT)
void p0_dump_adg(int level, int n_pkg, const P0PointRec *dev, const TraverseResult &qr) {
    const char *dir = std::getenv("AGPU_P0_DIR");
    if (dir == nullptr || n_pkg <= 0 || dev == nullptr) {
        return;
    }
    const int pts = n_pkg * 64;
    std::vector<P0PointRec> rec(static_cast<std::size_t>(pts));
    cudaMemcpy(rec.data(), dev, rec.size() * sizeof(P0PointRec), cudaMemcpyDeviceToHost);
    const std::string base = std::string(dir) + "/b_adg_l" + std::to_string(level);
    std::ofstream bin(base + "_points.bin", std::ios::binary);
    bin.write(reinterpret_cast<const char *>(rec.data()), static_cast<std::streamsize>(rec.size() * sizeof(P0PointRec)));
    std::ofstream csv(base + "_pkg.csv");
    csv << "pkg,upper_aabb,upper_out,lower_internal,lower_leaf_vote,lower_pass_leaf,loaded_tris,load_batches,pt_tests\n";
    for (int p = 0; p < n_pkg && p < static_cast<int>(qr.work.size()); ++p) {
        const auto &w = qr.work[static_cast<std::size_t>(p)];
        csv << p << "," << w.upper_aabb << "," << w.upper_out << "," << w.lower_internal << "," << w.lower_leaf_vote << ","
            << w.lower_pass_leaf << "," << w.loaded_tris << "," << w.load_batches << "," << w.pt_tests << "\n";
    }
}

void p0_dump_ax(int level, int n_pts) {
    const char *dir = std::getenv("AGPU_P0_DIR");
    if (dir == nullptr || n_pts <= 0) {
        return;
    }
    std::vector<P0AxPointRec> rec(static_cast<std::size_t>(n_pts));
    if (!arborx_p0_download(rec.data(), n_pts)) {
        return;
    }
    const std::string path = std::string(dir) + "/b_ax_l" + std::to_string(level) + "_points.bin";
    std::ofstream bin(path, std::ios::binary);
    bin.write(reinterpret_cast<const char *>(rec.data()), static_cast<std::streamsize>(rec.size() * sizeof(P0AxPointRec)));
}
#endif

int launch_count(int n) { return (n + 255) / 256; }

DeviceGrid device_grid_from(const Grid &grid) {
    DeviceGrid device;
    device.lower_x = static_cast<float>(grid.mesh_lower[0]);
    device.lower_y = static_cast<float>(grid.mesh_lower[1]);
    device.lower_z = static_cast<float>(grid.mesh_lower[2]);
    device.data_spacing = static_cast<float>(grid.data_spacing);
    device.grid_spacing = static_cast<float>(grid.grid_spacing);
    device.nx = grid.cell_count[0];
    device.ny = grid.cell_count[1];
    device.nz = grid.cell_count[2];
    return device;
}

template <class T>
void malloc_device(T *&p, std::size_t bytes, const char *step)
{
    check_cuda(cudaMalloc(&p, bytes), step);
    SPH::adaptive_gpu::detail::note_alloc(p, bytes);
}

void malloc_device(void **p, std::size_t bytes, const char *step)
{
    check_cuda(cudaMalloc(p, bytes), step);
    SPH::adaptive_gpu::detail::note_alloc(*p, bytes);
}

void free_level(DeviceLevel &level) {
    SPH::adaptive_gpu::detail::device_free(level.cell_package_index);
    SPH::adaptive_gpu::detail::device_free(level.cell_contain_id);
    SPH::adaptive_gpu::detail::device_free(level.package_cell_x);
    SPH::adaptive_gpu::detail::device_free(level.package_cell_y);
    SPH::adaptive_gpu::detail::device_free(level.package_cell_z);
    SPH::adaptive_gpu::detail::device_free(level.package_role);
    SPH::adaptive_gpu::detail::device_free(level.phi);
    SPH::adaptive_gpu::detail::device_free(level.near_interface);
    SPH::adaptive_gpu::detail::device_free(level.neighborhood);
    level = {};
}

__global__ void k_flags_from_label(const std::uint8_t *label, int n, std::uint8_t role, int *flags) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i < n) {
        flags[i] = label[i] == role ? 1 : 0;
    }
}

__global__ void k_assign_from_label(DeviceGrid grid, const std::uint8_t *label, const int *core_scan, int core_count,
                                    const int *inner_scan, int *cell_x, int *cell_y, int *cell_z, int *role,
                                    std::uint32_t *package_index) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    const int count = grid.nx * grid.ny * grid.nz;
    if (cell >= count) {
        return;
    }
    int package = -1;
    int package_role = 2;
    if (label[cell] == kRoleCore) {
        package = 2 + core_scan[cell];
        package_role = 3;
    } else if (label[cell] == kRoleInner) {
        package = 2 + core_count + inner_scan[cell];
        package_role = 2;
    }
    if (package < 0) {
        return;
    }
    const int plane = grid.ny * grid.nz;
    const int ix = cell / plane;
    const int rem = cell - ix * plane;
    const int iy = rem / grid.nz;
    const int iz = rem - iy * grid.nz;
    cell_x[package] = ix;
    cell_y[package] = iy;
    cell_z[package] = iz;
    role[package] = package_role;
    package_index[cell] = static_cast<std::uint32_t>(package);
}

__global__ void k_far_packages(float far_distance, float *phi, int *near_interface, std::uint32_t *neighborhood, int *cell_x,
                               int *cell_y, int *cell_z, int *role) {
    const int package = static_cast<int>(threadIdx.x);
    if (package > 1) {
        return;
    }
    const float value = package == 0 ? -far_distance : far_distance;
    const int near_id = package == 0 ? -2 : 2;
    cell_x[package] = -1;
    cell_y[package] = -1;
    cell_z[package] = -1;
    role[package] = package;
    for (int data = 0; data < 64; ++data) {
        phi[package * 64 + data] = value;
        near_interface[package * 64 + data] = near_id;
    }
    for (int slot = 0; slot < 27; ++slot) {
        neighborhood[package * 27 + slot] = static_cast<std::uint32_t>(package);
    }
}

__global__ void k_fill_l0_far(int n, std::uint32_t *package_index, int *contain) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i < n) {
        package_index[i] = 1u;
        contain[i] = 2;
    }
}

__device__ void cell_from_position_dev(DeviceGrid grid, float x, float y, float z, int &ix, int &iy, int &iz) {
    const int raw_x = static_cast<int>(floorf((x - grid.lower_x) / grid.grid_spacing));
    const int raw_y = static_cast<int>(floorf((y - grid.lower_y) / grid.grid_spacing));
    const int raw_z = static_cast<int>(floorf((z - grid.lower_z) / grid.grid_spacing));
    ix = max(0, min(grid.nx - 1, raw_x));
    iy = max(0, min(grid.ny - 1, raw_y));
    iz = max(0, min(grid.nz - 1, raw_z));
}

__device__ float probe_phi_dev(const DeviceLevel &coarse, float x, float y, float z) {
    int ix = 0, iy = 0, iz = 0;
    cell_from_position_dev(coarse.grid, x, y, z, ix, iy, iz);
    const int cell = ix * coarse.grid.ny * coarse.grid.nz + iy * coarse.grid.nz + iz;
    const unsigned int package = coarse.cell_package_index[cell];
    const int role = coarse.package_role[package];
    if (role == 0 || role == 1) {
        return coarse.phi[package * 64];
    }
    const float origin_x =
        coarse.grid.lower_x + static_cast<float>(ix) * coarse.grid.grid_spacing + 0.5f * coarse.grid.data_spacing;
    const float origin_y =
        coarse.grid.lower_y + static_cast<float>(iy) * coarse.grid.grid_spacing + 0.5f * coarse.grid.data_spacing;
    const float origin_z =
        coarse.grid.lower_z + static_cast<float>(iz) * coarse.grid.grid_spacing + 0.5f * coarse.grid.data_spacing;
    const int dix = max(0, min(3, static_cast<int>(rintf((x - origin_x) / coarse.grid.data_spacing))));
    const int diy = max(0, min(3, static_cast<int>(rintf((y - origin_y) / coarse.grid.data_spacing))));
    const int diz = max(0, min(3, static_cast<int>(rintf((z - origin_z) / coarse.grid.data_spacing))));
    return coarse.phi[package * 64 + dix * 16 + diy * 4 + diz];
}

// 只保留原 coarse kernel 的远场初值，不生成中心候选。
__global__ void k_far_from_coarse(DeviceLevel coarse, DeviceGrid grid, float far_distance, std::uint32_t *package_index,
                                 int *contain) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    const int cell_number = grid.nx * grid.ny * grid.nz;
    if (cell >= cell_number) {
        return;
    }
    const int plane = grid.ny * grid.nz;
    const int ix = cell / plane;
    const int rem = cell - ix * plane;
    const int iy = rem / grid.nz;
    const int iz = rem - iy * grid.nz;
    const float x = grid.lower_x + (static_cast<float>(ix) + 0.5f) * grid.grid_spacing;
    const float y = grid.lower_y + (static_cast<float>(iy) + 0.5f) * grid.grid_spacing;
    const float z = grid.lower_z + (static_cast<float>(iz) + 0.5f) * grid.grid_spacing;
    const float coarse_phi = probe_phi_dev(coarse, x, y, z);
    package_index[cell] = coarse_phi < 0.0f ? 0u : 1u;
    contain[cell] = 2;
    if (fabsf(coarse_phi) > far_distance) {
        contain[cell] = coarse_phi < 0.0f ? -1 : 1;
    }
}

__global__ void k_map_tc(const ClassifyRecord *rec, int nrec, const int *cell_x, const int *cell_y, const int *cell_z,
                         DeviceGrid grid, const std::uint32_t *packed_of, int packed_n, int *tc, int *bad) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= nrec) {
        return;
    }
    // records 按 cell_id 排序，但包序是先 Core 后 Inner。这里按包坐标找回记录。
    (void)rec;
    (void)cell_x;
    (void)cell_y;
    (void)cell_z;
    (void)grid;
    (void)packed_of;
    (void)packed_n;
    (void)tc;
    (void)bad;
}

__global__ void k_tc_of_package(const ClassifyRecord *rec, int nrec, const int *rec_of_cell, const int *cell_x, const int *cell_y,
                                const int *cell_z, DeviceGrid grid, int *tc, int *bad) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= nrec) {
        return;
    }
    const int package = p + 2;
    const int cell = cell_x[package] * grid.ny * grid.nz + cell_y[package] * grid.nz + cell_z[package];
    const int ri = rec_of_cell[cell];
    if (ri < 0 || ri >= nrec || rec[ri].tc_orig == kInvalidTriangle) {
        tc[p] = -1;
        atomicAdd(bad, 1);
        return;
    }
    tc[p] = static_cast<int>(rec[ri].tc_orig);
}

__global__ void k_rec_index(const ClassifyRecord *rec, int nrec, int *rec_of_cell) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i < nrec) {
        rec_of_cell[rec[i].cell_id] = i;
    }
}

__global__ void k_package_points(DeviceGrid grid, const int *cell_x, const int *cell_y, const int *cell_z, int n_pkg,
                                 float *qx, float *qy, float *qz, float *qlo, float *qhi) {
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    if (p >= n_pkg || local >= 64) {
        return;
    }
    const int package = p + 2;
    const int ix = local / 16;
    const int iy = (local - ix * 16) / 4;
    const int iz = local - ix * 16 - iy * 4;
    const float origin_x =
        grid.lower_x + static_cast<float>(cell_x[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
    const float origin_y =
        grid.lower_y + static_cast<float>(cell_y[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
    const float origin_z =
        grid.lower_z + static_cast<float>(cell_z[package]) * grid.grid_spacing + 0.5f * grid.data_spacing;
    const float x = origin_x + static_cast<float>(ix) * grid.data_spacing;
    const float y = origin_y + static_cast<float>(iy) * grid.data_spacing;
    const float z = origin_z + static_cast<float>(iz) * grid.data_spacing;
    const int qi = p * 64 + local;
    qx[qi] = x;
    qy[qi] = y;
    qz[qi] = z;
    (void)qlo;
    (void)qhi;
}

__global__ void k_package_aabb(const float *qx, const float *qy, const float *qz, int n_pkg, float *qlo, float *qhi) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= n_pkg) {
        return;
    }
    float lo[3] = {1e30f, 1e30f, 1e30f};
    float hi[3] = {-1e30f, -1e30f, -1e30f};
    for (int k = 0; k < 64; ++k) {
        const float v[3] = {qx[p * 64 + k], qy[p * 64 + k], qz[p * 64 + k]};
        for (int a = 0; a < 3; ++a) {
            lo[a] = v[a] < lo[a] ? v[a] : lo[a];
            hi[a] = v[a] > hi[a] ? v[a] : hi[a];
        }
    }
    for (int a = 0; a < 3; ++a) {
        qlo[p * 3 + a] = bump_down(lo[a]);
        qhi[p * 3 + a] = bump_up(hi[a]);
    }
}

__global__ void k_tc_bound(const float *qx, const float *qy, const float *qz, const int *tc, int n_pkg, DeviceTables tables,
                           const std::uint32_t *packed_of, const std::uint32_t *orig, int packed_n, float *u2, float *init_d2,
                           int *bad) {
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    if (p >= n_pkg || local >= 64) {
        return;
    }
    __shared__ float sd2[64];
    const int orig_id = tc[p];
    float d2 = 0.0f;
    int ok = 0;
    if (orig_id >= 0 && orig_id < tables.triangles && packed_of != nullptr && orig_id < packed_n) {
        const std::uint32_t gidx = packed_of[orig_id];
        if (gidx != kInvalidTriangle && orig[gidx] == static_cast<std::uint32_t>(orig_id)) {
            ok = 1;
            const int qi = p * 64 + local;
            const int a = tables.i0[orig_id];
            const int b = tables.i1[orig_id];
            const int c = tables.i2[orig_id];
            const PtHit<float> hit =
                closest_feature(Pt3<float>{qx[qi], qy[qi], qz[qi]}, Pt3<float>{tables.x[a], tables.y[a], tables.z[a]},
                                Pt3<float>{tables.x[b], tables.y[b], tables.z[b]},
                                Pt3<float>{tables.x[c], tables.y[c], tables.z[c]});
            d2 = hit.dist2;
        }
    }
    sd2[local] = ok ? sq_hi_nonneg(sqrtf(fmaxf(d2, 0.0f))) : 0.0f;
    // 保守距离平方：对 float dist2 再向上扩一格，覆盖开方再平方的舍入。
    if (ok) {
        sd2[local] = bump_up(d2);
        if (!(sd2[local] >= d2)) {
            sd2[local] = d2;
        }
    }
    init_d2[p * 64 + local] = ok ? d2 : -1.0f;
    __syncthreads();
    if (local == 0) {
        float m = 0.0f;
        int good = ok;
        for (int k = 0; k < 64; ++k) {
            m = sd2[k] > m ? sd2[k] : m;
        }
        u2[p] = good ? m : 1e30f;
        if (!good) {
            atomicAdd(bad, 1);
        }
    }
}

__global__ void k_scatter_phi(const float *phi_pts, const int *near_pts, int n_pkg, float *phi, int *near_interface) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i < n_pkg * 64) {
        phi[(i / 64 + 2) * 64 + (i % 64)] = phi_pts[i];
        near_interface[(i / 64 + 2) * 64 + (i % 64)] = near_pts[i];
    }
}

int scanned_total(const int *flags, const int *scan, int count) {
    if (count < 1) {
        return 0;
    }
    int last_flag = 0, last_scan = 0;
    check_cuda(cudaMemcpy(&last_flag, flags + (count - 1), sizeof(int), cudaMemcpyDeviceToHost), "读标志");
    check_cuda(cudaMemcpy(&last_scan, scan + (count - 1), sizeof(int), cudaMemcpyDeviceToHost), "读扫描");
    return last_scan + last_flag;
}

std::uint32_t morton_expand(std::uint32_t v) {
    v &= 0x3ffu;
    v = (v | (v << 16)) & 0x030000FFu;
    v = (v | (v << 8)) & 0x0300F00Fu;
    v = (v | (v << 4)) & 0x030C30C3u;
    v = (v | (v << 2)) & 0x09249249u;
    return v;
}

Level download_level(const DeviceLevel &device, const Grid &grid) {
    Level level;
    level.grid = grid;
    level.cell_package_index.resize(static_cast<std::size_t>(device.cell_number));
    level.cell_contain_id.resize(static_cast<std::size_t>(device.cell_number));
    check_cuda(cudaMemcpy(level.cell_package_index.data(), device.cell_package_index,
                          level.cell_package_index.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost),
               "拷回格子包号");
    check_cuda(cudaMemcpy(level.cell_contain_id.data(), device.cell_contain_id,
                          level.cell_contain_id.size() * sizeof(int), cudaMemcpyDeviceToHost),
               "拷回格子号");
    const int packages = device.package_count;
    std::vector<int> cell_x(static_cast<std::size_t>(packages)), cell_y(static_cast<std::size_t>(packages)),
        cell_z(static_cast<std::size_t>(packages)), role(static_cast<std::size_t>(packages));
    std::vector<float> phi(static_cast<std::size_t>(packages) * 64);
    std::vector<int> near(static_cast<std::size_t>(packages) * 64);
    std::vector<std::uint32_t> neighborhood(static_cast<std::size_t>(packages) * 27);
    check_cuda(cudaMemcpy(cell_x.data(), device.package_cell_x, cell_x.size() * sizeof(int), cudaMemcpyDeviceToHost), "x");
    check_cuda(cudaMemcpy(cell_y.data(), device.package_cell_y, cell_y.size() * sizeof(int), cudaMemcpyDeviceToHost), "y");
    check_cuda(cudaMemcpy(cell_z.data(), device.package_cell_z, cell_z.size() * sizeof(int), cudaMemcpyDeviceToHost), "z");
    check_cuda(cudaMemcpy(role.data(), device.package_role, role.size() * sizeof(int), cudaMemcpyDeviceToHost), "role");
    check_cuda(cudaMemcpy(phi.data(), device.phi, phi.size() * sizeof(float), cudaMemcpyDeviceToHost), "phi");
    check_cuda(cudaMemcpy(near.data(), device.near_interface, near.size() * sizeof(int), cudaMemcpyDeviceToHost), "near");
    check_cuda(cudaMemcpy(neighborhood.data(), device.neighborhood, neighborhood.size() * sizeof(std::uint32_t),
                          cudaMemcpyDeviceToHost),
               "nb");
    level.packages.resize(static_cast<std::size_t>(packages));
    for (int package = 0; package < packages; ++package) {
        Package &host = level.packages[static_cast<std::size_t>(package)];
        host.cell[0] = cell_x[static_cast<std::size_t>(package)];
        host.cell[1] = cell_y[static_cast<std::size_t>(package)];
        host.cell[2] = cell_z[static_cast<std::size_t>(package)];
        host.role = static_cast<PackageRole>(role[static_cast<std::size_t>(package)]);
        for (int data = 0; data < 64; ++data) {
            host.phi[data] = static_cast<double>(phi[static_cast<std::size_t>(package) * 64 + data]);
            host.near_interface_id[data] = near[static_cast<std::size_t>(package) * 64 + data];
        }
        for (int slot = 0; slot < 27; ++slot) {
            host.neighborhood[slot] = neighborhood[static_cast<std::size_t>(package) * 27 + slot];
        }
    }
    return level;
}

__global__ void k_labels_from_map(const std::uint32_t *package_index, const int *package_role, int cells, std::uint8_t *label) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (cell >= cells) {
        return;
    }
    const unsigned pkg = package_index[cell];
    const int role = package_role[pkg];
    label[cell] = (role == 2 || role == 3) ? static_cast<std::uint8_t>(role) : static_cast<std::uint8_t>(0);
}

Grid framework_grid(const FrameworkGrid &src) {
    Grid grid;
    grid.mesh_lower = make_vec3(src.mesh_lower[0], src.mesh_lower[1], src.mesh_lower[2]);
    grid.grid_spacing = src.grid_spacing;
    grid.data_spacing = src.data_spacing;
    grid.cell_count[0] = src.all_cells[0];
    grid.cell_count[1] = src.all_cells[1];
    grid.cell_count[2] = src.all_cells[2];
    return grid;
}

HostBandStats g_framework_stats;

} // namespace

HostBandStats host_band_stats() { return g_framework_stats; }
void host_band_stats_reset() { g_framework_stats = HostBandStats{}; }

bool prepare_center_bvh(const Mesh &mesh, BandResident &res, BandBuildReport &rep, std::string &err) {
    try {
        const auto t0 = Clock::now();
        const PseudonormalField field = build_pseudonormals(mesh);
        rep.pseudonormal_seconds = elapsed(t0);
        const auto t1 = Clock::now();
        upload_tables(mesh, field, res.tables);
        res.tables_owned = true;
        SPH::adaptive_gpu::detail::maybe_fail_inject(1, "injected fail after triangle tables");
        SPH::adaptive_gpu::detail::on_prepare("tables", 0, 0);
        rep.table_upload_seconds = elapsed(t1);
        const auto t2 = Clock::now();
        res.arborx = build_arborx_tree(res.tables);
        rep.arborx_bvh_seconds = elapsed(t2);
        g_framework_stats.arborx_prepare_count += 1;
        return true;
    } catch (const std::exception &ex) {
        err = ex.what();
        if (res.tables_owned)
        {
            free_tables(res.tables);
            res.tables_owned = false;
        }
        return false;
    }
}

bool prepare_adaptive_tree(const Mesh &mesh, const SourceGrid &source, int max_pkg, BandResident &res,
                                       BandBuildReport &rep, std::string &err) {
    GpuMesh gm;
    const auto t0 = Clock::now();
    if (!gpu_mesh_upload(mesh, gm, err)) {
        return false;
    }
    rep.mesh_upload_seconds = gm.upload_s;
    const auto t1 = Clock::now();
    if (!build_adaptive_tree(gm, source, res.tree, err)) {
        gpu_mesh_free(gm);
        return false;
    }
    res.tree_owned = true;
    rep.adaptive_tree_seconds = elapsed(t1);
    gpu_mesh_free(gm);
    rep.tree_ready_seconds = elapsed(t0);
    QueryGrid query;
    query.grid = make_grid(mesh.lower, mesh.upper, source.h / 4.0);
    const auto t_mirror = Clock::now();
    if (!gpu_tree_to_host(res.tree, source, query, res.host_tree, nullptr, err)) {
        return false;
    }
    const L0StackBound bound = l0_subtree_stack_bound_any(res.host_tree);
    res.stack_cap = bound.chosen_small;
    res.l0_entries = bound.l0_entries;
    res.trav_cap = std::max(bound.l0_entries, 1);
    rep.host_mirror_seconds = elapsed(t_mirror);
    CleanQueryFlags clean;
    clean.drop_dummy = true;
    clean.skip_host_hits = true;
    clean.defer_map = true;
    clean_query_set_flags(clean);
    if (!query_begin_borrow_tree(res.query, res.tree, max_pkg)) {
        err = res.query.message;
        return false;
    }
    if (!query_set_stack_capacity(res.query, res.stack_cap)) {
        err = res.query.message;
        return false;
    }
    const GpuPoolStats &pool = gpu_pool_stats();
    g_framework_stats.tree_prepare_count += 1;
    g_framework_stats.pool_request = static_cast<int>(pool.request);
    g_framework_stats.pool_init_capacity = static_cast<int>(pool.init_cap);
    g_framework_stats.pool_capacity = static_cast<int>(pool.final_cap);
    g_framework_stats.pool_used = static_cast<int>(pool.used);
    g_framework_stats.pool_growths = pool.growths;
    SPH::adaptive_gpu::detail::on_prepare("adaptive_tree", 0, source.h);
    (void)t0;
    return true;
}

void free_band_resident(BandResident &res) {
    query_end(res.query);
    if (res.tree_owned) {
        gpu_tree_free(res.tree);
        res.tree_owned = false;
    }
    if (res.arborx != nullptr) {
        free_arborx_tree(res.arborx);
        res.arborx = nullptr;
    }
    if (res.tables_owned) {
        free_tables(res.tables);
        res.tables_owned = false;
    }
}

bool build_host_band(BandResident &res, const Mesh &mesh, const FrameworkGrid *levels, int level_count,
                                 const HostCoarse *external_coarse, DeviceHostBand &band, BandBuildReport &rep,
                                 std::string &err) {
    (void)mesh;
    band = {};
    if (res.arborx == nullptr || !res.query.ok || res.tree.d_nodes == nullptr) {
        err = "adaptive resident 未就绪";
        return false;
    }
    if (levels == nullptr || level_count <= 0) {
        err = "framework grids missing";
        return false;
    }
    std::vector<DeviceLevel> stored;
    std::vector<ClassifyLevel> classified;
    DeviceLevel external_device{};
    ClassifyLevel external_nb{};
    bool external_owned = false;
    try {
        if (external_coarse != nullptr) {
            const Grid cg = framework_grid(external_coarse->grid);
            external_device.grid = device_grid_from(cg);
            external_device.cell_number = static_cast<int>(cg.cell_number());
            external_device.package_count = external_coarse->package_count;
            malloc_device(external_device.cell_package_index,
                          static_cast<std::size_t>(external_device.cell_number) * sizeof(std::uint32_t), "ext map");
            DeviceLevelGuard external_guard(&external_device);
            SPH::adaptive_gpu::detail::maybe_fail_inject(2, "injected fail after first external coarse alloc");
            malloc_device(external_device.package_role,
                          static_cast<std::size_t>(external_device.package_count) * sizeof(int), "ext role");
            malloc_device(external_device.phi,
                          static_cast<std::size_t>(external_device.package_count) * 64 * sizeof(float), "ext phi");
            check_cuda(cudaMemcpy(external_device.cell_package_index, external_coarse->cell_package_index,
                                  static_cast<std::size_t>(external_device.cell_number) * sizeof(std::uint32_t),
                                  cudaMemcpyHostToDevice),
                       "ext map up");
            check_cuda(cudaMemcpy(external_device.package_role, external_coarse->package_role,
                                  static_cast<std::size_t>(external_device.package_count) * sizeof(int),
                                  cudaMemcpyHostToDevice),
                       "ext role up");
            std::vector<float> phi_f(static_cast<std::size_t>(external_coarse->phi_length));
            for (int i = 0; i < external_coarse->phi_length; ++i) {
                phi_f[static_cast<std::size_t>(i)] = static_cast<float>(external_coarse->package_phi[i]);
            }
            check_cuda(cudaMemcpy(external_device.phi, phi_f.data(), phi_f.size() * sizeof(float), cudaMemcpyHostToDevice),
                       "ext phi up");
            external_nb.grid = external_device.grid;
            external_nb.cells = external_device.cell_number;
            CudaMem ext_label;
            malloc_device(&ext_label.p, static_cast<std::size_t>(external_nb.cells), "ext label");
            k_labels_from_map<<<launch_count(external_device.cell_number), 256>>>(
                external_device.cell_package_index, external_device.package_role, external_device.cell_number,
                ext_label.get<std::uint8_t>());
            check_cuda(cudaGetLastError(), "ext label");
            external_nb.d_label = ext_label.get<std::uint8_t>();
            ext_label.p = nullptr;
            external_owned = true;
            external_guard.dismiss();
        }

        const LeafView leaves = classify_leaf_view(res.tree);
        for (int level_index = 0; level_index < level_count; ++level_index) {
            const Grid host_grid = framework_grid(levels[level_index]);
            DeviceLevel level{};
            level.grid = device_grid_from(host_grid);
            level.cell_number = static_cast<int>(host_grid.cell_number());
            const int cells = level.cell_number;
            const float far_distance =
                static_cast<float>(levels[level_index].grid_spacing * levels[level_index].buffer_width);
            malloc_device(level.cell_package_index, static_cast<std::size_t>(cells) * sizeof(std::uint32_t), "pkg");
            DeviceLevelGuard level_guard(&level);
            SPH::adaptive_gpu::detail::maybe_fail_inject(3, "injected fail after first current-level alloc");
            malloc_device(level.cell_contain_id, static_cast<std::size_t>(cells) * sizeof(int), "contain");

            if (level_index == 0 && external_coarse == nullptr) {
                k_fill_l0_far<<<launch_count(cells), 256>>>(cells, level.cell_package_index, level.cell_contain_id);
            } else if (level_index == 0) {
                k_far_from_coarse<<<launch_count(cells), 256>>>(external_device, level.grid, far_distance,
                                                                level.cell_package_index, level.cell_contain_id);
            } else {
                k_far_from_coarse<<<launch_count(cells), 256>>>(stored.back(), level.grid, far_distance,
                                                                level.cell_package_index, level.cell_contain_id);
            }
            check_cuda(cudaGetLastError(), "far");
            check_cuda(cudaDeviceSynchronize(), "far sync");

            ClassifyConfig cfg;
            cfg.path = ClassifyPath::LeafAabb;
            ClassifyLevel nb{};
            ClassifyStats st{};
            const ClassifyLevel *coarse_nb = nullptr;
            if (level_index > 0) {
                coarse_nb = &classified.back();
            } else if (external_owned) {
                coarse_nb = &external_nb;
            }
            if (!classify_level(*res.arborx, res.tables, leaves, level.grid, levels[level_index].level, coarse_nb, cfg,
                                      nb, st, nullptr, err)) {
                throw std::runtime_error(err);
            }
            classified.push_back(nb);
            g_framework_stats.center_queries += static_cast<int>(st.submitted);
            g_framework_stats.core += st.core;
            g_framework_stats.inner += st.inner;
            g_framework_stats.tc_core_reuse += st.core;
            g_framework_stats.tc_inner_reuse += st.inner;

            int n_pkg = 0;
            std::size_t packages = 0;
            {
                CudaMem is_core, is_inner, core_scan, inner_scan;
                malloc_device(&is_core.p, static_cast<std::size_t>(cells) * sizeof(int), "core");
                malloc_device(&is_inner.p, static_cast<std::size_t>(cells) * sizeof(int), "inner");
                malloc_device(&core_scan.p, static_cast<std::size_t>(cells) * sizeof(int), "cscan");
                malloc_device(&inner_scan.p, static_cast<std::size_t>(cells) * sizeof(int), "iscan");
                k_flags_from_label<<<launch_count(cells), 256>>>(nb.d_label, cells, kRoleCore, is_core.get<int>());
                k_flags_from_label<<<launch_count(cells), 256>>>(nb.d_label, cells, kRoleInner, is_inner.get<int>());
                thrust::exclusive_scan(thrust::device_ptr<int>(is_core.get<int>()),
                                       thrust::device_ptr<int>(is_core.get<int>()) + cells,
                                       thrust::device_ptr<int>(core_scan.get<int>()));
                thrust::exclusive_scan(thrust::device_ptr<int>(is_inner.get<int>()),
                                       thrust::device_ptr<int>(is_inner.get<int>()) + cells,
                                       thrust::device_ptr<int>(inner_scan.get<int>()));
                level.core_packages = scanned_total(is_core.get<int>(), core_scan.get<int>(), cells);
                level.inner_packages = scanned_total(is_inner.get<int>(), inner_scan.get<int>(), cells);
                level.package_count = 2 + level.core_packages + level.inner_packages;
                n_pkg = level.core_packages + level.inner_packages;
                packages = static_cast<std::size_t>(level.package_count);
                malloc_device(level.package_cell_x, packages * sizeof(int), "px");
                malloc_device(level.package_cell_y, packages * sizeof(int), "py");
                malloc_device(level.package_cell_z, packages * sizeof(int), "pz");
                malloc_device(level.package_role, packages * sizeof(int), "role");
                malloc_device(level.phi, packages * 64 * sizeof(float), "phi");
                malloc_device(level.near_interface, packages * 64 * sizeof(int), "near");
                malloc_device(level.neighborhood, packages * 27 * sizeof(std::uint32_t), "nbh");
                k_far_packages<<<1, 2>>>(far_distance, level.phi, level.near_interface, level.neighborhood, level.package_cell_x,
                                         level.package_cell_y, level.package_cell_z, level.package_role);
                k_assign_from_label<<<launch_count(cells), 256>>>(level.grid, nb.d_label, core_scan.get<int>(), level.core_packages,
                                                                  inner_scan.get<int>(), level.package_cell_x, level.package_cell_y,
                                                                  level.package_cell_z, level.package_role,
                                                                  level.cell_package_index);
                check_cuda(cudaGetLastError(), "assign");
                check_cuda(cudaDeviceSynchronize(), "scan assign");
            }
            if (n_pkg > 0) {
                if (n_pkg > res.query.max_pkg) {
                    query_end(res.query);
                    if (!query_begin_borrow_tree(res.query, res.tree, n_pkg) ||
                        !query_set_stack_capacity(res.query, res.stack_cap)) {
                        err = res.query.message;
                        throw std::runtime_error(err);
                    }
                }
                const std::size_t pts = static_cast<std::size_t>(n_pkg) * 64;
                CudaMem qx, qy, qz, qlo, qhi, u2, init_d2, tc, rec_of, bad, phi_pts, near_pts, feat_pts;
                malloc_device(&qx.p, pts * sizeof(float), "qx");
                SPH::adaptive_gpu::detail::maybe_fail_inject(4, "injected fail after first query-temp alloc");
                malloc_device(&qy.p, pts * sizeof(float), "qy");
                malloc_device(&qz.p, pts * sizeof(float), "qz");
                malloc_device(&qlo.p, static_cast<std::size_t>(n_pkg) * 3 * sizeof(float), "qlo");
                malloc_device(&qhi.p, static_cast<std::size_t>(n_pkg) * 3 * sizeof(float), "qhi");
                malloc_device(&u2.p, static_cast<std::size_t>(n_pkg) * sizeof(float), "u2");
                malloc_device(&init_d2.p, pts * sizeof(float), "init");
                malloc_device(&tc.p, static_cast<std::size_t>(n_pkg) * sizeof(int), "tc");
                malloc_device(&rec_of.p, static_cast<std::size_t>(cells) * sizeof(int), "rec_of");
                malloc_device(&bad.p, sizeof(int), "bad");
                check_cuda(cudaMemset(rec_of.p, 0xff, static_cast<std::size_t>(cells) * sizeof(int)), "rec_of init");
                check_cuda(cudaMemset(bad.p, 0, sizeof(int)), "bad0");
                k_rec_index<<<launch_count(nb.active), 256>>>(nb.d_records, nb.active, rec_of.get<int>());
                k_tc_of_package<<<launch_count(n_pkg), 256>>>(nb.d_records, nb.active, rec_of.get<int>(), level.package_cell_x,
                                                              level.package_cell_y, level.package_cell_z, level.grid, tc.get<int>(),
                                                              bad.get<int>());
                launch_fill_package_points(level.grid, level, qx.get<float>(), qy.get<float>(), qz.get<float>());
                k_package_aabb<<<launch_count(n_pkg), 256>>>(qx.get<float>(), qy.get<float>(), qz.get<float>(), n_pkg, qlo.get<float>(), qhi.get<float>());
                const int packed_n = res.tree.tri_count;
                k_tc_bound<<<n_pkg, 64>>>(qx.get<float>(), qy.get<float>(), qz.get<float>(), tc.get<int>(), n_pkg, res.tables, res.tree.d_packed, res.tree.d_orig, packed_n, u2.get<float>(),
                                          init_d2.get<float>(), bad.get<int>());
                check_cuda(cudaGetLastError(), "bound");
                int bad_h = 0;
                check_cuda(cudaMemcpy(&bad_h, bad.p, sizeof(int), cudaMemcpyDeviceToHost), "bad read");
                if (bad_h != 0) {
                    err = "Tc 映射失败";
                    throw std::runtime_error(err);
                }
                if (!query_bind_device_points(res.query, n_pkg, qlo.get<float>(), qhi.get<float>(), qx.get<float>(), qy.get<float>(), qz.get<float>(), true)) {
                    err = res.query.message;
                    throw std::runtime_error(err);
                }
                if (!query_upload_certificates(res.query, u2.get<float>(), tc.get<int>())) {
                    err = res.query.message;
                    throw std::runtime_error(err);
                }
                std::vector<int> cx(static_cast<std::size_t>(level.package_count)), cy(cx.size()), cz(cx.size());
                check_cuda(cudaMemcpy(cx.data(), level.package_cell_x, cx.size() * sizeof(int), cudaMemcpyDeviceToHost), "cx");
                check_cuda(cudaMemcpy(cy.data(), level.package_cell_y, cy.size() * sizeof(int), cudaMemcpyDeviceToHost), "cy");
                check_cuda(cudaMemcpy(cz.data(), level.package_cell_z, cz.size() * sizeof(int), cudaMemcpyDeviceToHost), "cz");
                std::vector<int> order(static_cast<std::size_t>(n_pkg));
                for (int i = 0; i < n_pkg; ++i) {
                    order[static_cast<std::size_t>(i)] = i;
                }
                std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
                    const auto ka = morton_expand(static_cast<std::uint32_t>(cx[static_cast<std::size_t>(a + 2)])) |
                                    (morton_expand(static_cast<std::uint32_t>(cy[static_cast<std::size_t>(a + 2)])) << 1) |
                                    (morton_expand(static_cast<std::uint32_t>(cz[static_cast<std::size_t>(a + 2)])) << 2);
                    const auto kb = morton_expand(static_cast<std::uint32_t>(cx[static_cast<std::size_t>(b + 2)])) |
                                    (morton_expand(static_cast<std::uint32_t>(cy[static_cast<std::size_t>(b + 2)])) << 1) |
                                    (morton_expand(static_cast<std::uint32_t>(cz[static_cast<std::size_t>(b + 2)])) << 2);
                    return ka != kb ? ka < kb : a < b;
                });
                if (!query_set_block_map(res.query, order)) {
                    err = res.query.message;
                    throw std::runtime_error(err);
                }
                query_set_lower_kind(res.query, LowerKindQ32::Q32PointVote);
                g_framework_stats.lower_kind = static_cast<int>(LowerKindQ32::Q32PointVote);
                QueryRunConfig qcfg;
                qcfg.upper = UpperMap::A2;
                qcfg.lower = LowerEvalKind::DYNL;
                qcfg.eval = EvalKind::B;
                qcfg.instrument = false;
                qcfg.return_workloads = false;
                qcfg.return_csr = false;
                qcfg.compare_cpu_scan = false;
                qcfg.validate_cpu_ref = false;
                qcfg.timing_only = true;
                qcfg.bound_strategy = BoundStrategy::U2;
                qcfg.trav_cap = res.trav_cap;
                const TraverseResult qr =
                    query_traverse_bound_n(res.query, n_pkg, qcfg, TraversePath::L0Subtree, false, false);
                if (!qr.gpu.ok || qr.overflow_packages != 0 || qr.fallback_packages != 0) {
                    err = qr.gpu.message.empty() ? "query overflow or fallback" : qr.gpu.message;
                    g_framework_stats.overflow += qr.overflow_packages;
                    g_framework_stats.fallback += qr.fallback_packages;
                    throw std::runtime_error(err);
                }
                g_framework_stats.q32_packages += n_pkg;
                g_framework_stats.q32_points += n_pkg * 64;
                malloc_device(&phi_pts.p, pts * sizeof(float), "phi pts");
                malloc_device(&near_pts.p, pts * sizeof(int), "near pts");
                malloc_device(&feat_pts.p, pts * sizeof(unsigned), "feat pts");
                const ClosestHit *hits = query_device_hits(res.query);
                const auto *sign_hits = reinterpret_cast<const ArborxSignHit *>(hits);
                const int bad_hits = launch_count_invalid_hits(sign_hits, static_cast<int>(pts), res.tables.triangles);
                if (bad_hits != 0) {
                    err = "无效命中";
                    throw std::runtime_error(err);
                }
                launch_signed_phi_from_hits(res.tables, qx.get<float>(), qy.get<float>(), qz.get<float>(), sign_hits, static_cast<int>(pts), phi_pts.get<float>(), near_pts.get<int>(),
                                            feat_pts.get<unsigned>());
                g_framework_stats.valid_hits += static_cast<int>(pts);
                k_scatter_phi<<<launch_count(static_cast<int>(pts)), 256>>>(phi_pts.get<float>(), near_pts.get<int>(), n_pkg, level.phi,
                                                                            level.near_interface);
                check_cuda(cudaGetLastError(), "scatter");
                check_cuda(cudaDeviceSynchronize(), "query temps done");
            }
            write_package_contain(level);
            diffuse_contain(level);
            write_neighborhood(level);
            check_cuda(cudaDeviceSynchronize(), "contain sync");

            HostBandLevel host;
            host.grid = levels[level_index];
            host.cell_far_sign.assign(static_cast<std::size_t>(cells), 1);
            std::vector<std::uint32_t> map(static_cast<std::size_t>(cells));
            check_cuda(cudaMemcpy(map.data(), level.cell_package_index, map.size() * sizeof(std::uint32_t),
                                  cudaMemcpyDeviceToHost),
                       "map down");
            host.coarse_cell_package_index.assign(map.begin(), map.end());
            for (int c = 0; c < cells; ++c) {
                if (map[static_cast<std::size_t>(c)] == 0u) {
                    host.cell_far_sign[static_cast<std::size_t>(c)] = -1;
                } else if (map[static_cast<std::size_t>(c)] == 1u) {
                    host.cell_far_sign[static_cast<std::size_t>(c)] = 1;
                } else {
                    host.cell_far_sign[static_cast<std::size_t>(c)] = 0;
                }
            }
            std::vector<int> role(packages), cell_x(packages), cell_y(packages), cell_z(packages);
            std::vector<float> phi(packages * 64);
            std::vector<int> near(packages * 64);
            check_cuda(cudaMemcpy(role.data(), level.package_role, packages * sizeof(int), cudaMemcpyDeviceToHost), "role");
            check_cuda(cudaMemcpy(cell_x.data(), level.package_cell_x, packages * sizeof(int), cudaMemcpyDeviceToHost), "x");
            check_cuda(cudaMemcpy(cell_y.data(), level.package_cell_y, packages * sizeof(int), cudaMemcpyDeviceToHost), "y");
            check_cuda(cudaMemcpy(cell_z.data(), level.package_cell_z, packages * sizeof(int), cudaMemcpyDeviceToHost), "z");
            check_cuda(cudaMemcpy(phi.data(), level.phi, phi.size() * sizeof(float), cudaMemcpyDeviceToHost), "phi");
            check_cuda(cudaMemcpy(near.data(), level.near_interface, near.size() * sizeof(int), cudaMemcpyDeviceToHost),
                       "near");
            host.coarse_package_role = role;
            host.coarse_package_phi.resize(phi.size());
            for (std::size_t i = 0; i < phi.size(); ++i) {
                host.coarse_package_phi[i] = static_cast<double>(phi[i]);
            }
            for (int p = 2; p < level.package_count; ++p) {
                HostPackage pkg;
                pkg.cell[0] = cell_x[static_cast<std::size_t>(p)];
                pkg.cell[1] = cell_y[static_cast<std::size_t>(p)];
                pkg.cell[2] = cell_z[static_cast<std::size_t>(p)];
                pkg.role = role[static_cast<std::size_t>(p)];
                for (int s = 0; s < 64; ++s) {
                    pkg.phi[s] = static_cast<double>(phi[static_cast<std::size_t>(p) * 64 + s]);
                    pkg.near_id[s] = near[static_cast<std::size_t>(p) * 64 + s];
                }
                host.packages.push_back(pkg);
            }
            if (level_index + 1 < level_count) {
                std::vector<int> owners(static_cast<std::size_t>(level.package_count), 0);
                for (int c = 0; c < cells; ++c) {
                    const std::uint32_t pkg = map[static_cast<std::size_t>(c)];
                    if (pkg >= static_cast<std::uint32_t>(level.package_count)) {
                        err = "coarse map out of range before finer read";
                            throw std::runtime_error(err);
                    }
                    if (pkg <= 1u) {
                        if (role[pkg] != static_cast<int>(pkg)) {
                            err = "reserved coarse package role mismatch before finer read";
                                    throw std::runtime_error(err);
                        }
                        continue;
                    }
                    owners[pkg] += 1;
                    if (owners[pkg] > 1 || (role[pkg] != 2 && role[pkg] != 3)) {
                        err = "occupied coarse mapping invalid before finer read";
                            throw std::runtime_error(err);
                    }
                }
                for (int p = 2; p < level.package_count; ++p) {
                    if (owners[static_cast<std::size_t>(p)] != 1) {
                        err = "occupied coarse package missing unique owner before finer read";
                            throw std::runtime_error(err);
                    }
                }
            }
            band.levels.push_back(std::move(host));
            stored.push_back(level);
            level_guard.dismiss();
            g_framework_stats.host_writebacks += 1;
        }
        for (auto &lv : stored) {
            free_level(lv);
        }
        for (auto &nb : classified) {
            classify_level_free(nb);
        }
        if (external_owned) {
            free_level(external_device);
            SPH::adaptive_gpu::detail::device_free(external_nb.d_label);
            external_nb.d_label = nullptr;
        }
        (void)rep;
        return true;
    } catch (const std::exception &ex) {
        err = ex.what();
        band = {};
        for (auto &lv : stored) {
            free_level(lv);
        }
        for (auto &nb : classified) {
            classify_level_free(nb);
        }
        if (external_owned) {
            free_level(external_device);
            SPH::adaptive_gpu::detail::device_free(external_nb.d_label);
            external_nb.d_label = nullptr;
        }
        return false;
    }
}

} // namespace adaptive_gpu
} // namespace SPH
