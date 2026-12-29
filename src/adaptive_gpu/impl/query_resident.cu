#include "query_resident.hpp"
#include "device_memory.hpp"

#include "point_triangle.cuh"
#include "coop_dfs.cuh"
#include "tree_device.cuh"
#if defined(AGPU_P0_COUNT)
#include "p0_diag.hpp"
namespace SPH::adaptive_gpu {
__device__ P0PointRec *d_s1_p0 = nullptr;
__device__ P1ConvRec *d_p1_conv = nullptr;
__device__ const float *d_p1_dstar = nullptr;
__device__ float d_p1_h = 0;
void p0_publish() {
    P0PointRec *p = p0_host_bound();
    cudaMemcpyToSymbol(d_s1_p0, &p, sizeof(p));
    P1ConvRec *c = p1_conv_host_ptr();
    const float *ds = p1_dstar_host_ptr();
    float h = p1_h_host();
    cudaMemcpyToSymbol(d_p1_conv, &c, sizeof(c));
    cudaMemcpyToSymbol(d_p1_dstar, &ds, sizeof(ds));
    cudaMemcpyToSymbol(d_p1_h, &h, sizeof(h));
}
} // namespace SPH::adaptive_gpu
#endif

#include <cub/device/device_scan.cuh>
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace SPH::adaptive_gpu {
namespace {
CleanQueryFlags g_query_flags{};
CleanQueryStats g_query_stats{};
bool g_query_flags_loaded = false;
int g_cuda_mallocs = 0;
std::uint64_t g_cuda_bytes = 0;
std::uint64_t g_cuda_live = 0;
std::uint64_t g_cuda_peak = 0;

void query_load_env_once() {
    if (g_query_flags_loaded) {
        return;
    }
    g_query_flags_loaded = true;
    g_query_flags.drop_dummy = true;
    g_query_flags.skip_host_hits = true;
    g_query_flags.defer_map = true;
}
} // namespace

void clean_query_set_flags(CleanQueryFlags flags) {
    g_query_flags_loaded = true;
    g_query_flags = flags;
}
CleanQueryFlags clean_query_flags() {
    query_load_env_once();
    return g_query_flags;
}
void clean_query_reset_stats() { g_query_stats = CleanQueryStats{}; }
CleanQueryStats clean_query_stats() { return g_query_stats; }
void clean_query_note_dummy(std::uint64_t elems) { g_query_stats.dummy_elems += elems; }

CudaAllocStats cuda_alloc_stats() {
    CudaAllocStats out;
    out.mallocs = g_cuda_mallocs;
    out.bytes = g_cuda_bytes;
    out.live_bytes = g_cuda_live;
    out.peak_bytes = g_cuda_peak;
    return out;
}
void cuda_alloc_stats_reset() {
    g_cuda_mallocs = 0;
    g_cuda_bytes = 0;
    g_cuda_live = 0;
    g_cuda_peak = 0;
}

namespace {

#define AGPU_CHECK(expr)                                                                                                           \
    do {                                                                                                                         \
        const cudaError_t _e = (expr);                                                                                           \
        if (_e != cudaSuccess) {                                                                                                 \
            throw std::runtime_error(std::string("cuda: ") + cudaGetErrorString(_e));                                            \
        }                                                                                                                        \
    } while (0)

template <typename T>
T *dalloc(std::size_t n, std::uint64_t &bytes) {
    T *p = nullptr;
    if (n == 0) {
        return nullptr;
    }
    AGPU_CHECK(cudaMalloc(&p, n * sizeof(T)));
    const std::uint64_t added = static_cast<std::uint64_t>(n) * sizeof(T);
    bytes += added;
    g_cuda_mallocs += 1;
    g_cuda_bytes += added;
    g_cuda_live += added;
    if (g_cuda_live > g_cuda_peak) {
        g_cuda_peak = g_cuda_live;
    }
    SPH::adaptive_gpu::detail::note_alloc(p, static_cast<std::size_t>(added));
    return p;
}

void dfree(void *p)
{
    SPH::adaptive_gpu::detail::device_free(p);
}

struct DevGeom {
    float *v0x{}, *v0y{}, *v0z{};
    float *v1x{}, *v1y{}, *v1z{};
    float *v2x{}, *v2y{}, *v2z{};
    std::uint32_t *orig{};
};

struct PkgWork {
    std::uint64_t visited_internal;
    std::uint64_t tested_aabb;
    std::uint64_t rejected_nodes;
    std::uint64_t rejected_leaves;
    int max_stack;
    int overflow;
    std::uint64_t produced;
    std::uint64_t ballot_lanes;
    std::uint64_t retained_tris;
    std::uint64_t lower_rejected_leaves;
};

struct PkgGuard {
    int overflow;
    std::uint64_t produced;
};

struct CudaEventPair {
    cudaEvent_t a{}, b{};
    CudaEventPair() {
        AGPU_CHECK(cudaEventCreate(&a));
        AGPU_CHECK(cudaEventCreate(&b));
    }
    ~CudaEventPair() {
        cudaEventDestroy(a);
        cudaEventDestroy(b);
    }
    void start() { AGPU_CHECK(cudaEventRecord(a)); }
    double stop_ms() {
        AGPU_CHECK(cudaEventRecord(b));
        AGPU_CHECK(cudaEventSynchronize(b));
        float ms = 0;
        AGPU_CHECK(cudaEventElapsedTime(&ms, a, b));
        return static_cast<double>(ms) * 1e-3;
    }
};

void exclusive_scan_cpu_impl(const std::uint64_t *counts, std::uint64_t *offsets, int n) {
    offsets[0] = 0;
    for (int i = 0; i < n; ++i) {
        if (offsets[i] > std::numeric_limits<std::uint64_t>::max() - counts[i]) {
            throw std::runtime_error("S1: CSR 前缀和溢出");
        }
        offsets[i + 1] = offsets[i] + counts[i];
    }
}

void gpu_inclusive_to_offsets(const std::uint64_t *d_counts, std::uint64_t *d_offsets, int n, void *&temp,
                              std::size_t &temp_cap) {
    AGPU_CHECK(cudaMemset(d_offsets, 0, sizeof(std::uint64_t)));
    if (n <= 0) {
        return;
    }
    std::size_t bytes = 0;
    AGPU_CHECK(cub::DeviceScan::InclusiveSum(nullptr, bytes, d_counts, d_offsets + 1, n));
    if (bytes > temp_cap) {
        if (temp != nullptr) {
            dfree(temp);
        }
        temp = nullptr;
        AGPU_CHECK(cudaMalloc(&temp, bytes));
        temp_cap = bytes;
    }
    AGPU_CHECK(cub::DeviceScan::InclusiveSum(temp, bytes, d_counts, d_offsets + 1, n));
}

template <bool Stats>
__global__ void k_count(const TreeNode *nodes, int node_count, int root, std::uint32_t leaf_begin, const float *qlo,
                        const float *qhi, const float *u2, std::uint64_t *counts, PkgGuard *guard, PkgWork *work,
                        int n_pkg) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= n_pkg) {
        return;
    }
    DfsFrame stack[kDfsStackCap];
    TraverseStats st;
    const float lo[3] = {qlo[p * 3], qlo[p * 3 + 1], qlo[p * 3 + 2]};
    const float hi[3] = {qhi[p * 3], qhi[p * 3 + 1], qhi[p * 3 + 2]};
    traverse_nodes<Stats>(nodes, node_count, root, leaf_begin, lo, hi, u2[p], stack, kDfsStackCap,
                             [](std::uint32_t) {}, st);
    counts[p] = st.produced;
    guard[p].overflow = st.overflow;
    guard[p].produced = st.produced;
    if constexpr (Stats) {
        work[p].visited_internal = st.visited_internal;
        work[p].tested_aabb = st.tested_aabb;
        work[p].rejected_nodes = st.rejected_nodes;
        work[p].rejected_leaves = st.rejected_leaves;
        work[p].max_stack = st.max_stack;
        work[p].overflow = st.overflow;
        work[p].produced = st.produced;
    }
}

template <bool Stats>
__global__ void k_fill(const TreeNode *nodes, int node_count, int root, std::uint32_t leaf_begin, const float *qlo,
                       const float *qhi, const float *u2, const std::uint64_t *offsets, std::uint32_t *leaves,
                       PkgGuard *guard, PkgWork *work, int n_pkg) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= n_pkg) {
        return;
    }
    const std::uint64_t base = offsets[p];
    const std::uint64_t cap = offsets[p + 1] - offsets[p];
    DfsFrame stack[kDfsStackCap];
    TraverseStats st;
    const float lo[3] = {qlo[p * 3], qlo[p * 3 + 1], qlo[p * 3 + 2]};
    const float hi[3] = {qhi[p * 3], qhi[p * 3 + 1], qhi[p * 3 + 2]};
    traverse_nodes<Stats>(
        nodes, node_count, root, leaf_begin, lo, hi, u2[p], stack, kDfsStackCap,
        [&](std::uint32_t leaf) {
            if (st.produced >= cap) {
                st.overflow = 1;
                return;
            }
            leaves[base + st.produced] = leaf;
        },
        st);
    if (st.produced != cap) {
        st.overflow = 1;
    }
    guard[p].overflow = st.overflow;
    guard[p].produced = st.produced;
    if constexpr (Stats) {
        work[p].visited_internal = st.visited_internal;
        work[p].tested_aabb = st.tested_aabb;
        work[p].rejected_nodes = st.rejected_nodes;
        work[p].rejected_leaves = st.rejected_leaves;
        work[p].max_stack = st.max_stack;
        work[p].overflow = st.overflow;
        work[p].produced = st.produced;
    }
}

void launch_count(bool stats, const TreeNode *d_nodes, int node_count, int root, std::uint32_t leaf_begin,
                  const float *d_qlo, const float *d_qhi, const float *d_u2, std::uint64_t *d_counts, PkgGuard *d_guard,
                  PkgWork *d_work, int n_pkg, int grid, int tpb) {
    if (stats) {
        k_count<true><<<grid, tpb>>>(d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_counts, d_guard,
                                     d_work, n_pkg);
    } else {
        k_count<false><<<grid, tpb>>>(d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_counts, d_guard,
                                      nullptr, n_pkg);
    }
}

void launch_fill(bool stats, const TreeNode *d_nodes, int node_count, int root, std::uint32_t leaf_begin,
                 const float *d_qlo, const float *d_qhi, const float *d_u2, const std::uint64_t *d_off,
                 std::uint32_t *d_leaves, PkgGuard *d_guard, PkgWork *d_work, int n_pkg, int grid, int tpb) {
    if (stats) {
        k_fill<true><<<grid, tpb>>>(d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_off, d_leaves, d_guard,
                                    d_work, n_pkg);
    } else {
        k_fill<false><<<grid, tpb>>>(d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_off, d_leaves, d_guard,
                                     nullptr, n_pkg);
    }
}

template <int GW, bool Stats, bool Fill>
__global__ void k_coop_dfs(const TreeNode *nodes, int node_count, int root, std::uint32_t leaf_begin, const float *qlo,
                           const float *qhi, const float *u2, const std::uint64_t *offsets, std::uint32_t *leaves,
                           std::uint64_t *counts, PkgGuard *guard, PkgWork *work, CoopHist hist,
                           unsigned long long *ballot_lanes, int n_pkg) {
    constexpr int groups = CoopLaunch<GW>::kGroups;
    const int g = static_cast<int>(threadIdx.x) / GW;
    const int lg = static_cast<int>(threadIdx.x) % GW;
    const int p = static_cast<int>(blockIdx.x) * groups + g;
    if (p >= n_pkg) {
        return;
    }
    TraverseStats st;
    int overflow = 0;
    const float lo[3] = {qlo[p * 3], qlo[p * 3 + 1], qlo[p * 3 + 2]};
    const float hi[3] = {qhi[p * 3], qhi[p * 3 + 1], qhi[p * 3 + 2]};
    if constexpr (Fill) {
        const std::uint64_t base = offsets[p];
        const std::uint64_t cap = offsets[p + 1] - offsets[p];
        coop_traverse<GW, Stats>(
            nodes, node_count, root, leaf_begin, lo, hi, u2[p],
            [&](std::uint32_t leaf) {
                if (st.produced >= cap) {
                    st.overflow = 1;
                    return;
                }
                leaves[base + st.produced] = leaf;
            },
            st, overflow, hist, ballot_lanes);
        overflow = overflow || st.overflow;
        if (st.produced != cap) {
            overflow = 1;
        }
    } else {
        coop_traverse<GW, Stats>(nodes, node_count, root, leaf_begin, lo, hi, u2[p], [](std::uint32_t) {}, st,
                                    overflow, hist, ballot_lanes);
        if (lg == 0) {
            counts[p] = st.produced;
        }
    }
    if (lg == 0) {
        guard[p].overflow = overflow || st.overflow;
        guard[p].produced = st.produced;
        if constexpr (Stats) {
            work[p].visited_internal = st.visited_internal;
            work[p].tested_aabb = st.tested_aabb;
            work[p].rejected_nodes = st.rejected_nodes;
            work[p].rejected_leaves = st.rejected_leaves;
            work[p].max_stack = st.max_stack;
            work[p].overflow = overflow || st.overflow;
            work[p].produced = st.produced;
        }
    }
}

template <int GW>
void launch_coop_count(bool stats, const TreeNode *d_nodes, int node_count, int root, std::uint32_t leaf_begin,
                       const float *d_qlo, const float *d_qhi, const float *d_u2, std::uint64_t *d_counts,
                       PkgGuard *d_guard, PkgWork *d_work, CoopHist hist, unsigned long long *ballot, int n_pkg) {
    const int tpb = 64;
    const int ppb = 64 / GW;
    const int grid = n_pkg <= 0 ? 0 : (n_pkg + ppb - 1) / ppb;
    if (grid <= 0) {
        return;
    }
    if (stats) {
        k_coop_dfs<GW, true, false><<<grid, tpb>>>(d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, nullptr,
                                                   nullptr, d_counts, d_guard, d_work, hist, ballot, n_pkg);
    } else {
        k_coop_dfs<GW, false, false><<<grid, tpb>>>(d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, nullptr,
                                                    nullptr, d_counts, d_guard, nullptr, hist, nullptr, n_pkg);
    }
}

template <int GW>
void launch_coop_fill(bool stats, const TreeNode *d_nodes, int node_count, int root, std::uint32_t leaf_begin,
                      const float *d_qlo, const float *d_qhi, const float *d_u2, const std::uint64_t *d_off,
                      std::uint32_t *d_leaves, PkgGuard *d_guard, PkgWork *d_work, CoopHist hist,
                      unsigned long long *ballot, int n_pkg) {
    const int tpb = 64;
    const int ppb = 64 / GW;
    const int grid = n_pkg <= 0 ? 0 : (n_pkg + ppb - 1) / ppb;
    if (grid <= 0) {
        return;
    }
    if (stats) {
        k_coop_dfs<GW, true, true><<<grid, tpb>>>(d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_off,
                                                  d_leaves, nullptr, d_guard, d_work, hist, ballot, n_pkg);
    } else {
        k_coop_dfs<GW, false, true><<<grid, tpb>>>(d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_off,
                                                   d_leaves, nullptr, d_guard, nullptr, hist, nullptr, n_pkg);
    }
}

void launch_count_map(UpperMap upper, bool stats, const TreeNode *d_nodes, int node_count, int root,
                      std::uint32_t leaf_begin, const float *d_qlo, const float *d_qhi, const float *d_u2,
                      std::uint64_t *d_counts, PkgGuard *d_guard, PkgWork *d_work, CoopHist hist,
                      unsigned long long *ballot, int n_pkg) {
    if (upper == UpperMap::A1) {
        launch_coop_count<8>(stats, d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_counts, d_guard, d_work,
                             hist, ballot, n_pkg);
    } else if (upper == UpperMap::A2) {
        launch_coop_count<32>(stats, d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_counts, d_guard, d_work,
                              hist, ballot, n_pkg);
    } else {
        const int tpb = 64;
        const int grid = (n_pkg + tpb - 1) / tpb;
        launch_count(stats, d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_counts, d_guard, d_work, n_pkg,
                     grid, tpb);
    }
}

void launch_fill_map(UpperMap upper, bool stats, const TreeNode *d_nodes, int node_count, int root,
                     std::uint32_t leaf_begin, const float *d_qlo, const float *d_qhi, const float *d_u2,
                     const std::uint64_t *d_off, std::uint32_t *d_leaves, PkgGuard *d_guard, PkgWork *d_work,
                     CoopHist hist, unsigned long long *ballot, int n_pkg) {
    if (upper == UpperMap::A1) {
        launch_coop_fill<8>(stats, d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_off, d_leaves, d_guard,
                            d_work, hist, ballot, n_pkg);
    } else if (upper == UpperMap::A2) {
        launch_coop_fill<32>(stats, d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_off, d_leaves, d_guard,
                             d_work, hist, ballot, n_pkg);
    } else {
        const int tpb = 64;
        const int grid = (n_pkg + tpb - 1) / tpb;
        launch_fill(stats, d_nodes, node_count, root, leaf_begin, d_qlo, d_qhi, d_u2, d_off, d_leaves, d_guard, d_work,
                    n_pkg, grid, tpb);
    }
}

__device__ void consider(float px, float py, float pz, float ax, float ay, float az, float bx, float by, float bz,
                         float cx, float cy, float cz, std::uint32_t orig, float &best, std::uint32_t &best_id,
                         unsigned int &feat) {
    const PtHit<float> hit = closest_feature(Pt3<float>{px, py, pz}, Pt3<float>{ax, ay, az}, Pt3<float>{bx, by, bz},
                                             Pt3<float>{cx, cy, cz});
    if (!finite_f(hit.dist2)) {
        return;
    }
    if (hit.dist2 < best || (hit.dist2 == best && orig < best_id)) {
        best = hit.dist2;
        best_id = orig;
        feat = static_cast<unsigned int>(hit.feature);
    }
}

template <bool Instrument>
__global__ void k_direct(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *offsets,
                         const std::uint32_t *leaves, const float *v0x, const float *v0y, const float *v0z,
                         const float *v1x, const float *v1y, const float *v1z, const float *v2x, const float *v2y,
                         const float *v2z, const std::uint32_t *orig, const float *qx, const float *qy, const float *qz,
                         ClosestHit *out, std::uint64_t *tests, int n_pkg) {
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    if (p >= n_pkg || local >= kPointsPerPackage) {
        return;
    }
    const int qi = p * kPointsPerPackage + local;
    const float px = qx[qi];
    const float py = qy[qi];
    const float pz = qz[qi];
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = offsets[p];
    const std::uint64_t end = offsets[p + 1];
    for (std::uint64_t i = begin; i < end; ++i) {
        const TreeNode n = nodes[leaf_begin + leaves[i]];
        for (std::uint32_t t = 0; t < n.tri_count; ++t) {
            const std::uint32_t g = n.tri_begin + t;
            consider(px, py, pz, v0x[g], v0y[g], v0z[g], v1x[g], v1y[g], v1z[g], v2x[g], v2y[g], v2z[g], orig[g], best,
                     best_id, feat);
            if constexpr (Instrument) {
                ++local_tests;
            }
        }
    }
    out[qi].dist2 = best;
    out[qi].orig_id = best_id;
    out[qi].feature = feat;
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        sh[local] = local_tests;
        __syncthreads();
        if (local == 0 && tests) {
            std::uint64_t s = 0;
            for (int i = 0; i < kPointsPerPackage; ++i) {
                s += sh[i];
            }
            tests[p] = s;
        }
    }
}

template <bool Instrument>
__global__ void k_shared(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *offsets,
                         const std::uint32_t *leaves, const float *v0x, const float *v0y, const float *v0z,
                         const float *v1x, const float *v1y, const float *v1z, const float *v2x, const float *v2y,
                         const float *v2z, const std::uint32_t *orig, const float *qx, const float *qy, const float *qz,
                         ClosestHit *out, std::uint64_t *tests, int n_pkg) {
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    if (p >= n_pkg) {
        return;
    }
    __shared__ float s0x[kLeafCap], s0y[kLeafCap], s0z[kLeafCap];
    __shared__ float s1x[kLeafCap], s1y[kLeafCap], s1z[kLeafCap];
    __shared__ float s2x[kLeafCap], s2y[kLeafCap], s2z[kLeafCap];
    __shared__ std::uint32_t sid[kLeafCap];
    static_assert(kLeafCap * (9 * 4 + 4) <= 2048, "B shared memory budget");
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = offsets[p];
    const std::uint64_t end = offsets[p + 1];
    for (std::uint64_t i = begin; i < end; ++i) {
        const TreeNode n = nodes[leaf_begin + leaves[i]];
        const int count = static_cast<int>(n.tri_count);
        for (int base = 0; base < count; base += kLeafCap) {
            const int nload = (count - base) < kLeafCap ? (count - base) : kLeafCap;
            if (local < nload) {
                const std::uint32_t g = n.tri_begin + static_cast<std::uint32_t>(base + local);
                s0x[local] = v0x[g];
                s0y[local] = v0y[g];
                s0z[local] = v0z[g];
                s1x[local] = v1x[g];
                s1y[local] = v1y[g];
                s1z[local] = v1z[g];
                s2x[local] = v2x[g];
                s2y[local] = v2y[g];
                s2z[local] = v2z[g];
                sid[local] = orig[g];
            }
            __syncthreads();
            if (local < kPointsPerPackage) {
                for (int t = 0; t < nload; ++t) {
                    consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t], sid[t],
                             best, best_id, feat);
                    if constexpr (Instrument) {
                        ++local_tests;
                    }
                }
            }
            __syncthreads();
        }
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        if (local < kPointsPerPackage) {
            sh[local] = local_tests;
        }
        __syncthreads();
        if (local == 0 && tests) {
            std::uint64_t s = 0;
            for (int i = 0; i < kPointsPerPackage; ++i) {
                s += sh[i];
            }
            tests[p] = s;
        }
    }
}

void launch_direct(bool instrument, const TreeNode *d_nodes, std::uint32_t leaf_begin, const std::uint64_t *d_off,
                   const std::uint32_t *d_leaves, const DevGeom &g, const float *d_qx, const float *d_qy,
                   const float *d_qz, ClosestHit *d_a, std::uint64_t *d_ta, int n_pkg) {
    if (instrument) {
        k_direct<true><<<n_pkg, kPointsPerPackage>>>(d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x,
                                                       g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig, d_qx, d_qy, d_qz, d_a,
                                                       d_ta, n_pkg);
    } else {
        k_direct<false><<<n_pkg, kPointsPerPackage>>>(d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x,
                                                        g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig, d_qx, d_qy, d_qz,
                                                        d_a, nullptr, n_pkg);
    }
}

void launch_shared(bool instrument, const TreeNode *d_nodes, std::uint32_t leaf_begin, const std::uint64_t *d_off,
                   const std::uint32_t *d_leaves, const DevGeom &g, const float *d_qx, const float *d_qy,
                   const float *d_qz, ClosestHit *d_b, std::uint64_t *d_tb, int n_pkg) {
    if (instrument) {
        k_shared<true><<<n_pkg, kPointsPerPackage>>>(d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x,
                                                       g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig, d_qx, d_qy, d_qz, d_b,
                                                       d_tb, n_pkg);
    } else {
        k_shared<false><<<n_pkg, kPointsPerPackage>>>(d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x,
                                                        g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig, d_qx, d_qy, d_qz,
                                                        d_b, nullptr, n_pkg);
    }
}

__device__ int prefix_len(int n_cand, int pid) {
    const double frac[6] = {0.0, 0.10, 0.25, 0.50, 0.75, 1.0};
    return static_cast<int>(floor(static_cast<double>(n_cand) * frac[pid]));
}

template <bool Dynamic>
__device__ void write_prefix_snaps(GpuPrefixSnap *prefix_snaps, int p, int local, int processed, int n_cand, float w2,
                                      float best) {
    if (!prefix_snaps || local >= kPointsPerPackage) {
        return;
    }
    for (int pid = 0; pid < 6; ++pid) {
        if (prefix_len(n_cand, pid) != processed) {
            continue;
        }
        GpuPrefixSnap rec{};
        rec.package_index = p;
        rec.local = local;
        rec.prefix_id = pid;
        rec.prefix_len = processed;
        rec.n_cand = n_cand;
        rec.initial_w2 = w2;
        rec.best2 = best;
        rec.has_next = processed < n_cand ? 1 : 0;
        if (rec.has_next) {
            rec.next_filter_raw2 = Dynamic ? best : w2;
            rec.next_filter_safe2 = safe_upper2(rec.next_filter_raw2);
        }
        prefix_snaps[(p * 6 + pid) * kPointsPerPackage + local] = rec;
    }
}

template <bool Instrument, bool Dynamic, bool Trace, bool PrefixSnap = false>
__global__ void k_witness(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *offsets,
                          const std::uint32_t *leaves, const float *v0x, const float *v0y, const float *v0z,
                          const float *v1x, const float *v1y, const float *v1z, const float *v2x, const float *v2y,
                          const float *v2z, const std::uint32_t *orig, const float *qx, const float *qy, const float *qz,
                          const std::uint32_t *packed_of, int packed_n, const int *tc_orig, ClosestHit *out,
                          std::uint64_t *tests, std::uint64_t *retained, std::uint64_t *rejected, std::uint64_t *masks,
                          GpuLeafTrace *trace, const int *trace_base, GpuChunkTrace *chunks, int n_pkg,
                          GpuPrefixSnap *prefix_snaps) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float s0x[kLeafCap], s0y[kLeafCap], s0z[kLeafCap];
    __shared__ float s1x[kLeafCap], s1y[kLeafCap], s1z[kLeafCap];
    __shared__ float s2x[kLeafCap], s2y[kLeafCap], s2z[kLeafCap];
    __shared__ std::uint32_t sid[kLeafCap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ unsigned wbits[2];
    __shared__ std::uint64_t sh_retain, sh_reject;
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        sh_retain = 0;
        sh_reject = 0;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    const float w2 = best;
    const int n_cand = static_cast<int>(offsets[p + 1] - offsets[p]);
    if constexpr (PrefixSnap) {
        write_prefix_snaps<Dynamic>(prefix_snaps, p, local, 0, n_cand, w2, best);
    }
    if constexpr (Trace) {
        if (trace && trace_base && local < kPointsPerPackage) {
            GpuLeafTrace rec{};
            rec.package_index = p;
            rec.original_csr_index = -1;
            rec.leaf_id = 0;
            rec.local = local;
            rec.initial_w2 = w2;
            rec.entry_filter_bound2 = w2;
            rec.entry_best2 = best;
            rec.point_box_d2 = 0;
            rec.vote = 1;
            rec.block_mask = ~0ull;
            rec.block_retained = 1;
            rec.exit_best2 = best;
            rec.exit_best_id = best_id;
            trace[trace_base[p] + local] = rec;
        }
        __syncthreads();
    }
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = offsets[p];
    const std::uint64_t end = offsets[p + 1];
    for (std::uint64_t i = begin; i < end; ++i) {
        const TreeNode n = nodes[leaf_begin + leaves[i]];
        const float entry_best = best;
        const float bound2 = Dynamic ? best : w2;
        const float d2 = point_box_l2_lo(px, py, pz, n.aabb.lo, n.aabb.hi);
        const float ub2 = safe_upper2(bound2);
        const int need_i = (local < kPointsPerPackage && d2 <= ub2) ? 1 : 0;
        const int block_need = __syncthreads_or(need_i);
        const unsigned warp_bits = __ballot_sync(0xFFFFFFFFu, need_i != 0);
        if ((local & 31) == 0) {
            wbits[local / 32] = warp_bits;
        }
        __syncthreads();
        const std::uint64_t block_mask =
            static_cast<std::uint64_t>(wbits[0]) | (static_cast<std::uint64_t>(wbits[1]) << 32);
        if (masks && local == 0) {
            masks[i] = block_mask;
        }
        if (!block_need) {
            if (local == 0) {
                ++sh_reject;
                if constexpr (Instrument) {
                    if (chunks) {
                        GpuChunkTrace rec{};
                        rec.csr_index = static_cast<int>(i);
                        rec.n_chunks = 0;
                        chunks[i] = rec;
                    }
                }
            }
            if constexpr (Trace) {
                if (trace && trace_base && local < kPointsPerPackage) {
                    GpuLeafTrace rec{};
                    rec.package_index = p;
                    rec.original_csr_index = static_cast<int>(i);
                    rec.leaf_id = leaves[i];
                    rec.local = local;
                    rec.initial_w2 = w2;
                    rec.entry_filter_bound2 = bound2;
                    rec.entry_best2 = entry_best;
                    rec.point_box_d2 = d2;
                    rec.vote = need_i;
                    rec.block_mask = block_mask;
                    rec.block_retained = 0;
                    rec.exit_best2 = best;
                    rec.exit_best_id = best_id;
                    const int li = static_cast<int>(i - begin);
                    trace[trace_base[p] + (1 + li) * kPointsPerPackage + local] = rec;
                }
            }
            __syncthreads();
            if constexpr (PrefixSnap) {
                write_prefix_snaps<Dynamic>(prefix_snaps, p, local, static_cast<int>(i - begin) + 1, n_cand, w2, best);
            }
            continue;
        }
        const int count = static_cast<int>(n.tri_count);
        if (local == 0) {
            sh_retain += static_cast<std::uint64_t>(count);
            if constexpr (Instrument) {
                if (chunks) {
                    GpuChunkTrace rec{};
                    rec.csr_index = static_cast<int>(i);
                    chunks[i] = rec;
                }
            }
        }
        int chunk_i = 0;
        for (int base = 0; base < count; base += kLeafCap) {
            const int nload = (count - base) < kLeafCap ? (count - base) : kLeafCap;
            if (local < nload) {
                const std::uint32_t gidx = n.tri_begin + static_cast<std::uint32_t>(base + local);
                s0x[local] = v0x[gidx];
                s0y[local] = v0y[gidx];
                s0z[local] = v0z[gidx];
                s1x[local] = v1x[gidx];
                s1y[local] = v1y[gidx];
                s1z[local] = v1z[gidx];
                s2x[local] = v2x[gidx];
                s2y[local] = v2y[gidx];
                s2z[local] = v2z[gidx];
                sid[local] = orig[gidx];
            }
            __syncthreads();
            if constexpr (Instrument) {
                if (chunks && local == 0 && chunk_i < 8) {
                    chunks[i].csr_index = static_cast<int>(i);
                    chunks[i].n_chunks = chunk_i + 1;
                    chunks[i].sizes[chunk_i] = nload;
                    chunks[i].id_lo[chunk_i] = sid[0];
                    chunks[i].id_hi[chunk_i] = sid[nload - 1];
                }
            }
            if (local < kPointsPerPackage) {
                for (int t = 0; t < nload; ++t) {
                    consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t], sid[t],
                             best, best_id, feat);
                    if constexpr (Instrument) {
                        ++local_tests;
                    }
                }
            }
            __syncthreads();
            ++chunk_i;
        }
        if constexpr (Trace) {
            if (trace && trace_base && local < kPointsPerPackage) {
                GpuLeafTrace rec{};
                rec.package_index = p;
                rec.original_csr_index = static_cast<int>(i);
                rec.leaf_id = leaves[i];
                rec.local = local;
                rec.initial_w2 = w2;
                rec.entry_filter_bound2 = bound2;
                rec.entry_best2 = entry_best;
                rec.point_box_d2 = d2;
                rec.vote = need_i;
                rec.block_mask = block_mask;
                rec.block_retained = 1;
                rec.exit_best2 = best;
                rec.exit_best_id = best_id;
                const int li = static_cast<int>(i - begin);
                trace[trace_base[p] + (1 + li) * kPointsPerPackage + local] = rec;
            }
            __syncthreads();
        }
        if constexpr (PrefixSnap) {
            write_prefix_snaps<Dynamic>(prefix_snaps, p, local, static_cast<int>(i - begin) + 1, n_cand, w2, best);
        }
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        if (local < kPointsPerPackage) {
            sh[local] = local_tests;
        }
        __syncthreads();
        if (local == 0) {
            if (tests) {
                std::uint64_t s = 0;
                for (int i = 0; i < kPointsPerPackage; ++i) {
                    s += sh[i];
                }
                tests[p] = s;
            }
            if (retained) {
                retained[p] = sh_retain;
            }
            if (rejected) {
                rejected[p] = sh_reject;
            }
        }
    } else if (local == 0) {
        if (retained) {
            retained[p] = sh_retain;
        }
        if (rejected) {
            rejected[p] = sh_reject;
        }
    }
}

struct PassChunk {
    int source_csr;
    std::uint32_t leaf_id;
    int chunk_base;
    int n_tri;
};

__global__ void k_pass_count(const std::uint64_t *offsets, const std::uint64_t *masks, std::uint64_t *counts, int n_pkg) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= n_pkg) {
        return;
    }
    std::uint64_t n = 0;
    if (masks) {
        for (std::uint64_t i = offsets[p]; i < offsets[p + 1]; ++i) {
            if (masks[i] != 0) {
                ++n;
            }
        }
    }
    counts[p] = n;
}

__global__ void k_pass_fill(const std::uint64_t *offsets, const std::uint32_t *leaves, const std::uint64_t *masks,
                            const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *pass_off, int *pass_csr,
                            std::uint32_t *pass_leaf, int *pass_ntri, int n_pkg) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= n_pkg) {
        return;
    }
    int w = static_cast<int>(pass_off[p]);
    for (std::uint64_t i = offsets[p]; i < offsets[p + 1]; ++i) {
        if (!masks || masks[i] == 0) {
            continue;
        }
        const std::uint32_t leaf = leaves[i];
        pass_csr[w] = static_cast<int>(i);
        pass_leaf[w] = leaf;
        pass_ntri[w] = static_cast<int>(nodes[leaf_begin + leaf].tri_count);
        ++w;
    }
}

__global__ void k_chunk_count(const std::uint64_t *pass_off, const int *pass_ntri, std::uint64_t *counts, int n_pkg) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= n_pkg) {
        return;
    }
    std::uint64_t n = 0;
    for (std::uint64_t i = pass_off[p]; i < pass_off[p + 1]; ++i) {
        const int nt = pass_ntri[i];
        n += static_cast<std::uint64_t>((nt + kLeafCap - 1) / kLeafCap);
    }
    counts[p] = n;
}

__global__ void k_chunk_fill(const std::uint64_t *pass_off, const int *pass_csr, const std::uint32_t *pass_leaf,
                             const int *pass_ntri, const std::uint64_t *chunk_off, PassChunk *chunks, int n_pkg) {
    const int p = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= n_pkg) {
        return;
    }
    int w = static_cast<int>(chunk_off[p]);
    for (std::uint64_t i = pass_off[p]; i < pass_off[p + 1]; ++i) {
        const int nt = pass_ntri[i];
        for (int base = 0; base < nt; base += kLeafCap) {
            PassChunk c{};
            c.source_csr = pass_csr[i];
            c.leaf_id = pass_leaf[i];
            c.chunk_base = base;
            c.n_tri = (nt - base) < kLeafCap ? (nt - base) : kLeafCap;
            chunks[w++] = c;
        }
    }
}

template <bool Instrument>
__global__ void k_replay_serial(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *chunk_off,
                                const PassChunk *chunks, const float *v0x, const float *v0y, const float *v0z,
                                const float *v1x, const float *v1y, const float *v1z, const float *v2x, const float *v2y,
                                const float *v2z, const std::uint32_t *orig, const float *qx, const float *qy,
                                const float *qz, const std::uint32_t *packed_of, int packed_n, const int *tc_orig,
                                ClosestHit *out, std::uint64_t *tests, std::uint64_t *retained, GpuReplayTrace *trace,
                                const int *trace_base, std::uint32_t *seq, const int *seq_base, int n_pkg) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float s0x[kLeafCap], s0y[kLeafCap], s0z[kLeafCap];
    __shared__ float s1x[kLeafCap], s1y[kLeafCap], s1z[kLeafCap];
    __shared__ float s2x[kLeafCap], s2y[kLeafCap], s2z[kLeafCap];
    __shared__ std::uint32_t sid[kLeafCap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ std::uint64_t sh_retain;
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        sh_retain = 0;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = chunk_off[p];
    const std::uint64_t end = chunk_off[p + 1];
    int step = 0;
    int seq_cursor = 0;
    for (std::uint64_t i = begin; i < end; ++i, ++step) {
        const PassChunk c = chunks[i];
        const TreeNode n = nodes[leaf_begin + c.leaf_id];
        const int nload = c.n_tri;
        if (local < nload) {
            const std::uint32_t gidx = n.tri_begin + static_cast<std::uint32_t>(c.chunk_base + local);
            s0x[local] = v0x[gidx];
            s0y[local] = v0y[gidx];
            s0z[local] = v0z[gidx];
            s1x[local] = v1x[gidx];
            s1y[local] = v1y[gidx];
            s1z[local] = v1z[gidx];
            s2x[local] = v2x[gidx];
            s2y[local] = v2y[gidx];
            s2z[local] = v2z[gidx];
            sid[local] = orig[gidx];
        }
        __syncthreads();
        if (local == 0) {
            sh_retain += static_cast<std::uint64_t>(nload);
            if constexpr (Instrument) {
                if (trace && trace_base) {
                    GpuReplayTrace rec{};
                    rec.package_index = p;
                    rec.step = step;
                    rec.source_csr = c.source_csr;
                    rec.leaf_id = c.leaf_id;
                    rec.chunk_base = c.chunk_base;
                    rec.buffer = -1;
                    rec.n_tri = nload;
                    rec.load_order = step;
                    rec.consume_order = step;
                    trace[trace_base[p] + step] = rec;
                }
                if (seq && seq_base) {
                    for (int t = 0; t < nload; ++t) {
                        seq[seq_base[p] + seq_cursor + t] = sid[t];
                    }
                }
            }
        }
        if (local < kPointsPerPackage) {
            for (int t = 0; t < nload; ++t) {
                consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t], sid[t], best,
                         best_id, feat);
                if constexpr (Instrument) {
                    ++local_tests;
                }
            }
        }
        seq_cursor += nload;
        __syncthreads();
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        if (local < kPointsPerPackage) {
            sh[local] = local_tests;
        }
        __syncthreads();
        if (local == 0) {
            if (tests) {
                std::uint64_t s = 0;
                for (int i = 0; i < kPointsPerPackage; ++i) {
                    s += sh[i];
                }
                tests[p] = s;
            }
            if (retained) {
                retained[p] = sh_retain;
            }
        }
    } else if (local == 0 && retained) {
        retained[p] = sh_retain;
    }
}

template <bool Instrument>
__global__ void k_replay_dbuf(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *chunk_off,
                              const PassChunk *chunks, const float *v0x, const float *v0y, const float *v0z,
                              const float *v1x, const float *v1y, const float *v1z, const float *v2x, const float *v2y,
                              const float *v2z, const std::uint32_t *orig, const float *qx, const float *qy,
                              const float *qz, const std::uint32_t *packed_of, int packed_n, const int *tc_orig,
                              ClosestHit *out, std::uint64_t *tests, std::uint64_t *retained, GpuReplayTrace *trace,
                              const int *trace_base, std::uint32_t *seq, const int *seq_base, GpuDbufStamp *stamps,
                              const int *stamp_base, int n_pkg) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int tid_l = static_cast<int>(threadIdx.x);
    const int warp_id = tid_l >> 5;
    const int lane = tid_l & 31;
    const int local = tid_l; // 0..63 compute, 64..95 load
    __shared__ float a0x[kLeafCap], a0y[kLeafCap], a0z[kLeafCap];
    __shared__ float a1x[kLeafCap], a1y[kLeafCap], a1z[kLeafCap];
    __shared__ float a2x[kLeafCap], a2y[kLeafCap], a2z[kLeafCap];
    __shared__ std::uint32_t aid[kLeafCap];
    __shared__ float b0x[kLeafCap], b0y[kLeafCap], b0z[kLeafCap];
    __shared__ float b1x[kLeafCap], b1y[kLeafCap], b1z[kLeafCap];
    __shared__ float b2x[kLeafCap], b2y[kLeafCap], b2z[kLeafCap];
    __shared__ std::uint32_t bid[kLeafCap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tc_id;
    __shared__ int have_tc;
    __shared__ std::uint64_t sh_retain;
    __shared__ int nchunk;
    const bool is_compute = local < kPointsPerPackage;
    const int qi = p * kPointsPerPackage + (is_compute ? local : 0);
    const float px = is_compute ? qx[qi] : 0;
    const float py = is_compute ? qy[qi] : 0;
    const float pz = is_compute ? qz[qi] : 0;
    if (tid_l == 0) {
        have_tc = 0;
        tc_id = kInvalidTriangle;
        sh_retain = 0;
        nchunk = static_cast<int>(chunk_off[p + 1] - chunk_off[p]);
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tc_id = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && is_compute) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tc_id, best, best_id, feat);
    }
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = chunk_off[p];
    auto load_chunk = [&](int step, int buf) {
        const PassChunk c = chunks[begin + static_cast<std::uint64_t>(step)];
        const TreeNode n = nodes[leaf_begin + c.leaf_id];
        const int nload = c.n_tri;
        for (int t = lane; t < nload; t += 32) {
            const std::uint32_t gidx = n.tri_begin + static_cast<std::uint32_t>(c.chunk_base + t);
            if (buf == 0) {
                a0x[t] = v0x[gidx];
                a0y[t] = v0y[gidx];
                a0z[t] = v0z[gidx];
                a1x[t] = v1x[gidx];
                a1y[t] = v1y[gidx];
                a1z[t] = v1z[gidx];
                a2x[t] = v2x[gidx];
                a2y[t] = v2y[gidx];
                a2z[t] = v2z[gidx];
                aid[t] = orig[gidx];
            } else {
                b0x[t] = v0x[gidx];
                b0y[t] = v0y[gidx];
                b0z[t] = v0z[gidx];
                b1x[t] = v1x[gidx];
                b1y[t] = v1y[gidx];
                b1z[t] = v1z[gidx];
                b2x[t] = v2x[gidx];
                b2y[t] = v2y[gidx];
                b2z[t] = v2z[gidx];
                bid[t] = orig[gidx];
            }
        }
    };
    auto stamp = [&](int step, int buf, int role, unsigned long long t0, unsigned long long t1) {
        if constexpr (Instrument) {
            if (stamps && stamp_base && lane == 0) {
                GpuDbufStamp rec{};
                rec.package_index = p;
                rec.step = step;
                rec.warp_id = warp_id;
                rec.t_begin = t0;
                rec.t_end = t1;
                rec.buffer = buf;
                rec.role = role;
                stamps[stamp_base[p] + step * 3 + warp_id] = rec;
            }
        }
    };
    if (nchunk > 0) {
        unsigned long long t0 = 0, t1 = 0;
        if (warp_id == 2) {
            if constexpr (Instrument) {
                t0 = clock64();
            }
            load_chunk(0, 0);
            if constexpr (Instrument) {
                t1 = clock64();
            }
            stamp(0, 0, 1, t0, t1);
        }
        __syncthreads();
        int cur = 0;
        int seq_cursor = 0;
        for (int step = 0; step < nchunk; ++step) {
            const int nload = chunks[begin + static_cast<std::uint64_t>(step)].n_tri;
            unsigned long long c0 = 0, c1 = 0, l0 = 0, l1 = 0;
            if (is_compute) {
                if constexpr (Instrument) {
                    c0 = clock64();
                }
                for (int t = 0; t < nload; ++t) {
                    if (cur == 0) {
                        consider(px, py, pz, a0x[t], a0y[t], a0z[t], a1x[t], a1y[t], a1z[t], a2x[t], a2y[t], a2z[t],
                                 aid[t], best, best_id, feat);
                    } else {
                        consider(px, py, pz, b0x[t], b0y[t], b0z[t], b1x[t], b1y[t], b1z[t], b2x[t], b2y[t], b2z[t],
                                 bid[t], best, best_id, feat);
                    }
                    if constexpr (Instrument) {
                        ++local_tests;
                    }
                }
                if constexpr (Instrument) {
                    c1 = clock64();
                }
                stamp(step, cur, 0, c0, c1);
            } else if (warp_id == 2 && step + 1 < nchunk) {
                if constexpr (Instrument) {
                    l0 = clock64();
                }
                load_chunk(step + 1, 1 - cur);
                if constexpr (Instrument) {
                    l1 = clock64();
                }
                stamp(step + 1, 1 - cur, 1, l0, l1);
            }
            __syncthreads();
            if (tid_l == 0) {
                sh_retain += static_cast<std::uint64_t>(nload);
                if constexpr (Instrument) {
                    const PassChunk c = chunks[begin + static_cast<std::uint64_t>(step)];
                    if (trace && trace_base) {
                        GpuReplayTrace rec{};
                        rec.package_index = p;
                        rec.step = step;
                        rec.source_csr = c.source_csr;
                        rec.leaf_id = c.leaf_id;
                        rec.chunk_base = c.chunk_base;
                        rec.buffer = cur;
                        rec.n_tri = nload;
                        rec.load_order = step;
                        rec.consume_order = step;
                        trace[trace_base[p] + step] = rec;
                    }
                    if (seq && seq_base) {
                        for (int t = 0; t < nload; ++t) {
                            seq[seq_base[p] + seq_cursor + t] = (cur == 0) ? aid[t] : bid[t];
                        }
                    }
                }
            }
            seq_cursor += nload;
            if constexpr (Instrument) {
                __syncthreads();
            }
            cur = 1 - cur;
        }
    }
    if (is_compute) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        if (is_compute) {
            sh[local] = local_tests;
        }
        __syncthreads();
        if (tid_l == 0) {
            if (tests) {
                std::uint64_t s = 0;
                for (int i = 0; i < kPointsPerPackage; ++i) {
                    s += sh[i];
                }
                tests[p] = s;
            }
            if (retained) {
                retained[p] = sh_retain;
            }
        }
    } else if (tid_l == 0 && retained) {
        retained[p] = sh_retain;
    }
}

template <bool Instrument>
__global__ void k_replay_dbuf64(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *chunk_off,
                                const PassChunk *chunks, const float *v0x, const float *v0y, const float *v0z,
                                const float *v1x, const float *v1y, const float *v1z, const float *v2x, const float *v2y,
                                const float *v2z, const std::uint32_t *orig, const float *qx, const float *qy,
                                const float *qz, const std::uint32_t *packed_of, int packed_n, const int *tc_orig,
                                ClosestHit *out, std::uint64_t *tests, std::uint64_t *retained, GpuReplayTrace *trace,
                                const int *trace_base, std::uint32_t *seq, const int *seq_base, GpuDbufStamp *stamps,
                                const int *stamp_base, int n_pkg) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    const int warp_id = local >> 5;
    const int lane = local & 31;
    __shared__ float a0x[kLeafCap], a0y[kLeafCap], a0z[kLeafCap];
    __shared__ float a1x[kLeafCap], a1y[kLeafCap], a1z[kLeafCap];
    __shared__ float a2x[kLeafCap], a2y[kLeafCap], a2z[kLeafCap];
    __shared__ std::uint32_t aid[kLeafCap];
    __shared__ float b0x[kLeafCap], b0y[kLeafCap], b0z[kLeafCap];
    __shared__ float b1x[kLeafCap], b1y[kLeafCap], b1z[kLeafCap];
    __shared__ float b2x[kLeafCap], b2y[kLeafCap], b2z[kLeafCap];
    __shared__ std::uint32_t bid[kLeafCap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ std::uint64_t sh_retain;
    __shared__ int nchunk;
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        sh_retain = 0;
        nchunk = static_cast<int>(chunk_off[p + 1] - chunk_off[p]);
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = chunk_off[p];
    auto issue_chunk = [&](int step, float &r0, float &r1, float &r2, float &r3, float &r4, std::uint32_t &rid,
                           bool &valid) {
        const PassChunk c = chunks[begin + static_cast<std::uint64_t>(step)];
        const TreeNode n = nodes[leaf_begin + c.leaf_id];
        valid = lane < c.n_tri;
        rid = kInvalidTriangle;
        r0 = r1 = r2 = r3 = r4 = 0;
        if (!valid) {
            return;
        }
        const std::uint32_t gidx = n.tri_begin + static_cast<std::uint32_t>(c.chunk_base + lane);
        if (warp_id == 0) {
            r0 = v0x[gidx];
            r1 = v0y[gidx];
            r2 = v0z[gidx];
            r3 = v1x[gidx];
            r4 = v1y[gidx];
        } else {
            r0 = v1z[gidx];
            r1 = v2x[gidx];
            r2 = v2y[gidx];
            r3 = v2z[gidx];
            rid = orig[gidx];
        }
    };
    auto commit_chunk = [&](int buf, bool valid, float r0, float r1, float r2, float r3, float r4, std::uint32_t rid) {
        if (!valid) {
            return;
        }
        if (buf == 0) {
            if (warp_id == 0) {
                a0x[lane] = r0;
                a0y[lane] = r1;
                a0z[lane] = r2;
                a1x[lane] = r3;
                a1y[lane] = r4;
            } else {
                a1z[lane] = r0;
                a2x[lane] = r1;
                a2y[lane] = r2;
                a2z[lane] = r3;
                aid[lane] = rid;
            }
        } else if (warp_id == 0) {
            b0x[lane] = r0;
            b0y[lane] = r1;
            b0z[lane] = r2;
            b1x[lane] = r3;
            b1y[lane] = r4;
        } else {
            b1z[lane] = r0;
            b2x[lane] = r1;
            b2y[lane] = r2;
            b2z[lane] = r3;
            bid[lane] = rid;
        }
    };
    auto stamp = [&](int step, int buf, int role, unsigned long long t0, unsigned long long t1) {
        if constexpr (Instrument) {
            if (stamps && stamp_base && lane == 0) {
                GpuDbufStamp rec{};
                rec.package_index = p;
                rec.step = step;
                rec.warp_id = warp_id;
                rec.t_begin = t0;
                rec.t_end = t1;
                rec.buffer = buf;
                rec.role = role;
                stamps[stamp_base[p] + step * 4 + warp_id * 2 + role] = rec;
            }
        }
    };
    if (nchunk > 0) {
        float r0, r1, r2, r3, r4;
        std::uint32_t rid;
        bool valid = false;
        unsigned long long t0 = 0, t1 = 0;
        if constexpr (Instrument) {
            t0 = clock64();
        }
        issue_chunk(0, r0, r1, r2, r3, r4, rid, valid);
        commit_chunk(0, valid, r0, r1, r2, r3, r4, rid);
        if constexpr (Instrument) {
            t1 = clock64();
        }
        stamp(0, 0, 1, t0, t1);
        __syncthreads();
        int cur = 0;
        int seq_cursor = 0;
        for (int step = 0; step < nchunk; ++step) {
            const int nload = chunks[begin + static_cast<std::uint64_t>(step)].n_tri;
            float p0 = 0, p1 = 0, p2 = 0, p3 = 0, p4 = 0;
            std::uint32_t pid = kInvalidTriangle;
            bool pvalid = false;
            unsigned long long l0 = 0, l1 = 0, c0 = 0, c1 = 0;
            if (step + 1 < nchunk) {
                if constexpr (Instrument) {
                    l0 = clock64();
                }
                issue_chunk(step + 1, p0, p1, p2, p3, p4, pid, pvalid);
            }
            const float *c0x = (cur == 0) ? a0x : b0x;
            const float *c0y = (cur == 0) ? a0y : b0y;
            const float *c0z = (cur == 0) ? a0z : b0z;
            const float *c1x = (cur == 0) ? a1x : b1x;
            const float *c1y = (cur == 0) ? a1y : b1y;
            const float *c1z = (cur == 0) ? a1z : b1z;
            const float *c2x = (cur == 0) ? a2x : b2x;
            const float *c2y = (cur == 0) ? a2y : b2y;
            const float *c2z = (cur == 0) ? a2z : b2z;
            const std::uint32_t *cid = (cur == 0) ? aid : bid;
            if constexpr (Instrument) {
                c0 = clock64();
            }
            if (local < kPointsPerPackage) {
                for (int t = 0; t < nload; ++t) {
                    consider(px, py, pz, c0x[t], c0y[t], c0z[t], c1x[t], c1y[t], c1z[t], c2x[t], c2y[t], c2z[t], cid[t],
                             best, best_id, feat);
                    if constexpr (Instrument) {
                        ++local_tests;
                    }
                }
            }
            if constexpr (Instrument) {
                c1 = clock64();
            }
            stamp(step, cur, 0, c0, c1);
            if (step + 1 < nchunk) {
                commit_chunk(1 - cur, pvalid, p0, p1, p2, p3, p4, pid);
                if constexpr (Instrument) {
                    l1 = clock64();
                }
                stamp(step + 1, 1 - cur, 1, l0, l1);
            }
            if (local == 0) {
                sh_retain += static_cast<std::uint64_t>(nload);
                if constexpr (Instrument) {
                    const PassChunk c = chunks[begin + static_cast<std::uint64_t>(step)];
                    if (trace && trace_base) {
                        GpuReplayTrace rec{};
                        rec.package_index = p;
                        rec.step = step;
                        rec.source_csr = c.source_csr;
                        rec.leaf_id = c.leaf_id;
                        rec.chunk_base = c.chunk_base;
                        rec.buffer = cur;
                        rec.n_tri = nload;
                        rec.load_order = step;
                        rec.consume_order = step;
                        trace[trace_base[p] + step] = rec;
                    }
                    if (seq && seq_base) {
                        for (int t = 0; t < nload; ++t) {
                            seq[seq_base[p] + seq_cursor + t] = cid[t];
                        }
                    }
                }
            }
            seq_cursor += nload;
            if (step + 1 < nchunk) {
                __syncthreads();
                cur = 1 - cur;
            } else if constexpr (Instrument) {
                __syncthreads();
            }
        }
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        if (local < kPointsPerPackage) {
            sh[local] = local_tests;
        }
        __syncthreads();
        if (local == 0) {
            if (tests) {
                std::uint64_t s = 0;
                for (int i = 0; i < kPointsPerPackage; ++i) {
                    s += sh[i];
                }
                tests[p] = s;
            }
            if (retained) {
                retained[p] = sh_retain;
            }
        }
    } else if (local == 0 && retained) {
        retained[p] = sh_retain;
    }
}

__global__ void k_inject_fill_mismatch(PkgGuard *guard, int n_pkg) {
    if (blockIdx.x == 0 && threadIdx.x == 0 && n_pkg > 0 && guard != nullptr) {
        guard[0].produced = guard[0].produced + 1;
    }
}

template <int Cap, bool Instrument>
__global__ void k_witness_batch(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *offsets,
                                const std::uint32_t *leaves, const float *v0x, const float *v0y, const float *v0z,
                                const float *v1x, const float *v1y, const float *v1z, const float *v2x, const float *v2y,
                                const float *v2z, const std::uint32_t *orig, const float *qx, const float *qy,
                                const float *qz, const std::uint32_t *packed_of, int packed_n, const int *tc_orig,
                                ClosestHit *out, std::uint64_t *tests, std::uint64_t *retained, std::uint64_t *rejected,
                                std::uint64_t *masks, GpuBatchPkgStats *bpkg, GpuBatchRec *brec, const int *brec_base,
                                std::uint32_t *seq, const int *seq_base, int n_pkg) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float s0x[Cap], s0y[Cap], s0z[Cap];
    __shared__ float s1x[Cap], s1y[Cap], s1z[Cap];
    __shared__ float s2x[Cap], s2y[Cap], s2z[Cap];
    __shared__ std::uint32_t sid[Cap];
    __shared__ std::uint32_t seg_begin[Cap];
    __shared__ int seg_count[Cap];
    __shared__ int seg_dst[Cap];
    __shared__ int leaf_csr[Cap];
    __shared__ int leaf_ntri[Cap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ unsigned wbits[2];
    __shared__ std::uint64_t sh_retain, sh_reject;
    __shared__ int nseg, batch_tris, batch_leaves, n_src, batch_index, loaded_tris, loaded_leaves, src_intervals;
    __shared__ int vote_sync, load_sync, overwrite_sync, votes, flush_flag, start_new, oversized, seq_cursor;
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        sh_retain = 0;
        sh_reject = 0;
        nseg = 0;
        batch_tris = 0;
        batch_leaves = 0;
        n_src = 0;
        batch_index = 0;
        loaded_tris = 0;
        loaded_leaves = 0;
        src_intervals = 0;
        vote_sync = 0;
        load_sync = 0;
        overwrite_sync = 0;
        votes = 0;
        seq_cursor = 0;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    const float w2 = best;
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = offsets[p];
    const std::uint64_t end = offsets[p + 1];

    auto flush_batch = [&]() {
        __syncthreads();
        for (int s = 0; s < nseg; ++s) {
            const int cnt = seg_count[s];
            const int dst = seg_dst[s];
            const std::uint32_t src = seg_begin[s];
            for (int t = local; t < cnt; t += kPointsPerPackage) {
                const std::uint32_t gidx = src + static_cast<std::uint32_t>(t);
                s0x[dst + t] = v0x[gidx];
                s0y[dst + t] = v0y[gidx];
                s0z[dst + t] = v0z[gidx];
                s1x[dst + t] = v1x[gidx];
                s1y[dst + t] = v1y[gidx];
                s1z[dst + t] = v1z[gidx];
                s2x[dst + t] = v2x[gidx];
                s2y[dst + t] = v2y[gidx];
                s2z[dst + t] = v2z[gidx];
                sid[dst + t] = orig[gidx];
            }
        }
        __syncthreads();
        if (local == 0) {
            ++load_sync;
            loaded_tris += batch_tris;
            loaded_leaves += batch_leaves;
            src_intervals += n_src;
            if constexpr (Instrument) {
                if (brec && brec_base) {
                    const int slot = brec_base[p] + batch_index;
                    GpuBatchRec rec{};
                    rec.package_index = p;
                    rec.batch_index = batch_index;
                    rec.n_leaf = batch_leaves;
                    rec.n_tri = batch_tris;
                    rec.n_src_interval = n_src;
                    rec.first_id = batch_tris > 0 ? sid[0] : 0;
                    rec.last_id = batch_tris > 0 ? sid[batch_tris - 1] : 0;
                    rec.src0_begin = nseg > 0 ? seg_begin[0] : 0;
                    rec.src0_count = nseg > 0 ? seg_count[0] : 0;
                    brec[slot] = rec;
                }
                if (seq && seq_base) {
                    const int base = seq_base[p] + seq_cursor;
                    for (int t = 0; t < batch_tris; ++t) {
                        seq[base + t] = sid[t];
                    }
                    seq_cursor += batch_tris;
                }
            }
        }
        __syncthreads();
        if (local < kPointsPerPackage) {
            for (int t = 0; t < batch_tris; ++t) {
                consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t], sid[t], best,
                         best_id, feat);
                if constexpr (Instrument) {
                    ++local_tests;
                }
            }
        }
        __syncthreads();
        if (local == 0) {
            ++overwrite_sync;
            ++batch_index;
            nseg = 0;
            batch_tris = 0;
            batch_leaves = 0;
            n_src = 0;
        }
        __syncthreads();
    };

    for (std::uint64_t i = begin; i < end; ++i) {
        const TreeNode n = nodes[leaf_begin + leaves[i]];
        const float bound2 = w2;
        const float d2 = point_box_l2_lo(px, py, pz, n.aabb.lo, n.aabb.hi);
        const float ub2 = safe_upper2(bound2);
        const int need_i = (local < kPointsPerPackage && d2 <= ub2) ? 1 : 0;
        const int block_need = __syncthreads_or(need_i);
        const unsigned warp_bits = __ballot_sync(0xFFFFFFFFu, need_i != 0);
        if ((local & 31) == 0) {
            wbits[local / 32] = warp_bits;
        }
        __syncthreads();
        if (local == 0) {
            ++vote_sync;
            ++votes;
        }
        const std::uint64_t block_mask =
            static_cast<std::uint64_t>(wbits[0]) | (static_cast<std::uint64_t>(wbits[1]) << 32);
        if (masks && local == 0) {
            masks[i] = block_mask;
        }
        if (!block_need) {
            if (local == 0) {
                ++sh_reject;
            }
            __syncthreads();
            continue;
        }
        const int count = static_cast<int>(n.tri_count);
        if (local == 0) {
            sh_retain += static_cast<std::uint64_t>(count);
            flush_flag = 0;
            start_new = 0;
            oversized = 0;
            if (count > Cap) {
                oversized = 1;
                flush_flag = batch_tris > 0 ? 1 : 0;
            } else if (batch_tris + count > Cap) {
                flush_flag = 1;
                start_new = 1;
            } else {
                const int dst = batch_tris;
                seg_begin[nseg] = n.tri_begin;
                seg_count[nseg] = count;
                seg_dst[nseg] = dst;
                leaf_csr[batch_leaves] = static_cast<int>(i);
                leaf_ntri[batch_leaves] = count;
                ++nseg;
                ++n_src;
                ++batch_leaves;
                batch_tris += count;
            }
        }
        __syncthreads();
        if (flush_flag) {
            flush_batch();
        }
        if (oversized) {
            for (int base = 0; base < count; base += Cap) {
                const int nload = (count - base) < Cap ? (count - base) : Cap;
                if (local == 0) {
                    nseg = 1;
                    n_src = 1;
                    batch_leaves = (base == 0) ? 1 : 0;
                    batch_tris = nload;
                    seg_begin[0] = n.tri_begin + static_cast<std::uint32_t>(base);
                    seg_count[0] = nload;
                    seg_dst[0] = 0;
                }
                __syncthreads();
                flush_batch();
            }
            continue;
        }
        if (start_new) {
            if (local == 0) {
                nseg = 1;
                n_src = 1;
                batch_leaves = 1;
                batch_tris = count;
                seg_begin[0] = n.tri_begin;
                seg_count[0] = count;
                seg_dst[0] = 0;
                leaf_csr[0] = static_cast<int>(i);
                leaf_ntri[0] = count;
            }
            __syncthreads();
        }
    }
    __syncthreads();
    if (local == 0) {
        flush_flag = batch_tris > 0 ? 1 : 0;
    }
    __syncthreads();
    if (flush_flag) {
        flush_batch();
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        if (local < kPointsPerPackage) {
            sh[local] = local_tests;
        }
        __syncthreads();
        if (local == 0) {
            if (tests) {
                std::uint64_t s = 0;
                for (int i = 0; i < kPointsPerPackage; ++i) {
                    s += sh[i];
                }
                tests[p] = s;
            }
            if (retained) {
                retained[p] = sh_retain;
            }
            if (rejected) {
                rejected[p] = sh_reject;
            }
            if (bpkg) {
                GpuBatchPkgStats st{};
                st.package_index = p;
                st.n_batch = batch_index;
                st.loaded_tris = loaded_tris;
                st.loaded_leaves = loaded_leaves;
                st.src_intervals = src_intervals;
                st.votes = votes;
                st.vote_sync = vote_sync;
                st.batch_load_sync = load_sync;
                st.batch_overwrite_sync = overwrite_sync;
                st.pt_tests = tests ? tests[p] : 0;
                st.fill_rate = (batch_index > 0) ? static_cast<double>(loaded_tris) / (static_cast<double>(batch_index) * Cap)
                                                : 0.0;
                bpkg[p] = st;
            }
        }
    } else if (local == 0) {
        if (retained) {
            retained[p] = sh_retain;
        }
        if (rejected) {
            rejected[p] = sh_reject;
        }
        if (bpkg) {
            GpuBatchPkgStats st{};
            st.package_index = p;
            st.n_batch = batch_index;
            st.loaded_tris = loaded_tris;
            st.loaded_leaves = loaded_leaves;
            st.src_intervals = src_intervals;
            st.votes = votes;
            st.vote_sync = vote_sync;
            st.batch_load_sync = load_sync;
            st.batch_overwrite_sync = overwrite_sync;
            st.fill_rate = (batch_index > 0) ? static_cast<double>(loaded_tris) / (static_cast<double>(batch_index) * Cap)
                                            : 0.0;
            bpkg[p] = st;
        }
    }
}

template <bool Instrument>
__global__ void k_witness_batch64_warp(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *offsets,
                                       const std::uint32_t *leaves, const float *v0x, const float *v0y, const float *v0z,
                                       const float *v1x, const float *v1y, const float *v1z, const float *v2x,
                                       const float *v2y, const float *v2z, const std::uint32_t *orig, const float *qx,
                                       const float *qy, const float *qz, const std::uint32_t *packed_of, int packed_n,
                                       const int *tc_orig, ClosestHit *out, std::uint64_t *tests, std::uint64_t *retained,
                                       std::uint64_t *rejected, std::uint64_t *masks, GpuBatchPkgStats *bpkg,
                                       GpuBatchRec *brec, const int *brec_base, std::uint32_t *seq, const int *seq_base,
                                       GpuWarpLoadRec *wrec, int *wrec_count, const int *wrec_base, int n_pkg) {
    (void)n_pkg;
    constexpr int Cap = 64;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    const int warp_id = local >> 5;
    const int lane = local & 31;
    __shared__ float s0x[Cap], s0y[Cap], s0z[Cap];
    __shared__ float s1x[Cap], s1y[Cap], s1z[Cap];
    __shared__ float s2x[Cap], s2y[Cap], s2z[Cap];
    __shared__ std::uint32_t sid[Cap];
    __shared__ std::uint32_t seg_begin[Cap];
    __shared__ int seg_count[Cap];
    __shared__ int seg_dst[Cap];
    __shared__ int seg_leaf_csr[Cap];
    __shared__ std::uint32_t seg_leaf_id[Cap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ unsigned wbits[2];
    __shared__ std::uint64_t sh_retain, sh_reject;
    __shared__ int nseg, batch_tris, batch_leaves, batch_index, loaded_tris, loaded_leaves, src_intervals;
    __shared__ int vote_sync, load_sync, overwrite_sync, votes, seq_cursor, warp_cursor;
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        sh_retain = 0;
        sh_reject = 0;
        nseg = 0;
        batch_tris = 0;
        batch_leaves = 0;
        batch_index = 0;
        loaded_tris = 0;
        loaded_leaves = 0;
        src_intervals = 0;
        vote_sync = 0;
        load_sync = 0;
        overwrite_sync = 0;
        votes = 0;
        seq_cursor = 0;
        warp_cursor = 0;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    const float w2 = best;
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = offsets[p];
    const std::uint64_t end = offsets[p + 1];
    int local_nseg = 0;
    int local_batch_tris = 0;
    int local_batch_leaves = 0;

    auto publish_and_flush = [&]() {
        __syncthreads();
        for (int s = warp_id; s < nseg; s += 2) {
            const int cnt = seg_count[s];
            const int dst = seg_dst[s];
            const std::uint32_t src = seg_begin[s];
            for (int t = lane; t < cnt; t += 32) {
                const std::uint32_t gidx = src + static_cast<std::uint32_t>(t);
                s0x[dst + t] = v0x[gidx];
                s0y[dst + t] = v0y[gidx];
                s0z[dst + t] = v0z[gidx];
                s1x[dst + t] = v1x[gidx];
                s1y[dst + t] = v1y[gidx];
                s1z[dst + t] = v1z[gidx];
                s2x[dst + t] = v2x[gidx];
                s2y[dst + t] = v2y[gidx];
                s2z[dst + t] = v2z[gidx];
                sid[dst + t] = orig[gidx];
            }
            if constexpr (Instrument) {
                if (lane == 0 && wrec && wrec_base) {
                    const int slot = wrec_base[p] + warp_cursor + s;
                    GpuWarpLoadRec rec{};
                    rec.package_index = p;
                    rec.batch_index = batch_index;
                    rec.warp_id = warp_id;
                    rec.segment = s;
                    rec.leaf_csr = seg_leaf_csr[s];
                    rec.leaf_id = seg_leaf_id[s];
                    rec.src_begin = src;
                    rec.dst = dst;
                    rec.n_tri = cnt;
                    wrec[slot] = rec;
                }
            }
        }
        __syncthreads();
        if (local == 0) {
            if constexpr (Instrument) {
                ++load_sync;
                loaded_tris += batch_tris;
                loaded_leaves += batch_leaves;
                src_intervals += nseg;
                warp_cursor += nseg;
                if (brec && brec_base) {
                    const int slot = brec_base[p] + batch_index;
                    GpuBatchRec rec{};
                    rec.package_index = p;
                    rec.batch_index = batch_index;
                    rec.n_leaf = batch_leaves;
                    rec.n_tri = batch_tris;
                    rec.n_src_interval = nseg;
                    rec.first_id = batch_tris > 0 ? sid[0] : 0;
                    rec.last_id = batch_tris > 0 ? sid[batch_tris - 1] : 0;
                    rec.src0_begin = nseg > 0 ? seg_begin[0] : 0;
                    rec.src0_count = nseg > 0 ? seg_count[0] : 0;
                    brec[slot] = rec;
                }
                if (seq && seq_base) {
                    const int base = seq_base[p] + seq_cursor;
                    for (int t = 0; t < batch_tris; ++t) {
                        seq[base + t] = sid[t];
                    }
                    seq_cursor += batch_tris;
                }
            }
        }
        if (local < kPointsPerPackage) {
            for (int t = 0; t < batch_tris; ++t) {
                consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t], sid[t], best,
                         best_id, feat);
                if constexpr (Instrument) {
                    ++local_tests;
                }
            }
        }
        __syncthreads();
        if (local == 0) {
            if constexpr (Instrument) {
                ++overwrite_sync;
            }
            ++batch_index;
            nseg = 0;
            batch_tris = 0;
            batch_leaves = 0;
        }
        local_nseg = 0;
        local_batch_tris = 0;
        local_batch_leaves = 0;
    };

    for (std::uint64_t i = begin; i < end; ++i) {
        const TreeNode n = nodes[leaf_begin + leaves[i]];
        const float d2 = point_box_l2_lo(px, py, pz, n.aabb.lo, n.aabb.hi);
        const float ub2 = safe_upper2(w2);
        const int need_i = (local < kPointsPerPackage && d2 <= ub2) ? 1 : 0;
        const int block_need = __syncthreads_or(need_i);
        const unsigned warp_bits = __ballot_sync(0xFFFFFFFFu, need_i != 0);
        if ((local & 31) == 0) {
            wbits[local / 32] = warp_bits;
        }
        __syncthreads();
        if constexpr (Instrument) {
            if (local == 0) {
                ++vote_sync;
                ++votes;
            }
            const std::uint64_t block_mask =
                static_cast<std::uint64_t>(wbits[0]) | (static_cast<std::uint64_t>(wbits[1]) << 32);
            if (masks && local == 0) {
                masks[i] = block_mask;
            }
        }
        if (!block_need) {
            if (local == 0) {
                ++sh_reject;
            }
            continue;
        }
        const int count = static_cast<int>(n.tri_count);
        if (count > Cap) {
            if (local_batch_tris > 0) {
                publish_and_flush();
            }
            if (local == 0) {
                sh_retain += static_cast<std::uint64_t>(count);
            }
            for (int base = 0; base < count; base += Cap) {
                const int nload = (count - base) < Cap ? (count - base) : Cap;
                if (local == 0) {
                    nseg = 1;
                    batch_leaves = (base == 0) ? 1 : 0;
                    batch_tris = nload;
                    seg_begin[0] = n.tri_begin + static_cast<std::uint32_t>(base);
                    seg_count[0] = nload;
                    seg_dst[0] = 0;
                    seg_leaf_csr[0] = static_cast<int>(i);
                    seg_leaf_id[0] = leaves[i];
                }
                local_nseg = 1;
                local_batch_tris = nload;
                local_batch_leaves = (base == 0) ? 1 : 0;
                publish_and_flush();
            }
            continue;
        }
        if (local_batch_tris + count > Cap) {
            publish_and_flush();
        }
        if (local == 0) {
            sh_retain += static_cast<std::uint64_t>(count);
            seg_begin[local_nseg] = n.tri_begin;
            seg_count[local_nseg] = count;
            seg_dst[local_nseg] = local_batch_tris;
            seg_leaf_csr[local_nseg] = static_cast<int>(i);
            seg_leaf_id[local_nseg] = leaves[i];
            nseg = local_nseg + 1;
            batch_tris = local_batch_tris + count;
            batch_leaves = local_batch_leaves + 1;
        }
        ++local_nseg;
        local_batch_tris += count;
        ++local_batch_leaves;
    }
    if (local_batch_tris > 0) {
        publish_and_flush();
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        if (local < kPointsPerPackage) {
            sh[local] = local_tests;
        }
        __syncthreads();
        if (local == 0) {
            if (tests) {
                std::uint64_t s = 0;
                for (int i = 0; i < kPointsPerPackage; ++i) {
                    s += sh[i];
                }
                tests[p] = s;
            }
            if (retained) {
                retained[p] = sh_retain;
            }
            if (rejected) {
                rejected[p] = sh_reject;
            }
            if (wrec_count) {
                wrec_count[p] = warp_cursor;
            }
            if (bpkg) {
                GpuBatchPkgStats st{};
                st.package_index = p;
                st.n_batch = batch_index;
                st.loaded_tris = loaded_tris;
                st.loaded_leaves = loaded_leaves;
                st.src_intervals = src_intervals;
                st.votes = votes;
                st.vote_sync = vote_sync;
                st.batch_load_sync = load_sync;
                st.batch_overwrite_sync = overwrite_sync;
                st.pt_tests = tests ? tests[p] : 0;
                st.fill_rate = (batch_index > 0) ? static_cast<double>(loaded_tris) / (static_cast<double>(batch_index) * Cap)
                                                : 0.0;
                bpkg[p] = st;
            }
        }
    } else if (local == 0) {
        if (retained) {
            retained[p] = sh_retain;
        }
        if (rejected) {
            rejected[p] = sh_reject;
        }
    }
}

bool batch_cap_ok(int cap) { return cap == 32 || cap == 64 || cap == 128 || cap == 256; }

void launch_witness_batch(bool instrument, int cap, const TreeNode *d_nodes, std::uint32_t leaf_begin,
                          const std::uint64_t *d_off, const std::uint32_t *d_leaves, const DevGeom &g, const float *d_qx,
                          const float *d_qy, const float *d_qz, const std::uint32_t *d_packed, int packed_n,
                          const int *d_tc, ClosestHit *d_b, std::uint64_t *d_tb, std::uint64_t *d_ret, std::uint64_t *d_rej,
                          std::uint64_t *d_masks, GpuBatchPkgStats *d_bpkg, GpuBatchRec *d_brec, const int *d_brec_base,
                          std::uint32_t *d_seq, const int *d_seq_base, int n_pkg, bool warp_load = false,
                          GpuWarpLoadRec *d_wrec = nullptr, int *d_wrec_count = nullptr, const int *d_wrec_base = nullptr) {
    if (n_pkg <= 0) {
        return;
    }
    if (warp_load && cap == 64) {
        if (instrument) {
            k_witness_batch64_warp<true><<<n_pkg, kPointsPerPackage>>>(
                d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
                d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, d_bpkg, d_brec, d_brec_base,
                d_seq, d_seq_base, d_wrec, d_wrec_count, d_wrec_base, n_pkg);
        } else {
            k_witness_batch64_warp<false><<<n_pkg, kPointsPerPackage>>>(
                d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
                d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, d_bpkg, d_brec, d_brec_base,
                d_seq, d_seq_base, d_wrec, d_wrec_count, d_wrec_base, n_pkg);
        }
        return;
    }
#define AGPU_LAUNCH_BATCH(CAP, INST)                                                                                               \
    k_witness_batch<CAP, INST><<<n_pkg, kPointsPerPackage>>>(                                                                   \
        d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig, d_qx,     \
        d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, d_bpkg, d_brec, d_brec_base, d_seq,            \
        d_seq_base, n_pkg)
    if (instrument) {
        if (cap == 32) {
            AGPU_LAUNCH_BATCH(32, true);
        } else if (cap == 64) {
            AGPU_LAUNCH_BATCH(64, true);
        } else if (cap == 128) {
            AGPU_LAUNCH_BATCH(128, true);
        } else {
            AGPU_LAUNCH_BATCH(256, true);
        }
    } else {
        if (cap == 32) {
            AGPU_LAUNCH_BATCH(32, false);
        } else if (cap == 64) {
            AGPU_LAUNCH_BATCH(64, false);
        } else if (cap == 128) {
            AGPU_LAUNCH_BATCH(128, false);
        } else {
            AGPU_LAUNCH_BATCH(256, false);
        }
    }
#undef AGPU_LAUNCH_BATCH
}

void launch_witness(bool instrument, bool dynamic, bool trace, const TreeNode *d_nodes, std::uint32_t leaf_begin,
                    const std::uint64_t *d_off, const std::uint32_t *d_leaves, const DevGeom &g, const float *d_qx,
                    const float *d_qy, const float *d_qz, const std::uint32_t *d_packed, int packed_n, const int *d_tc,
                    ClosestHit *d_b, std::uint64_t *d_tb, std::uint64_t *d_ret, std::uint64_t *d_rej, std::uint64_t *d_masks,
                    GpuLeafTrace *d_trace, const int *d_trace_base, GpuChunkTrace *d_chunks, int n_pkg,
                    int batch_cap = 0, GpuBatchPkgStats *d_bpkg = nullptr, GpuBatchRec *d_brec = nullptr,
                    const int *d_brec_base = nullptr, std::uint32_t *d_seq = nullptr, const int *d_seq_base = nullptr,
                    bool warp_load = false, GpuWarpLoadRec *d_wrec = nullptr, int *d_wrec_count = nullptr,
                    const int *d_wrec_base = nullptr, GpuPrefixSnap *d_prefix = nullptr) {
    if (n_pkg <= 0) {
        return;
    }
    if (!dynamic && batch_cap_ok(batch_cap)) {
        launch_witness_batch(instrument, batch_cap, d_nodes, leaf_begin, d_off, d_leaves, g, d_qx, d_qy, d_qz, d_packed,
                             packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, d_bpkg, d_brec, d_brec_base, d_seq,
                             d_seq_base, n_pkg, warp_load, d_wrec, d_wrec_count, d_wrec_base);
        return;
    }
    if (d_prefix && dynamic) {
        k_witness<true, true, false, true><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
            d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, nullptr, nullptr, d_chunks,
            n_pkg, d_prefix);
    } else if (d_prefix) {
        k_witness<true, false, false, true><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
            d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, nullptr, nullptr, d_chunks,
            n_pkg, d_prefix);
    } else if (trace && dynamic) {
        k_witness<true, true, true><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
            d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, d_trace, d_trace_base, d_chunks,
            n_pkg, nullptr);
    } else if (trace) {
        k_witness<true, false, true><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
            d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, d_trace, d_trace_base, d_chunks,
            n_pkg, nullptr);
    } else if (instrument && dynamic) {
        k_witness<true, true, false><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
            d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, nullptr, nullptr, d_chunks,
            n_pkg, nullptr);
    } else if (instrument) {
        k_witness<true, false, false><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
            d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, nullptr, nullptr, d_chunks,
            n_pkg, nullptr);
    } else if (dynamic) {
        k_witness<false, true, false><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
            d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, nullptr, d_ret, d_rej, d_masks, nullptr, nullptr, nullptr,
            n_pkg, nullptr);
    } else {
        k_witness<false, false, false><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, g.orig,
            d_qx, d_qy, d_qz, d_packed, packed_n, d_tc, d_b, nullptr, d_ret, d_rej, d_masks, nullptr, nullptr, nullptr,
            n_pkg, nullptr);
    }
}

void fill_batch_trace_bounds(const HostTree &tree, std::uint32_t leaf_begin, const std::vector<std::uint64_t> &off,
                             const std::vector<std::uint32_t> &leaves, int cap, std::vector<int> &rec_base,
                             std::vector<int> &seq_base, int &nrec, int &nseq) {
    const int n_pkg = static_cast<int>(off.size()) - 1;
    rec_base.assign(static_cast<std::size_t>(std::max(n_pkg, 0)), 0);
    seq_base.assign(static_cast<std::size_t>(std::max(n_pkg, 0)), 0);
    nrec = 0;
    nseq = 0;
    const int use_cap = cap > 0 ? cap : kLeafCap;
    for (int p = 0; p < n_pkg; ++p) {
        rec_base[static_cast<std::size_t>(p)] = nrec;
        seq_base[static_cast<std::size_t>(p)] = nseq;
        int rec = 0;
        int seq = 0;
        for (std::uint64_t i = off[static_cast<std::size_t>(p)]; i < off[static_cast<std::size_t>(p + 1)]; ++i) {
            const std::uint32_t leaf = leaves[static_cast<std::size_t>(i)];
            const TreeNode &n = tree.nodes[leaf_begin + leaf];
            const int count = static_cast<int>(n.tri_count);
            seq += count;
            rec += (count + use_cap - 1) / use_cap;
        }
        nrec += std::max(rec, 1);
        nseq += seq;
    }
}

template <bool Instrument>
__global__ void k_vote_static(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *offsets,
                              const std::uint32_t *leaves, const float *v0x, const float *v0y, const float *v0z,
                              const float *v1x, const float *v1y, const float *v1z, const float *v2x, const float *v2y,
                              const float *v2z, const float *qx, const float *qy, const float *qz,
                              const std::uint32_t *packed_of, int packed_n, const int *tc_orig, ClosestHit *out,
                              std::uint64_t *masks, std::uint64_t *init_tests, int n_pkg) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ unsigned wbits[2];
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    const float w2 = best;
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if (local == 0 && init_tests) {
        init_tests[p] = have_tc ? static_cast<std::uint64_t>(kPointsPerPackage) : 0;
    }
    const std::uint64_t begin = offsets[p];
    const std::uint64_t end = offsets[p + 1];
    for (std::uint64_t i = begin; i < end; ++i) {
        const TreeNode n = nodes[leaf_begin + leaves[i]];
        const float d2 = point_box_l2_lo(px, py, pz, n.aabb.lo, n.aabb.hi);
        const float ub2 = safe_upper2(w2);
        const int need_i = (local < kPointsPerPackage && d2 <= ub2) ? 1 : 0;
        (void)__syncthreads_or(need_i);
        const unsigned warp_bits = __ballot_sync(0xFFFFFFFFu, need_i != 0);
        if ((local & 31) == 0) {
            wbits[local / 32] = warp_bits;
        }
        __syncthreads();
        if (masks && local == 0) {
            masks[i] = static_cast<std::uint64_t>(wbits[0]) | (static_cast<std::uint64_t>(wbits[1]) << 32);
        }
        __syncthreads();
    }
    (void)Instrument;
}

template <int Cap, bool Instrument>
__device__ void flush_batch64(int local, float px, float py, float pz, const float *v0x, const float *v0y,
                                 const float *v0z, const float *v1x, const float *v1y, const float *v1z, const float *v2x,
                                 const float *v2y, const float *v2z, const std::uint32_t *orig, float *s0x, float *s0y,
                                 float *s0z, float *s1x, float *s1y, float *s1z, float *s2x, float *s2y, float *s2z,
                                 std::uint32_t *sid, const std::uint32_t *seg_begin, const int *seg_count,
                                 const int *seg_dst, int &nseg, int &batch_tris, int &batch_leaves, int &n_src,
                                 int &batch_index, int &loaded_tris, int &loaded_leaves, int &src_intervals, int &load_sync,
                                 int &overwrite_sync, int &seq_cursor, float &best, std::uint32_t &best_id,
                                 unsigned int &feat, std::uint64_t &local_tests, GpuBatchRec *brec, const int *brec_base,
                                 std::uint32_t *seq, const int *seq_base, int p) {
    __syncthreads();
    for (int s = 0; s < nseg; ++s) {
        const int cnt = seg_count[s];
        const int dst = seg_dst[s];
        const std::uint32_t src = seg_begin[s];
        for (int t = local; t < cnt; t += kPointsPerPackage) {
            const std::uint32_t gidx = src + static_cast<std::uint32_t>(t);
            s0x[dst + t] = v0x[gidx];
            s0y[dst + t] = v0y[gidx];
            s0z[dst + t] = v0z[gidx];
            s1x[dst + t] = v1x[gidx];
            s1y[dst + t] = v1y[gidx];
            s1z[dst + t] = v1z[gidx];
            s2x[dst + t] = v2x[gidx];
            s2y[dst + t] = v2y[gidx];
            s2z[dst + t] = v2z[gidx];
            sid[dst + t] = orig[gidx];
        }
    }
    __syncthreads();
    if (local == 0) {
        ++load_sync;
        loaded_tris += batch_tris;
        loaded_leaves += batch_leaves;
        src_intervals += n_src;
        if constexpr (Instrument) {
            if (brec && brec_base) {
                const int slot = brec_base[p] + batch_index;
                GpuBatchRec rec{};
                rec.package_index = p;
                rec.batch_index = batch_index;
                rec.n_leaf = batch_leaves;
                rec.n_tri = batch_tris;
                rec.n_src_interval = n_src;
                rec.first_id = batch_tris > 0 ? sid[0] : 0;
                rec.last_id = batch_tris > 0 ? sid[batch_tris - 1] : 0;
                rec.src0_begin = nseg > 0 ? seg_begin[0] : 0;
                rec.src0_count = nseg > 0 ? seg_count[0] : 0;
                brec[slot] = rec;
            }
            if (seq && seq_base) {
                const int base = seq_base[p] + seq_cursor;
                for (int t = 0; t < batch_tris; ++t) {
                    seq[base + t] = sid[t];
                }
                seq_cursor += batch_tris;
            }
        }
    }
    __syncthreads();
    if (local < kPointsPerPackage) {
        for (int t = 0; t < batch_tris; ++t) {
            consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t], sid[t], best,
                     best_id, feat);
            if constexpr (Instrument) {
                ++local_tests;
            }
        }
    }
    __syncthreads();
    if (local == 0) {
        ++overwrite_sync;
        ++batch_index;
        nseg = 0;
        batch_tris = 0;
        batch_leaves = 0;
        n_src = 0;
    }
    __syncthreads();
}

template <int Cap, bool Instrument>
__global__ void k_batch64_compute(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint64_t *pass_off,
                                  const std::uint32_t *pass_leaf, const int *pass_ntri, const float *v0x, const float *v0y,
                                  const float *v0z, const float *v1x, const float *v1y, const float *v1z, const float *v2x,
                                  const float *v2y, const float *v2z, const std::uint32_t *orig, const float *qx,
                                  const float *qy, const float *qz, ClosestHit *out, std::uint64_t *tests,
                                  std::uint64_t *retained, GpuBatchPkgStats *bpkg, GpuBatchRec *brec,
                                  const int *brec_base, std::uint32_t *seq, const int *seq_base, int n_pkg) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float s0x[Cap], s0y[Cap], s0z[Cap];
    __shared__ float s1x[Cap], s1y[Cap], s1z[Cap];
    __shared__ float s2x[Cap], s2y[Cap], s2z[Cap];
    __shared__ std::uint32_t sid[Cap];
    __shared__ std::uint32_t seg_begin[Cap];
    __shared__ int seg_count[Cap];
    __shared__ int seg_dst[Cap];
    __shared__ std::uint64_t sh_retain;
    __shared__ int nseg, batch_tris, batch_leaves, n_src, batch_index, loaded_tris, loaded_leaves, src_intervals;
    __shared__ int load_sync, overwrite_sync, flush_flag, start_new, oversized, seq_cursor;
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    if (local == 0) {
        sh_retain = 0;
        nseg = 0;
        batch_tris = 0;
        batch_leaves = 0;
        n_src = 0;
        batch_index = 0;
        loaded_tris = 0;
        loaded_leaves = 0;
        src_intervals = 0;
        load_sync = 0;
        overwrite_sync = 0;
        seq_cursor = 0;
        flush_flag = 0;
        start_new = 0;
        oversized = 0;
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (local < kPointsPerPackage) {
        best = out[qi].dist2;
        best_id = out[qi].orig_id;
        feat = out[qi].feature;
    }
    std::uint64_t local_tests = 0;
    const std::uint64_t begin = pass_off[p];
    const std::uint64_t end = pass_off[p + 1];

    for (std::uint64_t j = begin; j < end; ++j) {
        const std::uint32_t leaf = pass_leaf[j];
        const int count = pass_ntri[j];
        const TreeNode n = nodes[leaf_begin + leaf];
        if (local == 0) {
            sh_retain += static_cast<std::uint64_t>(count);
            flush_flag = 0;
            start_new = 0;
            oversized = 0;
            if (count > Cap) {
                oversized = 1;
                flush_flag = batch_tris > 0 ? 1 : 0;
            } else if (batch_tris + count > Cap) {
                flush_flag = 1;
                start_new = 1;
            } else {
                const int dst = batch_tris;
                seg_begin[nseg] = n.tri_begin;
                seg_count[nseg] = count;
                seg_dst[nseg] = dst;
                ++nseg;
                ++n_src;
                ++batch_leaves;
                batch_tris += count;
            }
        }
        __syncthreads();
        const int do_flush = flush_flag;
        const int do_over = oversized;
        const int do_new = start_new;
        if (do_flush) {
            flush_batch64<Cap, Instrument>(local, px, py, pz, v0x, v0y, v0z, v1x, v1y, v1z, v2x, v2y, v2z, orig, s0x,
                                              s0y, s0z, s1x, s1y, s1z, s2x, s2y, s2z, sid, seg_begin, seg_count, seg_dst,
                                              nseg, batch_tris, batch_leaves, n_src, batch_index, loaded_tris,
                                              loaded_leaves, src_intervals, load_sync, overwrite_sync, seq_cursor, best,
                                              best_id, feat, local_tests, brec, brec_base, seq, seq_base, p);
        }
        if (do_over) {
            for (int base = 0; base < count; base += Cap) {
                const int nload = (count - base) < Cap ? (count - base) : Cap;
                if (local == 0) {
                    nseg = 1;
                    n_src = 1;
                    batch_leaves = (base == 0) ? 1 : 0;
                    batch_tris = nload;
                    seg_begin[0] = n.tri_begin + static_cast<std::uint32_t>(base);
                    seg_count[0] = nload;
                    seg_dst[0] = 0;
                }
                __syncthreads();
                flush_batch64<Cap, Instrument>(local, px, py, pz, v0x, v0y, v0z, v1x, v1y, v1z, v2x, v2y, v2z, orig,
                                                  s0x, s0y, s0z, s1x, s1y, s1z, s2x, s2y, s2z, sid, seg_begin, seg_count,
                                                  seg_dst, nseg, batch_tris, batch_leaves, n_src, batch_index, loaded_tris,
                                                  loaded_leaves, src_intervals, load_sync, overwrite_sync, seq_cursor,
                                                  best, best_id, feat, local_tests, brec, brec_base, seq, seq_base, p);
            }
            continue;
        }
        if (do_new) {
            if (local == 0) {
                nseg = 1;
                n_src = 1;
                batch_leaves = 1;
                batch_tris = count;
                seg_begin[0] = n.tri_begin;
                seg_count[0] = count;
                seg_dst[0] = 0;
            }
        }
        __syncthreads();
    }
    __syncthreads();
    if (local == 0) {
        flush_flag = batch_tris > 0 ? 1 : 0;
    }
    __syncthreads();
    const int do_tail = flush_flag;
    if (do_tail) {
        flush_batch64<Cap, Instrument>(local, px, py, pz, v0x, v0y, v0z, v1x, v1y, v1z, v2x, v2y, v2z, orig, s0x, s0y,
                                          s0z, s1x, s1y, s1z, s2x, s2y, s2z, sid, seg_begin, seg_count, seg_dst, nseg,
                                          batch_tris, batch_leaves, n_src, batch_index, loaded_tris, loaded_leaves,
                                          src_intervals, load_sync, overwrite_sync, seq_cursor, best, best_id, feat,
                                          local_tests, brec, brec_base, seq, seq_base, p);
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    if constexpr (Instrument) {
        __shared__ std::uint64_t sh[kPointsPerPackage];
        if (local < kPointsPerPackage) {
            sh[local] = local_tests;
        }
        __syncthreads();
        if (local == 0) {
            if (tests) {
                std::uint64_t s = 0;
                for (int i = 0; i < kPointsPerPackage; ++i) {
                    s += sh[i];
                }
                tests[p] = s;
            }
            if (retained) {
                retained[p] = sh_retain;
            }
            if (bpkg) {
                GpuBatchPkgStats st{};
                st.package_index = p;
                st.n_batch = batch_index;
                st.loaded_tris = loaded_tris;
                st.loaded_leaves = loaded_leaves;
                st.src_intervals = src_intervals;
                st.batch_load_sync = load_sync;
                st.batch_overwrite_sync = overwrite_sync;
                st.pt_tests = tests ? tests[p] : 0;
                st.fill_rate = (batch_index > 0) ? static_cast<double>(loaded_tris) / (static_cast<double>(batch_index) * Cap)
                                                : 0.0;
                bpkg[p] = st;
            }
        }
    } else if (local == 0) {
        if (retained) {
            retained[p] = sh_retain;
        }
        if (bpkg) {
            GpuBatchPkgStats st{};
            st.package_index = p;
            st.n_batch = batch_index;
            st.loaded_tris = loaded_tris;
            st.loaded_leaves = loaded_leaves;
            st.src_intervals = src_intervals;
            st.fill_rate = (batch_index > 0) ? static_cast<double>(loaded_tris) / (static_cast<double>(batch_index) * Cap)
                                            : 0.0;
            bpkg[p] = st;
        }
    }
}

void launch_vote_static(bool instrument, const TreeNode *d_nodes, std::uint32_t leaf_begin, const std::uint64_t *d_off,
                        const std::uint32_t *d_leaves, const DevGeom &g, const float *d_qx, const float *d_qy,
                        const float *d_qz, const std::uint32_t *d_packed, int packed_n, const int *d_tc, ClosestHit *d_hits,
                        std::uint64_t *d_masks, std::uint64_t *d_init_tests, int n_pkg) {
    if (n_pkg <= 0) {
        return;
    }
    if (instrument) {
        k_vote_static<true><<<n_pkg, kPointsPerPackage>>>(d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z,
                                                            g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, d_qx, d_qy, d_qz,
                                                            d_packed, packed_n, d_tc, d_hits, d_masks, d_init_tests, n_pkg);
    } else {
        k_vote_static<false><<<n_pkg, kPointsPerPackage>>>(d_nodes, leaf_begin, d_off, d_leaves, g.v0x, g.v0y, g.v0z,
                                                             g.v1x, g.v1y, g.v1z, g.v2x, g.v2y, g.v2z, d_qx, d_qy, d_qz,
                                                             d_packed, packed_n, d_tc, d_hits, d_masks, d_init_tests, n_pkg);
    }
}

void launch_batch64_compute(bool instrument, const TreeNode *d_nodes, std::uint32_t leaf_begin, const std::uint64_t *d_pass_off,
                            const std::uint32_t *d_pass_leaf, const int *d_pass_ntri, const DevGeom &g, const float *d_qx,
                            const float *d_qy, const float *d_qz, ClosestHit *d_hits, std::uint64_t *d_tb, std::uint64_t *d_ret,
                            GpuBatchPkgStats *d_bpkg, GpuBatchRec *d_brec, const int *d_brec_base, std::uint32_t *d_seq,
                            const int *d_seq_base, int n_pkg) {
    if (n_pkg <= 0) {
        return;
    }
    if (instrument) {
        k_batch64_compute<64, true><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_pass_off, d_pass_leaf, d_pass_ntri, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x,
            g.v2y, g.v2z, g.orig, d_qx, d_qy, d_qz, d_hits, d_tb, d_ret, d_bpkg, d_brec, d_brec_base, d_seq, d_seq_base,
            n_pkg);
    } else {
        k_batch64_compute<64, false><<<n_pkg, kPointsPerPackage>>>(
            d_nodes, leaf_begin, d_pass_off, d_pass_leaf, d_pass_ntri, g.v0x, g.v0y, g.v0z, g.v1x, g.v1y, g.v1z, g.v2x,
            g.v2y, g.v2z, g.orig, d_qx, d_qy, d_qz, d_hits, d_tb, d_ret, d_bpkg, d_brec, d_brec_base, d_seq, d_seq_base,
            n_pkg);
    }
}

} // namespace

void exclusive_scan_cpu(const std::uint64_t *counts, std::uint64_t *offsets, int n) {
    exclusive_scan_cpu_impl(counts, offsets, n);
}

bool exclusive_scan_self_test(std::string &message) {
    const std::vector<std::vector<std::uint64_t>> cases = {
        {},
        {0},
        {0, 0, 0},
        {1, 0, 2, 0, 3},
        {0, 0, 5, 0, 1, 0},
        {7, 0, 0, 0, 0, 0, 0, 4},
    };
    void *temp = nullptr;
    std::size_t temp_cap = 0;
    for (const auto &counts : cases) {
        const int n = static_cast<int>(counts.size());
        std::vector<std::uint64_t> cpu(static_cast<std::size_t>(n) + 1, 0);
        if (n > 0) {
            exclusive_scan_cpu_impl(counts.data(), cpu.data(), n);
        }
        std::uint64_t bytes = 0;
        std::uint64_t *d_counts = dalloc<std::uint64_t>(static_cast<std::size_t>(std::max(n, 1)), bytes);
        std::uint64_t *d_off = dalloc<std::uint64_t>(static_cast<std::size_t>(n) + 1, bytes);
        if (n > 0) {
            AGPU_CHECK(cudaMemcpy(d_counts, counts.data(), counts.size() * sizeof(std::uint64_t), cudaMemcpyHostToDevice));
        }
        gpu_inclusive_to_offsets(d_counts, d_off, n, temp, temp_cap);
        std::vector<std::uint64_t> gpu(static_cast<std::size_t>(n) + 1, 0);
        AGPU_CHECK(cudaMemcpy(gpu.data(), d_off, gpu.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        dfree(d_counts);
        dfree(d_off);
        if (gpu != cpu) {
            if (temp) {
                dfree(temp);
            }
            message = "scan self-test mismatch";
            return false;
        }
    }
    if (temp) {
        dfree(temp);
    }
    message = "PASS";
    return true;
}

GpuQueryResult gpu_query(const HostTree &tree, const std::vector<QueryPackage> &packages, const QueryRunConfig &config) {
    GpuQueryResult result;
    const int n_all = static_cast<int>(packages.size());
    const bool want_a = config.eval == EvalKind::A || config.eval == EvalKind::Both;
    const bool want_b = (config.eval == EvalKind::B || config.eval == EvalKind::Both) &&
                       config.lower != LowerEvalKind::None;
    const bool use_shared_b = want_b && config.lower == LowerEvalKind::B;
    const bool use_sl = want_b && config.lower == LowerEvalKind::SL;
    const bool use_dynl = want_b && config.lower == LowerEvalKind::DYNL;
    const bool stats = config.return_workloads && !config.timing_only;
    const auto wall0 = std::chrono::steady_clock::now();
    CudaEventPair ev_complete;
    if (want_a) {
        result.hits_a.assign(static_cast<std::size_t>(n_all) * kPointsPerPackage, ClosestHit{});
    }
    if (want_b) {
        result.hits_b.assign(static_cast<std::size_t>(n_all) * kPointsPerPackage, ClosestHit{});
    }
    if (stats) {
        result.workloads.resize(static_cast<std::size_t>(n_all));
    }
    if (config.return_csr) {
        result.csr.offsets.assign(static_cast<std::size_t>(n_all) + 1, 0);
    }
    const int max_batch = std::max(1, config.max_batch);
    result.expected_batches = n_all == 0 ? 0 : (n_all + max_batch - 1) / max_batch;
    if (n_all == 0) {
        return result;
    }
    if (tree.nodes.empty() || tree.geometry.size() == 0) {
        result.ok = false;
        result.message = "空树或空几何";
        return result;
    }

    CudaEventPair ev;
    std::uint64_t bytes = 0;
    ev.start();
    TreeNode *d_nodes = dalloc<TreeNode>(tree.nodes.size(), bytes);
    AGPU_CHECK(cudaMemcpy(d_nodes, tree.nodes.data(), tree.nodes.size() * sizeof(TreeNode), cudaMemcpyHostToDevice));
    DevGeom g;
    const std::size_t nt = tree.geometry.size();
    g.v0x = dalloc<float>(nt, bytes);
    g.v0y = dalloc<float>(nt, bytes);
    g.v0z = dalloc<float>(nt, bytes);
    g.v1x = dalloc<float>(nt, bytes);
    g.v1y = dalloc<float>(nt, bytes);
    g.v1z = dalloc<float>(nt, bytes);
    g.v2x = dalloc<float>(nt, bytes);
    g.v2y = dalloc<float>(nt, bytes);
    g.v2z = dalloc<float>(nt, bytes);
    g.orig = dalloc<std::uint32_t>(nt, bytes);
    AGPU_CHECK(cudaMemcpy(g.v0x, tree.geometry.v0x.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.v0y, tree.geometry.v0y.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.v0z, tree.geometry.v0z.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.v1x, tree.geometry.v1x.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.v1y, tree.geometry.v1y.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.v1z, tree.geometry.v1z.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.v2x, tree.geometry.v2x.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.v2y, tree.geometry.v2y.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.v2z, tree.geometry.v2z.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(g.orig, tree.geometry.orig_id.data(), nt * sizeof(std::uint32_t), cudaMemcpyHostToDevice));
    result.timing.upload_tree_s += ev.stop_ms();
    result.tree_bytes = tree.nodes.size() * sizeof(TreeNode);
    result.geometry_bytes = nt * (9 * sizeof(float) + sizeof(std::uint32_t));

    std::uint32_t *d_packed = nullptr;
    int packed_n = 0;
    if (!tree.geometry.packed_of_orig.empty()) {
        packed_n = static_cast<int>(tree.geometry.packed_of_orig.size());
        d_packed = dalloc<std::uint32_t>(tree.geometry.packed_of_orig.size(), bytes);
        AGPU_CHECK(cudaMemcpy(d_packed, tree.geometry.packed_of_orig.data(),
                            tree.geometry.packed_of_orig.size() * sizeof(std::uint32_t), cudaMemcpyHostToDevice));
    }
    result.child_count_hist.assign(34, 0);
    result.pass_count_hist.assign(34, 0);
    unsigned long long *d_child_hist = nullptr;
    unsigned long long *d_pass_hist = nullptr;
    unsigned long long *d_count_ballot = nullptr;
    unsigned long long *d_fill_ballot = nullptr;
    if (stats) {
        d_child_hist = dalloc<unsigned long long>(34, bytes);
        d_pass_hist = dalloc<unsigned long long>(34, bytes);
        d_count_ballot = dalloc<unsigned long long>(1, bytes);
        d_fill_ballot = dalloc<unsigned long long>(1, bytes);
        AGPU_CHECK(cudaMemset(d_child_hist, 0, 34 * sizeof(unsigned long long)));
        AGPU_CHECK(cudaMemset(d_pass_hist, 0, 34 * sizeof(unsigned long long)));
        AGPU_CHECK(cudaMemset(d_count_ballot, 0, sizeof(unsigned long long)));
        AGPU_CHECK(cudaMemset(d_fill_ballot, 0, sizeof(unsigned long long)));
    }
    CoopHist coop_hist{d_child_hist, d_pass_hist};

    const std::uint32_t leaf_begin = tree.plane_begin[static_cast<std::size_t>(tree.leaf_plane)];
    ev_complete.start();
    std::vector<std::uint32_t> all_leaves;
    void *scan_temp = nullptr;
    std::size_t scan_temp_cap = 0;
    int cursor = 0;
    auto fail_free = [&]() {
        dfree(d_nodes);
        dfree(g.v0x);
        dfree(g.v0y);
        dfree(g.v0z);
        dfree(g.v1x);
        dfree(g.v1y);
        dfree(g.v1z);
        dfree(g.v2x);
        dfree(g.v2y);
        dfree(g.v2z);
        dfree(g.orig);
        if (d_packed) {
            dfree(d_packed);
        }
        if (d_child_hist) {
            dfree(d_child_hist);
        }
        if (d_pass_hist) {
            dfree(d_pass_hist);
        }
        if (d_count_ballot) {
            dfree(d_count_ballot);
        }
        if (d_fill_ballot) {
            dfree(d_fill_ballot);
        }
        if (scan_temp) {
            dfree(scan_temp);
        }
    };
    while (cursor < n_all) {
        const int n_pkg = std::min(max_batch, n_all - cursor);
        ++result.batches;
        std::vector<float> qlo(static_cast<std::size_t>(n_pkg) * 3);
        std::vector<float> qhi(static_cast<std::size_t>(n_pkg) * 3);
        std::vector<float> u2(static_cast<std::size_t>(n_pkg));
        std::vector<float> qx(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        std::vector<float> qy(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        std::vector<float> qz(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        for (int i = 0; i < n_pkg; ++i) {
            const QueryPackage &pkg = packages[static_cast<std::size_t>(cursor + i)];
            qlo[static_cast<std::size_t>(i * 3 + 0)] = pkg.q_aabb.lo[0];
            qlo[static_cast<std::size_t>(i * 3 + 1)] = pkg.q_aabb.lo[1];
            qlo[static_cast<std::size_t>(i * 3 + 2)] = pkg.q_aabb.lo[2];
            qhi[static_cast<std::size_t>(i * 3 + 0)] = pkg.q_aabb.hi[0];
            qhi[static_cast<std::size_t>(i * 3 + 1)] = pkg.q_aabb.hi[1];
            qhi[static_cast<std::size_t>(i * 3 + 2)] = pkg.q_aabb.hi[2];
            u2[static_cast<std::size_t>(i)] = pkg.U2;
            for (int k = 0; k < kPointsPerPackage; ++k) {
                qx[static_cast<std::size_t>(i * kPointsPerPackage + k)] = pkg.qx[k];
                qy[static_cast<std::size_t>(i * kPointsPerPackage + k)] = pkg.qy[k];
                qz[static_cast<std::size_t>(i * kPointsPerPackage + k)] = pkg.qz[k];
            }
        }
        std::uint64_t qbytes = 0;
        ev.start();
        float *d_qlo = dalloc<float>(qlo.size(), qbytes);
        float *d_qhi = dalloc<float>(qhi.size(), qbytes);
        float *d_u2 = dalloc<float>(u2.size(), qbytes);
        float *d_qx = dalloc<float>(qx.size(), qbytes);
        float *d_qy = dalloc<float>(qy.size(), qbytes);
        float *d_qz = dalloc<float>(qz.size(), qbytes);
        AGPU_CHECK(cudaMemcpy(d_qlo, qlo.data(), qlo.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(d_qhi, qhi.data(), qhi.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(d_u2, u2.data(), u2.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(d_qx, qx.data(), qx.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(d_qy, qy.data(), qy.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(d_qz, qz.data(), qz.size() * sizeof(float), cudaMemcpyHostToDevice));
        result.timing.upload_query_s += ev.stop_ms();
        result.query_bytes += qbytes;

        std::uint64_t *d_counts = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), qbytes);
        PkgGuard *d_count_guard = dalloc<PkgGuard>(static_cast<std::size_t>(n_pkg), qbytes);
        PkgGuard *d_fill_guard = dalloc<PkgGuard>(static_cast<std::size_t>(n_pkg), qbytes);
        PkgWork *d_count_work = stats ? dalloc<PkgWork>(static_cast<std::size_t>(n_pkg), qbytes) : nullptr;
        PkgWork *d_fill_work = stats ? dalloc<PkgWork>(static_cast<std::size_t>(n_pkg), qbytes) : nullptr;
        ev.start();
        launch_count_map(config.upper, stats, d_nodes, static_cast<int>(tree.nodes.size()), tree.root_index, leaf_begin,
                         d_qlo, d_qhi, d_u2, d_counts, d_count_guard, d_count_work, coop_hist, d_count_ballot, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        result.timing.count_s += ev.stop_ms();

        std::uint64_t *d_off = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg) + 1, qbytes);
        ev.start();
        gpu_inclusive_to_offsets(d_counts, d_off, n_pkg, scan_temp, scan_temp_cap);
        result.timing.scan_s += ev.stop_ms();
        std::uint64_t total_leaves = 0;
        AGPU_CHECK(cudaMemcpy(&total_leaves, d_off + n_pkg, sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        result.scan_total_copied_bytes += sizeof(std::uint64_t);
        result.candidate_leaves_total += total_leaves;
        result.csr_device_bytes += total_leaves * sizeof(std::uint32_t) + (static_cast<std::uint64_t>(n_pkg) + 1) * sizeof(std::uint64_t);

        std::vector<std::uint64_t> counts(static_cast<std::size_t>(n_pkg));
        AGPU_CHECK(cudaMemcpy(counts.data(), d_counts, counts.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        for (std::uint64_t c : counts) {
            result.candidate_leaves_max = std::max(result.candidate_leaves_max, c);
        }

        std::vector<PkgGuard> count_guard(static_cast<std::size_t>(n_pkg));
        AGPU_CHECK(cudaMemcpy(count_guard.data(), d_count_guard, count_guard.size() * sizeof(PkgGuard),
                            cudaMemcpyDeviceToHost));
        ScanCheck scan;
        scan.batch = result.batches - 1;
        scan.n_pkg = n_pkg;
        scan.gpu_total = total_leaves;
        scan.total_copied_bytes = sizeof(std::uint64_t);
        if (config.compare_cpu_scan) {
            std::vector<std::uint64_t> cpu_off(static_cast<std::size_t>(n_pkg) + 1, 0);
            exclusive_scan_cpu_impl(counts.data(), cpu_off.data(), n_pkg);
            std::vector<std::uint64_t> gpu_off(static_cast<std::size_t>(n_pkg) + 1, 0);
            AGPU_CHECK(cudaMemcpy(gpu_off.data(), d_off, gpu_off.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
            scan.cpu_total = cpu_off.back();
            for (std::size_t i = 0; i < gpu_off.size(); ++i) {
                if (gpu_off[i] != cpu_off[i]) {
                    ++scan.offset_mismatches;
                }
            }
            for (std::uint64_t c : counts) {
                if (c == 0) {
                    ++scan.zero_counts;
                }
            }
            scan.ok = scan.offset_mismatches == 0 && scan.cpu_total == scan.gpu_total;
            if (!scan.ok) {
                result.cpu_gpu_scan_match = false;
                result.ok = false;
                result.message = "CPU/GPU Exclusive Scan 不一致";
            }
        } else {
            scan.cpu_total = scan.gpu_total;
        }
        result.scan_checks.push_back(scan);

        for (int i = 0; i < n_pkg; ++i) {
            if (count_guard[static_cast<std::size_t>(i)].overflow) {
                result.ok = false;
                result.message = "DFS 栈溢出";
                result.stack_overflows += 1;
            }
            if (count_guard[static_cast<std::size_t>(i)].produced == 0) {
                result.empty_candidate_packages += 1;
            }
        }
        auto batch_free_q = [&]() {
            dfree(d_qlo);
            dfree(d_qhi);
            dfree(d_u2);
            dfree(d_qx);
            dfree(d_qy);
            dfree(d_qz);
            dfree(d_counts);
            dfree(d_count_guard);
            dfree(d_fill_guard);
            if (d_count_work) {
                dfree(d_count_work);
            }
            if (d_fill_work) {
                dfree(d_fill_work);
            }
            dfree(d_off);
        };
        if (!result.ok) {
            batch_free_q();
            fail_free();
            return result;
        }
        if (result.empty_candidate_packages > 0 && tree.geometry.size() > 0) {
            result.ok = false;
            result.message = "非空曲面上出现空候选";
            batch_free_q();
            fail_free();
            return result;
        }
        if (total_leaves > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max() / sizeof(std::uint32_t))) {
            result.ok = false;
            result.message = "CSR 叶子字节数溢出";
            batch_free_q();
            fail_free();
            return result;
        }

        std::uint32_t *d_leaves = dalloc<std::uint32_t>(static_cast<std::size_t>(total_leaves), qbytes);
        ev.start();
        launch_fill_map(config.upper, stats, d_nodes, static_cast<int>(tree.nodes.size()), tree.root_index, leaf_begin,
                        d_qlo, d_qhi, d_u2, d_off, d_leaves, d_fill_guard, d_fill_work, coop_hist, d_fill_ballot, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        result.timing.fill_s += ev.stop_ms();
        std::vector<PkgGuard> fill_guard(static_cast<std::size_t>(n_pkg));
        AGPU_CHECK(cudaMemcpy(fill_guard.data(), d_fill_guard, fill_guard.size() * sizeof(PkgGuard),
                            cudaMemcpyDeviceToHost));
        for (int i = 0; i < n_pkg; ++i) {
            if (fill_guard[static_cast<std::size_t>(i)].overflow ||
                fill_guard[static_cast<std::size_t>(i)].produced != count_guard[static_cast<std::size_t>(i)].produced) {
                result.ok = false;
                result.message = "Fill 与 Count 不一致或写越界";
            }
        }
        if (!result.ok) {
            dfree(d_leaves);
            batch_free_q();
            fail_free();
            return result;
        }

        std::vector<PkgWork> count_work;
        std::vector<PkgWork> fill_work;
        std::vector<std::uint32_t> h_leaves;
        std::vector<std::uint64_t> off;
        const bool want_batch = (use_sl && !use_dynl && batch_cap_ok(config.lower_batch_cap));
        const bool want_batch_trace = want_batch && (config.keep_batch_trace || config.instrument) && !config.timing_only;
        if (stats || config.return_csr || want_batch_trace) {
            off.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
            AGPU_CHECK(cudaMemcpy(off.data(), d_off, off.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        }
        if ((config.return_csr || want_batch_trace) && total_leaves > 0) {
            h_leaves.resize(static_cast<std::size_t>(total_leaves));
            AGPU_CHECK(cudaMemcpy(h_leaves.data(), d_leaves, h_leaves.size() * sizeof(std::uint32_t),
                                cudaMemcpyDeviceToHost));
        }
        if (stats) {
            count_work.resize(static_cast<std::size_t>(n_pkg));
            fill_work.resize(static_cast<std::size_t>(n_pkg));
            AGPU_CHECK(cudaMemcpy(count_work.data(), d_count_work, count_work.size() * sizeof(PkgWork),
                                cudaMemcpyDeviceToHost));
            AGPU_CHECK(cudaMemcpy(fill_work.data(), d_fill_work, fill_work.size() * sizeof(PkgWork),
                                cudaMemcpyDeviceToHost));
        }

        ClosestHit *d_a = want_a ? dalloc<ClosestHit>(static_cast<std::size_t>(n_pkg) * kPointsPerPackage, qbytes) : nullptr;
        ClosestHit *d_b = want_b ? dalloc<ClosestHit>(static_cast<std::size_t>(n_pkg) * kPointsPerPackage, qbytes) : nullptr;
        std::uint64_t *d_ta = (config.instrument && want_a) ? dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), qbytes)
                                                           : nullptr;
        std::uint64_t *d_tb = (config.instrument && want_b) ? dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), qbytes)
                                                           : nullptr;
        std::uint64_t *d_ret = (use_sl || use_dynl) ? dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), qbytes)
                                                    : nullptr;
        std::uint64_t *d_rej = (use_sl || use_dynl) ? dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), qbytes)
                                                    : nullptr;
        std::uint64_t *d_masks = (config.keep_leaf_masks && (use_sl || use_dynl) && total_leaves > 0)
                                     ? dalloc<std::uint64_t>(static_cast<std::size_t>(total_leaves), qbytes)
                                     : nullptr;
        GpuLeafTrace *d_trace = nullptr;
        int *d_trace_base = nullptr;
        GpuChunkTrace *d_chunks = (config.instrument && config.keep_leaf_masks && (use_sl || use_dynl) && total_leaves > 0)
                                        ? dalloc<GpuChunkTrace>(static_cast<std::size_t>(total_leaves), qbytes)
                                        : nullptr;
        if (d_chunks) {
            AGPU_CHECK(cudaMemset(d_chunks, 0, static_cast<std::size_t>(total_leaves) * sizeof(GpuChunkTrace)));
        }
        GpuBatchPkgStats *d_bpkg = nullptr;
        GpuBatchRec *d_brec = nullptr;
        int *d_brec_base = nullptr;
        std::uint32_t *d_seq = nullptr;
        int *d_seq_base = nullptr;
        std::vector<int> h_brec_base, h_seq_base;
        int n_brec = 0, n_seq = 0;
        GpuWarpLoadRec *d_wrec = nullptr;
        int *d_wrec_count = nullptr;
        int *d_wrec_base = nullptr;
        std::vector<int> h_wrec_base;
        int n_wrec = 0;
        if (want_batch && (config.instrument || config.keep_batch_trace) && !config.timing_only) {
            d_bpkg = dalloc<GpuBatchPkgStats>(static_cast<std::size_t>(n_pkg), qbytes);
            AGPU_CHECK(cudaMemset(d_bpkg, 0, static_cast<std::size_t>(n_pkg) * sizeof(GpuBatchPkgStats)));
            if (config.keep_batch_trace) {
                if (off.empty()) {
                    off.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
                    AGPU_CHECK(cudaMemcpy(off.data(), d_off, off.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
                }
                if (h_leaves.empty() && total_leaves > 0) {
                    h_leaves.resize(static_cast<std::size_t>(total_leaves));
                    AGPU_CHECK(cudaMemcpy(h_leaves.data(), d_leaves, h_leaves.size() * sizeof(std::uint32_t),
                                        cudaMemcpyDeviceToHost));
                }
                fill_batch_trace_bounds(tree, leaf_begin, off, h_leaves, config.lower_batch_cap, h_brec_base, h_seq_base,
                                        n_brec, n_seq);
                d_brec = dalloc<GpuBatchRec>(static_cast<std::size_t>(std::max(n_brec, 1)), qbytes);
                d_brec_base = dalloc<int>(static_cast<std::size_t>(n_pkg), qbytes);
                d_seq = dalloc<std::uint32_t>(static_cast<std::size_t>(std::max(n_seq, 1)), qbytes);
                d_seq_base = dalloc<int>(static_cast<std::size_t>(n_pkg), qbytes);
                AGPU_CHECK(cudaMemcpy(d_brec_base, h_brec_base.data(), h_brec_base.size() * sizeof(int),
                                    cudaMemcpyHostToDevice));
                AGPU_CHECK(cudaMemcpy(d_seq_base, h_seq_base.data(), h_seq_base.size() * sizeof(int),
                                    cudaMemcpyHostToDevice));
            }
            if (config.lower_batch_warp_load && config.keep_batch_trace) {
                if (n_brec <= 0) {
                    if (off.empty()) {
                        off.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
                        AGPU_CHECK(cudaMemcpy(off.data(), d_off, off.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
                    }
                    if (h_leaves.empty() && total_leaves > 0) {
                        h_leaves.resize(static_cast<std::size_t>(total_leaves));
                        AGPU_CHECK(cudaMemcpy(h_leaves.data(), d_leaves, h_leaves.size() * sizeof(std::uint32_t),
                                            cudaMemcpyDeviceToHost));
                    }
                    fill_batch_trace_bounds(tree, leaf_begin, off, h_leaves, config.lower_batch_cap, h_brec_base, h_seq_base,
                                            n_brec, n_seq);
                }
                h_wrec_base = h_brec_base;
                n_wrec = n_brec;
                d_wrec = dalloc<GpuWarpLoadRec>(static_cast<std::size_t>(std::max(n_wrec, 1)), qbytes);
                d_wrec_count = dalloc<int>(static_cast<std::size_t>(n_pkg), qbytes);
                d_wrec_base = dalloc<int>(static_cast<std::size_t>(n_pkg), qbytes);
                AGPU_CHECK(cudaMemset(d_wrec_count, 0, static_cast<std::size_t>(n_pkg) * sizeof(int)));
                AGPU_CHECK(cudaMemcpy(d_wrec_base, h_wrec_base.data(), h_wrec_base.size() * sizeof(int),
                                    cudaMemcpyHostToDevice));
            }
        }
        int *d_tc = nullptr;
        if (use_sl || use_dynl) {
            std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
            for (int i = 0; i < n_pkg; ++i) {
                if (config.tc_orig) {
                    tc[static_cast<std::size_t>(i)] = config.tc_orig[cursor + i];
                } else {
                    tc[static_cast<std::size_t>(i)] = packages[static_cast<std::size_t>(cursor + i)].witness_triangle;
                }
            }
            d_tc = dalloc<int>(static_cast<std::size_t>(n_pkg), qbytes);
            AGPU_CHECK(cudaMemcpy(d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
        }
        if (want_a) {
            ev.start();
            launch_direct(config.instrument, d_nodes, leaf_begin, d_off, d_leaves, g, d_qx, d_qy, d_qz, d_a, d_ta, n_pkg);
            AGPU_CHECK(cudaGetLastError());
            result.timing.eval_a_s += ev.stop_ms();
        }
        if (use_shared_b) {
            ev.start();
            launch_shared(config.instrument, d_nodes, leaf_begin, d_off, d_leaves, g, d_qx, d_qy, d_qz, d_b, d_tb, n_pkg);
            AGPU_CHECK(cudaGetLastError());
            result.timing.eval_b_s += ev.stop_ms();
        } else if (use_sl || use_dynl) {
            const bool want_trace = config.keep_gpu_prefix && !config.timing_only;
            if (want_trace) {
                std::vector<std::uint64_t> off_tr(static_cast<std::size_t>(n_pkg) + 1, 0);
                AGPU_CHECK(cudaMemcpy(off_tr.data(), d_off, off_tr.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
                std::vector<int> base(static_cast<std::size_t>(n_pkg), 0);
                int nrec = 0;
                for (int i = 0; i < n_pkg; ++i) {
                    base[static_cast<std::size_t>(i)] = nrec;
                    const int nleaf = static_cast<int>(off_tr[static_cast<std::size_t>(i + 1)] - off_tr[static_cast<std::size_t>(i)]);
                    nrec += (1 + nleaf) * kPointsPerPackage;
                }
                d_trace = dalloc<GpuLeafTrace>(static_cast<std::size_t>(std::max(nrec, 1)), qbytes);
                d_trace_base = dalloc<int>(static_cast<std::size_t>(n_pkg), qbytes);
                AGPU_CHECK(cudaMemcpy(d_trace_base, base.data(), base.size() * sizeof(int), cudaMemcpyHostToDevice));
                ev.start();
                launch_witness(true, use_dynl, true, d_nodes, leaf_begin, d_off, d_leaves, g, d_qx, d_qy, d_qz, d_packed,
                               packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, d_trace, d_trace_base, d_chunks, n_pkg,
                               config.lower_batch_cap, d_bpkg, d_brec, d_brec_base, d_seq, d_seq_base,
                               config.lower_batch_warp_load, d_wrec, d_wrec_count, d_wrec_base);
                AGPU_CHECK(cudaGetLastError());
                if (use_dynl) {
                    result.timing.eval_dynl_s += ev.stop_ms();
                } else {
                    result.timing.eval_sl_s += ev.stop_ms();
                }
                if (nrec > 0) {
                    std::vector<GpuLeafTrace> htr(static_cast<std::size_t>(nrec));
                    AGPU_CHECK(cudaMemcpy(htr.data(), d_trace, htr.size() * sizeof(GpuLeafTrace), cudaMemcpyDeviceToHost));
                    const int csr_base = static_cast<int>(all_leaves.size());
                    for (auto &rec : htr) {
                        rec.package_index += cursor;
                        if (rec.original_csr_index >= 0) {
                            rec.original_csr_index += csr_base;
                        }
                    }
                    result.gpu_prefix.insert(result.gpu_prefix.end(), htr.begin(), htr.end());
                }
            } else {
                ev.start();
                launch_witness(config.instrument, use_dynl, false, d_nodes, leaf_begin, d_off, d_leaves, g, d_qx, d_qy,
                               d_qz, d_packed, packed_n, d_tc, d_b, d_tb, d_ret, d_rej, d_masks, nullptr, nullptr, d_chunks,
                               n_pkg, config.lower_batch_cap, d_bpkg, d_brec, d_brec_base, d_seq, d_seq_base,
                               config.lower_batch_warp_load, d_wrec, d_wrec_count, d_wrec_base);
                AGPU_CHECK(cudaGetLastError());
                if (use_dynl) {
                    result.timing.eval_dynl_s += ev.stop_ms();
                } else {
                    result.timing.eval_sl_s += ev.stop_ms();
                }
            }
        }
        ev.start();
        if (want_a) {
            AGPU_CHECK(cudaMemcpy(result.hits_a.data() + static_cast<std::size_t>(cursor) * kPointsPerPackage, d_a,
                                static_cast<std::size_t>(n_pkg) * kPointsPerPackage * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        if (want_b) {
            AGPU_CHECK(cudaMemcpy(result.hits_b.data() + static_cast<std::size_t>(cursor) * kPointsPerPackage, d_b,
                                static_cast<std::size_t>(n_pkg) * kPointsPerPackage * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        result.timing.output_sync_s += ev.stop_ms();
        std::vector<std::uint64_t> ta(static_cast<std::size_t>(n_pkg), 0), tb(static_cast<std::size_t>(n_pkg), 0);
        std::vector<std::uint64_t> ret(static_cast<std::size_t>(n_pkg), 0), rej(static_cast<std::size_t>(n_pkg), 0);
        if (d_ta) {
            AGPU_CHECK(cudaMemcpy(ta.data(), d_ta, ta.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        }
        if (d_tb) {
            AGPU_CHECK(cudaMemcpy(tb.data(), d_tb, tb.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        }
        if (d_ret) {
            AGPU_CHECK(cudaMemcpy(ret.data(), d_ret, ret.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        }
        if (d_rej) {
            AGPU_CHECK(cudaMemcpy(rej.data(), d_rej, rej.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        }
        if (config.keep_leaf_masks && d_masks && total_leaves > 0) {
            std::vector<std::uint64_t> h_masks(static_cast<std::size_t>(total_leaves), 0);
            AGPU_CHECK(cudaMemcpy(h_masks.data(), d_masks, h_masks.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
            result.leaf_masks.insert(result.leaf_masks.end(), h_masks.begin(), h_masks.end());
        }
        if (d_chunks && total_leaves > 0) {
            std::vector<GpuChunkTrace> h_chunks(static_cast<std::size_t>(total_leaves));
            AGPU_CHECK(cudaMemcpy(h_chunks.data(), d_chunks, h_chunks.size() * sizeof(GpuChunkTrace),
                                cudaMemcpyDeviceToHost));
            const int csr_base = static_cast<int>(result.chunk_traces.size());
            for (auto &rec : h_chunks) {
                if (rec.csr_index >= 0) {
                    rec.csr_index += csr_base;
                }
            }
            result.chunk_traces.insert(result.chunk_traces.end(), h_chunks.begin(), h_chunks.end());
        }
        if (d_bpkg) {
            std::vector<GpuBatchPkgStats> h_bpkg(static_cast<std::size_t>(n_pkg));
            AGPU_CHECK(cudaMemcpy(h_bpkg.data(), d_bpkg, h_bpkg.size() * sizeof(GpuBatchPkgStats), cudaMemcpyDeviceToHost));
            for (auto &st : h_bpkg) {
                st.package_index += cursor;
            }
            result.batch_pkg.insert(result.batch_pkg.end(), h_bpkg.begin(), h_bpkg.end());
        }
        if (d_brec && n_brec > 0) {
            std::vector<GpuBatchRec> h_brec(static_cast<std::size_t>(n_brec));
            AGPU_CHECK(cudaMemcpy(h_brec.data(), d_brec, h_brec.size() * sizeof(GpuBatchRec), cudaMemcpyDeviceToHost));
            for (int p = 0; p < n_pkg; ++p) {
                const int nb = (p < static_cast<int>(result.batch_pkg.size()))
                                   ? result.batch_pkg[result.batch_pkg.size() - static_cast<std::size_t>(n_pkg) +
                                                      static_cast<std::size_t>(p)]
                                         .n_batch
                                   : 0;
                const int base = h_brec_base[static_cast<std::size_t>(p)];
                for (int b = 0; b < nb && base + b < n_brec; ++b) {
                    auto rec = h_brec[static_cast<std::size_t>(base + b)];
                    rec.package_index += cursor;
                    result.batch_recs.push_back(rec);
                }
            }
        }
        if (d_seq && n_seq > 0) {
            if (result.batch_tri_offsets.empty()) {
                result.batch_tri_offsets.push_back(0);
            }
            std::vector<std::uint32_t> h_seq(static_cast<std::size_t>(n_seq));
            AGPU_CHECK(cudaMemcpy(h_seq.data(), d_seq, h_seq.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
            for (int p = 0; p < n_pkg; ++p) {
                const int loaded = (p < static_cast<int>(result.batch_pkg.size()))
                                       ? result.batch_pkg[result.batch_pkg.size() - static_cast<std::size_t>(n_pkg) +
                                                          static_cast<std::size_t>(p)]
                                             .loaded_tris
                                       : 0;
                const int base = h_seq_base[static_cast<std::size_t>(p)];
                for (int t = 0; t < loaded && base + t < n_seq; ++t) {
                    result.batch_tri_ids.push_back(h_seq[static_cast<std::size_t>(base + t)]);
                }
                result.batch_tri_offsets.push_back(result.batch_tri_ids.size());
            }
        }
        if (d_wrec && d_wrec_count && n_wrec > 0) {
            std::vector<int> h_count(static_cast<std::size_t>(n_pkg), 0);
            AGPU_CHECK(cudaMemcpy(h_count.data(), d_wrec_count, h_count.size() * sizeof(int), cudaMemcpyDeviceToHost));
            std::vector<GpuWarpLoadRec> h_wrec(static_cast<std::size_t>(n_wrec));
            AGPU_CHECK(cudaMemcpy(h_wrec.data(), d_wrec, h_wrec.size() * sizeof(GpuWarpLoadRec), cudaMemcpyDeviceToHost));
            for (int p = 0; p < n_pkg; ++p) {
                const int nw = h_count[static_cast<std::size_t>(p)];
                const int base = h_wrec_base[static_cast<std::size_t>(p)];
                for (int k = 0; k < nw && base + k < n_wrec; ++k) {
                    auto rec = h_wrec[static_cast<std::size_t>(base + k)];
                    rec.package_index += cursor;
                    result.warp_loads.push_back(rec);
                }
            }
        }
        const std::uint64_t batch_csr_base = all_leaves.size();
        if (config.return_csr) {
            all_leaves.insert(all_leaves.end(), h_leaves.begin(), h_leaves.end());
        }
        if (stats) {
            for (int i = 0; i < n_pkg; ++i) {
                PackageWorkload &w = result.workloads[static_cast<std::size_t>(cursor + i)];
                const QueryPackage &pkg = packages[static_cast<std::size_t>(cursor + i)];
                w.package_id = pkg.package_id;
                w.level = pkg.level;
                w.dx = pkg.dx;
                w.h = pkg.h;
                w.role = pkg.role;
                w.bound_source = pkg.bound_source;
                w.U = pkg.U;
                w.count_visited_internal = count_work[static_cast<std::size_t>(i)].visited_internal;
                w.count_tested_aabb = count_work[static_cast<std::size_t>(i)].tested_aabb;
                w.count_rejected_nodes = count_work[static_cast<std::size_t>(i)].rejected_nodes;
                w.count_rejected_leaves = count_work[static_cast<std::size_t>(i)].rejected_leaves;
                w.fill_visited_internal = fill_work[static_cast<std::size_t>(i)].visited_internal;
                w.fill_tested_aabb = fill_work[static_cast<std::size_t>(i)].tested_aabb;
                w.fill_rejected_nodes = fill_work[static_cast<std::size_t>(i)].rejected_nodes;
                w.fill_rejected_leaves = fill_work[static_cast<std::size_t>(i)].rejected_leaves;
                w.candidate_leaves = static_cast<int>(count_guard[static_cast<std::size_t>(i)].produced);
                int tris = 0;
                if (config.return_csr) {
                    const std::uint64_t b = off[static_cast<std::size_t>(i)];
                    const std::uint64_t e = off[static_cast<std::size_t>(i + 1)];
                    if (e > h_leaves.size() || b > e) {
                        result.ok = false;
                        result.message = "CSR 越界";
                    } else {
                        for (std::uint64_t k = b; k < e; ++k) {
                            const std::uint32_t leaf = h_leaves[static_cast<std::size_t>(k)];
                            if (leaf_begin + leaf >= tree.nodes.size()) {
                                result.ok = false;
                                result.message = "CSR 叶子下标越界";
                                break;
                            }
                            tris += static_cast<int>(tree.nodes[leaf_begin + leaf].tri_count);
                        }
                    }
                    w.csr_bytes = (e - b) * sizeof(std::uint32_t) + sizeof(std::uint64_t);
                }
                w.candidate_tris = tris;
                w.actual_pt_tests_a = ta[static_cast<std::size_t>(i)];
                w.actual_pt_tests_b = tb[static_cast<std::size_t>(i)];
                w.max_stack = std::max(count_work[static_cast<std::size_t>(i)].max_stack,
                                       fill_work[static_cast<std::size_t>(i)].max_stack);
                w.overflow = 0;
                w.retained_tris = ret[static_cast<std::size_t>(i)];
                w.lower_rejected_leaves = rej[static_cast<std::size_t>(i)];
            }
        }
        if (config.return_csr) {
            for (int i = 0; i < n_pkg; ++i) {
                result.csr.offsets[static_cast<std::size_t>(cursor + i)] = batch_csr_base + off[static_cast<std::size_t>(i)];
            }
            result.csr.offsets[static_cast<std::size_t>(cursor + n_pkg)] = all_leaves.size();
            result.csr_bytes += total_leaves * sizeof(std::uint32_t) + off.size() * sizeof(std::uint64_t);
        }

        if (d_a) {
            dfree(d_a);
        }
        if (d_b) {
            dfree(d_b);
        }
        if (d_ta) {
            dfree(d_ta);
        }
        if (d_tb) {
            dfree(d_tb);
        }
        if (d_ret) {
            dfree(d_ret);
        }
        if (d_rej) {
            dfree(d_rej);
        }
        if (d_masks) {
            dfree(d_masks);
        }
        if (d_chunks) {
            dfree(d_chunks);
        }
        if (d_bpkg) {
            dfree(d_bpkg);
        }
        if (d_brec) {
            dfree(d_brec);
        }
        if (d_brec_base) {
            dfree(d_brec_base);
        }
        if (d_seq) {
            dfree(d_seq);
        }
        if (d_seq_base) {
            dfree(d_seq_base);
        }
        if (d_wrec) {
            dfree(d_wrec);
        }
        if (d_wrec_count) {
            dfree(d_wrec_count);
        }
        if (d_wrec_base) {
            dfree(d_wrec_base);
        }
        if (d_tc) {
            dfree(d_tc);
        }
        if (d_trace) {
            dfree(d_trace);
        }
        if (d_trace_base) {
            dfree(d_trace_base);
        }
        dfree(d_leaves);
        batch_free_q();
        cursor += n_pkg;
    }
    if (config.return_csr) {
        result.csr.leaves = std::move(all_leaves);
    }
    if (result.batches != result.expected_batches) {
        result.ok = false;
        result.message = "实际 Batch 数与预期不符";
    }
    if (stats && d_child_hist) {
        AGPU_CHECK(cudaMemcpy(result.child_count_hist.data(), d_child_hist, 34 * sizeof(unsigned long long),
                            cudaMemcpyDeviceToHost));
        AGPU_CHECK(cudaMemcpy(result.pass_count_hist.data(), d_pass_hist, 34 * sizeof(unsigned long long),
                            cudaMemcpyDeviceToHost));
        unsigned long long cb = 0, fb = 0;
        AGPU_CHECK(cudaMemcpy(&cb, d_count_ballot, sizeof(unsigned long long), cudaMemcpyDeviceToHost));
        AGPU_CHECK(cudaMemcpy(&fb, d_fill_ballot, sizeof(unsigned long long), cudaMemcpyDeviceToHost));
        result.count_ballot_lanes = cb;
        result.fill_ballot_lanes = fb;
    }
    result.lower_batch_cap = config.lower_batch_cap;
    result.lower_batch_warp_load = config.lower_batch_warp_load;
    result.batch_smem_geom_bytes = batch_geom_bytes(config.lower_batch_cap);
    result.batch_smem_meta_bytes = batch_meta_bytes(config.lower_batch_cap);
    result.batch_smem_total_bytes = config.lower_batch_warp_load ? witness_warp_shared_bytes()
                                                                : witness_shared_bytes(config.lower_batch_cap);
    result.timing.complete_event_s = ev_complete.stop_ms();
    result.timing.upper_total_s = result.timing.count_s + result.timing.scan_s + result.timing.fill_s;
    result.timing.eval_s = 0;
    result.timing.executed_lower_count = 0;
    if (want_a) {
        result.timing.eval_s += result.timing.eval_a_s;
        ++result.timing.executed_lower_count;
    }
    if (use_shared_b) {
        result.timing.eval_s += result.timing.eval_b_s;
        ++result.timing.executed_lower_count;
    } else if (use_sl) {
        result.timing.eval_s += result.timing.eval_sl_s;
        ++result.timing.executed_lower_count;
    } else if (use_dynl) {
        result.timing.eval_s += result.timing.eval_dynl_s;
        ++result.timing.executed_lower_count;
    }
    const double cand = result.timing.upload_query_s + result.timing.count_s + result.timing.scan_s + result.timing.fill_s +
                        result.timing.output_sync_s;
    result.timing.complete_query_a_s = want_a ? (cand + result.timing.eval_a_s) : 0;
    result.timing.complete_query_b_s = use_shared_b ? (cand + result.timing.eval_b_s) : 0;
    result.timing.complete_query_sl_s = use_sl ? (cand + result.timing.eval_sl_s) : 0;
    result.timing.complete_query_dynl_s = use_dynl ? (cand + result.timing.eval_dynl_s) : 0;
    result.timing.complete_query_s = result.timing.complete_event_s;
    result.timing.oneshot_preexisting_tc_s = result.timing.complete_query_s;
    result.timing.resident_lower_s = result.timing.eval_s;
    fail_free();
    result.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    return result;
}

void cpu_dfs_package(const HostTree &tree, const QueryPackage &pkg, std::vector<std::uint32_t> &leaves,
                        TraverseStats &stats) {
    leaves.clear();
    stats = TraverseStats{};
    if (tree.nodes.empty()) {
        stats.overflow = 1;
        return;
    }
    DfsFrame stack[kDfsStackCap];
    const std::uint32_t leaf_begin = tree.plane_begin[static_cast<std::size_t>(tree.leaf_plane)];
    const float lo[3] = {pkg.q_aabb.lo[0], pkg.q_aabb.lo[1], pkg.q_aabb.lo[2]};
    const float hi[3] = {pkg.q_aabb.hi[0], pkg.q_aabb.hi[1], pkg.q_aabb.hi[2]};
    traverse_nodes<true>(
        tree.nodes.data(), static_cast<int>(tree.nodes.size()), tree.root_index, leaf_begin, lo, hi, pkg.U2, stack,
        kDfsStackCap, [&](std::uint32_t leaf) { leaves.push_back(leaf); }, stats);
}

struct QueryResidentImpl {
    TreeNode *d_nodes = nullptr;
    DevGeom g{};
    std::uint32_t *d_packed = nullptr;
    int packed_n = 0;
    int node_count = 0;
    int root = 0;
    std::uint32_t leaf_begin = 0;
    int max_pkg = 0;
    int n_pkg = 0;
    float *d_qlo = nullptr;
    float *d_qhi = nullptr;
    float *d_qx = nullptr;
    float *d_qy = nullptr;
    float *d_qz = nullptr;
    float *d_u2 = nullptr;
    int *d_tc = nullptr;
    std::uint64_t *d_counts = nullptr;
    std::uint64_t *d_off = nullptr;
    PkgGuard *d_count_guard = nullptr;
    PkgGuard *d_fill_guard = nullptr;
    std::uint32_t *d_leaves = nullptr;
    std::size_t leaves_cap = 0;
    void *scan_temp = nullptr;
    std::size_t scan_temp_cap = 0;
    ClosestHit *d_hits = nullptr;
    bool csr_ready = false;
    std::uint64_t csr_leaves = 0;
    std::uint64_t *d_masks = nullptr;
    std::size_t masks_cap = 0;
    std::uint64_t *d_pass_counts = nullptr;
    std::uint64_t *d_pass_off = nullptr;
    int *d_pass_csr = nullptr;
    std::uint32_t *d_pass_leaf = nullptr;
    int *d_pass_ntri = nullptr;
    std::size_t pass_cap = 0;
    std::uint64_t *d_chunk_counts = nullptr;
    std::uint64_t *d_chunk_off = nullptr;
    PassChunk *d_chunks = nullptr;
    std::size_t chunk_cap = 0;
    bool pass_ready = false;
    std::uint64_t pass_total = 0;
    std::uint64_t chunk_total = 0;
    std::uint8_t *d_l0 = nullptr;
    bool owns_tree = true;
    std::uint32_t *d_trav = nullptr;
    int trav_cap = 0;
    int *d_trav_len = nullptr;
    int *d_trav_ov = nullptr;
    TraversePkgWork *d_trav_work = nullptr;
    int *d_fused_fail = nullptr;
    FusedPkgWork *d_fused_work = nullptr;
    std::uint64_t *d_passlist_off = nullptr;
    std::uint32_t *d_passlist_leaf = nullptr;
    int passlist_pkg = 0;
    std::uint64_t passlist_n = 0;
    PassBatchRec *d_batch_trace = nullptr;
    int *d_batch_n = nullptr;
    int batch_trace_cap = 0;
    std::uint64_t *d_batch_off = nullptr;
    PassBatchDesc *d_batch_desc = nullptr;
    std::uint64_t batch_desc_n = 0;
    int *d_block_to_pkg = nullptr;
    int block_map_n = 0;
    int certs_n = 0;
    int l0_lower_kind = 8;
    int small_stack_cap = 64;
    int *d_lower_ov = nullptr;
    int near_cap = 0;
};

void resident_free_query(QueryResidentImpl *p) {
    if (!p) {
        return;
    }
    dfree(p->d_qlo);
    dfree(p->d_qhi);
    dfree(p->d_qx);
    dfree(p->d_qy);
    dfree(p->d_qz);
    dfree(p->d_u2);
    dfree(p->d_tc);
    dfree(p->d_counts);
    dfree(p->d_off);
    dfree(p->d_count_guard);
    dfree(p->d_fill_guard);
    dfree(p->d_leaves);
    dfree(p->d_hits);
    dfree(p->d_masks);
    dfree(p->d_pass_counts);
    dfree(p->d_pass_off);
    dfree(p->d_pass_csr);
    dfree(p->d_pass_leaf);
    dfree(p->d_pass_ntri);
    dfree(p->d_chunk_counts);
    dfree(p->d_chunk_off);
    dfree(p->d_chunks);
    if (p->owns_tree) {
        dfree(p->d_l0);
    }
    dfree(p->d_trav);
    dfree(p->d_trav_len);
    dfree(p->d_trav_ov);
    dfree(p->d_trav_work);
    dfree(p->d_fused_fail);
    dfree(p->d_fused_work);
    dfree(p->d_passlist_off);
    dfree(p->d_passlist_leaf);
    dfree(p->d_batch_trace);
    dfree(p->d_batch_n);
    dfree(p->d_batch_off);
    dfree(p->d_batch_desc);
    dfree(p->d_block_to_pkg);
    dfree(p->d_lower_ov);
    if (p->scan_temp) {
        dfree(p->scan_temp);
    }
    p->d_qlo = p->d_qhi = p->d_qx = p->d_qy = p->d_qz = p->d_u2 = nullptr;
    p->d_tc = nullptr;
    p->d_counts = p->d_off = nullptr;
    p->d_count_guard = p->d_fill_guard = nullptr;
    p->d_leaves = nullptr;
    p->d_hits = nullptr;
    p->d_masks = nullptr;
    p->d_pass_counts = nullptr;
    p->d_pass_off = nullptr;
    p->d_pass_csr = nullptr;
    p->d_pass_leaf = nullptr;
    p->d_pass_ntri = nullptr;
    p->d_chunk_counts = nullptr;
    p->d_chunk_off = nullptr;
    p->d_chunks = nullptr;
    p->d_l0 = nullptr;
    p->d_trav = nullptr;
    p->d_trav_len = nullptr;
    p->d_trav_ov = nullptr;
    p->d_trav_work = nullptr;
    p->d_fused_fail = nullptr;
    p->d_fused_work = nullptr;
    p->d_passlist_off = nullptr;
    p->d_passlist_leaf = nullptr;
    p->d_batch_trace = nullptr;
    p->d_batch_n = nullptr;
    p->d_batch_off = nullptr;
    p->d_batch_desc = nullptr;
    p->d_block_to_pkg = nullptr;
    p->d_lower_ov = nullptr;
    p->near_cap = 0;
    p->block_map_n = 0;
    p->certs_n = 0;
    p->passlist_pkg = 0;
    p->passlist_n = 0;
    p->batch_trace_cap = 0;
    p->batch_desc_n = 0;
    p->trav_cap = 0;
    p->scan_temp = nullptr;
    p->leaves_cap = 0;
    p->masks_cap = 0;
    p->pass_cap = 0;
    p->chunk_cap = 0;
    p->scan_temp_cap = 0;
    p->n_pkg = 0;
    p->pass_ready = false;
    p->pass_total = 0;
    p->chunk_total = 0;
}

void resident_free_all(QueryResidentImpl *p) {
    if (!p) {
        return;
    }
    resident_free_query(p);
    if (p->owns_tree) {
        dfree(p->d_nodes);
        dfree(p->g.v0x);
        dfree(p->g.v0y);
        dfree(p->g.v0z);
        dfree(p->g.v1x);
        dfree(p->g.v1y);
        dfree(p->g.v1z);
        dfree(p->g.v2x);
        dfree(p->g.v2y);
        dfree(p->g.v2z);
        dfree(p->g.orig);
        dfree(p->d_packed);
    }
    delete p;
}

bool query_begin_from_host_tree(QueryResident &res, const HostTree &tree, int max_pkg) {
    query_end(res);
    res = QueryResident{};
    if (tree.nodes.empty() || tree.geometry.size() == 0 || max_pkg <= 0) {
        res.message = "resident 空树或容量非法";
        return false;
    }
    auto *p = new QueryResidentImpl();
    const auto t0 = std::chrono::steady_clock::now();
    try {
        std::uint64_t bytes = 0;
        p->d_nodes = dalloc<TreeNode>(tree.nodes.size(), bytes);
        AGPU_CHECK(cudaMemcpy(p->d_nodes, tree.nodes.data(), tree.nodes.size() * sizeof(TreeNode), cudaMemcpyHostToDevice));
        const std::size_t nt = tree.geometry.size();
        p->g.v0x = dalloc<float>(nt, bytes);
        p->g.v0y = dalloc<float>(nt, bytes);
        p->g.v0z = dalloc<float>(nt, bytes);
        p->g.v1x = dalloc<float>(nt, bytes);
        p->g.v1y = dalloc<float>(nt, bytes);
        p->g.v1z = dalloc<float>(nt, bytes);
        p->g.v2x = dalloc<float>(nt, bytes);
        p->g.v2y = dalloc<float>(nt, bytes);
        p->g.v2z = dalloc<float>(nt, bytes);
        p->g.orig = dalloc<std::uint32_t>(nt, bytes);
        AGPU_CHECK(cudaMemcpy(p->g.v0x, tree.geometry.v0x.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.v0y, tree.geometry.v0y.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.v0z, tree.geometry.v0z.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.v1x, tree.geometry.v1x.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.v1y, tree.geometry.v1y.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.v1z, tree.geometry.v1z.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.v2x, tree.geometry.v2x.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.v2y, tree.geometry.v2y.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.v2z, tree.geometry.v2z.data(), nt * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->g.orig, tree.geometry.orig_id.data(), nt * sizeof(std::uint32_t), cudaMemcpyHostToDevice));
        if (!tree.geometry.packed_of_orig.empty()) {
            p->packed_n = static_cast<int>(tree.geometry.packed_of_orig.size());
            p->d_packed = dalloc<std::uint32_t>(tree.geometry.packed_of_orig.size(), bytes);
            AGPU_CHECK(cudaMemcpy(p->d_packed, tree.geometry.packed_of_orig.data(),
                                tree.geometry.packed_of_orig.size() * sizeof(std::uint32_t), cudaMemcpyHostToDevice));
        }
        p->node_count = static_cast<int>(tree.nodes.size());
        p->root = tree.root_index;
        p->leaf_begin = tree.plane_begin[static_cast<std::size_t>(tree.leaf_plane)];
        p->d_l0 = dalloc<std::uint8_t>(tree.nodes.size(), bytes);
        if (tree.node_is_l0.size() == tree.nodes.size()) {
            AGPU_CHECK(cudaMemcpy(p->d_l0, tree.node_is_l0.data(), tree.nodes.size() * sizeof(std::uint8_t),
                                cudaMemcpyHostToDevice));
        } else {
            AGPU_CHECK(cudaMemset(p->d_l0, 0, tree.nodes.size() * sizeof(std::uint8_t)));
        }
        p->max_pkg = max_pkg;
        p->d_qlo = dalloc<float>(static_cast<std::size_t>(max_pkg) * 3, bytes);
        p->d_qhi = dalloc<float>(static_cast<std::size_t>(max_pkg) * 3, bytes);
        p->d_qx = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_qy = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_qz = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_u2 = dalloc<float>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_tc = dalloc<int>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_counts = dalloc<std::uint64_t>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_off = dalloc<std::uint64_t>(static_cast<std::size_t>(max_pkg) + 1, bytes);
        p->d_count_guard = dalloc<PkgGuard>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_fill_guard = dalloc<PkgGuard>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_hits = dalloc<ClosestHit>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_block_to_pkg = dalloc<int>(static_cast<std::size_t>(max_pkg), bytes);
        p->block_map_n = 0;
        p->certs_n = 0;
        AGPU_CHECK(cub::DeviceScan::InclusiveSum(nullptr, p->scan_temp_cap, p->d_counts, p->d_off + 1, max_pkg));
        if (p->scan_temp_cap > 0) {
            AGPU_CHECK(cudaMalloc(&p->scan_temp, p->scan_temp_cap));
            bytes += p->scan_temp_cap;
        }
        AGPU_CHECK(cudaDeviceSynchronize());
        res.impl = p;
        res.max_pkg = max_pkg;
        res.bytes = bytes;
        res.alloc_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        res.upload_tree_s = res.alloc_s;
        res.ok = true;
        return true;
    } catch (const std::exception &ex) {
        resident_free_all(p);
        res.message = ex.what();
        return false;
    }
}

bool query_begin_own_tree(QueryResident &res, DeviceTree &tree, int max_pkg) {
    query_end(res);
    res = QueryResident{};
    if (tree.d_nodes == nullptr || tree.node_count <= 0 || tree.tri_count <= 0 || max_pkg <= 0) {
        res.message = "resident device 空树或容量非法";
        return false;
    }
    auto *p = new QueryResidentImpl();
    const auto t0 = std::chrono::steady_clock::now();
    try {
        std::uint64_t bytes = 0;
        p->d_nodes = tree.d_nodes;
        tree.d_nodes = nullptr;
        p->g.v0x = tree.d_v0x;
        p->g.v0y = tree.d_v0y;
        p->g.v0z = tree.d_v0z;
        p->g.v1x = tree.d_v1x;
        p->g.v1y = tree.d_v1y;
        p->g.v1z = tree.d_v1z;
        p->g.v2x = tree.d_v2x;
        p->g.v2y = tree.d_v2y;
        p->g.v2z = tree.d_v2z;
        p->g.orig = tree.d_orig;
        tree.d_v0x = tree.d_v0y = tree.d_v0z = nullptr;
        tree.d_v1x = tree.d_v1y = tree.d_v1z = nullptr;
        tree.d_v2x = tree.d_v2y = tree.d_v2z = nullptr;
        tree.d_orig = nullptr;
        p->d_packed = tree.d_packed;
        tree.d_packed = nullptr;
        p->packed_n = p->d_packed ? tree.tri_count : 0;
        p->node_count = tree.node_count;
        p->root = tree.root;
        p->leaf_begin = tree.leaf_begin;
        p->d_l0 = tree.d_l0;
        tree.d_l0 = nullptr;
        bytes += static_cast<std::uint64_t>(p->node_count) * sizeof(TreeNode);
        bytes += static_cast<std::uint64_t>(tree.tri_count) * (10 * sizeof(float) + sizeof(std::uint32_t));
        bytes += static_cast<std::uint64_t>(p->packed_n) * sizeof(std::uint32_t);
        bytes += static_cast<std::uint64_t>(p->node_count) * sizeof(std::uint8_t);
        p->max_pkg = max_pkg;
        p->d_qlo = dalloc<float>(static_cast<std::size_t>(max_pkg) * 3, bytes);
        p->d_qhi = dalloc<float>(static_cast<std::size_t>(max_pkg) * 3, bytes);
        p->d_qx = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_qy = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_qz = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_u2 = dalloc<float>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_tc = dalloc<int>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_counts = dalloc<std::uint64_t>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_off = dalloc<std::uint64_t>(static_cast<std::size_t>(max_pkg) + 1, bytes);
        p->d_count_guard = dalloc<PkgGuard>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_fill_guard = dalloc<PkgGuard>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_hits = dalloc<ClosestHit>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_block_to_pkg = dalloc<int>(static_cast<std::size_t>(max_pkg), bytes);
        p->block_map_n = 0;
        p->certs_n = 0;
        AGPU_CHECK(cub::DeviceScan::InclusiveSum(nullptr, p->scan_temp_cap, p->d_counts, p->d_off + 1, max_pkg));
        if (p->scan_temp_cap > 0) {
            AGPU_CHECK(cudaMalloc(&p->scan_temp, p->scan_temp_cap));
            bytes += p->scan_temp_cap;
        }
        AGPU_CHECK(cudaDeviceSynchronize());
        res.impl = p;
        res.max_pkg = max_pkg;
        res.bytes = bytes;
        res.alloc_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        res.upload_tree_s = res.alloc_s;
        res.ok = true;
        return true;
    } catch (const std::exception &ex) {
        resident_free_all(p);
        res.message = ex.what();
        return false;
    }
}

bool query_begin_borrow_tree(QueryResident &res, const DeviceTree &tree, int max_pkg) {
    query_end(res);
    res = QueryResident{};
    if (tree.d_nodes == nullptr || tree.node_count <= 0 || tree.tri_count <= 0 || max_pkg <= 0) {
        res.message = "resident borrow 空树或容量非法";
        return false;
    }
    auto *p = new QueryResidentImpl();
    p->owns_tree = false;
    const auto t0 = std::chrono::steady_clock::now();
    try {
        std::uint64_t bytes = 0;
        p->d_nodes = tree.d_nodes;
        p->g.v0x = tree.d_v0x;
        p->g.v0y = tree.d_v0y;
        p->g.v0z = tree.d_v0z;
        p->g.v1x = tree.d_v1x;
        p->g.v1y = tree.d_v1y;
        p->g.v1z = tree.d_v1z;
        p->g.v2x = tree.d_v2x;
        p->g.v2y = tree.d_v2y;
        p->g.v2z = tree.d_v2z;
        p->g.orig = tree.d_orig;
        p->d_packed = tree.d_packed;
        p->packed_n = p->d_packed ? tree.tri_count : 0;
        p->node_count = tree.node_count;
        p->root = tree.root;
        p->leaf_begin = tree.leaf_begin;
        p->d_l0 = tree.d_l0;
        p->max_pkg = max_pkg;
        p->d_qlo = dalloc<float>(static_cast<std::size_t>(max_pkg) * 3, bytes);
        p->d_qhi = dalloc<float>(static_cast<std::size_t>(max_pkg) * 3, bytes);
        p->d_qx = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_qy = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_qz = dalloc<float>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_u2 = dalloc<float>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_tc = dalloc<int>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_counts = dalloc<std::uint64_t>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_off = dalloc<std::uint64_t>(static_cast<std::size_t>(max_pkg) + 1, bytes);
        p->d_count_guard = dalloc<PkgGuard>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_fill_guard = dalloc<PkgGuard>(static_cast<std::size_t>(max_pkg), bytes);
        p->d_hits = dalloc<ClosestHit>(static_cast<std::size_t>(max_pkg) * kPointsPerPackage, bytes);
        p->d_block_to_pkg = dalloc<int>(static_cast<std::size_t>(max_pkg), bytes);
        p->block_map_n = 0;
        p->certs_n = 0;
        AGPU_CHECK(cub::DeviceScan::InclusiveSum(nullptr, p->scan_temp_cap, p->d_counts, p->d_off + 1, max_pkg));
        if (p->scan_temp_cap > 0) {
            AGPU_CHECK(cudaMalloc(&p->scan_temp, p->scan_temp_cap));
            bytes += p->scan_temp_cap;
        }
        AGPU_CHECK(cudaDeviceSynchronize());
        res.impl = p;
        res.max_pkg = max_pkg;
        res.bytes = bytes;
        res.alloc_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        res.upload_tree_s = 0;
        res.ok = true;
        return true;
    } catch (const std::exception &ex) {
        resident_free_all(p);
        res.message = ex.what();
        return false;
    }
}

bool query_bind_device_points(QueryResident &res, int n_pkg, const float *qlo, const float *qhi, const float *qx,
                                       const float *qy, const float *qz, bool defer_block_map) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        res.message = "resident 未建立";
        return false;
    }
    p->block_map_n = 0;
    p->certs_n = 0;
    if (n_pkg <= 0 || n_pkg > p->max_pkg || qlo == nullptr || qx == nullptr) {
        res.message = "resident device query 包数越界";
        return false;
    }
    try {
        const std::size_t pts = static_cast<std::size_t>(n_pkg) * static_cast<std::size_t>(kPointsPerPackage);
        AGPU_CHECK(cudaMemcpy(p->d_qlo, qlo, static_cast<std::size_t>(n_pkg) * 3 * sizeof(float), cudaMemcpyDeviceToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_qhi, qhi, static_cast<std::size_t>(n_pkg) * 3 * sizeof(float), cudaMemcpyDeviceToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_qx, qx, pts * sizeof(float), cudaMemcpyDeviceToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_qy, qy, pts * sizeof(float), cudaMemcpyDeviceToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_qz, qz, pts * sizeof(float), cudaMemcpyDeviceToDevice));
        if (!defer_block_map) {
            std::vector<int> ident(static_cast<std::size_t>(n_pkg));
            for (int i = 0; i < n_pkg; ++i) {
                ident[static_cast<std::size_t>(i)] = i;
            }
            AGPU_CHECK(cudaMemcpy(p->d_block_to_pkg, ident.data(), ident.size() * sizeof(int), cudaMemcpyHostToDevice));
            g_query_stats.ident_h2d += 1;
            g_query_stats.ident_h2d_bytes += ident.size() * sizeof(int);
        }
        AGPU_CHECK(cudaDeviceSynchronize());
    } catch (const std::exception &ex) {
        p->block_map_n = 0;
        res.message = ex.what();
        return false;
    }
    p->n_pkg = n_pkg;
    p->block_map_n = defer_block_map ? 0 : n_pkg;
    p->csr_ready = false;
    p->csr_leaves = 0;
    p->pass_ready = false;
    res.n_pkg = n_pkg;
    return true;
}

bool query_upload_certificates(QueryResident &res, const float *u2, const int *tc) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr || p->n_pkg <= 0 || u2 == nullptr || tc == nullptr) {
        res.message = "resident cert 输入未绑定";
        return false;
    }
    try {
        AGPU_CHECK(cudaMemcpy(p->d_u2, u2, static_cast<std::size_t>(p->n_pkg) * sizeof(float), cudaMemcpyDeviceToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_tc, tc, static_cast<std::size_t>(p->n_pkg) * sizeof(int), cudaMemcpyDeviceToDevice));
    } catch (const std::exception &ex) {
        p->certs_n = 0;
        res.message = ex.what();
        return false;
    }
    p->certs_n = p->n_pkg;
    return true;
}

const ClosestHit *query_device_hits(const QueryResident &res) {
    auto *p = static_cast<const QueryResidentImpl *>(res.impl);
    return (res.ok && p != nullptr) ? p->d_hits : nullptr;
}

bool query_bind_host_packages(QueryResident &res, const std::vector<QueryPackage> &packages) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        res.message = "resident 未建立";
        return false;
    }
    const int n = static_cast<int>(packages.size());
    p->block_map_n = 0;
    p->certs_n = 0;
    if (n <= 0 || n > p->max_pkg) {
        res.message = "resident query 包数越界";
        return false;
    }
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<float> qlo(static_cast<std::size_t>(n) * 3), qhi(static_cast<std::size_t>(n) * 3);
    std::vector<float> qx(static_cast<std::size_t>(n) * kPointsPerPackage);
    std::vector<float> qy(static_cast<std::size_t>(n) * kPointsPerPackage);
    std::vector<float> qz(static_cast<std::size_t>(n) * kPointsPerPackage);
    for (int i = 0; i < n; ++i) {
        const QueryPackage &pkg = packages[static_cast<std::size_t>(i)];
        qlo[static_cast<std::size_t>(i * 3 + 0)] = pkg.q_aabb.lo[0];
        qlo[static_cast<std::size_t>(i * 3 + 1)] = pkg.q_aabb.lo[1];
        qlo[static_cast<std::size_t>(i * 3 + 2)] = pkg.q_aabb.lo[2];
        qhi[static_cast<std::size_t>(i * 3 + 0)] = pkg.q_aabb.hi[0];
        qhi[static_cast<std::size_t>(i * 3 + 1)] = pkg.q_aabb.hi[1];
        qhi[static_cast<std::size_t>(i * 3 + 2)] = pkg.q_aabb.hi[2];
        for (int k = 0; k < kPointsPerPackage; ++k) {
            qx[static_cast<std::size_t>(i * kPointsPerPackage + k)] = pkg.qx[k];
            qy[static_cast<std::size_t>(i * kPointsPerPackage + k)] = pkg.qy[k];
            qz[static_cast<std::size_t>(i * kPointsPerPackage + k)] = pkg.qz[k];
        }
    }
    try {
        AGPU_CHECK(cudaMemcpy(p->d_qlo, qlo.data(), qlo.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_qhi, qhi.data(), qhi.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_qx, qx.data(), qx.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_qy, qy.data(), qy.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_qz, qz.data(), qz.size() * sizeof(float), cudaMemcpyHostToDevice));
        std::vector<int> ident(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
            ident[static_cast<std::size_t>(i)] = i;
        }
        AGPU_CHECK(cudaMemcpy(p->d_block_to_pkg, ident.data(), ident.size() * sizeof(int), cudaMemcpyHostToDevice));
        g_query_stats.ident_h2d += 1;
        g_query_stats.ident_h2d_bytes += ident.size() * sizeof(int);
        AGPU_CHECK(cudaDeviceSynchronize());
    } catch (const std::exception &ex) {
        p->block_map_n = 0;
        p->certs_n = 0;
        res.message = ex.what();
        return false;
    }
    p->n_pkg = n;
    p->block_map_n = n;
    p->certs_n = 0;
    p->csr_ready = false;
    p->csr_leaves = 0;
    p->pass_ready = false;
    p->pass_total = 0;
    p->chunk_total = 0;
    res.n_pkg = n;
    res.upload_query_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

GpuQueryResult query_complete(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                     bool download_hits) {
    GpuQueryResult result;
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    const int n_pkg = static_cast<int>(packages.size());
    if (!res.ok || p == nullptr || n_pkg != p->n_pkg) {
        result.ok = false;
        result.message = "resident complete 输入未绑定";
        return result;
    }
    const bool use_shared_b = config.lower == LowerEvalKind::B;
    const bool use_sl = config.lower == LowerEvalKind::SL;
    const bool use_dynl = config.lower == LowerEvalKind::DYNL;
    const auto wall0 = std::chrono::steady_clock::now();
    std::uint64_t total_leaves = 0;
    p->csr_ready = false;
    p->csr_leaves = 0;
    p->pass_ready = false;
    p->pass_total = 0;
    p->chunk_total = 0;
    auto download_guard_state = [&](bool include_fill, bool include_csr) {
        result.count_values.assign(static_cast<std::size_t>(n_pkg), 0);
        result.count_guard.assign(static_cast<std::size_t>(n_pkg), GpuGuardRec{});
        AGPU_CHECK(cudaMemcpy(result.count_values.data(), p->d_counts, result.count_values.size() * sizeof(std::uint64_t),
                            cudaMemcpyDeviceToHost));
        std::vector<PkgGuard> raw_count(static_cast<std::size_t>(n_pkg));
        AGPU_CHECK(cudaMemcpy(raw_count.data(), p->d_count_guard, raw_count.size() * sizeof(PkgGuard),
                            cudaMemcpyDeviceToHost));
        for (int i = 0; i < n_pkg; ++i) {
            result.count_guard[static_cast<std::size_t>(i)].overflow = raw_count[static_cast<std::size_t>(i)].overflow;
            result.count_guard[static_cast<std::size_t>(i)].produced = raw_count[static_cast<std::size_t>(i)].produced;
        }
        if (include_fill) {
            result.fill_guard.assign(static_cast<std::size_t>(n_pkg), GpuGuardRec{});
            std::vector<PkgGuard> raw_fill(static_cast<std::size_t>(n_pkg));
            AGPU_CHECK(cudaMemcpy(raw_fill.data(), p->d_fill_guard, raw_fill.size() * sizeof(PkgGuard),
                                cudaMemcpyDeviceToHost));
            for (int i = 0; i < n_pkg; ++i) {
                result.fill_guard[static_cast<std::size_t>(i)].overflow = raw_fill[static_cast<std::size_t>(i)].overflow;
                result.fill_guard[static_cast<std::size_t>(i)].produced = raw_fill[static_cast<std::size_t>(i)].produced;
            }
        }
        if (include_csr) {
            result.csr.offsets.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
            AGPU_CHECK(cudaMemcpy(result.csr.offsets.data(), p->d_off, result.csr.offsets.size() * sizeof(std::uint64_t),
                                cudaMemcpyDeviceToHost));
            const std::uint64_t nleaf = result.csr.offsets.back();
            result.csr.leaves.resize(static_cast<std::size_t>(nleaf));
            if (nleaf > 0 && p->d_leaves) {
                AGPU_CHECK(cudaMemcpy(result.csr.leaves.data(), p->d_leaves, result.csr.leaves.size() * sizeof(std::uint32_t),
                                    cudaMemcpyDeviceToHost));
            }
        }
    };
    try {
        std::vector<float> u2(static_cast<std::size_t>(n_pkg));
        std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
        for (int i = 0; i < n_pkg; ++i) {
            u2[static_cast<std::size_t>(i)] = packages[static_cast<std::size_t>(i)].U2;
            if (config.tc_orig) {
                tc[static_cast<std::size_t>(i)] = config.tc_orig[i];
            } else {
                tc[static_cast<std::size_t>(i)] = packages[static_cast<std::size_t>(i)].witness_triangle;
            }
        }
        CudaEventPair ev_u, ev_c, ev_s, ev_f, ev_e, ev_all;
        ev_all.start();
        ev_u.start();
        AGPU_CHECK(cudaMemcpy(p->d_u2, u2.data(), u2.size() * sizeof(float), cudaMemcpyHostToDevice));
        if (use_sl || use_dynl) {
            AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
        }
        result.timing.upload_query_s = ev_u.stop_ms();
        CoopHist coop_hist{nullptr, nullptr};
        ev_c.start();
        launch_count_map(config.upper, false, p->d_nodes, p->node_count, p->root, p->leaf_begin, p->d_qlo, p->d_qhi, p->d_u2,
                         p->d_counts, p->d_count_guard, nullptr, coop_hist, nullptr, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        std::vector<PkgGuard> count_guard(static_cast<std::size_t>(n_pkg));
        AGPU_CHECK(cudaMemcpy(count_guard.data(), p->d_count_guard, count_guard.size() * sizeof(PkgGuard),
                            cudaMemcpyDeviceToHost));
        result.timing.count_s = ev_c.stop_ms();
        for (int i = 0; i < n_pkg; ++i) {
            if (count_guard[static_cast<std::size_t>(i)].overflow) {
                result.ok = false;
                result.fail_package = packages[static_cast<std::size_t>(i)].package_id;
                result.fail_stage = "count";
                result.fail_reason = "stack_overflow";
                result.message = "Count 栈溢出，已中止 Fill/Lower";
                result.stack_overflows += 1;
                result.timing.complete_event_s = ev_all.stop_ms();
                result.timing.executed_lower_count = 0;
                result.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
                if (config.export_resident_guard || config.return_csr) {
                    download_guard_state(false, false);
                }
                return result;
            }
        }
        ev_s.start();
        gpu_inclusive_to_offsets(p->d_counts, p->d_off, n_pkg, p->scan_temp, p->scan_temp_cap);
        result.timing.scan_s = ev_s.stop_ms();
        AGPU_CHECK(cudaMemcpy(&total_leaves, p->d_off + n_pkg, sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        result.scan_total_copied_bytes = sizeof(std::uint64_t);
        result.candidate_leaves_total = total_leaves;
        if (total_leaves > p->leaves_cap) {
            if (p->d_leaves) {
                dfree(p->d_leaves);
            }
            std::uint64_t grow = 0;
            p->d_leaves = dalloc<std::uint32_t>(static_cast<std::size_t>(std::max<std::uint64_t>(total_leaves, 1)), grow);
            p->leaves_cap = static_cast<std::size_t>(std::max<std::uint64_t>(total_leaves, 1));
            res.bytes += grow;
        }
        ev_f.start();
        result.fill_started = 1;
        launch_fill_map(config.upper, false, p->d_nodes, p->node_count, p->root, p->leaf_begin, p->d_qlo, p->d_qhi, p->d_u2,
                        p->d_off, p->d_leaves, p->d_fill_guard, nullptr, coop_hist, nullptr, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        if (config.inject_fill_mismatch) {
            k_inject_fill_mismatch<<<1, 1>>>(p->d_fill_guard, n_pkg);
            AGPU_CHECK(cudaGetLastError());
        }
        std::vector<std::uint64_t> offsets(static_cast<std::size_t>(n_pkg) + 1, 0);
        AGPU_CHECK(cudaMemcpy(offsets.data(), p->d_off, offsets.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        std::vector<PkgGuard> fill_guard(static_cast<std::size_t>(n_pkg));
        AGPU_CHECK(cudaMemcpy(fill_guard.data(), p->d_fill_guard, fill_guard.size() * sizeof(PkgGuard),
                            cudaMemcpyDeviceToHost));
        result.timing.fill_s = ev_f.stop_ms();
        for (int i = 0; i < n_pkg; ++i) {
            const std::uint64_t interval = offsets[static_cast<std::size_t>(i) + 1] - offsets[static_cast<std::size_t>(i)];
            if (fill_guard[static_cast<std::size_t>(i)].overflow ||
                fill_guard[static_cast<std::size_t>(i)].produced != interval) {
                result.ok = false;
                result.fail_package = packages[static_cast<std::size_t>(i)].package_id;
                result.fail_stage = "fill";
                result.fail_reason = fill_guard[static_cast<std::size_t>(i)].overflow ? "fill_overflow"
                                                                                 : "fill_produced_mismatch";
                result.message = "Fill 溢出或写入数与 CSR 区间不一致，已中止 Lower";
                result.timing.complete_event_s = ev_all.stop_ms();
                result.timing.executed_lower_count = 0;
                result.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
                if (config.export_resident_guard || config.return_csr) {
                    download_guard_state(true, true);
                }
                return result;
            }
        }
        ev_e.start();
        result.lower_started = 1;
        if (use_shared_b) {
            launch_shared(false, p->d_nodes, p->leaf_begin, p->d_off, p->d_leaves, p->g, p->d_qx, p->d_qy, p->d_qz, p->d_hits,
                          nullptr, n_pkg);
            AGPU_CHECK(cudaGetLastError());
            result.timing.eval_b_s = ev_e.stop_ms();
        } else if (use_sl || use_dynl) {
            launch_witness(false, use_dynl, false, p->d_nodes, p->leaf_begin, p->d_off, p->d_leaves, p->g, p->d_qx, p->d_qy,
                           p->d_qz, p->d_packed, p->packed_n, p->d_tc, p->d_hits, nullptr, nullptr, nullptr, nullptr, nullptr,
                           nullptr, nullptr, n_pkg, config.lower_batch_cap, nullptr, nullptr, nullptr, nullptr, nullptr,
                           config.lower_batch_warp_load);
            AGPU_CHECK(cudaGetLastError());
            if (use_dynl) {
                result.timing.eval_dynl_s = ev_e.stop_ms();
            } else {
                result.timing.eval_sl_s = ev_e.stop_ms();
            }
            result.lower_batch_cap = config.lower_batch_cap;
            result.batch_smem_geom_bytes = batch_geom_bytes(config.lower_batch_cap);
            result.batch_smem_meta_bytes = batch_meta_bytes(config.lower_batch_cap);
            result.batch_smem_total_bytes = config.lower_batch_warp_load ? witness_warp_shared_bytes()
                                                                        : witness_shared_bytes(config.lower_batch_cap);
        } else {
            result.ok = false;
            result.message = "resident complete 需要 Lower";
            result.lower_started = 0;
            return result;
        }
        AGPU_CHECK(cudaDeviceSynchronize());
        result.timing.complete_event_s = ev_all.stop_ms();
        result.timing.upper_total_s = result.timing.count_s + result.timing.scan_s + result.timing.fill_s;
        result.timing.eval_s = result.timing.eval_b_s + result.timing.eval_sl_s + result.timing.eval_dynl_s;
        result.timing.executed_lower_count = 1;
        result.timing.complete_query_s = result.timing.complete_event_s;
        result.timing.resident_lower_s = result.timing.eval_s;
        result.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        if (download_hits) {
            CudaEventPair ev_d;
            ev_d.start();
            AGPU_CHECK(cudaMemcpy(result.hits_b.data(), p->d_hits,
                                result.hits_b.size() * sizeof(ClosestHit), cudaMemcpyDeviceToHost));
            result.timing.output_sync_s = ev_d.stop_ms();
        }
        if (config.return_csr || config.export_resident_guard) {
            download_guard_state(true, true);
        }
        result.ok = true;
        p->csr_ready = true;
        p->csr_leaves = total_leaves;
        result.candidate_leaves_total = total_leaves;
    } catch (const std::exception &ex) {
        result.ok = false;
        result.message = ex.what();
        p->csr_ready = false;
    }
    result.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    result.timing.oneshot_actual_s = result.timing.wall_s;
    return result;
}

GpuQueryResult query_lower(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                  bool download_hits) {
    GpuQueryResult result;
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    const int n_pkg = static_cast<int>(packages.size());
    if (!res.ok || p == nullptr || n_pkg != p->n_pkg) {
        result.ok = false;
        result.message = "resident lower 输入未绑定";
        return result;
    }
    if (!p->csr_ready || p->d_leaves == nullptr) {
        result.ok = false;
        result.message = "resident lower 需要已驻留 CSR";
        return result;
    }
    const bool use_dynl = config.lower == LowerEvalKind::DYNL;
    const bool use_sl = config.lower == LowerEvalKind::SL;
    if (!use_sl && !use_dynl) {
        result.ok = false;
        result.message = "resident lower 需要 S-L";
        return result;
    }
    const auto wall0 = std::chrono::steady_clock::now();
    try {
        std::vector<float> u2(static_cast<std::size_t>(n_pkg));
        std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
        for (int i = 0; i < n_pkg; ++i) {
            u2[static_cast<std::size_t>(i)] = packages[static_cast<std::size_t>(i)].U2;
            if (config.tc_orig) {
                tc[static_cast<std::size_t>(i)] = config.tc_orig[i];
            } else {
                tc[static_cast<std::size_t>(i)] = packages[static_cast<std::size_t>(i)].witness_triangle;
            }
        }
        CudaEventPair ev_e, ev_all;
        ev_all.start();
        AGPU_CHECK(cudaMemcpy(p->d_u2, u2.data(), u2.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
        ev_e.start();
        result.lower_started = 1;
        const bool diag = !config.timing_only && (config.instrument || config.keep_leaf_masks || config.keep_batch_trace ||
                                                 config.keep_gpu_prefix || config.keep_prefix_snap);
        std::uint64_t *d_masks = nullptr;
        std::uint64_t *d_tb = nullptr;
        std::uint64_t *d_ret = nullptr;
        std::uint64_t *d_rej = nullptr;
        GpuLeafTrace *d_trace = nullptr;
        int *d_trace_base = nullptr;
        GpuPrefixSnap *d_prefix = nullptr;
        std::vector<int> h_trace_base;
        int n_trace = 0;
        GpuBatchPkgStats *d_bpkg = nullptr;
        GpuBatchRec *d_brec = nullptr;
        int *d_brec_base = nullptr;
        std::uint32_t *d_seq = nullptr;
        int *d_seq_base = nullptr;
        std::vector<int> h_brec_base, h_seq_base;
        int n_brec = 0, n_seq = 0;
        GpuWarpLoadRec *d_wrec = nullptr;
        int *d_wrec_count = nullptr;
        int *d_wrec_base = nullptr;
        std::vector<int> h_wrec_base;
        int n_wrec = 0;
        std::uint64_t tmp_bytes = 0;
        if (diag) {
            d_ret = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            d_rej = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            d_tb = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            AGPU_CHECK(cudaMemset(d_ret, 0, static_cast<std::size_t>(n_pkg) * sizeof(std::uint64_t)));
            AGPU_CHECK(cudaMemset(d_rej, 0, static_cast<std::size_t>(n_pkg) * sizeof(std::uint64_t)));
            AGPU_CHECK(cudaMemset(d_tb, 0, static_cast<std::size_t>(n_pkg) * sizeof(std::uint64_t)));
            if (config.keep_leaf_masks && p->csr_leaves > 0) {
                d_masks = dalloc<std::uint64_t>(static_cast<std::size_t>(p->csr_leaves), tmp_bytes);
                AGPU_CHECK(cudaMemset(d_masks, 0, static_cast<std::size_t>(p->csr_leaves) * sizeof(std::uint64_t)));
            }
            if (config.keep_gpu_prefix) {
                std::vector<std::uint64_t> off_tr(static_cast<std::size_t>(n_pkg) + 1, 0);
                AGPU_CHECK(cudaMemcpy(off_tr.data(), p->d_off, off_tr.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
                h_trace_base.assign(static_cast<std::size_t>(n_pkg), 0);
                for (int i = 0; i < n_pkg; ++i) {
                    h_trace_base[static_cast<std::size_t>(i)] = n_trace;
                    const int nleaf = static_cast<int>(off_tr[static_cast<std::size_t>(i + 1)] - off_tr[static_cast<std::size_t>(i)]);
                    n_trace += (1 + nleaf) * kPointsPerPackage;
                }
                d_trace = dalloc<GpuLeafTrace>(static_cast<std::size_t>(std::max(n_trace, 1)), tmp_bytes);
                d_trace_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                AGPU_CHECK(cudaMemcpy(d_trace_base, h_trace_base.data(), h_trace_base.size() * sizeof(int),
                                    cudaMemcpyHostToDevice));
            }
            if (config.keep_prefix_snap) {
                d_prefix = dalloc<GpuPrefixSnap>(static_cast<std::size_t>(n_pkg) * 6 * kPointsPerPackage, tmp_bytes);
                AGPU_CHECK(cudaMemset(d_prefix, 0,
                                    static_cast<std::size_t>(n_pkg) * 6 * kPointsPerPackage * sizeof(GpuPrefixSnap)));
            }
            if (batch_cap_ok(config.lower_batch_cap) && use_sl && !use_dynl) {
                d_bpkg = dalloc<GpuBatchPkgStats>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                AGPU_CHECK(cudaMemset(d_bpkg, 0, static_cast<std::size_t>(n_pkg) * sizeof(GpuBatchPkgStats)));
                if (config.keep_batch_trace) {
                    std::vector<std::uint64_t> off(static_cast<std::size_t>(n_pkg) + 1, 0);
                    AGPU_CHECK(cudaMemcpy(off.data(), p->d_off, off.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
                    std::vector<std::uint32_t> h_leaves(static_cast<std::size_t>(p->csr_leaves));
                    if (p->csr_leaves > 0) {
                        AGPU_CHECK(cudaMemcpy(h_leaves.data(), p->d_leaves, h_leaves.size() * sizeof(std::uint32_t),
                                            cudaMemcpyDeviceToHost));
                    }
                    std::vector<TreeNode> h_nodes(static_cast<std::size_t>(p->node_count));
                    AGPU_CHECK(cudaMemcpy(h_nodes.data(), p->d_nodes, h_nodes.size() * sizeof(TreeNode),
                                        cudaMemcpyDeviceToHost));
                    HostTree tmp;
                    tmp.nodes = std::move(h_nodes);
                    fill_batch_trace_bounds(tmp, p->leaf_begin, off, h_leaves, config.lower_batch_cap, h_brec_base,
                                            h_seq_base, n_brec, n_seq);
                    d_brec = dalloc<GpuBatchRec>(static_cast<std::size_t>(std::max(n_brec, 1)), tmp_bytes);
                    d_brec_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                    d_seq = dalloc<std::uint32_t>(static_cast<std::size_t>(std::max(n_seq, 1)), tmp_bytes);
                    d_seq_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                    AGPU_CHECK(cudaMemcpy(d_brec_base, h_brec_base.data(), h_brec_base.size() * sizeof(int),
                                        cudaMemcpyHostToDevice));
                    AGPU_CHECK(cudaMemcpy(d_seq_base, h_seq_base.data(), h_seq_base.size() * sizeof(int),
                                        cudaMemcpyHostToDevice));
                    if (config.lower_batch_warp_load) {
                        h_wrec_base = h_brec_base;
                        n_wrec = n_brec;
                        d_wrec = dalloc<GpuWarpLoadRec>(static_cast<std::size_t>(std::max(n_wrec, 1)), tmp_bytes);
                        d_wrec_count = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                        d_wrec_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                        AGPU_CHECK(cudaMemset(d_wrec_count, 0, static_cast<std::size_t>(n_pkg) * sizeof(int)));
                        AGPU_CHECK(cudaMemcpy(d_wrec_base, h_wrec_base.data(), h_wrec_base.size() * sizeof(int),
                                            cudaMemcpyHostToDevice));
                    }
                }
            }
        }
        launch_witness(diag, use_dynl, diag && config.keep_gpu_prefix && !config.keep_prefix_snap, p->d_nodes, p->leaf_begin,
                       p->d_off, p->d_leaves, p->g, p->d_qx, p->d_qy, p->d_qz, p->d_packed, p->packed_n, p->d_tc, p->d_hits,
                       d_tb, d_ret, d_rej, d_masks, d_trace, d_trace_base, nullptr, n_pkg, config.lower_batch_cap, d_bpkg,
                       d_brec, d_brec_base, d_seq, d_seq_base, config.lower_batch_warp_load, d_wrec, d_wrec_count,
                       d_wrec_base, d_prefix);
        AGPU_CHECK(cudaGetLastError());
        result.timing.eval_sl_s = use_dynl ? 0 : ev_e.stop_ms();
        result.timing.eval_dynl_s = use_dynl ? ev_e.stop_ms() : 0;
        AGPU_CHECK(cudaDeviceSynchronize());
        result.timing.complete_event_s = ev_all.stop_ms();
        result.timing.eval_s = result.timing.eval_sl_s + result.timing.eval_dynl_s;
        result.timing.resident_lower_s = result.timing.eval_s;
        result.timing.executed_lower_count = 1;
        result.candidate_leaves_total = p->csr_leaves;
        result.lower_batch_cap = config.lower_batch_cap;
        result.lower_batch_warp_load = config.lower_batch_warp_load;
        result.batch_smem_geom_bytes = batch_geom_bytes(config.lower_batch_cap);
        result.batch_smem_meta_bytes = batch_meta_bytes(config.lower_batch_cap);
        result.batch_smem_total_bytes = config.lower_batch_warp_load ? witness_warp_shared_bytes()
                                                                    : witness_shared_bytes(config.lower_batch_cap);
        result.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        if (download_hits) {
            AGPU_CHECK(cudaMemcpy(result.hits_b.data(), p->d_hits, result.hits_b.size() * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        if (diag) {
            if (d_masks && p->csr_leaves > 0) {
                result.leaf_masks.resize(static_cast<std::size_t>(p->csr_leaves));
                AGPU_CHECK(cudaMemcpy(result.leaf_masks.data(), d_masks, result.leaf_masks.size() * sizeof(std::uint64_t),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_ret) {
                result.retained_tris.resize(static_cast<std::size_t>(n_pkg));
                AGPU_CHECK(cudaMemcpy(result.retained_tris.data(), d_ret, result.retained_tris.size() * sizeof(std::uint64_t),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_rej) {
                result.rejected_leaves.resize(static_cast<std::size_t>(n_pkg));
                AGPU_CHECK(cudaMemcpy(result.rejected_leaves.data(), d_rej,
                                    result.rejected_leaves.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
            }
            if (d_tb) {
                result.pt_tests.resize(static_cast<std::size_t>(n_pkg));
                AGPU_CHECK(cudaMemcpy(result.pt_tests.data(), d_tb, result.pt_tests.size() * sizeof(std::uint64_t),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_trace && n_trace > 0) {
                result.gpu_prefix.resize(static_cast<std::size_t>(n_trace));
                AGPU_CHECK(cudaMemcpy(result.gpu_prefix.data(), d_trace, result.gpu_prefix.size() * sizeof(GpuLeafTrace),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_prefix) {
                result.prefix_snaps.resize(static_cast<std::size_t>(n_pkg) * 6 * kPointsPerPackage);
                AGPU_CHECK(cudaMemcpy(result.prefix_snaps.data(), d_prefix,
                                    result.prefix_snaps.size() * sizeof(GpuPrefixSnap), cudaMemcpyDeviceToHost));
            }
            if (d_bpkg) {
                result.batch_pkg.resize(static_cast<std::size_t>(n_pkg));
                AGPU_CHECK(cudaMemcpy(result.batch_pkg.data(), d_bpkg, result.batch_pkg.size() * sizeof(GpuBatchPkgStats),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_brec && n_brec > 0) {
                std::vector<GpuBatchRec> h_brec(static_cast<std::size_t>(n_brec));
                AGPU_CHECK(cudaMemcpy(h_brec.data(), d_brec, h_brec.size() * sizeof(GpuBatchRec), cudaMemcpyDeviceToHost));
                for (int pkg = 0; pkg < n_pkg; ++pkg) {
                    const int nb = result.batch_pkg[static_cast<std::size_t>(pkg)].n_batch;
                    const int base = h_brec_base[static_cast<std::size_t>(pkg)];
                    for (int b = 0; b < nb && base + b < n_brec; ++b) {
                        result.batch_recs.push_back(h_brec[static_cast<std::size_t>(base + b)]);
                    }
                }
            }
            if (d_seq && n_seq > 0) {
                result.batch_tri_offsets.assign(1, 0);
                std::vector<std::uint32_t> h_seq(static_cast<std::size_t>(n_seq));
                AGPU_CHECK(cudaMemcpy(h_seq.data(), d_seq, h_seq.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
                for (int pkg = 0; pkg < n_pkg; ++pkg) {
                    const int loaded = result.batch_pkg[static_cast<std::size_t>(pkg)].loaded_tris;
                    const int base = h_seq_base[static_cast<std::size_t>(pkg)];
                    for (int t = 0; t < loaded && base + t < n_seq; ++t) {
                        result.batch_tri_ids.push_back(h_seq[static_cast<std::size_t>(base + t)]);
                    }
                    result.batch_tri_offsets.push_back(result.batch_tri_ids.size());
                }
            }
            if (d_wrec && d_wrec_count && n_wrec > 0) {
                std::vector<int> h_count(static_cast<std::size_t>(n_pkg), 0);
                AGPU_CHECK(cudaMemcpy(h_count.data(), d_wrec_count, h_count.size() * sizeof(int), cudaMemcpyDeviceToHost));
                std::vector<GpuWarpLoadRec> h_wrec(static_cast<std::size_t>(n_wrec));
                AGPU_CHECK(cudaMemcpy(h_wrec.data(), d_wrec, h_wrec.size() * sizeof(GpuWarpLoadRec),
                                    cudaMemcpyDeviceToHost));
                for (int pkg = 0; pkg < n_pkg; ++pkg) {
                    const int nw = h_count[static_cast<std::size_t>(pkg)];
                    const int base = h_wrec_base[static_cast<std::size_t>(pkg)];
                    for (int k = 0; k < nw && base + k < n_wrec; ++k) {
                        result.warp_loads.push_back(h_wrec[static_cast<std::size_t>(base + k)]);
                    }
                }
            }
            dfree(d_masks);
            dfree(d_tb);
            dfree(d_ret);
            dfree(d_rej);
            dfree(d_trace);
            dfree(d_trace_base);
            dfree(d_prefix);
            dfree(d_bpkg);
            dfree(d_brec);
            dfree(d_brec_base);
            dfree(d_seq);
            dfree(d_seq_base);
            dfree(d_wrec);
            dfree(d_wrec_count);
            dfree(d_wrec_base);
        }
        result.ok = true;
    } catch (const std::exception &ex) {
        result.ok = false;
        result.message = ex.what();
    }
    result.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    return result;
}

GpuQueryResult query_capture_passlist(QueryResident &res, const std::vector<QueryPackage> &packages,
                                             const QueryRunConfig &config, bool download_host) {
    GpuQueryResult result;
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    const int n_pkg = static_cast<int>(packages.size());
    if (!res.ok || p == nullptr || n_pkg != p->n_pkg) {
        result.ok = false;
        result.message = "resident passlist 输入未绑定";
        return result;
    }
    if (!p->csr_ready || p->d_leaves == nullptr) {
        result.ok = false;
        result.message = "resident passlist 需要已驻留 CSR";
        return result;
    }
    try {
        std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
        for (int i = 0; i < n_pkg; ++i) {
            tc[static_cast<std::size_t>(i)] =
                config.tc_orig ? config.tc_orig[i] : packages[static_cast<std::size_t>(i)].witness_triangle;
        }
        AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
        std::uint64_t grow = 0;
        if (p->csr_leaves > p->masks_cap) {
            dfree(p->d_masks);
            p->d_masks = dalloc<std::uint64_t>(static_cast<std::size_t>(std::max<std::uint64_t>(p->csr_leaves, 1)), grow);
            p->masks_cap = static_cast<std::size_t>(std::max<std::uint64_t>(p->csr_leaves, 1));
        }
        if (p->d_masks && p->csr_leaves > 0) {
            AGPU_CHECK(cudaMemset(p->d_masks, 0, static_cast<std::size_t>(p->csr_leaves) * sizeof(std::uint64_t)));
        }
        CudaEventPair ev_vote;
        ev_vote.start();
        launch_witness(false, false, false, p->d_nodes, p->leaf_begin, p->d_off, p->d_leaves, p->g, p->d_qx, p->d_qy,
                       p->d_qz, p->d_packed, p->packed_n, p->d_tc, p->d_hits, nullptr, nullptr, nullptr, p->d_masks,
                       nullptr, nullptr, nullptr, n_pkg, 0);
        AGPU_CHECK(cudaGetLastError());
        result.pass_vote_s = ev_vote.stop_ms();
        result.timing.eval_sl_s = result.pass_vote_s;
        if (!p->d_pass_counts) {
            p->d_pass_counts = dalloc<std::uint64_t>(static_cast<std::size_t>(p->max_pkg), grow);
            p->d_pass_off = dalloc<std::uint64_t>(static_cast<std::size_t>(p->max_pkg) + 1, grow);
            p->d_chunk_counts = dalloc<std::uint64_t>(static_cast<std::size_t>(p->max_pkg), grow);
            p->d_chunk_off = dalloc<std::uint64_t>(static_cast<std::size_t>(p->max_pkg) + 1, grow);
        }
        const int grid = (n_pkg + 63) / 64;
        CudaEventPair ev_compact;
        ev_compact.start();
        k_pass_count<<<grid, 64>>>(p->d_off, p->d_masks, p->d_pass_counts, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        gpu_inclusive_to_offsets(p->d_pass_counts, p->d_pass_off, n_pkg, p->scan_temp, p->scan_temp_cap);
        AGPU_CHECK(cudaMemcpy(&p->pass_total, p->d_pass_off + n_pkg, sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        if (p->pass_total > p->pass_cap) {
            dfree(p->d_pass_csr);
            dfree(p->d_pass_leaf);
            dfree(p->d_pass_ntri);
            const std::size_t cap = static_cast<std::size_t>(std::max<std::uint64_t>(p->pass_total, 1));
            p->d_pass_csr = dalloc<int>(cap, grow);
            p->d_pass_leaf = dalloc<std::uint32_t>(cap, grow);
            p->d_pass_ntri = dalloc<int>(cap, grow);
            p->pass_cap = cap;
        }
        k_pass_fill<<<grid, 64>>>(p->d_off, p->d_leaves, p->d_masks, p->d_nodes, p->leaf_begin, p->d_pass_off, p->d_pass_csr,
                                  p->d_pass_leaf, p->d_pass_ntri, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        k_chunk_count<<<grid, 64>>>(p->d_pass_off, p->d_pass_ntri, p->d_chunk_counts, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        gpu_inclusive_to_offsets(p->d_chunk_counts, p->d_chunk_off, n_pkg, p->scan_temp, p->scan_temp_cap);
        AGPU_CHECK(cudaMemcpy(&p->chunk_total, p->d_chunk_off + n_pkg, sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        if (p->chunk_total > p->chunk_cap) {
            dfree(p->d_chunks);
            const std::size_t cap = static_cast<std::size_t>(std::max<std::uint64_t>(p->chunk_total, 1));
            p->d_chunks = dalloc<PassChunk>(cap, grow);
            p->chunk_cap = cap;
        }
        k_chunk_fill<<<grid, 64>>>(p->d_pass_off, p->d_pass_csr, p->d_pass_leaf, p->d_pass_ntri, p->d_chunk_off, p->d_chunks,
                                   n_pkg);
        AGPU_CHECK(cudaGetLastError());
        result.pass_compact_s = ev_compact.stop_ms();
        result.timing.scan_s = result.pass_compact_s;
        p->pass_ready = true;
        result.ok = true;
        result.candidate_leaves_total = p->csr_leaves;
        result.pass_offsets.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
        AGPU_CHECK(cudaMemcpy(result.pass_offsets.data(), p->d_pass_off, result.pass_offsets.size() * sizeof(std::uint64_t),
                            cudaMemcpyDeviceToHost));
        if (download_host) {
            CudaEventPair ev_xfer;
            ev_xfer.start();
            result.leaf_masks.resize(static_cast<std::size_t>(p->csr_leaves));
            if (p->csr_leaves > 0) {
                AGPU_CHECK(cudaMemcpy(result.leaf_masks.data(), p->d_masks, result.leaf_masks.size() * sizeof(std::uint64_t),
                                    cudaMemcpyDeviceToHost));
            }
            result.csr.offsets.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
            AGPU_CHECK(cudaMemcpy(result.csr.offsets.data(), p->d_off, result.csr.offsets.size() * sizeof(std::uint64_t),
                                cudaMemcpyDeviceToHost));
            result.csr.leaves.resize(static_cast<std::size_t>(p->csr_leaves));
            if (p->csr_leaves > 0) {
                AGPU_CHECK(cudaMemcpy(result.csr.leaves.data(), p->d_leaves, result.csr.leaves.size() * sizeof(std::uint32_t),
                                    cudaMemcpyDeviceToHost));
            }
            std::vector<int> h_csr(static_cast<std::size_t>(p->pass_total));
            std::vector<std::uint32_t> h_leaf(static_cast<std::size_t>(p->pass_total));
            std::vector<int> h_ntri(static_cast<std::size_t>(p->pass_total));
            if (p->pass_total > 0) {
                AGPU_CHECK(cudaMemcpy(h_csr.data(), p->d_pass_csr, h_csr.size() * sizeof(int), cudaMemcpyDeviceToHost));
                AGPU_CHECK(cudaMemcpy(h_leaf.data(), p->d_pass_leaf, h_leaf.size() * sizeof(std::uint32_t),
                                    cudaMemcpyDeviceToHost));
                AGPU_CHECK(cudaMemcpy(h_ntri.data(), p->d_pass_ntri, h_ntri.size() * sizeof(int), cudaMemcpyDeviceToHost));
            }
            for (int pkg = 0; pkg < n_pkg; ++pkg) {
                const std::uint64_t b = result.pass_offsets[static_cast<std::size_t>(pkg)];
                const std::uint64_t e = result.pass_offsets[static_cast<std::size_t>(pkg + 1)];
                for (std::uint64_t i = b; i < e; ++i) {
                    GpuPassLeaf rec{};
                    rec.package_index = pkg;
                    rec.pass_index = static_cast<int>(i - b);
                    rec.source_csr = h_csr[static_cast<std::size_t>(i)];
                    rec.leaf_id = h_leaf[static_cast<std::size_t>(i)];
                    rec.n_tri = h_ntri[static_cast<std::size_t>(i)];
                    result.pass_leaves.push_back(rec);
                }
            }
            result.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
            AGPU_CHECK(
                cudaMemcpy(result.hits_b.data(), p->d_hits, result.hits_b.size() * sizeof(ClosestHit), cudaMemcpyDeviceToHost));
            result.pass_transfer_s = ev_xfer.stop_ms();
            result.timing.output_sync_s = result.pass_transfer_s;
        }
    } catch (const std::exception &ex) {
        result.ok = false;
        result.message = ex.what();
        p->pass_ready = false;
    }
    return result;
}

bool query_prepare_vote_batch64(QueryResident &res) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        res.message = "resident 未建立";
        return false;
    }
    if (!p->csr_ready) {
        res.message = "prepare vote batch64 需要已驻留 CSR";
        return false;
    }
    try {
        std::uint64_t grow = 0;
        const std::size_t need = static_cast<std::size_t>(std::max<std::uint64_t>(p->csr_leaves, 1));
        if (p->csr_leaves > p->masks_cap) {
            dfree(p->d_masks);
            p->d_masks = dalloc<std::uint64_t>(need, grow);
            p->masks_cap = need;
        }
        if (!p->d_pass_counts) {
            p->d_pass_counts = dalloc<std::uint64_t>(static_cast<std::size_t>(p->max_pkg), grow);
            p->d_pass_off = dalloc<std::uint64_t>(static_cast<std::size_t>(p->max_pkg) + 1, grow);
        }
        if (p->csr_leaves > p->pass_cap || p->d_pass_csr == nullptr) {
            dfree(p->d_pass_csr);
            dfree(p->d_pass_leaf);
            dfree(p->d_pass_ntri);
            p->d_pass_csr = dalloc<int>(need, grow);
            p->d_pass_leaf = dalloc<std::uint32_t>(need, grow);
            p->d_pass_ntri = dalloc<int>(need, grow);
            p->pass_cap = need;
        }
        res.bytes += grow;
        return true;
    } catch (const std::exception &ex) {
        res.message = ex.what();
        return false;
    }
}

GpuQueryResult query_vote_batch64(QueryResident &res, const std::vector<QueryPackage> &packages,
                                         const QueryRunConfig &config, bool download_hits, bool stage_timing) {
    GpuQueryResult result;
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    const int n_pkg = static_cast<int>(packages.size());
    if (!res.ok || p == nullptr || n_pkg != p->n_pkg) {
        result.ok = false;
        result.message = "resident vote batch64 输入未绑定";
        return result;
    }
    if (!p->csr_ready || p->d_leaves == nullptr) {
        result.ok = false;
        result.message = "resident vote batch64 需要已驻留 CSR";
        return result;
    }
    const auto wall0 = std::chrono::steady_clock::now();
    try {
        std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
        for (int i = 0; i < n_pkg; ++i) {
            tc[static_cast<std::size_t>(i)] =
                config.tc_orig ? config.tc_orig[i] : packages[static_cast<std::size_t>(i)].witness_triangle;
        }
        AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
        if (!query_prepare_vote_batch64(res)) {
            result.ok = false;
            result.message = res.message;
            return result;
        }
        const bool diag = !config.timing_only && (config.instrument || config.keep_leaf_masks || config.keep_batch_trace);
        std::uint64_t tmp_bytes = 0;
        std::uint64_t *d_init = nullptr;
        std::uint64_t *d_tb = nullptr;
        std::uint64_t *d_ret = nullptr;
        GpuBatchPkgStats *d_bpkg = nullptr;
        GpuBatchRec *d_brec = nullptr;
        int *d_brec_base = nullptr;
        std::uint32_t *d_seq = nullptr;
        int *d_seq_base = nullptr;
        std::vector<int> h_brec_base, h_seq_base;
        int n_brec = 0, n_seq = 0;
        if (diag) {
            d_init = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            d_tb = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            d_ret = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            AGPU_CHECK(cudaMemset(d_init, 0, static_cast<std::size_t>(n_pkg) * sizeof(std::uint64_t)));
            AGPU_CHECK(cudaMemset(d_tb, 0, static_cast<std::size_t>(n_pkg) * sizeof(std::uint64_t)));
            AGPU_CHECK(cudaMemset(d_ret, 0, static_cast<std::size_t>(n_pkg) * sizeof(std::uint64_t)));
            d_bpkg = dalloc<GpuBatchPkgStats>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            AGPU_CHECK(cudaMemset(d_bpkg, 0, static_cast<std::size_t>(n_pkg) * sizeof(GpuBatchPkgStats)));
            if (config.keep_batch_trace) {
                std::vector<std::uint64_t> off(static_cast<std::size_t>(n_pkg) + 1, 0);
                AGPU_CHECK(cudaMemcpy(off.data(), p->d_off, off.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
                std::vector<std::uint32_t> h_leaves(static_cast<std::size_t>(p->csr_leaves));
                if (p->csr_leaves > 0) {
                    AGPU_CHECK(cudaMemcpy(h_leaves.data(), p->d_leaves, h_leaves.size() * sizeof(std::uint32_t),
                                        cudaMemcpyDeviceToHost));
                }
                std::vector<TreeNode> h_nodes(static_cast<std::size_t>(p->node_count));
                AGPU_CHECK(cudaMemcpy(h_nodes.data(), p->d_nodes, h_nodes.size() * sizeof(TreeNode), cudaMemcpyDeviceToHost));
                HostTree tmp;
                tmp.nodes = std::move(h_nodes);
                fill_batch_trace_bounds(tmp, p->leaf_begin, off, h_leaves, 64, h_brec_base, h_seq_base, n_brec, n_seq);
                d_brec = dalloc<GpuBatchRec>(static_cast<std::size_t>(std::max(n_brec, 1)), tmp_bytes);
                d_brec_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                d_seq = dalloc<std::uint32_t>(static_cast<std::size_t>(std::max(n_seq, 1)), tmp_bytes);
                d_seq_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                AGPU_CHECK(cudaMemcpy(d_brec_base, h_brec_base.data(), h_brec_base.size() * sizeof(int),
                                    cudaMemcpyHostToDevice));
                AGPU_CHECK(cudaMemcpy(d_seq_base, h_seq_base.data(), h_seq_base.size() * sizeof(int),
                                    cudaMemcpyHostToDevice));
            }
        }
        result.lower_started = 1;
        cudaEvent_t ev0{}, ev1{}, ev2{}, ev3{};
        AGPU_CHECK(cudaEventCreate(&ev0));
        AGPU_CHECK(cudaEventCreate(&ev1));
        AGPU_CHECK(cudaEventCreate(&ev2));
        AGPU_CHECK(cudaEventCreate(&ev3));
        AGPU_CHECK(cudaEventRecord(ev0));
        launch_vote_static(diag, p->d_nodes, p->leaf_begin, p->d_off, p->d_leaves, p->g, p->d_qx, p->d_qy, p->d_qz,
                           p->d_packed, p->packed_n, p->d_tc, p->d_hits, p->d_masks, d_init, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        AGPU_CHECK(cudaEventRecord(ev1));
        const int grid = (n_pkg + 63) / 64;
        k_pass_count<<<grid, 64>>>(p->d_off, p->d_masks, p->d_pass_counts, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        gpu_inclusive_to_offsets(p->d_pass_counts, p->d_pass_off, n_pkg, p->scan_temp, p->scan_temp_cap);
        k_pass_fill<<<grid, 64>>>(p->d_off, p->d_leaves, p->d_masks, p->d_nodes, p->leaf_begin, p->d_pass_off, p->d_pass_csr,
                                  p->d_pass_leaf, p->d_pass_ntri, n_pkg);
        AGPU_CHECK(cudaGetLastError());
        AGPU_CHECK(cudaEventRecord(ev2));
        launch_batch64_compute(diag, p->d_nodes, p->leaf_begin, p->d_pass_off, p->d_pass_leaf, p->d_pass_ntri, p->g, p->d_qx,
                               p->d_qy, p->d_qz, p->d_hits, d_tb, d_ret, d_bpkg, d_brec, d_brec_base, d_seq, d_seq_base,
                               n_pkg);
        AGPU_CHECK(cudaGetLastError());
        AGPU_CHECK(cudaEventRecord(ev3));
        AGPU_CHECK(cudaEventSynchronize(ev3));
        float ms01 = 0, ms12 = 0, ms23 = 0, ms03 = 0;
        AGPU_CHECK(cudaEventElapsedTime(&ms01, ev0, ev1));
        AGPU_CHECK(cudaEventElapsedTime(&ms12, ev1, ev2));
        AGPU_CHECK(cudaEventElapsedTime(&ms23, ev2, ev3));
        AGPU_CHECK(cudaEventElapsedTime(&ms03, ev0, ev3));
        result.vote_ms = static_cast<double>(ms01);
        result.compact_ms = static_cast<double>(ms12);
        result.batch64_compute_ms = static_cast<double>(ms23);
        result.lower_total_ms = static_cast<double>(ms03);
        result.pass_vote_s = result.vote_ms * 1e-3;
        result.pass_compact_s = result.compact_ms * 1e-3;
        result.timing.resident_lower_s = result.lower_total_ms * 1e-3;
        result.timing.eval_sl_s = result.timing.resident_lower_s;
        result.timing.eval_s = result.timing.resident_lower_s;
        result.timing.complete_event_s = result.timing.resident_lower_s;
        result.timing.executed_lower_count = 1;
        cudaEventDestroy(ev0);
        cudaEventDestroy(ev1);
        cudaEventDestroy(ev2);
        cudaEventDestroy(ev3);
        (void)stage_timing;
        p->pass_ready = true;
        if (!config.timing_only) {
            AGPU_CHECK(cudaMemcpy(&p->pass_total, p->d_pass_off + n_pkg, sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        }
        result.candidate_leaves_total = p->csr_leaves;
        result.lower_batch_cap = 64;
        result.batch_smem_geom_bytes = batch_geom_bytes(64);
        result.batch_smem_meta_bytes = batch_meta_bytes(64);
        result.batch_smem_total_bytes = witness_shared_bytes(64);
        result.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        if (download_hits) {
            AGPU_CHECK(cudaMemcpy(result.hits_b.data(), p->d_hits, result.hits_b.size() * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        if (diag) {
            if (p->d_masks && p->csr_leaves > 0) {
                result.leaf_masks.resize(static_cast<std::size_t>(p->csr_leaves));
                AGPU_CHECK(cudaMemcpy(result.leaf_masks.data(), p->d_masks, result.leaf_masks.size() * sizeof(std::uint64_t),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_ret) {
                result.retained_tris.resize(static_cast<std::size_t>(n_pkg));
                AGPU_CHECK(cudaMemcpy(result.retained_tris.data(), d_ret, result.retained_tris.size() * sizeof(std::uint64_t),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_tb) {
                result.pt_tests.resize(static_cast<std::size_t>(n_pkg));
                AGPU_CHECK(cudaMemcpy(result.pt_tests.data(), d_tb, result.pt_tests.size() * sizeof(std::uint64_t),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_init) {
                std::vector<std::uint64_t> init(static_cast<std::size_t>(n_pkg), 0);
                AGPU_CHECK(cudaMemcpy(init.data(), d_init, init.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
                result.vote_init_pt_tests = 0;
                for (auto v : init) {
                    result.vote_init_pt_tests += v;
                }
            }
            result.pass_offsets.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
            AGPU_CHECK(cudaMemcpy(result.pass_offsets.data(), p->d_pass_off, result.pass_offsets.size() * sizeof(std::uint64_t),
                                cudaMemcpyDeviceToHost));
            result.csr.offsets.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
            AGPU_CHECK(cudaMemcpy(result.csr.offsets.data(), p->d_off, result.csr.offsets.size() * sizeof(std::uint64_t),
                                cudaMemcpyDeviceToHost));
            result.csr.leaves.resize(static_cast<std::size_t>(p->csr_leaves));
            if (p->csr_leaves > 0) {
                AGPU_CHECK(cudaMemcpy(result.csr.leaves.data(), p->d_leaves, result.csr.leaves.size() * sizeof(std::uint32_t),
                                    cudaMemcpyDeviceToHost));
            }
            std::vector<int> h_csr(static_cast<std::size_t>(p->pass_total));
            std::vector<std::uint32_t> h_leaf(static_cast<std::size_t>(p->pass_total));
            std::vector<int> h_ntri(static_cast<std::size_t>(p->pass_total));
            if (p->pass_total > 0) {
                AGPU_CHECK(cudaMemcpy(h_csr.data(), p->d_pass_csr, h_csr.size() * sizeof(int), cudaMemcpyDeviceToHost));
                AGPU_CHECK(cudaMemcpy(h_leaf.data(), p->d_pass_leaf, h_leaf.size() * sizeof(std::uint32_t),
                                    cudaMemcpyDeviceToHost));
                AGPU_CHECK(cudaMemcpy(h_ntri.data(), p->d_pass_ntri, h_ntri.size() * sizeof(int), cudaMemcpyDeviceToHost));
            }
            for (int pkg = 0; pkg < n_pkg; ++pkg) {
                const std::uint64_t b = result.pass_offsets[static_cast<std::size_t>(pkg)];
                const std::uint64_t e = result.pass_offsets[static_cast<std::size_t>(pkg + 1)];
                for (std::uint64_t i = b; i < e; ++i) {
                    GpuPassLeaf rec{};
                    rec.package_index = pkg;
                    rec.pass_index = static_cast<int>(i - b);
                    rec.source_csr = h_csr[static_cast<std::size_t>(i)];
                    rec.leaf_id = h_leaf[static_cast<std::size_t>(i)];
                    rec.n_tri = h_ntri[static_cast<std::size_t>(i)];
                    result.pass_leaves.push_back(rec);
                }
            }
            if (d_bpkg) {
                result.batch_pkg.resize(static_cast<std::size_t>(n_pkg));
                AGPU_CHECK(cudaMemcpy(result.batch_pkg.data(), d_bpkg, result.batch_pkg.size() * sizeof(GpuBatchPkgStats),
                                    cudaMemcpyDeviceToHost));
            }
            if (d_brec && n_brec > 0) {
                std::vector<GpuBatchRec> h_brec(static_cast<std::size_t>(n_brec));
                AGPU_CHECK(cudaMemcpy(h_brec.data(), d_brec, h_brec.size() * sizeof(GpuBatchRec), cudaMemcpyDeviceToHost));
                for (int pkg = 0; pkg < n_pkg; ++pkg) {
                    const int nb = result.batch_pkg[static_cast<std::size_t>(pkg)].n_batch;
                    const int base = h_brec_base[static_cast<std::size_t>(pkg)];
                    for (int b = 0; b < nb && base + b < n_brec; ++b) {
                        result.batch_recs.push_back(h_brec[static_cast<std::size_t>(base + b)]);
                    }
                }
            }
            if (d_seq && n_seq > 0) {
                result.batch_tri_offsets.assign(1, 0);
                std::vector<std::uint32_t> h_seq(static_cast<std::size_t>(n_seq));
                AGPU_CHECK(cudaMemcpy(h_seq.data(), d_seq, h_seq.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
                for (int pkg = 0; pkg < n_pkg; ++pkg) {
                    const int loaded = result.batch_pkg[static_cast<std::size_t>(pkg)].loaded_tris;
                    const int base = h_seq_base[static_cast<std::size_t>(pkg)];
                    for (int t = 0; t < loaded && base + t < n_seq; ++t) {
                        result.batch_tri_ids.push_back(h_seq[static_cast<std::size_t>(base + t)]);
                    }
                    result.batch_tri_offsets.push_back(result.batch_tri_ids.size());
                }
            }
            dfree(d_init);
            dfree(d_tb);
            dfree(d_ret);
            dfree(d_bpkg);
            dfree(d_brec);
            dfree(d_brec_base);
            dfree(d_seq);
            dfree(d_seq_base);
        }
        result.ok = true;
    } catch (const std::exception &ex) {
        result.ok = false;
        result.message = ex.what();
    }
    result.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    return result;
}

GpuQueryResult query_replay(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                   bool double_buffer, bool download_hits) {
    return query_replay(res, packages, config, double_buffer ? ReplayPath::Dbuf96 : ReplayPath::Serial,
                                  download_hits);
}

GpuQueryResult query_replay(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                   ReplayPath path, bool download_hits) {
    GpuQueryResult result;
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    const int n_pkg = static_cast<int>(packages.size());
    if (!res.ok || p == nullptr || n_pkg != p->n_pkg) {
        result.ok = false;
        result.message = "resident replay 输入未绑定";
        return result;
    }
    if (!p->pass_ready || p->d_chunk_off == nullptr) {
        result.ok = false;
        result.message = "resident replay 需要已驻留通过列表";
        return result;
    }
    try {
        std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
        for (int i = 0; i < n_pkg; ++i) {
            tc[static_cast<std::size_t>(i)] =
                config.tc_orig ? config.tc_orig[i] : packages[static_cast<std::size_t>(i)].witness_triangle;
        }
        AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
        const bool diag = !config.timing_only && (config.instrument || config.keep_replay_trace || config.keep_dbuf_stamp);
        std::uint64_t tmp_bytes = 0;
        std::uint64_t *d_tb = nullptr;
        std::uint64_t *d_ret = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), tmp_bytes);
        AGPU_CHECK(cudaMemset(d_ret, 0, static_cast<std::size_t>(n_pkg) * sizeof(std::uint64_t)));
        GpuReplayTrace *d_trace = nullptr;
        int *d_trace_base = nullptr;
        std::uint32_t *d_seq = nullptr;
        int *d_seq_base = nullptr;
        GpuDbufStamp *d_stamps = nullptr;
        int *d_stamp_base = nullptr;
        std::vector<int> h_trace_base, h_seq_base, h_stamp_base;
        int n_trace = 0, n_seq = 0, n_stamp = 0;
        std::vector<std::uint64_t> chunk_off(static_cast<std::size_t>(n_pkg) + 1, 0);
        AGPU_CHECK(cudaMemcpy(chunk_off.data(), p->d_chunk_off, chunk_off.size() * sizeof(std::uint64_t),
                            cudaMemcpyDeviceToHost));
        if (diag) {
            d_tb = dalloc<std::uint64_t>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            h_trace_base.assign(static_cast<std::size_t>(n_pkg), 0);
            h_seq_base.assign(static_cast<std::size_t>(n_pkg), 0);
            h_stamp_base.assign(static_cast<std::size_t>(n_pkg), 0);
            std::vector<PassChunk> h_chunks(static_cast<std::size_t>(p->chunk_total));
            if (p->chunk_total > 0) {
                AGPU_CHECK(cudaMemcpy(h_chunks.data(), p->d_chunks, h_chunks.size() * sizeof(PassChunk),
                                    cudaMemcpyDeviceToHost));
            }
            for (int pkg = 0; pkg < n_pkg; ++pkg) {
                h_trace_base[static_cast<std::size_t>(pkg)] = n_trace;
                h_seq_base[static_cast<std::size_t>(pkg)] = n_seq;
                h_stamp_base[static_cast<std::size_t>(pkg)] = n_stamp;
                const int nc = static_cast<int>(chunk_off[static_cast<std::size_t>(pkg + 1)] -
                                                chunk_off[static_cast<std::size_t>(pkg)]);
                n_trace += nc;
                n_stamp += nc * ((path == ReplayPath::Dbuf64) ? 4 : 3);
                for (std::uint64_t i = chunk_off[static_cast<std::size_t>(pkg)];
                     i < chunk_off[static_cast<std::size_t>(pkg + 1)]; ++i) {
                    n_seq += h_chunks[static_cast<std::size_t>(i)].n_tri;
                }
            }
            d_trace = dalloc<GpuReplayTrace>(static_cast<std::size_t>(std::max(n_trace, 1)), tmp_bytes);
            d_trace_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            d_seq = dalloc<std::uint32_t>(static_cast<std::size_t>(std::max(n_seq, 1)), tmp_bytes);
            d_seq_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
            AGPU_CHECK(cudaMemcpy(d_trace_base, h_trace_base.data(), h_trace_base.size() * sizeof(int),
                                cudaMemcpyHostToDevice));
            AGPU_CHECK(cudaMemcpy(d_seq_base, h_seq_base.data(), h_seq_base.size() * sizeof(int), cudaMemcpyHostToDevice));
            if (path != ReplayPath::Serial && config.keep_dbuf_stamp) {
                d_stamps = dalloc<GpuDbufStamp>(static_cast<std::size_t>(std::max(n_stamp, 1)), tmp_bytes);
                d_stamp_base = dalloc<int>(static_cast<std::size_t>(n_pkg), tmp_bytes);
                AGPU_CHECK(cudaMemset(d_stamps, 0, static_cast<std::size_t>(std::max(n_stamp, 1)) * sizeof(GpuDbufStamp)));
                AGPU_CHECK(cudaMemcpy(d_stamp_base, h_stamp_base.data(), h_stamp_base.size() * sizeof(int),
                                    cudaMemcpyHostToDevice));
            }
        }
        CudaEventPair ev;
        ev.start();
        result.lower_started = 1;
        if (path == ReplayPath::Dbuf64) {
            if (diag) {
                k_replay_dbuf64<true><<<n_pkg, 64>>>(
                    p->d_nodes, p->leaf_begin, p->d_chunk_off, p->d_chunks, p->g.v0x, p->g.v0y, p->g.v0z, p->g.v1x,
                    p->g.v1y, p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed,
                    p->packed_n, p->d_tc, p->d_hits, d_tb, d_ret, d_trace, d_trace_base, d_seq, d_seq_base, d_stamps,
                    d_stamp_base, n_pkg);
            } else {
                k_replay_dbuf64<false><<<n_pkg, 64>>>(
                    p->d_nodes, p->leaf_begin, p->d_chunk_off, p->d_chunks, p->g.v0x, p->g.v0y, p->g.v0z, p->g.v1x,
                    p->g.v1y, p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed,
                    p->packed_n, p->d_tc, p->d_hits, nullptr, d_ret, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                    n_pkg);
            }
        } else if (path == ReplayPath::Dbuf96) {
            if (diag) {
                k_replay_dbuf<true><<<n_pkg, 96>>>(
                    p->d_nodes, p->leaf_begin, p->d_chunk_off, p->d_chunks, p->g.v0x, p->g.v0y, p->g.v0z, p->g.v1x,
                    p->g.v1y, p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed,
                    p->packed_n, p->d_tc, p->d_hits, d_tb, d_ret, d_trace, d_trace_base, d_seq, d_seq_base, d_stamps,
                    d_stamp_base, n_pkg);
            } else {
                k_replay_dbuf<false><<<n_pkg, 96>>>(
                    p->d_nodes, p->leaf_begin, p->d_chunk_off, p->d_chunks, p->g.v0x, p->g.v0y, p->g.v0z, p->g.v1x,
                    p->g.v1y, p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed,
                    p->packed_n, p->d_tc, p->d_hits, nullptr, d_ret, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                    n_pkg);
            }
        } else if (diag) {
            k_replay_serial<true><<<n_pkg, kPointsPerPackage>>>(
                p->d_nodes, p->leaf_begin, p->d_chunk_off, p->d_chunks, p->g.v0x, p->g.v0y, p->g.v0z, p->g.v1x, p->g.v1y,
                p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed, p->packed_n,
                p->d_tc, p->d_hits, d_tb, d_ret, d_trace, d_trace_base, d_seq, d_seq_base, n_pkg);
        } else {
            k_replay_serial<false><<<n_pkg, kPointsPerPackage>>>(
                p->d_nodes, p->leaf_begin, p->d_chunk_off, p->d_chunks, p->g.v0x, p->g.v0y, p->g.v0z, p->g.v1x, p->g.v1y,
                p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed, p->packed_n,
                p->d_tc, p->d_hits, nullptr, d_ret, nullptr, nullptr, nullptr, nullptr, n_pkg);
        }
        AGPU_CHECK(cudaGetLastError());
        result.timing.eval_sl_s = ev.stop_ms();
        AGPU_CHECK(cudaDeviceSynchronize());
        result.timing.resident_lower_s = result.timing.eval_sl_s;
        result.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        if (download_hits) {
            AGPU_CHECK(cudaMemcpy(result.hits_b.data(), p->d_hits, result.hits_b.size() * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        result.retained_tris.resize(static_cast<std::size_t>(n_pkg));
        AGPU_CHECK(cudaMemcpy(result.retained_tris.data(), d_ret, result.retained_tris.size() * sizeof(std::uint64_t),
                            cudaMemcpyDeviceToHost));
        if (diag) {
            std::vector<std::uint64_t> tests(static_cast<std::size_t>(n_pkg), 0);
            AGPU_CHECK(cudaMemcpy(tests.data(), d_tb, tests.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
            result.workloads.resize(static_cast<std::size_t>(n_pkg));
            for (int pkg = 0; pkg < n_pkg; ++pkg) {
                result.workloads[static_cast<std::size_t>(pkg)].actual_pt_tests_b = tests[static_cast<std::size_t>(pkg)];
            }
            if (n_trace > 0) {
                std::vector<GpuReplayTrace> h_trace(static_cast<std::size_t>(n_trace));
                AGPU_CHECK(cudaMemcpy(h_trace.data(), d_trace, h_trace.size() * sizeof(GpuReplayTrace),
                                    cudaMemcpyDeviceToHost));
                result.replay_traces = std::move(h_trace);
            }
            result.replay_tri_offsets.assign(1, 0);
            if (n_seq > 0) {
                std::vector<std::uint32_t> h_seq(static_cast<std::size_t>(n_seq));
                AGPU_CHECK(cudaMemcpy(h_seq.data(), d_seq, h_seq.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
                for (int pkg = 0; pkg < n_pkg; ++pkg) {
                    const int loaded = static_cast<int>(result.retained_tris[static_cast<std::size_t>(pkg)]);
                    const int base = h_seq_base[static_cast<std::size_t>(pkg)];
                    for (int t = 0; t < loaded && base + t < n_seq; ++t) {
                        result.replay_tri_ids.push_back(h_seq[static_cast<std::size_t>(base + t)]);
                    }
                    result.replay_tri_offsets.push_back(result.replay_tri_ids.size());
                }
            } else {
                for (int pkg = 0; pkg < n_pkg; ++pkg) {
                    result.replay_tri_offsets.push_back(0);
                }
            }
            if (d_stamps && n_stamp > 0) {
                result.dbuf_stamps.resize(static_cast<std::size_t>(n_stamp));
                AGPU_CHECK(cudaMemcpy(result.dbuf_stamps.data(), d_stamps,
                                    result.dbuf_stamps.size() * sizeof(GpuDbufStamp), cudaMemcpyDeviceToHost));
            }
            dfree(d_tb);
            dfree(d_trace);
            dfree(d_trace_base);
            dfree(d_seq);
            dfree(d_seq_base);
            dfree(d_stamps);
            dfree(d_stamp_base);
        }
        dfree(d_ret);
        result.batch_smem_total_bytes = (path == ReplayPath::Dbuf64)   ? replay_dbuf64_shared_bytes()
                                        : (path == ReplayPath::Dbuf96) ? replay_dbuf_shared_bytes()
                                                                         : replay_serial_shared_bytes();
        result.ok = true;
    } catch (const std::exception &ex) {
        result.ok = false;
        result.message = ex.what();
    }
    return result;
}

bool query_fetch(QueryResident &res, GpuQueryResult &out, bool download_csr) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr || p->n_pkg <= 0) {
        out.ok = false;
        out.message = "resident fetch 未绑定";
        return false;
    }
    try {
        out.hits_b.resize(static_cast<std::size_t>(p->n_pkg) * kPointsPerPackage);
        AGPU_CHECK(cudaMemcpy(out.hits_b.data(), p->d_hits, out.hits_b.size() * sizeof(ClosestHit), cudaMemcpyDeviceToHost));
        if (download_csr) {
            out.csr.offsets.assign(static_cast<std::size_t>(p->n_pkg) + 1, 0);
            AGPU_CHECK(cudaMemcpy(out.csr.offsets.data(), p->d_off, out.csr.offsets.size() * sizeof(std::uint64_t),
                                cudaMemcpyDeviceToHost));
            const std::uint64_t total = out.csr.offsets.back();
            out.csr.leaves.resize(static_cast<std::size_t>(total));
            out.candidate_leaves_total = total;
            if (total > 0) {
                AGPU_CHECK(cudaMemcpy(out.csr.leaves.data(), p->d_leaves, out.csr.leaves.size() * sizeof(std::uint32_t),
                                    cudaMemcpyDeviceToHost));
            }
        }
        out.ok = true;
        return true;
    } catch (const std::exception &ex) {
        out.ok = false;
        out.message = ex.what();
        return false;
    }
}

bool query_reverse_csr(QueryResident &res) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr || !p->csr_ready || p->d_leaves == nullptr) {
        return false;
    }
    try {
        std::vector<std::uint64_t> off(static_cast<std::size_t>(p->n_pkg) + 1, 0);
        AGPU_CHECK(cudaMemcpy(off.data(), p->d_off, off.size() * sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
        std::vector<std::uint32_t> leaves(static_cast<std::size_t>(p->csr_leaves));
        if (p->csr_leaves > 0) {
            AGPU_CHECK(cudaMemcpy(leaves.data(), p->d_leaves, leaves.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
        }
        for (int i = 0; i < p->n_pkg; ++i) {
            const auto b = static_cast<std::size_t>(off[static_cast<std::size_t>(i)]);
            const auto e = static_cast<std::size_t>(off[static_cast<std::size_t>(i + 1)]);
            if (e > b) {
                std::reverse(leaves.begin() + static_cast<std::ptrdiff_t>(b), leaves.begin() + static_cast<std::ptrdiff_t>(e));
            }
        }
        if (p->csr_leaves > 0) {
            AGPU_CHECK(cudaMemcpy(p->d_leaves, leaves.data(), leaves.size() * sizeof(std::uint32_t), cudaMemcpyHostToDevice));
        }
        return true;
    } catch (const std::exception &) {
        return false;
    }
}

void query_end(QueryResident &res) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    resident_free_all(p);
    res = QueryResident{};
}

int batch_geom_bytes(int batch_cap) {
    if (batch_cap <= 0) {
        return kLeafCap * (9 * static_cast<int>(sizeof(float)) + static_cast<int>(sizeof(std::uint32_t)));
    }
    return batch_cap * (9 * static_cast<int>(sizeof(float)) + static_cast<int>(sizeof(std::uint32_t)));
}

int batch_meta_bytes(int batch_cap) {
    const int cap = batch_cap > 0 ? batch_cap : kLeafCap;
    return cap * (static_cast<int>(sizeof(std::uint32_t)) + 4 * static_cast<int>(sizeof(int))) + 128;
}

int witness_shared_bytes(int batch_cap) {
    cudaFuncAttributes attr{};
    cudaError_t e = cudaSuccess;
    if (batch_cap == 32) {
        e = cudaFuncGetAttributes(&attr, k_witness_batch<32, false>);
    } else if (batch_cap == 64) {
        e = cudaFuncGetAttributes(&attr, k_witness_batch<64, false>);
    } else if (batch_cap == 128) {
        e = cudaFuncGetAttributes(&attr, k_witness_batch<128, false>);
    } else if (batch_cap == 256) {
        e = cudaFuncGetAttributes(&attr, k_witness_batch<256, false>);
    } else {
        e = cudaFuncGetAttributes(&attr, k_witness<false, false, false>);
    }
    if (e != cudaSuccess) {
        return batch_geom_bytes(batch_cap) + batch_meta_bytes(batch_cap);
    }
    return static_cast<int>(attr.sharedSizeBytes);
}

int witness_warp_shared_bytes() {
    cudaFuncAttributes attr{};
    const cudaError_t e = cudaFuncGetAttributes(&attr, k_witness_batch64_warp<false>);
    if (e != cudaSuccess) {
        return 0;
    }
    return static_cast<int>(attr.sharedSizeBytes);
}

int dbuf_geom_bytes() {
    return 2 * kLeafCap * (9 * static_cast<int>(sizeof(float)) + static_cast<int>(sizeof(std::uint32_t)));
}

int replay_serial_shared_bytes() {
    cudaFuncAttributes attr{};
    const cudaError_t e = cudaFuncGetAttributes(&attr, k_replay_serial<false>);
    if (e != cudaSuccess) {
        return 0;
    }
    return static_cast<int>(attr.sharedSizeBytes);
}

int replay_dbuf_shared_bytes() {
    cudaFuncAttributes attr{};
    const cudaError_t e = cudaFuncGetAttributes(&attr, k_replay_dbuf<false>);
    if (e != cudaSuccess) {
        return 0;
    }
    return static_cast<int>(attr.sharedSizeBytes);
}

int replay_dbuf64_shared_bytes() {
    cudaFuncAttributes attr{};
    const cudaError_t e = cudaFuncGetAttributes(&attr, k_replay_dbuf64<false>);
    if (e != cudaSuccess) {
        return 0;
    }
    return static_cast<int>(attr.sharedSizeBytes);
}

__global__ void k_trav_single(const TreeNode *nodes, int node_count, int root, std::uint32_t leaf_begin, const float *qlo,
                             const float *qhi, const float *u2, std::uint32_t *buf, int cap, int *lens, int *ovs,
                             TraversePkgWork *work, int n_pkg) {
    constexpr int GW = 32;
    constexpr int groups = 2;
    const int g = static_cast<int>(threadIdx.x) / GW;
    const int lg = static_cast<int>(threadIdx.x) % GW;
    const int p = static_cast<int>(blockIdx.x) * groups + g;
    if (p >= n_pkg) {
        return;
    }
    TraverseStats st;
    int overflow = 0;
    const float lo[3] = {qlo[p * 3], qlo[p * 3 + 1], qlo[p * 3 + 2]};
    const float hi[3] = {qhi[p * 3], qhi[p * 3 + 1], qhi[p * 3 + 2]};
    CoopHist hist{nullptr, nullptr};
    coop_traverse<GW, true>(
        nodes, node_count, root, leaf_begin, lo, hi, u2[p],
        [&](std::uint32_t leaf) {
            if (static_cast<int>(st.produced) < cap) {
                buf[static_cast<std::size_t>(p) * static_cast<std::size_t>(cap) + st.produced] = leaf;
            } else {
                st.overflow = 1;
            }
        },
        st, overflow, hist, nullptr);
    // coop_traverse 结束时会用栈溢出覆盖 st.overflow，缓冲溢出必须用 produced 与 cap 比较。
    const int prod = static_cast<int>(st.produced);
    overflow = overflow || (prod > cap);
    if (lg == 0) {
        lens[p] = prod > cap ? cap : prod;
        ovs[p] = overflow ? 1 : 0;
        if (work) {
            TraversePkgWork w{};
            w.package_index = p;
            w.upper_aabb = st.tested_aabb;
            w.upper_out = static_cast<std::uint64_t>(prod);
            w.overflow = overflow ? 1 : 0;
            w.produced = prod;
            work[p] = w;
        }
    }
}

template <int GroupWidth>
__device__ void coop_traverse_l0(const TreeNode *nodes, const std::uint8_t *is_l0, int node_count, int root,
                                    const float qlo[3], const float qhi[3], float u2, std::uint32_t *out, int cap,
                                    int &produced, int &overflow, std::uint64_t &tested) {
    constexpr int GW = GroupWidth;
    const int tid = static_cast<int>(threadIdx.x);
    const int g = tid / GW;
    const int lg = tid % GW;
    const unsigned mask = 0xFFFFFFFFu;
    const unsigned leader = 0u;
    __shared__ CoopFrame stk[kDfsStackCap][2];
    __shared__ int spv[2];
    __shared__ int ov[2];
    if (lg == 0) {
        spv[g] = 0;
        ov[g] = 0;
    }
    __syncwarp(mask);
    auto sh_u32 = [&](std::uint32_t v) { return __shfl_sync(mask, v, leader); };
    auto sh_int = [&](int v) { return static_cast<int>(__shfl_sync(mask, v, leader)); };
    produced = 0;
    overflow = 0;
    tested = 0;
    if (root < 0 || root >= node_count) {
        overflow = 1;
        return;
    }
    int root_reject = 0, root_l0 = 0, root_empty = 0, root_cc = 0;
    std::uint32_t root_cb = 0;
    if (lg == 0) {
        const TreeNode n = nodes[root];
        ++tested;
        root_reject = reject_box(qlo, qhi, n.aabb.lo, n.aabb.hi, u2) ? 1 : 0;
        root_l0 = is_l0[root] ? 1 : 0;
        root_empty = n.child_count == 0 ? 1 : 0;
        root_cc = static_cast<int>(n.child_count);
        root_cb = n.child_begin;
    }
    root_reject = sh_int(root_reject);
    root_l0 = sh_int(root_l0);
    root_empty = sh_int(root_empty);
    root_cc = sh_int(root_cc);
    root_cb = sh_u32(root_cb);
    if (root_reject) {
        return;
    }
    if (root_l0) {
        if (lg == 0) {
            if (cap > 0) {
                out[0] = static_cast<std::uint32_t>(root);
            }
            produced = 1;
            if (cap < 1) {
                overflow = 1;
            }
        }
        produced = sh_int(lg == 0 ? produced : 0);
        overflow = sh_int(lg == 0 ? overflow : 0);
        return;
    }
    if (root_empty) {
        return;
    }
    if (lg == 0) {
        stk[0][g].node = static_cast<std::uint32_t>(root);
        stk[0][g].child_begin = root_cb;
        stk[0][g].child_count = static_cast<std::uint32_t>(root_cc);
        stk[0][g].chunk = 0;
        stk[0][g].remain = 0;
        stk[0][g].passed = 0;
        spv[g] = 1;
    }
    __syncwarp(mask);
    while (true) {
        int ovf = 0, sp = 0;
        if (lg == 0) {
            ovf = ov[g];
            sp = spv[g];
        }
        ovf = sh_int(ovf);
        sp = sh_int(sp);
        if (ovf || sp <= 0) {
            break;
        }
        CoopFrame f{};
        if (lg == 0) {
            f = stk[sp - 1][g];
        }
        f.node = sh_u32(f.node);
        f.child_begin = sh_u32(f.child_begin);
        f.child_count = sh_u32(f.child_count);
        f.chunk = sh_u32(f.chunk);
        f.remain = sh_u32(f.remain);
        f.passed = sh_u32(f.passed);
        if (f.remain == 0) {
            if (f.chunk >= f.child_count) {
                if (lg == 0) {
                    spv[g] = sp - 1;
                }
                __syncwarp(mask);
                continue;
            }
            const int ci = static_cast<int>(f.chunk) + lg;
            int pred = 0, valid = 0;
            if (ci < static_cast<int>(f.child_count)) {
                const std::uint32_t child = f.child_begin + static_cast<std::uint32_t>(ci);
                if (static_cast<int>(child) < node_count) {
                    valid = 1;
                    const TreeNode c = nodes[child];
                    pred = reject_box(qlo, qhi, c.aabb.lo, c.aabb.hi, u2) ? 0 : 1;
                }
            }
            const unsigned local_pass = __ballot_sync(mask, pred != 0);
            const unsigned local_valid = __ballot_sync(mask, valid != 0);
            if (lg == 0) {
                tested += __popc(local_valid);
                f.remain = local_pass;
                f.passed += __popc(local_pass);
                if (local_pass == 0) {
                    f.chunk += static_cast<std::uint32_t>(GW);
                }
                stk[sp - 1][g] = f;
            }
            __syncwarp(mask);
            continue;
        }
        const unsigned bit = f.remain;
        const int c = static_cast<int>(__ffs(bit)) - 1;
        const std::uint32_t child = f.child_begin + static_cast<std::uint32_t>(static_cast<int>(f.chunk) + c);
        if (static_cast<int>(child) >= node_count) {
            if (lg == 0) {
                ov[g] = 1;
            }
            __syncwarp(mask);
            continue;
        }
        const TreeNode cn = nodes[child];
        const unsigned new_remain = bit & (bit - 1u);
        const int child_l0 = is_l0[child] ? 1 : 0;
        if (child_l0 || cn.tri_count > 0) {
            if (lg == 0) {
                if (produced < cap) {
                    out[produced] = child;
                } else {
                    overflow = 1;
                }
                ++produced;
                f.remain = new_remain;
                if (new_remain == 0) {
                    f.chunk += static_cast<std::uint32_t>(GW);
                }
                stk[sp - 1][g] = f;
            }
            __syncwarp(mask);
            continue;
        }
        if (cn.child_count == 0) {
            if (lg == 0) {
                f.remain = new_remain;
                if (new_remain == 0) {
                    f.chunk += static_cast<std::uint32_t>(GW);
                }
                stk[sp - 1][g] = f;
            }
            __syncwarp(mask);
            continue;
        }
        if (lg == 0) {
            f.remain = new_remain;
            if (new_remain == 0) {
                f.chunk += static_cast<std::uint32_t>(GW);
            }
            stk[sp - 1][g] = f;
            if (sp >= kDfsStackCap) {
                ov[g] = 1;
            } else {
                stk[sp][g].node = child;
                stk[sp][g].child_begin = cn.child_begin;
                stk[sp][g].child_count = cn.child_count;
                stk[sp][g].chunk = 0;
                stk[sp][g].remain = 0;
                stk[sp][g].passed = 0;
                spv[g] = sp + 1;
            }
        }
        __syncwarp(mask);
    }
    int ovf = 0, prod = 0;
    if (lg == 0) {
        ovf = ov[g];
        prod = produced;
    }
    overflow = sh_int(ovf) || overflow;
    produced = sh_int(prod);
    tested = static_cast<std::uint64_t>(sh_int(lg == 0 ? static_cast<int>(tested) : 0));
}

__global__ void k_trav_l0(const TreeNode *nodes, const std::uint8_t *is_l0, int node_count, int root, const float *qlo,
                          const float *qhi, const float *u2, std::uint32_t *buf, int cap, int *lens, int *ovs,
                          TraversePkgWork *work, int n_pkg) {
    constexpr int GW = 32;
    const int g = static_cast<int>(threadIdx.x) / GW;
    const int lg = static_cast<int>(threadIdx.x) % GW;
    const int p = static_cast<int>(blockIdx.x) * 2 + g;
    if (p >= n_pkg) {
        return;
    }
    const float lo[3] = {qlo[p * 3], qlo[p * 3 + 1], qlo[p * 3 + 2]};
    const float hi[3] = {qhi[p * 3], qhi[p * 3 + 1], qhi[p * 3 + 2]};
    int produced = 0, overflow = 0;
    std::uint64_t tested = 0;
    coop_traverse_l0<32>(nodes, is_l0, node_count, root, lo, hi, u2[p],
                            buf + static_cast<std::size_t>(p) * static_cast<std::size_t>(cap), cap, produced, overflow,
                            tested);
    if (produced > cap) {
        overflow = 1;
    }
    if (lg == 0) {
        lens[p] = produced > cap ? cap : produced;
        ovs[p] = overflow ? 1 : 0;
        if (work) {
            TraversePkgWork w{};
            w.package_index = p;
            w.upper_aabb = tested;
            w.upper_out = static_cast<std::uint64_t>(produced);
            w.overflow = overflow ? 1 : 0;
            w.produced = produced;
            work[p] = w;
        }
    }
}

__global__ void k_witness_span(const TreeNode *nodes, std::uint32_t leaf_begin, const std::uint32_t *buf, int cap,
                               const int *lens, const float *v0x, const float *v0y, const float *v0z, const float *v1x,
                               const float *v1y, const float *v1z, const float *v2x, const float *v2y, const float *v2z,
                               const std::uint32_t *orig, const float *qx, const float *qy, const float *qz,
                               const std::uint32_t *packed_of, int packed_n, const int *tc_orig, ClosestHit *out,
                               TraversePkgWork *work, int n_pkg) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float s0x[kLeafCap], s0y[kLeafCap], s0z[kLeafCap];
    __shared__ float s1x[kLeafCap], s1y[kLeafCap], s1z[kLeafCap];
    __shared__ float s2x[kLeafCap], s2y[kLeafCap], s2z[kLeafCap];
    __shared__ std::uint32_t sid[kLeafCap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    std::uint64_t local_tests = have_tc ? 1 : 0;
    std::uint64_t votes = 0, pass_leaf = 0, loaded = 0, batches = 0;
    const int n = lens[p];
    const std::uint32_t *leaves = buf + static_cast<std::size_t>(p) * static_cast<std::size_t>(cap);
    for (int i = 0; i < n; ++i) {
        const TreeNode nleaf = nodes[leaf_begin + leaves[i]];
        const float d2 = point_box_l2_lo(px, py, pz, nleaf.aabb.lo, nleaf.aabb.hi);
        const float ub2 = safe_upper2(best);
        const int need_i = (local < kPointsPerPackage && d2 <= ub2) ? 1 : 0;
        const int block_need = __syncthreads_or(need_i);
        if (local == 0) {
            ++votes;
        }
        if (!block_need) {
            __syncthreads();
            continue;
        }
        const int count = static_cast<int>(nleaf.tri_count);
        if (local == 0) {
            ++pass_leaf;
            loaded += static_cast<std::uint64_t>(count);
        }
        for (int base = 0; base < count; base += kLeafCap) {
            const int nload = (count - base) < kLeafCap ? (count - base) : kLeafCap;
            if (local < nload) {
                const std::uint32_t gidx = nleaf.tri_begin + static_cast<std::uint32_t>(base + local);
                s0x[local] = v0x[gidx];
                s0y[local] = v0y[gidx];
                s0z[local] = v0z[gidx];
                s1x[local] = v1x[gidx];
                s1y[local] = v1y[gidx];
                s1z[local] = v1z[gidx];
                s2x[local] = v2x[gidx];
                s2y[local] = v2y[gidx];
                s2z[local] = v2z[gidx];
                sid[local] = orig[gidx];
            }
            __syncthreads();
            if (local == 0) {
                ++batches;
            }
            if (local < kPointsPerPackage) {
                for (int t = 0; t < nload; ++t) {
                    consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t], sid[t],
                             best, best_id, feat);
                    ++local_tests;
                }
            }
            __syncthreads();
        }
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    __shared__ std::uint64_t sh[kPointsPerPackage];
    if (local < kPointsPerPackage) {
        sh[local] = local_tests;
    }
    __syncthreads();
    if (local == 0 && work) {
        std::uint64_t s = 0;
        for (int i = 0; i < kPointsPerPackage; ++i) {
            s += sh[i];
        }
        work[p].lower_leaf_vote = votes;
        work[p].lower_pass_leaf = pass_leaf;
        work[p].loaded_tris = loaded;
        work[p].load_batches = batches;
        work[p].pt_tests = s;
    }
}

__device__ void refresh_dyn_thresh(float best, float u2, float *sh_best, float &dyn, int local) {
    sh_best[local] = (local < kPointsPerPackage) ? safe_upper2(best) : 0.f;
    __syncthreads();
    if (local == 0) {
        float m = 0.f;
        for (int i = 0; i < kPointsPerPackage; ++i) {
            if (sh_best[i] > m) {
                m = sh_best[i];
            }
        }
        dyn = (u2 < m) ? u2 : m;
    }
    __syncthreads();
}

__global__ void k_l0_lower(const TreeNode *nodes, int node_count, const std::uint8_t *is_l0, const std::uint32_t *buf,
                           int cap, const int *lens, const float *qlo, const float *qhi, const float *u2, const float *v0x,
                           const float *v0y, const float *v0z, const float *v1x, const float *v1y, const float *v1z,
                           const float *v2x, const float *v2y, const float *v2z, const std::uint32_t *orig,
                           const float *qx, const float *qy, const float *qz, const std::uint32_t *packed_of, int packed_n,
                           const int *tc_orig, ClosestHit *out, TraversePkgWork *work, const int *block_to_pkg, int n_pkg) {
    (void)is_l0;
    (void)n_pkg;
    const int p = block_to_pkg[blockIdx.x];
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float s0x[kLeafCap], s0y[kLeafCap], s0z[kLeafCap];
    __shared__ float s1x[kLeafCap], s1y[kLeafCap], s1z[kLeafCap];
    __shared__ float s2x[kLeafCap], s2y[kLeafCap], s2z[kLeafCap];
    __shared__ std::uint32_t sid[kLeafCap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ float sh_best[kPointsPerPackage];
    __shared__ float sh_dyn;
    __shared__ int sh_node, sh_kind, sh_count, sh_begin, sh_sp, sh_ov;
    __shared__ int sh_stack[512];
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    const float lo[3] = {qlo[p * 3], qlo[p * 3 + 1], qlo[p * 3 + 2]};
    const float hi[3] = {qhi[p * 3], qhi[p * 3 + 1], qhi[p * 3 + 2]};
    const float uu2 = u2[p];
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        sh_ov = 0;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    refresh_dyn_thresh(best, uu2, sh_best, sh_dyn, local);
    std::uint64_t local_tests = have_tc ? 1 : 0;
    std::uint64_t internal = 0, votes = 0, rej_u2 = 0, rej_dyn = 0, pass_leaf = 0, loaded = 0, batches = 0,
                  refresh_n = 1;
    const int nentry = lens[p];
    const std::uint32_t *entries = buf + static_cast<std::size_t>(p) * static_cast<std::size_t>(cap);
    for (int e = 0; e < nentry; ++e) {
        if (local == 0) {
            sh_stack[0] = static_cast<int>(entries[e]);
            sh_sp = 1;
        }
        __syncthreads();
        while (true) {
            __syncthreads();
            if (local == 0) {
                sh_kind = 0;
                if (sh_sp <= 0) {
                    sh_kind = 3;
                } else {
                    const int nid = sh_stack[sh_sp - 1];
                    --sh_sp;
                    sh_node = nid;
                    if (nid < 0 || nid >= node_count) {
                        sh_ov = 1;
                        sh_kind = 3;
                    } else {
                        const TreeNode nd = nodes[nid];
                        const bool is_leaf = nd.tri_count > 0;
                        if (!is_leaf) {
                            ++internal;
                            if (reject_box(lo, hi, nd.aabb.lo, nd.aabb.hi, sh_dyn)) {
                                const float d2 = box_box_l2_lo(lo, hi, nd.aabb.lo, nd.aabb.hi);
                                if (d2 > uu2) {
                                    ++rej_u2;
                                } else {
                                    ++rej_dyn;
                                }
                                sh_kind = 0;
                            } else if (nd.child_count == 0) {
                                sh_kind = 0;
                            } else {
                                if (sh_sp + static_cast<int>(nd.child_count) > 512) {
                                    sh_ov = 1;
                                    sh_kind = 3;
                                } else {
                                    for (int c = static_cast<int>(nd.child_count) - 1; c >= 0; --c) {
                                        sh_stack[sh_sp++] = static_cast<int>(nd.child_begin) + c;
                                    }
                                    sh_kind = 0;
                                }
                            }
                        } else {
                            if (reject_box(lo, hi, nd.aabb.lo, nd.aabb.hi, uu2)) {
                                ++rej_u2;
                                sh_kind = 0;
                            } else {
                                sh_kind = 1;
                                sh_count = static_cast<int>(nd.tri_count);
                                sh_begin = static_cast<int>(nd.tri_begin);
                            }
                        }
                    }
                }
            }
            __syncthreads();
            if (sh_kind == 3) {
                break;
            }
            if (sh_kind != 1) {
                continue;
            }
            const TreeNode nleaf = nodes[sh_node];
            const float d2 = point_box_l2_lo(px, py, pz, nleaf.aabb.lo, nleaf.aabb.hi);
            const float ub2 = safe_upper2(best);
            const int need_i = (local < kPointsPerPackage && d2 <= ub2) ? 1 : 0;
            const int block_need = __syncthreads_or(need_i);
            if (local == 0) {
                ++votes;
            }
            if (!block_need) {
                __syncthreads();
                continue;
            }
            const int count = sh_count;
            if (local == 0) {
                ++pass_leaf;
                loaded += static_cast<std::uint64_t>(count);
            }
            for (int base = 0; base < count; base += kLeafCap) {
                const int nload = (count - base) < kLeafCap ? (count - base) : kLeafCap;
                if (local < nload) {
                    const std::uint32_t gidx = static_cast<std::uint32_t>(sh_begin + base + local);
                    s0x[local] = v0x[gidx];
                    s0y[local] = v0y[gidx];
                    s0z[local] = v0z[gidx];
                    s1x[local] = v1x[gidx];
                    s1y[local] = v1y[gidx];
                    s1z[local] = v1z[gidx];
                    s2x[local] = v2x[gidx];
                    s2y[local] = v2y[gidx];
                    s2z[local] = v2z[gidx];
                    sid[local] = orig[gidx];
                }
                __syncthreads();
                if (local == 0) {
                    ++batches;
                }
                if (local < kPointsPerPackage) {
                    for (int t = 0; t < nload; ++t) {
                        consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t],
                                 sid[t], best, best_id, feat);
                        ++local_tests;
                    }
                }
                __syncthreads();
            }
            refresh_dyn_thresh(best, uu2, sh_best, sh_dyn, local);
            if (local == 0) {
                ++refresh_n;
            }
        }
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    __shared__ std::uint64_t sh_tests[kPointsPerPackage];
    if (local < kPointsPerPackage) {
        sh_tests[local] = local_tests;
    }
    __syncthreads();
    if (local == 0 && work) {
        std::uint64_t s = 0;
        for (int i = 0; i < kPointsPerPackage; ++i) {
            s += sh_tests[i];
        }
        work[p].lower_internal = internal;
        work[p].lower_leaf_vote = votes;
        work[p].lower_reject_u2 = rej_u2;
        work[p].lower_reject_dyn = rej_dyn;
        work[p].lower_pass_leaf = pass_leaf;
        work[p].lower_thresh_refresh = refresh_n;
        work[p].loaded_tris = loaded;
        work[p].load_batches = batches;
        work[p].pt_tests = s;
    }
}

#include "q32_lower.cuh"

__global__ void k_l0_lower_diag(const TreeNode *nodes, int node_count, const std::uint32_t *buf, int cap, const int *lens,
                                const float *qlo, const float *qhi, const float *u2, const float *v0x, const float *v0y,
                                const float *v0z, const float *v1x, const float *v1y, const float *v1z, const float *v2x,
                                const float *v2y, const float *v2z, const std::uint32_t *orig, const float *qx,
                                const float *qy, const float *qz, const std::uint32_t *packed_of, int packed_n,
                                const int *tc_orig, ClosestHit *out, TraversePkgWork *work, L0PassLeaf *trace, int trace_cap,
                                int *trace_n, int *lower_ov, const int *block_to_pkg, L0BlockMapRec *block_rec,
                                int n_pkg) {
    (void)n_pkg;
    const int p = block_to_pkg[blockIdx.x];
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float s0x[kLeafCap], s0y[kLeafCap], s0z[kLeafCap];
    __shared__ float s1x[kLeafCap], s1y[kLeafCap], s1z[kLeafCap];
    __shared__ float s2x[kLeafCap], s2y[kLeafCap], s2z[kLeafCap];
    __shared__ std::uint32_t sid[kLeafCap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ float sh_best[kPointsPerPackage];
    __shared__ float sh_dyn;
    __shared__ int sh_node, sh_kind, sh_count, sh_begin, sh_sp, sh_ov, sh_entry, sh_passn;
    __shared__ int sh_stack[512];
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    const float lo[3] = {qlo[p * 3], qlo[p * 3 + 1], qlo[p * 3 + 2]};
    const float hi[3] = {qhi[p * 3], qhi[p * 3 + 1], qhi[p * 3 + 2]};
    const float uu2 = u2[p];
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        sh_ov = 0;
        sh_passn = 0;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    refresh_dyn_thresh(best, uu2, sh_best, sh_dyn, local);
    std::uint64_t local_tests = have_tc ? 1 : 0;
    std::uint64_t internal = 0, votes = 0, rej_u2 = 0, rej_dyn = 0, pass_leaf = 0, loaded = 0, batches = 0,
                  refresh_n = 1;
    const int nentry = lens[p];
    const std::uint32_t *entries = buf + static_cast<std::size_t>(p) * static_cast<std::size_t>(cap);
    if (local == 0 && block_rec) {
        L0BlockMapRec rec{};
        rec.block_idx = static_cast<int>(blockIdx.x);
        rec.pkg_slot = p;
        rec.tc = tc_orig ? tc_orig[p] : -1;
        rec.nentry = nentry;
        rec.first_entry = nentry > 0 ? static_cast<int>(entries[0]) : -1;
        block_rec[blockIdx.x] = rec;
    }
    for (int e = 0; e < nentry; ++e) {
        if (local == 0) {
            sh_entry = static_cast<int>(entries[e]);
            sh_stack[0] = sh_entry;
            sh_sp = 1;
        }
        __syncthreads();
        while (true) {
            __syncthreads();
            if (local == 0) {
                sh_kind = 0;
                if (sh_sp <= 0) {
                    sh_kind = 3;
                } else {
                    const int nid = sh_stack[sh_sp - 1];
                    --sh_sp;
                    sh_node = nid;
                    if (nid < 0 || nid >= node_count) {
                        sh_ov = 1;
                        sh_kind = 3;
                    } else {
                        const TreeNode nd = nodes[nid];
                        const bool is_leaf = nd.tri_count > 0;
                        if (!is_leaf) {
                            ++internal;
                            if (reject_box(lo, hi, nd.aabb.lo, nd.aabb.hi, sh_dyn)) {
                                const float d2 = box_box_l2_lo(lo, hi, nd.aabb.lo, nd.aabb.hi);
                                if (d2 > uu2) {
                                    ++rej_u2;
                                } else {
                                    ++rej_dyn;
                                }
                                sh_kind = 0;
                            } else if (nd.child_count == 0) {
                                sh_kind = 0;
                            } else {
                                if (sh_sp + static_cast<int>(nd.child_count) > 512) {
                                    sh_ov = 1;
                                    sh_kind = 3;
                                } else {
                                    for (int c = static_cast<int>(nd.child_count) - 1; c >= 0; --c) {
                                        sh_stack[sh_sp++] = static_cast<int>(nd.child_begin) + c;
                                    }
                                    sh_kind = 0;
                                }
                            }
                        } else {
                            if (reject_box(lo, hi, nd.aabb.lo, nd.aabb.hi, uu2)) {
                                ++rej_u2;
                                sh_kind = 0;
                            } else {
                                sh_kind = 1;
                                sh_count = static_cast<int>(nd.tri_count);
                                sh_begin = static_cast<int>(nd.tri_begin);
                            }
                        }
                    }
                }
            }
            __syncthreads();
            if (sh_kind == 3) {
                break;
            }
            if (sh_kind != 1) {
                continue;
            }
            const TreeNode nleaf = nodes[sh_node];
            const float d2 = point_box_l2_lo(px, py, pz, nleaf.aabb.lo, nleaf.aabb.hi);
            const float ub2 = safe_upper2(best);
            const int need_i = (local < kPointsPerPackage && d2 <= ub2) ? 1 : 0;
            const int block_need = __syncthreads_or(need_i);
            if (local == 0) {
                ++votes;
            }
            if (!block_need) {
                __syncthreads();
                continue;
            }
            const int count = sh_count;
            if (local == 0) {
                ++pass_leaf;
                loaded += static_cast<std::uint64_t>(count);
                if (trace && sh_passn < trace_cap) {
                    L0PassLeaf rec{};
                    rec.package_index = p;
                    rec.consume_seq = sh_passn;
                    rec.entry_id = sh_entry;
                    rec.leaf_id = sh_node;
                    rec.tri_begin = sh_begin;
                    rec.tri_count = count;
                    trace[static_cast<std::size_t>(p) * static_cast<std::size_t>(trace_cap) +
                          static_cast<std::size_t>(sh_passn)] = rec;
                }
                ++sh_passn;
            }
            for (int base = 0; base < count; base += kLeafCap) {
                const int nload = (count - base) < kLeafCap ? (count - base) : kLeafCap;
                if (local < nload) {
                    const std::uint32_t gidx = static_cast<std::uint32_t>(sh_begin + base + local);
                    s0x[local] = v0x[gidx];
                    s0y[local] = v0y[gidx];
                    s0z[local] = v0z[gidx];
                    s1x[local] = v1x[gidx];
                    s1y[local] = v1y[gidx];
                    s1z[local] = v1z[gidx];
                    s2x[local] = v2x[gidx];
                    s2y[local] = v2y[gidx];
                    s2z[local] = v2z[gidx];
                    sid[local] = orig[gidx];
                }
                __syncthreads();
                if (local == 0) {
                    ++batches;
                }
                if (local < kPointsPerPackage) {
                    for (int t = 0; t < nload; ++t) {
                        consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t],
                                 sid[t], best, best_id, feat);
                        ++local_tests;
                    }
                }
                __syncthreads();
            }
            refresh_dyn_thresh(best, uu2, sh_best, sh_dyn, local);
            if (local == 0) {
                ++refresh_n;
            }
        }
    }
    if (local < kPointsPerPackage) {
        out[qi].dist2 = best;
        out[qi].orig_id = best_id;
        out[qi].feature = feat;
    }
    __shared__ std::uint64_t sh_tests[kPointsPerPackage];
    if (local < kPointsPerPackage) {
        sh_tests[local] = local_tests;
    }
    __syncthreads();
    if (local == 0) {
        if (trace_n) {
            trace_n[p] = sh_passn;
        }
        if (lower_ov) {
            lower_ov[p] = sh_ov;
        }
        if (work) {
            std::uint64_t s = 0;
            for (int i = 0; i < kPointsPerPackage; ++i) {
                s += sh_tests[i];
            }
            work[p].lower_internal = internal;
            work[p].lower_leaf_vote = votes;
            work[p].lower_reject_u2 = rej_u2;
            work[p].lower_reject_dyn = rej_dyn;
            work[p].lower_pass_leaf = pass_leaf;
            work[p].lower_thresh_refresh = refresh_n;
            work[p].loaded_tris = loaded;
            work[p].load_batches = batches;
            work[p].pt_tests = s;
            work[p].overflow = sh_ov;
        }
    }
}

bool trav_ensure_buffers(QueryResidentImpl *p, QueryResident &res, int cap) {
    if (cap < 1) {
        cap = 1;
    }
    if (p->d_trav && p->trav_cap >= cap && p->d_trav_len && p->d_trav_ov) {
        return true;
    }
    dfree(p->d_trav);
    dfree(p->d_trav_len);
    dfree(p->d_trav_ov);
    dfree(p->d_trav_work);
    p->d_trav = nullptr;
    p->d_trav_len = nullptr;
    p->d_trav_ov = nullptr;
    p->d_trav_work = nullptr;
    std::uint64_t bytes = 0;
    p->d_trav = dalloc<std::uint32_t>(static_cast<std::size_t>(p->max_pkg) * static_cast<std::size_t>(cap), bytes);
    p->d_trav_len = dalloc<int>(static_cast<std::size_t>(p->max_pkg), bytes);
    p->d_trav_ov = dalloc<int>(static_cast<std::size_t>(p->max_pkg), bytes);
    p->d_trav_work = dalloc<TraversePkgWork>(static_cast<std::size_t>(p->max_pkg), bytes);
    p->trav_cap = cap;
    res.bytes += bytes;
    return p->d_trav && p->d_trav_len && p->d_trav_ov && p->d_trav_work;
}

bool near_ensure_buffers(QueryResidentImpl *p, QueryResident &res, int cap) {
    if (cap < 1) {
        cap = 1;
    }
    if (p->d_lower_ov && p->near_cap >= cap) {
        return true;
    }
    dfree(p->d_lower_ov);
    p->d_lower_ov = nullptr;
    std::uint64_t bytes = 0;
    p->d_lower_ov = dalloc<int>(static_cast<std::size_t>(p->max_pkg), bytes);
    p->near_cap = cap;
    res.bytes += bytes;
    return p->d_lower_ov != nullptr;
}

void launch_fixed_q32_lower(QueryResidentImpl *p, int n_pkg, TraversePkgWork *work) {
    launch_q32_near<0, 64, false, false, false, false>(
        n_pkg, p->d_nodes, p->node_count, p->d_trav, p->trav_cap, p->d_trav_len, p->d_u2, p->g.v0x, p->g.v0y, p->g.v0z,
        p->g.v1x, p->g.v1y, p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed,
        p->packed_n, p->d_tc, p->d_hits, work, p->d_lower_ov, p->d_block_to_pkg, nullptr, nullptr, 0, nullptr, nullptr, 0,
        nullptr, nullptr, nullptr, nullptr);
}

void prepare_near_lower(QueryResidentImpl *p, QueryResident &res, int n_pkg, bool) {
    if (p->block_map_n != n_pkg || p->d_block_to_pkg == nullptr) {
        throw std::runtime_error("Package-to-block map is not ready.");
    }
    if (!near_ensure_buffers(p, res, p->trav_cap)) {
        throw std::runtime_error("Failed to allocate lower-traversal overflow flags.");
    }
    AGPU_CHECK(cudaMemset(p->d_lower_ov, 0, static_cast<std::size_t>(n_pkg) * sizeof(int)));
}

void launch_resident_l0_lower(QueryResidentImpl *p, QueryResident &res, int n_pkg, TraversePkgWork *work, bool) {
    (void)res;
    if (p->block_map_n != n_pkg || p->d_block_to_pkg == nullptr) {
        throw std::runtime_error("Package-to-block map is not ready.");
    }
    launch_fixed_q32_lower(p, n_pkg, work);
}

int count_lower_ov(QueryResidentImpl *p, int n_pkg) {
    if (!p->d_lower_ov || n_pkg <= 0) {
        return 0;
    }
    std::vector<int> ov(static_cast<std::size_t>(n_pkg), 0);
    AGPU_CHECK(cudaMemcpy(ov.data(), p->d_lower_ov, ov.size() * sizeof(int), cudaMemcpyDeviceToHost));
    int n = 0;
    for (int v : ov) {
        n += v ? 1 : 0;
    }
    return n;
}

TraverseResult trav_complete_impl_n(QueryResident &res, int n_pkg, const std::vector<QueryPackage> *packages,
                                 const QueryRunConfig &config, TraversePath path, bool download_hits, bool collect_work,
                                 bool copy_certs) {
    TraverseResult out;
    out.path = path;
    out.trav_cap = config.trav_cap > 0 ? config.trav_cap : 16384;
    if (path == TraversePath::Baseline) {
        if (packages == nullptr) {
            out.gpu.ok = false;
            out.gpu.message = "Baseline 需要真实 Host packages";
            return out;
        }
        out.gpu = query_complete(res, *packages, config, download_hits);
        return out;
    }
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr || n_pkg <= 0 || n_pkg > p->max_pkg || n_pkg != p->n_pkg) {
        out.gpu.ok = false;
        out.gpu.message = "resident trav 输入未绑定";
        return out;
    }
    if (copy_certs) {
        if (packages == nullptr || static_cast<int>(packages->size()) != n_pkg) {
            out.gpu.ok = false;
            out.gpu.message = "resident trav 证书包数不匹配";
            return out;
        }
    } else if (p->certs_n != n_pkg) {
        out.gpu.ok = false;
        out.gpu.message = "resident trav 证书未绑定或包数不匹配";
        return out;
    }
    if (path != TraversePath::SinglePass && (p->block_map_n != n_pkg || p->d_block_to_pkg == nullptr)) {
        out.gpu.ok = false;
        out.gpu.message = "resident 映射未就绪";
        return out;
    }
    const auto wall0 = std::chrono::steady_clock::now();
    try {
        if (!trav_ensure_buffers(p, res, out.trav_cap)) {
            throw std::runtime_error("trav 缓冲分配失败");
        }
        CudaEventPair ev_u, ev_up, ev_lo, ev_all;
        ev_all.start();
        ev_u.start();
        if (copy_certs) {
            std::vector<float> u2(static_cast<std::size_t>(n_pkg));
            std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
            for (int i = 0; i < n_pkg; ++i) {
                u2[static_cast<std::size_t>(i)] = (*packages)[static_cast<std::size_t>(i)].U2;
                tc[static_cast<std::size_t>(i)] =
                    config.tc_orig ? config.tc_orig[i] : (*packages)[static_cast<std::size_t>(i)].witness_triangle;
            }
            AGPU_CHECK(cudaMemcpy(p->d_u2, u2.data(), u2.size() * sizeof(float), cudaMemcpyHostToDevice));
            AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
            p->certs_n = n_pkg;
        }
        out.gpu.timing.upload_query_s = ev_u.stop_ms();
        if (collect_work) {
            AGPU_CHECK(cudaMemset(p->d_trav_work, 0, static_cast<std::size_t>(n_pkg) * sizeof(TraversePkgWork)));
        }
        const int grid_u = (n_pkg + 1) / 2;
        ev_up.start();
        if (path == TraversePath::SinglePass) {
            k_trav_single<<<grid_u, 64>>>(p->d_nodes, p->node_count, p->root, p->leaf_begin, p->d_qlo, p->d_qhi, p->d_u2,
                                          p->d_trav, p->trav_cap, p->d_trav_len, p->d_trav_ov,
                                          collect_work ? p->d_trav_work : nullptr, n_pkg);
        } else {
            k_trav_l0<<<grid_u, 64>>>(p->d_nodes, p->d_l0, p->node_count, p->root, p->d_qlo, p->d_qhi, p->d_u2, p->d_trav,
                                      p->trav_cap, p->d_trav_len, p->d_trav_ov, collect_work ? p->d_trav_work : nullptr,
                                      n_pkg);
        }
        AGPU_CHECK(cudaGetLastError());
        g_query_stats.upper_launches += 1;
        out.gpu.timing.fill_s = ev_up.stop_ms();
        out.gpu.timing.upper_total_s = out.gpu.timing.fill_s;
        std::vector<int> lens(static_cast<std::size_t>(n_pkg), 0), ovs(static_cast<std::size_t>(n_pkg), 0);
        AGPU_CHECK(cudaMemcpy(lens.data(), p->d_trav_len, lens.size() * sizeof(int), cudaMemcpyDeviceToHost));
        AGPU_CHECK(cudaMemcpy(ovs.data(), p->d_trav_ov, ovs.size() * sizeof(int), cudaMemcpyDeviceToHost));
        out.produced = lens;
        out.overflow = ovs;
        int n_ov = 0;
        for (int v : ovs) {
            n_ov += v ? 1 : 0;
        }
        if (config.trav_force_overflow) {
            n_ov = n_pkg;
            std::fill(ovs.begin(), ovs.end(), 1);
        }
        out.overflow_packages = n_ov;
        if (n_ov > 0) {
            const auto tf0 = std::chrono::steady_clock::now();
            CoopHist coop_hist{nullptr, nullptr};
            launch_count_map(UpperMap::A2, false, p->d_nodes, p->node_count, p->root, p->leaf_begin, p->d_qlo, p->d_qhi,
                             p->d_u2, p->d_counts, p->d_count_guard, nullptr, coop_hist, nullptr, n_pkg);
            AGPU_CHECK(cudaGetLastError());
            gpu_inclusive_to_offsets(p->d_counts, p->d_off, n_pkg, p->scan_temp, p->scan_temp_cap);
            std::uint64_t total_leaves = 0;
            AGPU_CHECK(cudaMemcpy(&total_leaves, p->d_off + n_pkg, sizeof(std::uint64_t), cudaMemcpyDeviceToHost));
            if (total_leaves > p->leaves_cap) {
                if (p->d_leaves) {
                    dfree(p->d_leaves);
                }
                std::uint64_t grow = 0;
                p->d_leaves = dalloc<std::uint32_t>(static_cast<std::size_t>(std::max<std::uint64_t>(total_leaves, 1)), grow);
                p->leaves_cap = static_cast<std::size_t>(std::max<std::uint64_t>(total_leaves, 1));
                res.bytes += grow;
            }
            launch_fill_map(UpperMap::A2, false, p->d_nodes, p->node_count, p->root, p->leaf_begin, p->d_qlo, p->d_qhi,
                            p->d_u2, p->d_off, p->d_leaves, p->d_fill_guard, nullptr, coop_hist, nullptr, n_pkg);
            AGPU_CHECK(cudaGetLastError());
            GpuQueryResult fetched;
            fetched.csr.offsets.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
            AGPU_CHECK(cudaMemcpy(fetched.csr.offsets.data(), p->d_off, fetched.csr.offsets.size() * sizeof(std::uint64_t),
                                cudaMemcpyDeviceToHost));
            fetched.csr.leaves.resize(static_cast<std::size_t>(fetched.csr.offsets.back()));
            if (!fetched.csr.leaves.empty() && p->d_leaves) {
                AGPU_CHECK(cudaMemcpy(fetched.csr.leaves.data(), p->d_leaves,
                                    fetched.csr.leaves.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
            }
            p->csr_ready = true;
            p->csr_leaves = total_leaves;
            int max_need = p->trav_cap;
            for (int i = 0; i < n_pkg; ++i) {
                if (!ovs[static_cast<std::size_t>(i)]) {
                    continue;
                }
                const int nleaf = static_cast<int>(fetched.csr.offsets[static_cast<std::size_t>(i) + 1] -
                                                   fetched.csr.offsets[static_cast<std::size_t>(i)]);
                max_need = std::max(max_need, nleaf);
            }
            if (max_need > p->trav_cap) {
                if (!trav_ensure_buffers(p, res, max_need)) {
                    throw std::runtime_error("fallback 扩容失败");
                }
                out.trav_cap = max_need;
                // 扩容后需重跑非 fallback 包；整表改用基线 CSR 叶列表以保证顺序。
                for (int i = 0; i < n_pkg; ++i) {
                    ovs[static_cast<std::size_t>(i)] = 1;
                }
            }
            std::vector<std::uint32_t> host(static_cast<std::size_t>(n_pkg) * static_cast<std::size_t>(p->trav_cap), 0);
            AGPU_CHECK(cudaMemcpy(host.data(), p->d_trav, host.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
            for (int i = 0; i < n_pkg; ++i) {
                if (!ovs[static_cast<std::size_t>(i)]) {
                    continue;
                }
                const auto b = fetched.csr.offsets[static_cast<std::size_t>(i)];
                const auto e = fetched.csr.offsets[static_cast<std::size_t>(i) + 1];
                lens[static_cast<std::size_t>(i)] = static_cast<int>(e - b);
                for (std::uint64_t k = 0; k < e - b; ++k) {
                    std::uint32_t id = fetched.csr.leaves[static_cast<std::size_t>(b + k)];
                    if (path == TraversePath::L0Subtree) {
                        id = p->leaf_begin + id;
                    }
                    host[static_cast<std::size_t>(i) * static_cast<std::size_t>(p->trav_cap) + static_cast<std::size_t>(k)] =
                        id;
                }
            }
            AGPU_CHECK(cudaMemcpy(p->d_trav, host.data(), host.size() * sizeof(std::uint32_t), cudaMemcpyHostToDevice));
            AGPU_CHECK(cudaMemcpy(p->d_trav_len, lens.data(), lens.size() * sizeof(int), cudaMemcpyHostToDevice));
            out.fallback_packages = n_ov;
            out.fallback_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - tf0).count();
            out.produced = lens;
        }
        if (path != TraversePath::SinglePass) {
            if (p->block_map_n != n_pkg || p->d_block_to_pkg == nullptr) {
                throw std::runtime_error("resident 映射未就绪");
            }
            prepare_near_lower(p, res, n_pkg, collect_work);
            out.gpu.timing.eval_sl_s = 0;
        }
        ev_lo.start();
        out.gpu.lower_started = 1;
        if (path == TraversePath::SinglePass) {
            k_witness_span<<<n_pkg, kPointsPerPackage>>>(
                p->d_nodes, p->leaf_begin, p->d_trav, p->trav_cap, p->d_trav_len, p->g.v0x, p->g.v0y, p->g.v0z, p->g.v1x,
                p->g.v1y, p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed,
                p->packed_n, p->d_tc, p->d_hits, collect_work ? p->d_trav_work : nullptr, n_pkg);
            AGPU_CHECK(cudaGetLastError());
            out.gpu.timing.eval_dynl_s = ev_lo.stop_ms();
        } else {
            launch_resident_l0_lower(p, res, n_pkg, collect_work ? p->d_trav_work : nullptr, collect_work);
            AGPU_CHECK(cudaGetLastError());
            out.gpu.timing.eval_dynl_s = ev_lo.stop_ms();
        }
        g_query_stats.lower_launches += 1;
        g_query_stats.gpu_hits = n_pkg * kPointsPerPackage;
        AGPU_CHECK(cudaDeviceSynchronize());
        if (p->l0_lower_kind >= 8 && count_lower_ov(p, n_pkg) > 0) {
            throw std::runtime_error("Lower 栈溢出");
        }
        out.gpu.timing.complete_event_s = ev_all.stop_ms();
        out.gpu.timing.eval_s = out.gpu.timing.eval_dynl_s;
        out.gpu.timing.executed_lower_count = 1;
        out.gpu.timing.complete_query_s = out.gpu.timing.complete_event_s;
        const bool keep_host_hits = download_hits || !clean_query_flags().skip_host_hits;
        if (keep_host_hits) {
            out.gpu.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
            g_query_stats.host_hits_elems += out.gpu.hits_b.size();
            g_query_stats.host_hits_cap += out.gpu.hits_b.capacity();
        }
        if (download_hits) {
            AGPU_CHECK(cudaMemcpy(out.gpu.hits_b.data(), p->d_hits, out.gpu.hits_b.size() * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        if (collect_work) {
            out.work.resize(static_cast<std::size_t>(n_pkg));
            AGPU_CHECK(cudaMemcpy(out.work.data(), p->d_trav_work, out.work.size() * sizeof(TraversePkgWork),
                                cudaMemcpyDeviceToHost));
        }
        if (download_hits || collect_work) {
            std::vector<std::uint32_t> host(static_cast<std::size_t>(n_pkg) * static_cast<std::size_t>(p->trav_cap));
            AGPU_CHECK(cudaMemcpy(host.data(), p->d_trav, host.size() * sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
            out.gpu.csr.offsets.assign(static_cast<std::size_t>(n_pkg) + 1, 0);
            for (int i = 0; i < n_pkg; ++i) {
                out.gpu.csr.offsets[static_cast<std::size_t>(i) + 1] =
                    out.gpu.csr.offsets[static_cast<std::size_t>(i)] + static_cast<std::uint64_t>(lens[static_cast<std::size_t>(i)]);
            }
            out.gpu.csr.leaves.resize(static_cast<std::size_t>(out.gpu.csr.offsets.back()));
            for (int i = 0; i < n_pkg; ++i) {
                const auto dst = out.gpu.csr.offsets[static_cast<std::size_t>(i)];
                for (int k = 0; k < lens[static_cast<std::size_t>(i)]; ++k) {
                    out.gpu.csr.leaves[static_cast<std::size_t>(dst + static_cast<std::uint64_t>(k))] =
                        host[static_cast<std::size_t>(i) * static_cast<std::size_t>(p->trav_cap) + static_cast<std::size_t>(k)];
                }
            }
        }
        out.peak_bytes = res.bytes;
        out.gpu.ok = true;
    } catch (const std::exception &ex) {
        out.gpu.ok = false;
        out.gpu.message = ex.what();
    }
    out.gpu.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    out.gpu.timing.oneshot_actual_s = out.gpu.timing.wall_s;
    return out;
}

TraverseResult trav_complete_impl(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                TraversePath path, bool download_hits, bool collect_work, bool copy_certs) {
    return trav_complete_impl_n(res, static_cast<int>(packages.size()), &packages, config, path, download_hits,
                                collect_work, copy_certs);
}

TraverseResult query_traverse_complete(QueryResident &res, const std::vector<QueryPackage> &packages,
                                           const QueryRunConfig &config, TraversePath path, bool download_hits,
                                           bool collect_work) {
    return trav_complete_impl(res, packages, config, path, download_hits, collect_work, true);
}

TraverseResult query_traverse_bound(QueryResident &res, const std::vector<QueryPackage> &packages,
                                                 const QueryRunConfig &config, TraversePath path, bool download_hits,
                                                 bool collect_work) {
    if (packages.empty()) {
        TraverseResult out;
        out.gpu.ok = false;
        out.gpu.message = "resident trav 空包";
        return out;
    }
    return trav_complete_impl(res, packages, config, path, download_hits, collect_work, false);
}

TraverseResult query_traverse_bound_n(QueryResident &res, int n_pkg, const QueryRunConfig &config,
                                                   TraversePath path, bool download_hits, bool collect_work) {
    return trav_complete_impl_n(res, n_pkg, nullptr, config, path, download_hits, collect_work, false);
}

constexpr int kFusedStackMax = 4096;

__global__ void k_fused_root(const TreeNode *nodes, int node_count, int root, const float *qlo, const float *qhi,
                             const float *u2, const float *v0x, const float *v0y, const float *v0z, const float *v1x,
                             const float *v1y, const float *v1z, const float *v2x, const float *v2y, const float *v2z,
                             const std::uint32_t *orig, const float *qx, const float *qy, const float *qz,
                             const std::uint32_t *packed_of, int packed_n, const int *tc_orig, ClosestHit *out,
                             FusedPkgWork *work, int *fail, int stack_cap, int n_pkg) {
    (void)n_pkg;
    const int p = static_cast<int>(blockIdx.x);
    const int local = static_cast<int>(threadIdx.x);
    __shared__ float s0x[kLeafCap], s0y[kLeafCap], s0z[kLeafCap];
    __shared__ float s1x[kLeafCap], s1y[kLeafCap], s1z[kLeafCap];
    __shared__ float s2x[kLeafCap], s2y[kLeafCap], s2z[kLeafCap];
    __shared__ std::uint32_t sid[kLeafCap];
    __shared__ float t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z;
    __shared__ std::uint32_t tid;
    __shared__ int have_tc;
    __shared__ float sh_best[kPointsPerPackage];
    __shared__ float sh_dyn;
    __shared__ int sh_node, sh_kind, sh_count, sh_begin, sh_sp, sh_ov;
    __shared__ int sh_stack[kFusedStackMax];
    const int qi = p * kPointsPerPackage + local;
    const float px = (local < kPointsPerPackage) ? qx[qi] : 0;
    const float py = (local < kPointsPerPackage) ? qy[qi] : 0;
    const float pz = (local < kPointsPerPackage) ? qz[qi] : 0;
    const float lo[3] = {qlo[p * 3], qlo[p * 3 + 1], qlo[p * 3 + 2]};
    const float hi[3] = {qhi[p * 3], qhi[p * 3 + 1], qhi[p * 3 + 2]};
    const float uu2 = u2[p];
    const int cap = stack_cap > kFusedStackMax ? kFusedStackMax : stack_cap;
    if (local == 0) {
        have_tc = 0;
        tid = kInvalidTriangle;
        sh_ov = 0;
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x = v0x[gidx];
                t0y = v0y[gidx];
                t0z = v0z[gidx];
                t1x = v1x[gidx];
                t1y = v1y[gidx];
                t1z = v1z[gidx];
                t2x = v2x[gidx];
                t2y = v2y[gidx];
                t2z = v2z[gidx];
                tid = static_cast<std::uint32_t>(orig_id);
                have_tc = 1;
            }
        }
        if (root < 0 || root >= node_count || stack_cap < 1 || cap < 1) {
            sh_ov = 1;
            sh_sp = 0;
        } else {
            sh_stack[0] = root;
            sh_sp = 1;
        }
    }
    __syncthreads();
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    if (have_tc && local < kPointsPerPackage) {
        consider(px, py, pz, t0x, t0y, t0z, t1x, t1y, t1z, t2x, t2y, t2z, tid, best, best_id, feat);
    }
    refresh_dyn_thresh(best, uu2, sh_best, sh_dyn, local);
    std::uint64_t local_tests = have_tc ? 1 : 0;
    std::uint64_t internal = 0, leaf_aabb = 0, votes = 0, rej_u2 = 0, rej_dyn = 0, pass_leaf = 0, loaded = 0, batches = 0;
    const std::uint64_t thresh_init = 1;
    std::uint64_t thresh_refresh = 0;
    while (true) {
        __syncthreads();
        if (local == 0) {
            sh_kind = 0;
            if (sh_ov) {
                sh_kind = 3;
            } else if (sh_sp <= 0) {
                sh_kind = 3;
            } else {
                const int nid = sh_stack[sh_sp - 1];
                --sh_sp;
                sh_node = nid;
                if (nid < 0 || nid >= node_count) {
                    sh_ov = 1;
                    sh_kind = 3;
                } else {
                    const TreeNode nd = nodes[nid];
                    const bool is_leaf = nd.tri_count > 0;
                    if (!is_leaf) {
                        ++internal;
                        if (reject_box(lo, hi, nd.aabb.lo, nd.aabb.hi, sh_dyn)) {
                            const float d2 = box_box_l2_lo(lo, hi, nd.aabb.lo, nd.aabb.hi);
                            if (d2 > uu2) {
                                ++rej_u2;
                            } else {
                                ++rej_dyn;
                            }
                            sh_kind = 0;
                        } else if (nd.child_count == 0) {
                            sh_kind = 0;
                        } else if (sh_sp + static_cast<int>(nd.child_count) > cap) {
                            sh_ov = 1;
                            sh_kind = 3;
                        } else {
                            for (int c = static_cast<int>(nd.child_count) - 1; c >= 0; --c) {
                                sh_stack[sh_sp++] = static_cast<int>(nd.child_begin) + c;
                            }
                            sh_kind = 0;
                        }
                    } else {
                        ++leaf_aabb;
                        if (reject_box(lo, hi, nd.aabb.lo, nd.aabb.hi, uu2)) {
                            ++rej_u2;
                            sh_kind = 0;
                        } else {
                            sh_kind = 1;
                            sh_count = static_cast<int>(nd.tri_count);
                            sh_begin = static_cast<int>(nd.tri_begin);
                        }
                    }
                }
            }
        }
        __syncthreads();
        if (sh_kind == 3) {
            break;
        }
        if (sh_kind != 1) {
            continue;
        }
        const TreeNode nleaf = nodes[sh_node];
        const float d2 = point_box_l2_lo(px, py, pz, nleaf.aabb.lo, nleaf.aabb.hi);
        const float ub2 = safe_upper2(best);
        const int need_i = (local < kPointsPerPackage && d2 <= ub2) ? 1 : 0;
        const int block_need = __syncthreads_or(need_i);
        if (local == 0) {
            ++votes;
        }
        if (!block_need) {
            __syncthreads();
            continue;
        }
        const int count = sh_count;
        if (local == 0) {
            ++pass_leaf;
            loaded += static_cast<std::uint64_t>(count);
        }
        for (int base = 0; base < count; base += kLeafCap) {
            const int nload = (count - base) < kLeafCap ? (count - base) : kLeafCap;
            if (local < nload) {
                const std::uint32_t gidx = static_cast<std::uint32_t>(sh_begin + base + local);
                s0x[local] = v0x[gidx];
                s0y[local] = v0y[gidx];
                s0z[local] = v0z[gidx];
                s1x[local] = v1x[gidx];
                s1y[local] = v1y[gidx];
                s1z[local] = v1z[gidx];
                s2x[local] = v2x[gidx];
                s2y[local] = v2y[gidx];
                s2z[local] = v2z[gidx];
                sid[local] = orig[gidx];
            }
            __syncthreads();
            if (local == 0) {
                ++batches;
            }
            if (local < kPointsPerPackage) {
                for (int t = 0; t < nload; ++t) {
                    consider(px, py, pz, s0x[t], s0y[t], s0z[t], s1x[t], s1y[t], s1z[t], s2x[t], s2y[t], s2z[t], sid[t],
                             best, best_id, feat);
                    ++local_tests;
                }
            }
            __syncthreads();
        }
        refresh_dyn_thresh(best, uu2, sh_best, sh_dyn, local);
        if (local == 0) {
            ++thresh_refresh;
        }
    }
    __syncthreads();
    const int failed = sh_ov;
    if (local < kPointsPerPackage) {
        if (failed) {
            out[qi].dist2 = std::numeric_limits<float>::infinity();
            out[qi].orig_id = kInvalidTriangle;
            out[qi].feature = 6;
        } else {
            out[qi].dist2 = best;
            out[qi].orig_id = best_id;
            out[qi].feature = feat;
        }
    }
    if (local == 0 && fail) {
        fail[p] = failed;
    }
    __shared__ std::uint64_t sh_tests[kPointsPerPackage];
    if (local < kPointsPerPackage) {
        sh_tests[local] = local_tests;
    }
    __syncthreads();
    if (local == 0 && work) {
        std::uint64_t s = 0;
        for (int i = 0; i < kPointsPerPackage; ++i) {
            s += sh_tests[i];
        }
        FusedPkgWork w{};
        w.package_index = p;
        w.internal_aabb = internal;
        w.leaf_aabb = leaf_aabb;
        w.reject_u2 = rej_u2;
        w.reject_dyn = rej_dyn;
        w.leaf_vote = votes;
        w.pass_leaf = pass_leaf;
        w.loaded_tris = loaded;
        w.load_batches = batches;
        w.pt_tests = s;
        w.thresh_init = thresh_init;
        w.thresh_refresh = thresh_refresh;
        w.overflow = failed;
        w.fail = failed;
        work[p] = w;
    }
}

bool fused_ensure_buffers(QueryResidentImpl *p, QueryResident &res) {
    if (p->d_fused_fail && p->d_fused_work) {
        return true;
    }
    dfree(p->d_fused_fail);
    dfree(p->d_fused_work);
    p->d_fused_fail = nullptr;
    p->d_fused_work = nullptr;
    std::uint64_t bytes = 0;
    p->d_fused_fail = dalloc<int>(static_cast<std::size_t>(p->max_pkg), bytes);
    p->d_fused_work = dalloc<FusedPkgWork>(static_cast<std::size_t>(p->max_pkg), bytes);
    res.bytes += bytes;
    return p->d_fused_fail && p->d_fused_work;
}

FusedResult query_fused_complete(QueryResident &res, const std::vector<QueryPackage> &packages,
                                             const QueryRunConfig &config, bool download_hits, bool collect_work) {
    FusedResult out;
    out.stack_cap = config.fused_stack_cap > 0 ? config.fused_stack_cap : kFusedStackMax;
    if (config.fused_force_overflow) {
        out.stack_cap = 0;
    }
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    const int n_pkg = static_cast<int>(packages.size());
    if (!res.ok || p == nullptr || n_pkg != p->n_pkg) {
        out.gpu.ok = false;
        out.gpu.message = "resident fused 输入未绑定";
        return out;
    }
    const auto wall0 = std::chrono::steady_clock::now();
    try {
        if (!fused_ensure_buffers(p, res)) {
            throw std::runtime_error("fused 缓冲分配失败");
        }
        std::vector<float> u2(static_cast<std::size_t>(n_pkg));
        std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
        for (int i = 0; i < n_pkg; ++i) {
            u2[static_cast<std::size_t>(i)] = packages[static_cast<std::size_t>(i)].U2;
            tc[static_cast<std::size_t>(i)] =
                config.tc_orig ? config.tc_orig[i] : packages[static_cast<std::size_t>(i)].witness_triangle;
        }
        CudaEventPair ev_u, ev_k, ev_all;
        ev_all.start();
        ev_u.start();
        AGPU_CHECK(cudaMemcpy(p->d_u2, u2.data(), u2.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
        out.gpu.timing.upload_query_s = ev_u.stop_ms();
        AGPU_CHECK(cudaMemset(p->d_fused_fail, 0, static_cast<std::size_t>(n_pkg) * sizeof(int)));
        if (collect_work) {
            AGPU_CHECK(cudaMemset(p->d_fused_work, 0, static_cast<std::size_t>(n_pkg) * sizeof(FusedPkgWork)));
        }
        ev_k.start();
        k_fused_root<<<n_pkg, kPointsPerPackage>>>(
            p->d_nodes, p->node_count, p->root, p->d_qlo, p->d_qhi, p->d_u2, p->g.v0x, p->g.v0y, p->g.v0z, p->g.v1x,
            p->g.v1y, p->g.v1z, p->g.v2x, p->g.v2y, p->g.v2z, p->g.orig, p->d_qx, p->d_qy, p->d_qz, p->d_packed,
            p->packed_n, p->d_tc, p->d_hits, collect_work ? p->d_fused_work : nullptr, p->d_fused_fail, out.stack_cap,
            n_pkg);
        AGPU_CHECK(cudaGetLastError());
        out.gpu.timing.eval_dynl_s = ev_k.stop_ms();
        out.gpu.timing.eval_s = out.gpu.timing.eval_dynl_s;
        out.launch_count = 1;
        out.gpu.lower_started = 1;
        out.gpu.timing.executed_lower_count = 1;
        AGPU_CHECK(cudaDeviceSynchronize());
        out.gpu.timing.complete_event_s = ev_all.stop_ms();
        out.gpu.timing.complete_query_s = out.gpu.timing.complete_event_s;
        out.fail.assign(static_cast<std::size_t>(n_pkg), 0);
        AGPU_CHECK(cudaMemcpy(out.fail.data(), p->d_fused_fail, out.fail.size() * sizeof(int), cudaMemcpyDeviceToHost));
        for (int v : out.fail) {
            out.fail_packages += v ? 1 : 0;
        }
        out.gpu.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        if (download_hits) {
            AGPU_CHECK(cudaMemcpy(out.gpu.hits_b.data(), p->d_hits, out.gpu.hits_b.size() * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        if (collect_work) {
            out.work.resize(static_cast<std::size_t>(n_pkg));
            AGPU_CHECK(cudaMemcpy(out.work.data(), p->d_fused_work, out.work.size() * sizeof(FusedPkgWork),
                                cudaMemcpyDeviceToHost));
        }
        if (out.fail_packages > 0) {
            out.gpu.ok = false;
            out.gpu.message = "fused 栈溢出或非法节点，已拒收部分结果";
            out.gpu.fail_stage = "fused";
            out.gpu.fail_reason = "stack_overflow";
            for (int i = 0; i < n_pkg; ++i) {
                if (out.fail[static_cast<std::size_t>(i)]) {
                    out.gpu.fail_package = packages[static_cast<std::size_t>(i)].package_id;
                    break;
                }
            }
        } else {
            out.gpu.ok = true;
        }
    } catch (const std::exception &ex) {
        out.gpu.ok = false;
        out.gpu.message = ex.what();
    }
    out.gpu.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    out.gpu.timing.oneshot_actual_s = out.gpu.timing.wall_s;
    return out;
}

bool upload_frozen_l0(QueryResidentImpl *p, const LeafCsr &frozen, int n_pkg, int cap) {
    if (static_cast<int>(frozen.offsets.size()) != n_pkg + 1) {
        return false;
    }
    std::vector<std::uint32_t> host(static_cast<std::size_t>(n_pkg) * static_cast<std::size_t>(cap), 0);
    std::vector<int> lens(static_cast<std::size_t>(n_pkg), 0);
    for (int i = 0; i < n_pkg; ++i) {
        const auto b = frozen.offsets[static_cast<std::size_t>(i)];
        const auto e = frozen.offsets[static_cast<std::size_t>(i) + 1];
        const int n = static_cast<int>(e - b);
        if (n > cap) {
            return false;
        }
        lens[static_cast<std::size_t>(i)] = n;
        for (int k = 0; k < n; ++k) {
            host[static_cast<std::size_t>(i) * static_cast<std::size_t>(cap) + static_cast<std::size_t>(k)] =
                frozen.leaves[static_cast<std::size_t>(b + static_cast<std::uint64_t>(k))];
        }
    }
    AGPU_CHECK(cudaMemcpy(p->d_trav, host.data(), host.size() * sizeof(std::uint32_t), cudaMemcpyHostToDevice));
    AGPU_CHECK(cudaMemcpy(p->d_trav_len, lens.data(), lens.size() * sizeof(int), cudaMemcpyHostToDevice));
    return true;
}

TraverseResult query_lower_replay(QueryResident &res, const std::vector<QueryPackage> &packages,
                                             const QueryRunConfig &config, const LeafCsr &frozen, bool download_hits,
                                             bool collect_work) {
    TraverseResult out;
    out.path = TraversePath::L0Subtree;
    out.trav_cap = config.trav_cap > 0 ? config.trav_cap : 16384;
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    const int n_pkg = static_cast<int>(packages.size());
    if (!res.ok || p == nullptr || n_pkg != p->n_pkg) {
        out.gpu.ok = false;
        out.gpu.message = "resident L0 replay 输入未绑定";
        return out;
    }
    if (p->block_map_n != n_pkg || p->d_block_to_pkg == nullptr) {
        out.gpu.ok = false;
        out.gpu.message = "resident 映射未就绪";
        return out;
    }
    const auto wall0 = std::chrono::steady_clock::now();
    try {
        if (!trav_ensure_buffers(p, res, out.trav_cap)) {
            throw std::runtime_error("L0 replay 缓冲分配失败");
        }
        std::vector<float> u2(static_cast<std::size_t>(n_pkg));
        std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
        for (int i = 0; i < n_pkg; ++i) {
            u2[static_cast<std::size_t>(i)] = packages[static_cast<std::size_t>(i)].U2;
            tc[static_cast<std::size_t>(i)] =
                config.tc_orig ? config.tc_orig[i] : packages[static_cast<std::size_t>(i)].witness_triangle;
        }
        CudaEventPair ev_u, ev_lo, ev_all;
        ev_all.start();
        ev_u.start();
        AGPU_CHECK(cudaMemcpy(p->d_u2, u2.data(), u2.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
        if (!upload_frozen_l0(p, frozen, n_pkg, p->trav_cap)) {
            throw std::runtime_error("冻结 L0 入口上传失败");
        }
        out.gpu.timing.upload_query_s = ev_u.stop_ms();
        if (collect_work) {
            AGPU_CHECK(cudaMemset(p->d_trav_work, 0, static_cast<std::size_t>(n_pkg) * sizeof(TraversePkgWork)));
        }
        prepare_near_lower(p, res, n_pkg, collect_work);
        out.gpu.timing.eval_sl_s = 0;
        ev_lo.start();
        launch_resident_l0_lower(p, res, n_pkg, collect_work ? p->d_trav_work : nullptr, collect_work);
        AGPU_CHECK(cudaGetLastError());
        out.gpu.timing.eval_dynl_s = ev_lo.stop_ms();
        AGPU_CHECK(cudaDeviceSynchronize());
        if (p->l0_lower_kind >= 8 && count_lower_ov(p, n_pkg) > 0) {
            throw std::runtime_error("Lower 栈溢出");
        }
        out.gpu.timing.complete_event_s = ev_all.stop_ms();
        out.gpu.timing.eval_s = out.gpu.timing.eval_dynl_s;
        out.gpu.timing.complete_query_s = out.gpu.timing.complete_event_s;
        out.gpu.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        if (download_hits) {
            AGPU_CHECK(cudaMemcpy(out.gpu.hits_b.data(), p->d_hits, out.gpu.hits_b.size() * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        if (collect_work) {
            out.work.resize(static_cast<std::size_t>(n_pkg));
            AGPU_CHECK(cudaMemcpy(out.work.data(), p->d_trav_work, out.work.size() * sizeof(TraversePkgWork),
                                cudaMemcpyDeviceToHost));
        }
        out.gpu.csr = frozen;
        out.gpu.ok = true;
    } catch (const std::exception &ex) {
        out.gpu.ok = false;
        out.gpu.message = ex.what();
    }
    out.gpu.timing.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    return out;
}

bool query_set_block_map(QueryResident &res, const std::vector<int> &block_to_pkg) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr || p->d_block_to_pkg == nullptr) {
        res.message = "resident 映射未建立";
        return false;
    }
    p->block_map_n = 0;
    const int n = p->n_pkg;
    if (static_cast<int>(block_to_pkg.size()) != n || n <= 0) {
        res.message = "映射长度非法";
        return false;
    }
    std::vector<char> seen(static_cast<std::size_t>(n), 0);
    for (int v : block_to_pkg) {
        if (v < 0 || v >= n || seen[static_cast<std::size_t>(v)]) {
            res.message = "映射不是双射";
            return false;
        }
        seen[static_cast<std::size_t>(v)] = 1;
    }
    try {
        AGPU_CHECK(cudaMemcpy(p->d_block_to_pkg, block_to_pkg.data(), block_to_pkg.size() * sizeof(int),
                            cudaMemcpyHostToDevice));
        g_query_stats.final_h2d += 1;
        g_query_stats.final_h2d_bytes += block_to_pkg.size() * sizeof(int);
        p->block_map_n = n;
    } catch (const std::exception &ex) {
        p->block_map_n = 0;
        res.message = ex.what();
        return false;
    }
    return true;
}

bool query_block_map_ready(const QueryResident &res) {
    auto *p = static_cast<const QueryResidentImpl *>(res.impl);
    return res.ok && p != nullptr && p->n_pkg > 0 && p->block_map_n == p->n_pkg && p->d_block_to_pkg != nullptr;
}

bool query_upload_certs_host(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    const int n_pkg = static_cast<int>(packages.size());
    if (!res.ok || p == nullptr || n_pkg != p->n_pkg) {
        res.message = "resident cert 输入未绑定";
        return false;
    }
    std::vector<float> u2(static_cast<std::size_t>(n_pkg));
    std::vector<int> tc(static_cast<std::size_t>(n_pkg), -1);
    for (int i = 0; i < n_pkg; ++i) {
        u2[static_cast<std::size_t>(i)] = packages[static_cast<std::size_t>(i)].U2;
        tc[static_cast<std::size_t>(i)] =
            config.tc_orig ? config.tc_orig[i] : packages[static_cast<std::size_t>(i)].witness_triangle;
    }
    try {
        AGPU_CHECK(cudaMemcpy(p->d_u2, u2.data(), u2.size() * sizeof(float), cudaMemcpyHostToDevice));
        AGPU_CHECK(cudaMemcpy(p->d_tc, tc.data(), tc.size() * sizeof(int), cudaMemcpyHostToDevice));
    } catch (const std::exception &ex) {
        p->certs_n = 0;
        res.message = ex.what();
        return false;
    }
    p->certs_n = n_pkg;
    return true;
}

bool query_traverse_buffer_info(const QueryResident &res, TraverseBufferInfo &info) {
    info = TraverseBufferInfo{};
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        return false;
    }
    info.max_pkg = p->max_pkg;
    info.n_pkg = p->n_pkg;
    info.trav_cap = p->trav_cap;
    if (p->d_trav && p->trav_cap > 0 && p->max_pkg > 0) {
        info.id_bytes = static_cast<std::uint64_t>(p->max_pkg) * static_cast<std::uint64_t>(p->trav_cap) *
                        sizeof(std::uint32_t);
    }
    if (p->d_trav_len && p->max_pkg > 0) {
        info.len_bytes = static_cast<std::uint64_t>(p->max_pkg) * sizeof(int);
    }
    if (p->d_trav_ov && p->max_pkg > 0) {
        info.ov_bytes = static_cast<std::uint64_t>(p->max_pkg) * sizeof(int);
    }
    if (p->d_trav_work && p->max_pkg > 0) {
        info.work_bytes = static_cast<std::uint64_t>(p->max_pkg) * sizeof(TraversePkgWork);
    }
    info.meta_bytes = info.len_bytes + info.ov_bytes;
    info.total_bytes = info.id_bytes + info.meta_bytes + info.work_bytes;
    info.extra_staging = 0;
    return p->d_trav != nullptr;
}

bool query_upload_frozen_l0(QueryResident &res, const LeafCsr &frozen, int trav_cap) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr || p->n_pkg <= 0) {
        res.message = "resident frozen L0 未绑定";
        return false;
    }
    const int cap = trav_cap > 0 ? trav_cap : 16384;
    try {
        if (!trav_ensure_buffers(p, res, cap)) {
            throw std::runtime_error("frozen L0 缓冲分配失败");
        }
        if (!upload_frozen_l0(p, frozen, p->n_pkg, p->trav_cap)) {
            throw std::runtime_error("冻结 L0 入口上传失败");
        }
    } catch (const std::exception &ex) {
        res.message = ex.what();
        return false;
    }
    return true;
}

TraverseResult query_lower_only(QueryResident &res, bool download_hits, bool collect_work) {
    TraverseResult out;
    out.path = TraversePath::L0Subtree;
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr || p->n_pkg <= 0 || p->d_trav == nullptr || p->d_block_to_pkg == nullptr ||
        p->block_map_n != p->n_pkg) {
        out.gpu.ok = false;
        out.gpu.message = "resident L0 lower 输入未就绪";
        return out;
    }
    const int n_pkg = p->n_pkg;
    out.trav_cap = p->trav_cap;
    try {
        if (collect_work && !trav_ensure_buffers(p, res, p->trav_cap)) {
            throw std::runtime_error("L0 lower 工作量缓冲分配失败");
        }
        if (collect_work) {
            AGPU_CHECK(cudaMemset(p->d_trav_work, 0, static_cast<std::size_t>(n_pkg) * sizeof(TraversePkgWork)));
        }
        prepare_near_lower(p, res, n_pkg, collect_work);
        out.gpu.timing.eval_sl_s = 0;
        CudaEventPair ev_lo;
        ev_lo.start();
        launch_resident_l0_lower(p, res, n_pkg, collect_work ? p->d_trav_work : nullptr, collect_work);
        AGPU_CHECK(cudaGetLastError());
        out.gpu.timing.eval_dynl_s = ev_lo.stop_ms();
        AGPU_CHECK(cudaDeviceSynchronize());
        if (p->l0_lower_kind >= 8 && count_lower_ov(p, n_pkg) > 0) {
            throw std::runtime_error("Lower 栈溢出");
        }
        out.gpu.timing.eval_s = out.gpu.timing.eval_dynl_s;
        out.gpu.hits_b.resize(static_cast<std::size_t>(n_pkg) * kPointsPerPackage);
        if (download_hits) {
            AGPU_CHECK(cudaMemcpy(out.gpu.hits_b.data(), p->d_hits, out.gpu.hits_b.size() * sizeof(ClosestHit),
                                cudaMemcpyDeviceToHost));
        }
        if (collect_work) {
            out.work.resize(static_cast<std::size_t>(n_pkg));
            AGPU_CHECK(cudaMemcpy(out.work.data(), p->d_trav_work, out.work.size() * sizeof(TraversePkgWork),
                                cudaMemcpyDeviceToHost));
        }
        out.gpu.ok = true;
    } catch (const std::exception &ex) {
        out.gpu.ok = false;
        out.gpu.message = ex.what();
    }
    return out;
}

bool query_set_lower_kind(QueryResident &res, LowerKindQ32 kind) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        res.message = "resident is not ready";
        return false;
    }
    p->l0_lower_kind = static_cast<int>(kind);
    return true;
}

LowerKindQ32 query_lower_kind(const QueryResident &res) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        return LowerKindQ32::Q32PointVote;
    }
    return static_cast<LowerKindQ32>(p->l0_lower_kind);
}

L0StackBound l0_subtree_stack_bound_any(const HostTree &tree) {
    const auto t0 = std::chrono::steady_clock::now();
    L0StackBound out;
    const int n = static_cast<int>(tree.nodes.size());
    std::vector<int> need(static_cast<std::size_t>(n), 0);
    std::vector<char> state(static_cast<std::size_t>(n), 0);
    auto compute_need = [&](auto &&self, int nid) -> int {
        if (nid < 0 || nid >= n) {
            return 1;
        }
        if (state[static_cast<std::size_t>(nid)] == 2) {
            return need[static_cast<std::size_t>(nid)];
        }
        if (state[static_cast<std::size_t>(nid)] == 1) {
            return 1;
        }
        state[static_cast<std::size_t>(nid)] = 1;
        const TreeNode &nd = tree.nodes[static_cast<std::size_t>(nid)];
        int val = 1;
        if (nd.tri_count == 0 && nd.child_count > 0) {
            const int k = static_cast<int>(nd.child_count);
            int mx = 1;
            for (int i = 0; i < k; ++i) {
                mx = std::max(mx, self(self, static_cast<int>(nd.child_begin) + i));
            }
            val = std::max(1, (k - 1) + mx);
        }
        need[static_cast<std::size_t>(nid)] = val;
        state[static_cast<std::size_t>(nid)] = 2;
        return val;
    };
    auto sim_high = [&](int entry) {
        std::vector<int> st;
        st.push_back(entry);
        int high = 1;
        int guard = 0;
        while (!st.empty() && guard < 10000000) {
            ++guard;
            const int nid = st.back();
            st.pop_back();
            if (nid < 0 || nid >= n) {
                continue;
            }
            const TreeNode &nd = tree.nodes[static_cast<std::size_t>(nid)];
            if (nd.tri_count > 0 || nd.child_count == 0) {
                continue;
            }
            std::vector<int> ch;
            for (int c = 0; c < static_cast<int>(nd.child_count); ++c) {
                ch.push_back(static_cast<int>(nd.child_begin) + c);
            }
            std::sort(ch.begin(), ch.end(), [&](int a, int b) {
                const int na = (a >= 0 && a < n) ? need[static_cast<std::size_t>(a)] : 1;
                const int nb = (b >= 0 && b < n) ? need[static_cast<std::size_t>(b)] : 1;
                if (na != nb) {
                    return na > nb;
                }
                return a < b;
            });
            for (int c = static_cast<int>(ch.size()) - 1; c >= 0; --c) {
                st.push_back(ch[static_cast<std::size_t>(c)]);
            }
            high = std::max(high, static_cast<int>(st.size()));
        }
        return high;
    };
    int topo = 0;
    int sim = 0;
    int l0 = 0;
    for (int i = 0; i < n; ++i) {
        compute_need(compute_need, i);
        if (i < static_cast<int>(tree.node_is_l0.size()) && tree.node_is_l0[static_cast<std::size_t>(i)]) {
            ++l0;
            topo = std::max(topo, need[static_cast<std::size_t>(i)]);
            sim = std::max(sim, sim_high(i));
        }
    }
    if (l0 == 0) {
        for (int i = 0; i < n; ++i) {
            topo = std::max(topo, need[static_cast<std::size_t>(i)]);
            sim = std::max(sim, sim_high(i));
        }
    }
    out.topo_max = topo;
    out.overflow_nodes = sim;
    out.l0_entries = l0;
    out.compiled_small = 64;
    const int bound = std::max(topo, sim);
    if (bound <= 64) {
        out.chosen_small = 64;
        out.reason = (topo == sim) ? "any_order_topo_max_le_64" : "any_order_sim_mismatch_use_max_le_64";
    } else if (bound <= 128) {
        out.chosen_small = 128;
        out.reason = "any_order_bound_le_128";
    } else if (bound <= 256) {
        out.chosen_small = 256;
        out.reason = "any_order_bound_le_256";
    } else if (bound <= 512) {
        out.chosen_small = 512;
        out.reason = "any_order_bound_le_512";
    } else {
        out.chosen_small = 512;
        out.reason = "any_order_bound_gt_512_keep_512_with_overflow_check";
    }
    out.prep_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return out;
}

L0StackBound l0_subtree_stack_bound(const HostTree &tree) { return l0_subtree_stack_bound_any(tree); }

bool query_set_stack_capacity(QueryResident &res, int cap) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        res.message = "resident is not ready";
        return false;
    }
    if (cap != 64 && cap != 128 && cap != 256 && cap != 512) {
        res.message = "invalid small stack cap";
        return false;
    }
    p->small_stack_cap = cap;
    return true;
}

int query_stack_capacity(const QueryResident &res) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        return 64;
    }
    return p->small_stack_cap;
}

L0DiagResult query_lower_diag_mapped(QueryResident &, const std::vector<QueryPackage> &,
                                                    const QueryRunConfig &, const LeafCsr &,
                                                    std::vector<L0BlockMapRec> *) {
    L0DiagResult out;
    out.trav.gpu.ok = false;
    out.trav.gpu.message = "Experimental lower diagnostics were removed from the production backend.";
    return out;
}

L0DiagResult query_lower_diag(QueryResident &res, const std::vector<QueryPackage> &packages,
                                             const QueryRunConfig &config, const LeafCsr &frozen) {
    return query_lower_diag_mapped(res, packages, config, frozen, nullptr);
}

NearSortResult query_near_sort_stats(QueryResident &) {
    NearSortResult out;
    out.ok = false;
    out.message = "Near-First sort statistics were removed from the production backend.";
    return out;
}

NearBoundResult query_near_bound_stats(QueryResident &, const std::vector<QueryPackage> &,
                                                   const QueryRunConfig &, const LeafCsr &) {
    NearBoundResult out;
    out.ok = false;
    out.message = "Near-First bound statistics were removed from the production backend.";
    return out;
}

NearConsumeResult query_near_consume(QueryResident &) {
    NearConsumeResult out;
    out.ok = false;
    out.message = "Near-First consume diagnostics were removed from the production backend.";
    return out;
}

double query_last_sort_s(const QueryResident &) { return 0; }

int query_lower_overflow_packages(QueryResident &res) {
    auto *p = static_cast<QueryResidentImpl *>(res.impl);
    if (!res.ok || p == nullptr) {
        return 0;
    }
    try {
        return count_lower_ov(p, p->n_pkg);
    } catch (...) {
        return -1;
    }
}

NearHitTraceResult query_near_hit_trace(QueryResident &, const std::vector<QueryPackage> &,
                                                    const QueryRunConfig &, const LeafCsr &, int) {
    NearHitTraceResult out;
    out.ok = false;
    out.message = "Near-First hit traces were removed from the production backend.";
    return out;
}

} // namespace SPH::adaptive_gpu
