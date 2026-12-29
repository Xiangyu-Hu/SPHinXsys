#include "adaptive_tree.hpp"

#include "build_diag.hpp"
#include "numeric_guard.hpp"
#include "spatial_tree.hpp"

#include <cuda_runtime.h>

#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_scan.cuh>
#include <cub/device/device_select.cuh>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{
namespace {

using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

#define GB_CHECK(cmd)                                                                                                  \
    do {                                                                                                               \
        const cudaError_t e_ = (cmd);                                                                                  \
        if (e_ != cudaSuccess) {                                                                                       \
            throw std::runtime_error(std::string("build_adaptive_tree: ") + cudaGetErrorString(e_) + " @ " #cmd);       \
        }                                                                                                              \
    } while (0)

cudaError_t diag_memcpy(void *dst, const void *src, std::size_t bytes, cudaMemcpyKind kind) {
    const auto t0 = Clock::now();
    const cudaError_t rc = cudaMemcpy(dst, src, bytes, kind);
    const char *name = "D2D";
    if (kind == cudaMemcpyDeviceToHost) {
        name = "D2H";
    } else if (kind == cudaMemcpyHostToDevice) {
        name = "H2D";
    }
    build_diag_note_copy(name, bytes, elapsed(t0));
    return rc;
}

template <typename T> cudaError_t diag_malloc(T **p, std::size_t bytes) {
    const auto t0 = Clock::now();
    const cudaError_t rc = cudaMalloc(p, bytes);
    build_diag_note_alloc("cuda", "cudaMalloc", bytes, elapsed(t0), static_cast<int>(rc), *p);
    return rc;
}

cudaError_t diag_free(void *p) {
    const auto t0 = Clock::now();
    const cudaError_t rc = cudaFree(p);
    build_diag_note_free("cuda", "cudaFree", 0, elapsed(t0), static_cast<int>(rc), p);
    return rc;
}

template <typename T> struct DevBuf {
    T *p = nullptr;
    std::size_t cap = 0;

    DevBuf() = default;
    DevBuf(const DevBuf &) = delete;
    DevBuf &operator=(const DevBuf &) = delete;
    ~DevBuf() {
        if (p != nullptr) {
            const auto t_free = Clock::now();
            const cudaError_t free_rc = cudaFree(p);
            build_diag_note_free("DevBuf", "cudaFree", cap * sizeof(T), elapsed(t_free), static_cast<int>(free_rc), p);
        }
    }

    void resize(std::size_t n) {
        if (n > cap) {
            std::size_t c = cap ? cap : 1024;
            while (c < n) {
                c *= 2;
            }
            T *np = nullptr;
            const auto t_alloc = Clock::now();
            const cudaError_t alloc_rc = cudaMalloc(&np, c * sizeof(T));
            build_diag_note_alloc("DevBuf", "cudaMalloc", c * sizeof(T), elapsed(t_alloc), static_cast<int>(alloc_rc), np);
            GB_CHECK(alloc_rc);
            if (p != nullptr && cap > 0) {
                GB_CHECK(diag_memcpy(np, p, cap * sizeof(T), cudaMemcpyDeviceToDevice));
                const auto t_free = Clock::now();
                const cudaError_t free_rc = cudaFree(p);
                build_diag_note_free("DevBuf", "cudaFree", cap * sizeof(T), elapsed(t_free), static_cast<int>(free_rc), p);
            }
            p = np;
            cap = c;
        }
    }
};

struct CubTemp {
    void *p = nullptr;
    std::size_t cap = 0;
    ~CubTemp() {
        if (p != nullptr) {
            const auto t_free = Clock::now();
            const cudaError_t free_rc = cudaFree(p);
            build_diag_note_free("CubTemp", "cudaFree", cap, elapsed(t_free), static_cast<int>(free_rc), p);
        }
    }

    void resize(std::size_t n) {
        if (n > cap) {
            if (p != nullptr) {
                const auto t_free = Clock::now();
                const cudaError_t free_rc = cudaFree(p);
                build_diag_note_free("CubTemp", "cudaFree", cap, elapsed(t_free), static_cast<int>(free_rc), p);
            }
            const auto t_alloc = Clock::now();
            const cudaError_t alloc_rc = cudaMalloc(&p, n);
            build_diag_note_alloc("CubTemp", "cudaMalloc", n, elapsed(t_alloc), static_cast<int>(alloc_rc), p);
            GB_CHECK(alloc_rc);
            cap = n;
        }
    }
};

struct LogicalNode {
    float lo[3];
    float hi[3];
    std::uint32_t child_begin; // 全局 child_buf 下标（内部节点）
    std::uint32_t child_count;
    std::uint32_t tri_begin; // 叶：hist_perm[hist] 内区间
    std::uint32_t tri_count;
    int cell[3];
    int level;           // 空间层；合并节点为 -1
    std::uint32_t hist;  // tri_begin 指向的快照
    std::uint32_t flags; // bit0 叶，bit1 Source L0 入口
    std::uint32_t reason; // 0 capacity, 1 max_depth, 2 indistinguishable
};

constexpr std::uint32_t kFlagLeaf = 1u;
constexpr std::uint32_t kFlagL0 = 2u;

constexpr int kTpb = 256;

int grid_of(int n) { return n > 0 ? (n + kTpb - 1) / kTpb : 1; }

// ---------- 基础 kernel ----------

__global__ void k_iota(int *p, int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        p[i] = i;
    }
}

__global__ void k_range(int *p, int base, int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        p[i] = base + i;
    }
}

__global__ void k_flip(const std::uint32_t *in, std::uint32_t *out, int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        out[i] = in[i] ^ 0x80000000u;
    }
}

__global__ void k_dec(std::uint32_t *p, int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        p[i] -= 1u;
    }
}

// 按 idxout 重排四个数组（稳定 LSD 的一趟；调用方负责 ping-pong）。
__global__ void k_gather4(const int *idx, const std::uint32_t *ax, const std::uint32_t *ay, const std::uint32_t *az,
                          const int *av, std::uint32_t *bx, std::uint32_t *by, std::uint32_t *bz, int *bv, int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    const int s = idx[i];
    bx[i] = ax[s];
    by[i] = ay[s];
    bz[i] = az[s];
    bv[i] = av[s];
}

__global__ void k_copy4(std::uint32_t *dst_x, std::uint32_t *dst_y, std::uint32_t *dst_z, int *dst_v,
                        const std::uint32_t *sx, const std::uint32_t *sy, const std::uint32_t *sz, const int *sv,
                        int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    dst_x[i] = sx[i];
    dst_y[i] = sy[i];
    dst_z[i] = sz[i];
    dst_v[i] = sv[i];
}

// (x,y,z) 字典序稳定 LSD 排序：键分量可为负（内部符号翻转保序），值数组随键重排。
void sort3(std::uint32_t *kx, std::uint32_t *ky, std::uint32_t *kz, int *val, int n, DevBuf<std::uint32_t> &bakx,
           DevBuf<std::uint32_t> &baky, DevBuf<std::uint32_t> &bakz, DevBuf<int> &bakv, DevBuf<std::uint32_t> &flip,
           DevBuf<std::uint32_t> &kout, DevBuf<int> &idx, DevBuf<int> &idxout, CubTemp &temp) {
    bakx.resize(n);
    baky.resize(n);
    bakz.resize(n);
    bakv.resize(n);
    flip.resize(n);
    kout.resize(n);
    idx.resize(n);
    idxout.resize(n);
    for (int pass = 2; pass >= 0; --pass) {
        const std::uint32_t *comp = (pass == 2) ? kz : (pass == 1 ? ky : kx);
        k_flip<<<grid_of(n), kTpb>>>(comp, flip.p, n);
        k_iota<<<grid_of(n), kTpb>>>(idx.p, n);
        std::size_t temp_bytes = 0;
        cub::DeviceRadixSort::SortPairs(nullptr, temp_bytes, flip.p, kout.p, idx.p, idxout.p, n);
        temp.resize(temp_bytes);
        cub::DeviceRadixSort::SortPairs(temp.p, temp_bytes, flip.p, kout.p, idx.p, idxout.p, n);
        k_gather4<<<grid_of(n), kTpb>>>(idxout.p, kx, ky, kz, val, bakx.p, baky.p, bakz.p, bakv.p, n);
        k_copy4<<<grid_of(n), kTpb>>>(kx, ky, kz, val, bakx.p, baky.p, bakz.p, bakv.p, n);
    }
}

// 每三角形 double 质心（与 CPU centroid_of 同序运算）、L0 格、保守三角形盒。
__global__ void k_precompute(const double *vx, const double *vy, const double *vz, const int *f0, const int *f1,
                             const int *f2, int n, double ox, double oy, double oz, double h0, double *cx, double *cy,
                             double *cz, int *ix0, int *iy0, int *iz0, float *taabb) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= n) {
        return;
    }
    const int a = f0[t], b = f1[t], c = f2[t];
    const double ax = vx[a], ay = vy[a], az = vz[a];
    const double bx = vx[b], by = vy[b], bz = vz[b];
    const double cxv = vx[c], cyv = vy[c], czv = vz[c];
    cx[t] = (ax + bx + cxv) / 3.0;
    cy[t] = (ay + by + cyv) / 3.0;
    cz[t] = (az + bz + czv) / 3.0;
    ix0[t] = static_cast<int>(floor((cx[t] - ox) / h0));
    iy0[t] = static_cast<int>(floor((cy[t] - oy) / h0));
    iz0[t] = static_cast<int>(floor((cz[t] - oz) / h0));
    const float f[9] = {static_cast<float>(ax), static_cast<float>(ay), static_cast<float>(az),
                        static_cast<float>(bx), static_cast<float>(by), static_cast<float>(bz),
                        static_cast<float>(cxv), static_cast<float>(cyv), static_cast<float>(czv)};
    float lo[3] = {f[0], f[1], f[2]};
    float hi[3] = {f[0], f[1], f[2]};
    for (int k = 1; k < 3; ++k) {
        for (int a2 = 0; a2 < 3; ++a2) {
            lo[a2] = fminf(lo[a2], f[k * 3 + a2]);
            hi[a2] = fmaxf(hi[a2], f[k * 3 + a2]);
        }
    }
    taabb[t * 6 + 0] = bump_down(lo[0]);
    taabb[t * 6 + 1] = bump_down(lo[1]);
    taabb[t * 6 + 2] = bump_down(lo[2]);
    taabb[t * 6 + 3] = bump_up(hi[0]);
    taabb[t * 6 + 4] = bump_up(hi[1]);
    taabb[t * 6 + 5] = bump_up(hi[2]);
}

// 把每个组号写进其区间（组区间覆盖 [0,m)）。
__global__ void k_fill_grank(const std::uint32_t *gbegin, int ngrp, std::uint32_t *grank) {
    const int g = blockIdx.x;
    if (g >= ngrp) {
        return;
    }
    for (std::uint32_t i = gbegin[g] + threadIdx.x; i < gbegin[g + 1]; i += blockDim.x) {
        grank[i] = static_cast<std::uint32_t>(g);
    }
}

// 深度 d 的子格 digit（dx*4+dy*2+dz，与 CPU 字典序孩子序一致），并组装 64 位排序键。
__global__ void k_digit(const int *perm, int m, const double *cx, const double *cy, const double *cz, double ox, double oy,
                        double oz, double h, const std::uint32_t *grank, std::uint64_t *key) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= m) {
        return;
    }
    const int t = perm[i];
    const int ix = static_cast<int>(floor((cx[t] - ox) / h));
    const int iy = static_cast<int>(floor((cy[t] - oy) / h));
    const int iz = static_cast<int>(floor((cz[t] - oz) / h));
    const std::uint32_t digit = static_cast<std::uint32_t>((ix & 1) * 4 + (iy & 1) * 2 + (iz & 1));
    key[i] = (static_cast<std::uint64_t>(grank[i]) << 32) | (static_cast<std::uint64_t>(digit) << 28) |
             static_cast<std::uint32_t>(t);
}

__global__ void k_seg_flags64(const std::uint64_t *key, int m, std::uint32_t *flags) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= m) {
        return;
    }
    flags[i] = (i == 0 || (key[i] >> 28) != (key[i - 1] >> 28)) ? 1u : 0u;
}

__global__ void k_seg_flags3(const std::uint32_t *kx, const std::uint32_t *ky, const std::uint32_t *kz, int n,
                             std::uint32_t *flags) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    flags[i] = (i == 0 || kx[i] != kx[i - 1] || ky[i] != ky[i - 1] || kz[i] != kz[i - 1]) ? 1u : 0u;
}

__global__ void k_seg_begin(const std::uint32_t *flags, const std::uint32_t *seg, int m, std::uint32_t *seg_begin) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < m && flags[i]) {
        seg_begin[seg[i]] = static_cast<std::uint32_t>(i);
    }
}

__global__ void k_set_u32(std::uint32_t *p, std::uint32_t v) { *p = v; }

__global__ void k_init_child_begin(LogicalNode *nodes, std::uint32_t id0, std::uint32_t id1) {
    const std::uint32_t i = id0 + blockIdx.x * blockDim.x + threadIdx.x;
    if (i < id1) {
        nodes[i].child_begin = 0xffffffffu;
        nodes[i].child_count = 0;
    }
}

// 每个子组一个线程：计数、重合质心检查、建逻辑节点、写子 CSR 与父区间。
__global__ void k_make_children(const std::uint64_t *key, const int *sval, const std::uint32_t *seg_begin, int nchild,
                                std::uint32_t node_base, std::uint32_t child_base, const std::uint32_t *gparent,
                                const double *cx, const double *cy, const double *cz, double ox, double oy, double oz,
                                double h, int level, int max_level, int usable_next, std::uint32_t hist,
                                std::uint32_t *child_buf, LogicalNode *nodes, std::uint32_t *seg_active) {
    const int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= nchild) {
        return;
    }
    const std::uint32_t begin = seg_begin[s];
    const std::uint32_t end = seg_begin[s + 1];
    const std::uint32_t count = end - begin;
    const std::uint32_t grank = static_cast<std::uint32_t>(key[begin] >> 32);
    const std::uint32_t parent = gparent[grank];

    double mn[3] = {std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
                    std::numeric_limits<double>::max()};
    double mx[3] = {std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest(),
                    std::numeric_limits<double>::lowest()};
    for (std::uint32_t i = begin; i < end; ++i) {
        const int t = sval[i];
        mn[0] = fmin(mn[0], cx[t]);
        mn[1] = fmin(mn[1], cy[t]);
        mn[2] = fmin(mn[2], cz[t]);
        mx[0] = fmax(mx[0], cx[t]);
        mx[1] = fmax(mx[1], cy[t]);
        mx[2] = fmax(mx[2], cz[t]);
    }
    const bool coincide = (mn[0] == mx[0]) && (mn[1] == mx[1]) && (mn[2] == mx[2]);

    const bool leaf =
        count <= static_cast<std::uint32_t>(kLeafCap) || level >= max_level || !usable_next || coincide;
    const std::uint32_t id = node_base + static_cast<std::uint32_t>(s);
    child_buf[child_base + s] = id;

    LogicalNode nd{};
    const int t0 = sval[begin];
    nd.cell[0] = static_cast<int>(floor((cx[t0] - ox) / h));
    nd.cell[1] = static_cast<int>(floor((cy[t0] - oy) / h));
    nd.cell[2] = static_cast<int>(floor((cz[t0] - oz) / h));
    nd.level = level;
    nd.hist = hist;
    nd.flags = (leaf ? kFlagLeaf : 0u);
    if (leaf) {
        nd.reason = count <= static_cast<std::uint32_t>(kLeafCap) ? 0u : (level >= max_level ? 1u : 2u);
        nd.tri_begin = begin;
        nd.tri_count = count;
    } else {
        nd.reason = 0;
        nd.child_begin = 0xffffffffu;
        nd.child_count = 0;
        seg_active[s] = 1u;
    }
    nodes[id] = nd;

    atomicMin(&nodes[parent].child_begin, child_base + static_cast<std::uint32_t>(s));
    atomicAdd(&nodes[parent].child_count, 1u);
}

__global__ void k_active_flag(const std::uint32_t *seg_active, const std::uint32_t *seg, int m, std::uint32_t *flag) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < m) {
        flag[i] = seg_active[seg[i]];
    }
}

// 下一深度组表：起点 = 之前活动位置计数（inclusive），父 = 子组自己的逻辑节点。
__global__ void k_next_groups(const std::uint32_t *seg_begin, const std::uint32_t *pos_rank,
                              const std::uint32_t *seg_rank_incl, const std::uint32_t *seg_active, int nchild,
                              std::uint32_t node_base, std::uint32_t *gbegin_new, std::uint32_t *gparent_new) {
    const int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= nchild || !seg_active[s]) {
        return;
    }
    const std::uint32_t rank = seg_rank_incl[s] - 1u;
    const std::uint32_t begin = seg_begin[s];
    gbegin_new[rank] = (begin == 0) ? 0u : pos_rank[begin - 1];
    gparent_new[rank] = node_base + static_cast<std::uint32_t>(s);
}

// ---- 深度 0：L0 入口节点 ----
__global__ void k_l0_nodes(const int *sorted_perm, const std::uint32_t *seg_begin, int ncells,
                           std::uint32_t node_base, const int *ix0, const int *iy0, const int *iz0,
                           const double *cx, const double *cy, const double *cz, int usable1, LogicalNode *nodes) {
    const int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c >= ncells) {
        return;
    }
    const std::uint32_t begin = seg_begin[c];
    const std::uint32_t end = seg_begin[c + 1];
    const std::uint32_t count = end - begin;
    double mn[3] = {std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
                    std::numeric_limits<double>::max()};
    double mx[3] = {std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest(),
                    std::numeric_limits<double>::lowest()};
    for (std::uint32_t i = begin; i < end; ++i) {
        const int t = sorted_perm[i];
        mn[0] = fmin(mn[0], cx[t]);
        mn[1] = fmin(mn[1], cy[t]);
        mn[2] = fmin(mn[2], cz[t]);
        mx[0] = fmax(mx[0], cx[t]);
        mx[1] = fmax(mx[1], cy[t]);
        mx[2] = fmax(mx[2], cz[t]);
    }
    const bool coincide = (mn[0] == mx[0]) && (mn[1] == mx[1]) && (mn[2] == mx[2]);
    const bool leaf = count <= static_cast<std::uint32_t>(kLeafCap) || !usable1 || coincide;

    LogicalNode nd{};
    const int t0 = sorted_perm[begin];
    nd.cell[0] = ix0[t0];
    nd.cell[1] = iy0[t0];
    nd.cell[2] = iz0[t0];
    nd.level = 0;
    nd.hist = 0;
    nd.flags = kFlagL0 | (leaf ? kFlagLeaf : 0u);
    if (leaf) {
        nd.reason = count <= static_cast<std::uint32_t>(kLeafCap) ? 0u : 2u;
        nd.tri_begin = begin;
        nd.tri_count = count;
    } else {
        nd.reason = 0;
        nd.child_begin = 0xffffffffu;
        nd.child_count = 0;
    }
    nodes[node_base + static_cast<std::uint32_t>(c)] = nd;
}

// 深度 0 的活动标记：按位置查所属 L0 单元是否内部节点。
__global__ void k_l0_active_positions(const std::uint32_t *seg, const LogicalNode *nodes, std::uint32_t l0_base, int m,
                                      std::uint32_t *flag) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < m) {
        flag[i] = (nodes[l0_base + seg[i]].flags & kFlagLeaf) ? 0u : 1u;
    }
}

__global__ void k_cell_active(const LogicalNode *nodes, std::uint32_t l0_base, int ncells, std::uint32_t *cactive) {    const int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c < ncells) {
        cactive[c] = (nodes[l0_base + c].flags & kFlagLeaf) ? 0u : 1u;
    }
}

__global__ void k_l0_groups(const std::uint32_t *seg_begin, const std::uint32_t *pos_rank,
                            const std::uint32_t *crank_excl, const LogicalNode *nodes, std::uint32_t l0_base,
                            int ncells, std::uint32_t *gbegin, std::uint32_t *gparent) {
    const int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c >= ncells) {
        return;
    }
    if (nodes[l0_base + c].flags & kFlagLeaf) {
        return;
    }
    const std::uint32_t rank = crank_excl[c];
    const std::uint32_t begin = seg_begin[c];
    gbegin[rank] = (begin == 0) ? 0u : pos_rank[begin - 1];
    gparent[rank] = l0_base + static_cast<std::uint32_t>(c);
}

// ---- 合并树 ----
// apply_shift=true 仅第一轮：CPU 先把 L0 键平移 min，再逐级 >>1。
__global__ void k_key_shift(const LogicalNode *nodes, const int *cur, int n, const int *shift, int apply_shift,
                            std::uint32_t *kx, std::uint32_t *ky, std::uint32_t *kz) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    const LogicalNode &nd = nodes[static_cast<std::size_t>(cur[i])];
    if (apply_shift) {
        kx[i] = static_cast<std::uint32_t>((nd.cell[0] - shift[0]) >> 1);
        ky[i] = static_cast<std::uint32_t>((nd.cell[1] - shift[1]) >> 1);
        kz[i] = static_cast<std::uint32_t>((nd.cell[2] - shift[2]) >> 1);
    } else {
        kx[i] = static_cast<std::uint32_t>(nd.cell[0] >> 1);
        ky[i] = static_cast<std::uint32_t>(nd.cell[1] >> 1);
        kz[i] = static_cast<std::uint32_t>(nd.cell[2] >> 1);
    }
}

__global__ void k_min_cell(const LogicalNode *nodes, std::uint32_t base, int n, int *shift) {
    // 单 block 归约；n 大时循环
    int mx = std::numeric_limits<int>::max();
    int my = std::numeric_limits<int>::max();
    int mz = std::numeric_limits<int>::max();
    for (int i = threadIdx.x; i < n; i += blockDim.x) {
        mx = min(mx, nodes[base + i].cell[0]);
        my = min(my, nodes[base + i].cell[1]);
        mz = min(mz, nodes[base + i].cell[2]);
    }
    __shared__ int sx[32], sy[32], sz[32];
    const int lane = threadIdx.x & 31;
    const int wid = threadIdx.x >> 5;
    mx = min(mx, __shfl_down_sync(0xffffffffu, mx, 16));
    my = min(my, __shfl_down_sync(0xffffffffu, my, 16));
    mz = min(mz, __shfl_down_sync(0xffffffffu, mz, 16));
    mx = min(mx, __shfl_down_sync(0xffffffffu, mx, 8));
    my = min(my, __shfl_down_sync(0xffffffffu, my, 8));
    mz = min(mz, __shfl_down_sync(0xffffffffu, mz, 8));
    mx = min(mx, __shfl_down_sync(0xffffffffu, mx, 4));
    my = min(my, __shfl_down_sync(0xffffffffu, my, 4));
    mz = min(mz, __shfl_down_sync(0xffffffffu, mz, 4));
    mx = min(mx, __shfl_down_sync(0xffffffffu, mx, 2));
    my = min(my, __shfl_down_sync(0xffffffffu, my, 2));
    mz = min(mz, __shfl_down_sync(0xffffffffu, mz, 2));
    mx = min(mx, __shfl_down_sync(0xffffffffu, mx, 1));
    my = min(my, __shfl_down_sync(0xffffffffu, my, 1));
    mz = min(mz, __shfl_down_sync(0xffffffffu, mz, 1));
    if (lane == 0) {
        sx[wid] = mx;
        sy[wid] = my;
        sz[wid] = mz;
    }
    __syncthreads();
    if (wid == 0) {
        const int nw = (blockDim.x + 31) >> 5;
        mx = lane < nw ? sx[lane] : std::numeric_limits<int>::max();
        my = lane < nw ? sy[lane] : std::numeric_limits<int>::max();
        mz = lane < nw ? sz[lane] : std::numeric_limits<int>::max();
        for (int off = 16; off > 0; off >>= 1) {
            mx = min(mx, __shfl_down_sync(0xffffffffu, mx, off));
            my = min(my, __shfl_down_sync(0xffffffffu, my, off));
            mz = min(mz, __shfl_down_sync(0xffffffffu, mz, off));
        }
        if (lane == 0) {
            shift[0] = mx;
            shift[1] = my;
            shift[2] = mz;
        }
    }
}

__global__ void k_merge_parents(const std::uint32_t *seg_begin, int npar, std::uint32_t node_base,
                                std::uint32_t child_base, const int *sorted_cur, const std::uint32_t *kx,
                                const std::uint32_t *ky, const std::uint32_t *kz, std::uint32_t *child_buf,
                                LogicalNode *nodes) {
    const int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= npar) {
        return;
    }
    const std::uint32_t begin = seg_begin[s];
    const std::uint32_t end = seg_begin[s + 1];
    const std::uint32_t id = node_base + static_cast<std::uint32_t>(s);
    LogicalNode nd{};
    nd.cell[0] = static_cast<int>(kx[begin]);
    nd.cell[1] = static_cast<int>(ky[begin]);
    nd.cell[2] = static_cast<int>(kz[begin]);
    nd.level = -1;
    nd.hist = 0;
    nd.flags = 0;
    nd.reason = 0;
    nd.child_begin = child_base + begin;
    nd.child_count = end - begin;
    nodes[id] = nd;
    for (std::uint32_t i = begin; i < end; ++i) {
        child_buf[child_base + i] = static_cast<std::uint32_t>(sorted_cur[i]);
    }
}

// ---- BFS ----
__global__ void k_child_counts(const std::uint32_t *bfs, int lb, int le, const LogicalNode *nodes,
                               std::uint32_t *counts) {
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < le - lb) {
        counts[idx] = nodes[bfs[lb + idx]].child_count;
    }
}

__global__ void k_bfs_scatter(const std::uint32_t *bfs, int lb, int le, const std::uint32_t *off,
                              const LogicalNode *nodes, const std::uint32_t *child_buf, std::uint32_t next_begin,
                              std::uint32_t *bfs_out) {
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= le - lb) {
        return;
    }
    const LogicalNode &n = nodes[bfs[lb + idx]];
    for (std::uint32_t c = 0; c < n.child_count; ++c) {
        bfs_out[next_begin + off[idx] + c] = child_buf[n.child_begin + c];
    }
}

__global__ void k_pmap(const std::uint32_t *bfs, int n, std::uint32_t *pmap) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        pmap[bfs[i]] = static_cast<std::uint32_t>(i);
    }
}

// ---- 组装 packed TreeNode ----
__global__ void k_pack_nodes(const std::uint32_t *bfs, const std::uint32_t *pmap, const LogicalNode *nodes,
                             const std::uint32_t *child_buf, int n, TreeNode *out, std::uint8_t *d_l0, int *d_level,
                             int *d_cell, std::uint32_t *d_reason) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    const LogicalNode &src = nodes[bfs[i]];
    TreeNode sn{};
    if (src.child_count > 0) {
        sn.child_begin = pmap[child_buf[src.child_begin]];
        sn.child_count = src.child_count;
    }
    sn.tri_count = (src.flags & kFlagLeaf) ? src.tri_count : 0u;
    out[i] = sn;
    d_l0[i] = (src.flags & kFlagL0) ? 1 : 0;
    d_level[i] = src.level;
    d_cell[i * 3 + 0] = src.cell[0];
    d_cell[i * 3 + 1] = src.cell[1];
    d_cell[i * 3 + 2] = src.cell[2];
    d_reason[i] = src.reason;
}

__global__ void k_leaf_tri_begin(const std::uint32_t *scan, int n, TreeNode *out) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n && out[i].tri_count > 0) {
        out[i].tri_begin = scan[i];
    }
}

__global__ void k_geom_pack(const TreeNode *nodes, int n, const double *vx, const double *vy, const double *vz,
                            const int *f0, const int *f1, const int *f2, const int *const *hist_perm,
                            const std::uint32_t *bfs, const LogicalNode *logical, float *g0x, float *g0y, float *g0z,
                            float *g1x, float *g1y, float *g1z, float *g2x, float *g2y, float *g2z,
                            std::uint32_t *d_orig, std::uint32_t *d_packed) {
    const int leaf = blockIdx.x;
    if (leaf >= n) {
        return;
    }
    const TreeNode &nd = nodes[leaf];
    if (nd.tri_count == 0) {
        return;
    }
    const LogicalNode &src = logical[bfs[leaf]];
    const int *hist = hist_perm[src.hist];
    for (std::uint32_t j = threadIdx.x; j < nd.tri_count; j += blockDim.x) {
        const int orig = hist[src.tri_begin + j];
        const int a = f0[orig], b = f1[orig], c = f2[orig];
        const std::uint32_t pos = nd.tri_begin + j;
        g0x[pos] = static_cast<float>(vx[a]);
        g0y[pos] = static_cast<float>(vy[a]);
        g0z[pos] = static_cast<float>(vz[a]);
        g1x[pos] = static_cast<float>(vx[b]);
        g1y[pos] = static_cast<float>(vy[b]);
        g1z[pos] = static_cast<float>(vz[b]);
        g2x[pos] = static_cast<float>(vx[c]);
        g2y[pos] = static_cast<float>(vy[c]);
        g2z[pos] = static_cast<float>(vz[c]);
        d_orig[pos] = static_cast<std::uint32_t>(orig);
        d_packed[orig] = pos;
    }
}

// ---- AABB ----
__global__ void k_w_of(const TreeNode *nodes, int n, std::uint32_t *w) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        w[i] = nodes[i].tri_count; // 内部节点为 0
    }
}

__global__ void k_leaf_aabb(TreeNode *nodes, int n, const float *taabb, const std::uint32_t *d_orig) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n || nodes[i].tri_count == 0) {
        return;
    }
    TreeNode &nd = nodes[i];
    float lo[3] = {std::numeric_limits<float>::max(), std::numeric_limits<float>::max(),
                   std::numeric_limits<float>::max()};
    float hi[3] = {-std::numeric_limits<float>::max(), -std::numeric_limits<float>::max(),
                   -std::numeric_limits<float>::max()};
    for (std::uint32_t j = 0; j < nd.tri_count; ++j) {
        const std::uint32_t orig = d_orig[nd.tri_begin + j];
        const float *tb = taabb + static_cast<std::size_t>(orig) * 6;
        for (int a = 0; a < 3; ++a) {
            lo[a] = fminf(lo[a], tb[a]);
            hi[a] = fmaxf(hi[a], tb[3 + a]);
        }
    }
    nd.aabb.lo[0] = bump_down(lo[0]);
    nd.aabb.lo[1] = bump_down(lo[1]);
    nd.aabb.lo[2] = bump_down(lo[2]);
    nd.aabb.hi[0] = bump_up(hi[0]);
    nd.aabb.hi[1] = bump_up(hi[1]);
    nd.aabb.hi[2] = bump_up(hi[2]);
}

__global__ void k_internal_aabb(TreeNode *nodes, int lb, int le) {
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= le - lb) {
        return;
    }
    TreeNode &nd = nodes[lb + idx];
    if (nd.child_count == 0) {
        return;
    }
    float lo[3] = {std::numeric_limits<float>::max(), std::numeric_limits<float>::max(),
                   std::numeric_limits<float>::max()};
    float hi[3] = {-std::numeric_limits<float>::max(), -std::numeric_limits<float>::max(),
                   -std::numeric_limits<float>::max()};
    for (std::uint32_t c = 0; c < nd.child_count; ++c) {
        const TreeNode &ch = nodes[nd.child_begin + c];
        for (int a = 0; a < 3; ++a) {
            lo[a] = fminf(lo[a], ch.aabb.lo[a]);
            hi[a] = fmaxf(hi[a], ch.aabb.hi[a]);
        }
    }
    nd.aabb.lo[0] = bump_down(lo[0]);
    nd.aabb.lo[1] = bump_down(lo[1]);
    nd.aabb.lo[2] = bump_down(lo[2]);
    nd.aabb.hi[0] = bump_up(hi[0]);
    nd.aabb.hi[1] = bump_up(hi[1]);
    nd.aabb.hi[2] = bump_up(hi[2]);
}

__global__ void k_final_stats(const TreeNode *nodes, const std::uint8_t *d_l0, int n, int *stats) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    if (nodes[i].tri_count > 0) {
        atomicAdd(stats + 0, 1);
        atomicMax(stats + 3, static_cast<int>(nodes[i].tri_count));
    } else {
        atomicAdd(stats + 1, 1);
        atomicMax(stats + 2, static_cast<int>(nodes[i].child_count));
    }
    if (d_l0[i]) {
        atomicAdd(stats + 4, 1);
    }
}

} // namespace

bool gpu_mesh_upload(const Mesh &mesh, GpuMesh &out, std::string &err) {
    const auto t0 = Clock::now();
    try {
        out = GpuMesh{};
        const std::size_t nv = mesh.vertices.size();
        const std::size_t nf = mesh.faces.size();
        if (nv == 0 || nf == 0) {
            err = "空网格";
            return false;
        }
        std::vector<double> hx(nv), hy(nv), hz(nv);
        std::vector<int> f0(nf), f1(nf), f2(nf);
        for (std::size_t i = 0; i < nv; ++i) {
            hx[i] = mesh.vertices[i][0];
            hy[i] = mesh.vertices[i][1];
            hz[i] = mesh.vertices[i][2];
        }
        for (std::size_t i = 0; i < nf; ++i) {
            f0[i] = mesh.faces[i][0];
            f1[i] = mesh.faces[i][1];
            f2[i] = mesh.faces[i][2];
        }
        GB_CHECK(diag_malloc(&out.d_vx, nv * sizeof(double)));
        GB_CHECK(diag_malloc(&out.d_vy, nv * sizeof(double)));
        GB_CHECK(diag_malloc(&out.d_vz, nv * sizeof(double)));
        GB_CHECK(diag_malloc(&out.d_f0, nf * sizeof(int)));
        GB_CHECK(diag_malloc(&out.d_f1, nf * sizeof(int)));
        GB_CHECK(diag_malloc(&out.d_f2, nf * sizeof(int)));
        GB_CHECK(diag_memcpy(out.d_vx, hx.data(), nv * sizeof(double), cudaMemcpyHostToDevice));
        GB_CHECK(diag_memcpy(out.d_vy, hy.data(), nv * sizeof(double), cudaMemcpyHostToDevice));
        GB_CHECK(diag_memcpy(out.d_vz, hz.data(), nv * sizeof(double), cudaMemcpyHostToDevice));
        GB_CHECK(diag_memcpy(out.d_f0, f0.data(), nf * sizeof(int), cudaMemcpyHostToDevice));
        GB_CHECK(diag_memcpy(out.d_f1, f1.data(), nf * sizeof(int), cudaMemcpyHostToDevice));
        GB_CHECK(diag_memcpy(out.d_f2, f2.data(), nf * sizeof(int), cudaMemcpyHostToDevice));
        out.vert_count = static_cast<int>(nv);
        out.tri_count = static_cast<int>(nf);
        out.bytes = 3 * nv * sizeof(double) + 3 * nf * sizeof(int);
        GB_CHECK(cudaDeviceSynchronize());
        out.upload_s = elapsed(t0);
        return true;
    } catch (const std::exception &ex) {
        err = ex.what();
        gpu_mesh_free(out);
        return false;
    }
}

void gpu_mesh_free(GpuMesh &mesh) {
    diag_free(mesh.d_vx);
    diag_free(mesh.d_vy);
    diag_free(mesh.d_vz);
    diag_free(mesh.d_f0);
    diag_free(mesh.d_f1);
    diag_free(mesh.d_f2);
    mesh = GpuMesh{};
}

bool build_adaptive_tree(const GpuMesh &mesh, const SourceGrid &source, DeviceTree &out, std::string &err) {
    const auto t_total = Clock::now();
    DeviceTree result{};
    try {
        const int n = mesh.tri_count;
        if (n <= 0) {
            err = "空网格";
            return false;
        }
        if (n >= (1 << 28)) {
            err = "三角形数超过 2^28，64 位排序键放不下";
            return false;
        }
        if (!(source.h > 0.0) || !std::isfinite(source.h)) {
            err = "Source Cell 边长非法";
            return false;
        }

        // 每级 h 与可用性（与 CPU level_h / next_level_usable 一致）
        double hlevel[kAdaptiveMaxLevel + 2];
        int usable[kAdaptiveMaxLevel + 2];
        for (int d = 0; d <= kAdaptiveMaxLevel + 1; ++d) {
            hlevel[d] = std::ldexp(source.h, -d);
            usable[d] = (hlevel[d] > 0.0 && std::isfinite(hlevel[d])) ? 1 : 0;
        }

        CubTemp temp;
        DevBuf<std::uint32_t> d_one;
        d_one.resize(4);

        const auto t_key = Clock::now();
        DevBuf<double> d_cx, d_cy, d_cz;
        DevBuf<int> d_ix0, d_iy0, d_iz0;
        DevBuf<float> d_taabb;
        d_cx.resize(n);
        d_cy.resize(n);
        d_cz.resize(n);
        d_ix0.resize(n);
        d_iy0.resize(n);
        d_iz0.resize(n);
        d_taabb.resize(static_cast<std::size_t>(n) * 6);
        k_precompute<<<grid_of(n), kTpb>>>(mesh.d_vx, mesh.d_vy, mesh.d_vz, mesh.d_f0, mesh.d_f1, mesh.d_f2, n,
                                           source.origin[0], source.origin[1], source.origin[2], source.h, d_cx.p,
                                           d_cy.p, d_cz.p, d_ix0.p, d_iy0.p, d_iz0.p, d_taabb.p);

        // ---- 初始 L0 排序（值 = 三角形号，稳定排序保持平局原序 = 原号升序）----
        DevBuf<std::uint32_t> d_skx, d_sky, d_skz;
        DevBuf<int> d_perm;
        d_skx.resize(n);
        d_sky.resize(n);
        d_skz.resize(n);
        d_perm.resize(n);
        GB_CHECK(diag_memcpy(d_skx.p, d_ix0.p, sizeof(std::uint32_t) * n, cudaMemcpyDeviceToDevice));
        GB_CHECK(diag_memcpy(d_sky.p, d_iy0.p, sizeof(std::uint32_t) * n, cudaMemcpyDeviceToDevice));
        GB_CHECK(diag_memcpy(d_skz.p, d_iz0.p, sizeof(std::uint32_t) * n, cudaMemcpyDeviceToDevice));
        k_iota<<<grid_of(n), kTpb>>>(d_perm.p, n);
        {
            DevBuf<std::uint32_t> bakx, baky, bakz, flip, kout;
            DevBuf<int> bakv, idx, idxout;
            sort3(d_skx.p, d_sky.p, d_skz.p, d_perm.p, n, bakx, baky, bakz, bakv, flip, kout, idx, idxout, temp);
        }

        // L0 分段
        DevBuf<std::uint32_t> d_flags, d_seg, d_seg_begin, d_pos_rank;
        d_flags.resize(n);
        d_seg.resize(n);
        d_pos_rank.resize(n);
        k_seg_flags3<<<grid_of(n), kTpb>>>(d_skx.p, d_sky.p, d_skz.p, n, d_flags.p);
        std::size_t tb = 0;
        cub::DeviceScan::InclusiveSum(nullptr, tb, d_flags.p, d_seg.p, n);
        temp.resize(tb);
        cub::DeviceScan::InclusiveSum(temp.p, tb, d_flags.p, d_seg.p, n);
        int ncells = 0;
        GB_CHECK(diag_memcpy(&ncells, d_seg.p + (n - 1), sizeof(int), cudaMemcpyDeviceToHost));
        k_dec<<<grid_of(n), kTpb>>>(d_seg.p, n);
        d_seg_begin.resize(static_cast<std::size_t>(ncells) + 1);
        k_seg_begin<<<grid_of(n), kTpb>>>(d_flags.p, d_seg.p, n, d_seg_begin.p);
        k_set_u32<<<1, 1>>>(d_seg_begin.p + ncells, static_cast<std::uint32_t>(n));

        // ---- 逻辑节点池与子 CSR（增长式）----
        DevBuf<LogicalNode> d_nodes;
        const std::size_t Ntri = static_cast<std::size_t>(n);
        const std::size_t request = gpu_compact_pool() ? (Ntri / 8 + (Ntri % 8 != 0 ? 1 : 0))
                                                         : (2 * Ntri + 64);
        if (request < Ntri / 8) {
            throw std::runtime_error("节点池初始请求溢出");
        }
        gpu_pool_stats_reset();
        gpu_pool_stats().request = request;
        gpu_pool_stats().compact = gpu_compact_pool() ? 1 : 0;
        d_nodes.resize(request);
        std::uint64_t node_cap = d_nodes.cap;
        gpu_pool_stats().init_cap = d_nodes.cap;
        std::uint32_t node_count = 0;
        std::uint64_t child_cap = 0;
        std::uint32_t child_count = 0;
        DevBuf<std::uint32_t> d_child_buf;
        auto reserve_nodes = [&](std::uint32_t add) {
            if (add > 0 && node_count > std::numeric_limits<std::uint32_t>::max() - add) {
                throw std::runtime_error("节点计数溢出");
            }
            const std::uint64_t need = static_cast<std::uint64_t>(node_count) + add;
            if (need > node_cap) {
                const std::uint64_t old_cap = node_cap;
                while (need > node_cap) {
                    if (node_cap > (std::numeric_limits<std::uint64_t>::max() - 64) / 2) {
                        throw std::runtime_error("节点池容量溢出");
                    }
                    node_cap = node_cap * 2 + 64;
                }
                if (node_cap > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
                    throw std::runtime_error("节点池容量超出 size_t");
                }
                d_nodes.resize(static_cast<std::size_t>(node_cap));
                GpuPoolGrowth ev;
                ev.stage = build_diag().stage;
                ev.old_cap = old_cap;
                ev.new_cap = d_nodes.cap;
                ev.copy_bytes = old_cap * sizeof(LogicalNode);
                ev.coexist_bytes = (old_cap + d_nodes.cap) * sizeof(LogicalNode);
                ev.node_count = node_count;
                gpu_pool_stats().events.push_back(ev);
                gpu_pool_stats().growths += 1;
                node_cap = d_nodes.cap;
            }
        };
        auto reserve_children = [&](std::uint32_t add) {
            if (static_cast<std::uint64_t>(child_count) + add > child_cap) {
                while (static_cast<std::uint64_t>(child_count) + add > child_cap) {
                    child_cap = child_cap * 2 + 64;
                }
                d_child_buf.resize(child_cap);
            }
        };

        // hist 快照（d_hist[d] = 深度 d 的排序后三角形序列）
        DevBuf<int> d_hist[kAdaptiveMaxLevel + 1];
        d_hist[0].resize(n);
        GB_CHECK(diag_memcpy(d_hist[0].p, d_perm.p, sizeof(int) * n, cudaMemcpyDeviceToDevice));

        // ---- 深度 0：L0 入口 ----
        reserve_nodes(static_cast<std::uint32_t>(ncells));
        k_l0_nodes<<<grid_of(ncells), kTpb>>>(d_perm.p, d_seg_begin.p, ncells, node_count, d_ix0.p, d_iy0.p, d_iz0.p,
                                              d_cx.p, d_cy.p, d_cz.p, usable[1], d_nodes.p);
        const std::uint32_t l0_base = node_count;
        node_count += static_cast<std::uint32_t>(ncells);

        // 活动 L0 组 → 组表 + 压缩工作序列
        DevBuf<std::uint32_t> d_active_flag, d_cactive, d_crank;
        d_active_flag.resize(n);
        d_cactive.resize(ncells);
        d_crank.resize(ncells);
        k_l0_active_positions<<<grid_of(n), kTpb>>>(d_seg.p, d_nodes.p, l0_base, n, d_active_flag.p);
        tb = 0;
        cub::DeviceScan::InclusiveSum(nullptr, tb, d_active_flag.p, d_pos_rank.p, n);
        temp.resize(tb);
        cub::DeviceScan::InclusiveSum(temp.p, tb, d_active_flag.p, d_pos_rank.p, n);
        int m = 0;
        GB_CHECK(diag_memcpy(&m, d_pos_rank.p + (n - 1), sizeof(int), cudaMemcpyDeviceToHost));
        DevBuf<int> d_work, d_work2;
        d_work.resize(n);
        std::size_t tsel = 0;
        cub::DeviceSelect::Flagged(nullptr, tsel, d_perm.p, d_active_flag.p, d_work.p, d_one.p, n);
        temp.resize(tsel);
        cub::DeviceSelect::Flagged(temp.p, tsel, d_perm.p, d_active_flag.p, d_work.p, d_one.p, n);
        k_cell_active<<<grid_of(ncells), kTpb>>>(d_nodes.p, l0_base, ncells, d_cactive.p);
        tb = 0;
        cub::DeviceScan::ExclusiveSum(nullptr, tb, d_cactive.p, d_crank.p, ncells);
        temp.resize(tb);
        cub::DeviceScan::ExclusiveSum(temp.p, tb, d_cactive.p, d_crank.p, ncells);
        int nag = 0;
        GB_CHECK(diag_memcpy(&nag, d_crank.p + (ncells - 1), sizeof(int), cudaMemcpyDeviceToHost));
        int last_active = 0;
        GB_CHECK(diag_memcpy(&last_active, d_cactive.p + (ncells - 1), sizeof(int), cudaMemcpyDeviceToHost));
        nag += last_active;

        DevBuf<std::uint32_t> d_gbegin_a, d_gparent_a, d_gbegin_b, d_gparent_b;
        d_gbegin_a.resize(static_cast<std::size_t>(nag) + 1);
        d_gparent_a.resize(static_cast<std::size_t>(nag) + 1);
        k_l0_groups<<<grid_of(ncells), kTpb>>>(d_seg_begin.p, d_pos_rank.p, d_crank.p, d_nodes.p, l0_base, ncells,
                                               d_gbegin_a.p, d_gparent_a.p);
        k_set_u32<<<1, 1>>>(d_gbegin_a.p + nag, static_cast<std::uint32_t>(m));
        std::uint32_t *d_gbegin = d_gbegin_a.p;
        std::uint32_t *d_gparent = d_gparent_a.p;
        const double key_s = elapsed(t_key);

        // ---- 深度循环 1..10 ----
        const auto t_split = Clock::now();
        DevBuf<std::uint64_t> d_key, d_kout64;
        DevBuf<std::uint32_t> d_grank, d_active_seg, d_seg_rank;
        DevBuf<int> d_vout64;
        for (int d = 1; d <= kAdaptiveMaxLevel && nag > 0; ++d) {
            d_grank.resize(m);
            d_key.resize(m);
            k_fill_grank<<<nag, kTpb>>>(d_gbegin, nag, d_grank.p);
            k_digit<<<grid_of(m), kTpb>>>(d_work.p, m, d_cx.p, d_cy.p, d_cz.p, source.origin[0], source.origin[1],
                                          source.origin[2], hlevel[d], d_grank.p, d_key.p);
            d_kout64.resize(m);
            d_vout64.resize(m);
            std::size_t tsort = 0;
            cub::DeviceRadixSort::SortPairs(nullptr, tsort, d_key.p, d_kout64.p, d_work.p, d_vout64.p, m);
            temp.resize(tsort);
            cub::DeviceRadixSort::SortPairs(temp.p, tsort, d_key.p, d_kout64.p, d_work.p, d_vout64.p, m);

            d_hist[d].resize(m);
            GB_CHECK(diag_memcpy(d_hist[d].p, d_vout64.p, sizeof(int) * m, cudaMemcpyDeviceToDevice));

            k_seg_flags64<<<grid_of(m), kTpb>>>(d_kout64.p, m, d_flags.p);
            tb = 0;
            cub::DeviceScan::InclusiveSum(nullptr, tb, d_flags.p, d_seg.p, m);
            temp.resize(tb);
            cub::DeviceScan::InclusiveSum(temp.p, tb, d_flags.p, d_seg.p, m);
            int nchild = 0;
            GB_CHECK(diag_memcpy(&nchild, d_seg.p + (m - 1), sizeof(int), cudaMemcpyDeviceToHost));
            k_dec<<<grid_of(m), kTpb>>>(d_seg.p, m);
            d_seg_begin.resize(static_cast<std::size_t>(nchild) + 1);
            k_seg_begin<<<grid_of(m), kTpb>>>(d_flags.p, d_seg.p, m, d_seg_begin.p);
            k_set_u32<<<1, 1>>>(d_seg_begin.p + nchild, static_cast<std::uint32_t>(m));

            reserve_nodes(static_cast<std::uint32_t>(nchild));
            reserve_children(static_cast<std::uint32_t>(nchild));
            k_init_child_begin<<<grid_of(nchild), kTpb>>>(d_nodes.p, node_count,
                                                          node_count + static_cast<std::uint32_t>(nchild));
            d_active_seg.resize(nchild);
            GB_CHECK(cudaMemset(d_active_seg.p, 0, sizeof(std::uint32_t) * nchild));
            k_make_children<<<grid_of(nchild), kTpb>>>(
                d_kout64.p, d_vout64.p, d_seg_begin.p, nchild, node_count, child_count, d_gparent, d_cx.p, d_cy.p,
                d_cz.p, source.origin[0], source.origin[1], source.origin[2], hlevel[d], d, kAdaptiveMaxLevel,
                usable[d + 1], static_cast<std::uint32_t>(d), d_child_buf.p, d_nodes.p, d_active_seg.p);
            node_count += static_cast<std::uint32_t>(nchild);
            child_count += static_cast<std::uint32_t>(nchild);

            // 压缩出下一深度工作序列
            k_active_flag<<<grid_of(m), kTpb>>>(d_active_seg.p, d_seg.p, m, d_active_flag.p);
            tb = 0;
            cub::DeviceScan::InclusiveSum(nullptr, tb, d_active_flag.p, d_pos_rank.p, m);
            temp.resize(tb);
            cub::DeviceScan::InclusiveSum(temp.p, tb, d_active_flag.p, d_pos_rank.p, m);
            int m_new = 0;
            GB_CHECK(diag_memcpy(&m_new, d_pos_rank.p + (m - 1), sizeof(int), cudaMemcpyDeviceToHost));
            int nag_new = 0;
            const bool groups_on_a = (d_gbegin == d_gbegin_a.p);
            std::uint32_t *next_gbegin = groups_on_a ? d_gbegin_b.p : d_gbegin_a.p;
            std::uint32_t *next_gparent = groups_on_a ? d_gparent_b.p : d_gparent_a.p;
            if (m_new > 0) {
                d_work2.resize(m);
                tsel = 0;
                cub::DeviceSelect::Flagged(nullptr, tsel, d_vout64.p, d_active_flag.p, d_work2.p, d_one.p, m);
                temp.resize(tsel);
                cub::DeviceSelect::Flagged(temp.p, tsel, d_vout64.p, d_active_flag.p, d_work2.p, d_one.p, m);
                d_seg_rank.resize(nchild);
                tb = 0;
                cub::DeviceScan::InclusiveSum(nullptr, tb, d_active_seg.p, d_seg_rank.p, nchild);
                temp.resize(tb);
                cub::DeviceScan::InclusiveSum(temp.p, tb, d_active_seg.p, d_seg_rank.p, nchild);
                GB_CHECK(diag_memcpy(&nag_new, d_seg_rank.p + (nchild - 1), sizeof(int), cudaMemcpyDeviceToHost));
                const std::uint32_t node_base = node_count - static_cast<std::uint32_t>(nchild);
                if (groups_on_a) {
                    d_gbegin_b.resize(static_cast<std::size_t>(nag_new) + 1);
                    d_gparent_b.resize(static_cast<std::size_t>(nag_new) + 1);
                    next_gbegin = d_gbegin_b.p;
                    next_gparent = d_gparent_b.p;
                } else {
                    d_gbegin_a.resize(static_cast<std::size_t>(nag_new) + 1);
                    d_gparent_a.resize(static_cast<std::size_t>(nag_new) + 1);
                    next_gbegin = d_gbegin_a.p;
                    next_gparent = d_gparent_a.p;
                }
                k_next_groups<<<grid_of(nchild), kTpb>>>(d_seg_begin.p, d_pos_rank.p, d_seg_rank.p, d_active_seg.p,
                                                         nchild, node_base, next_gbegin, next_gparent);
                k_set_u32<<<1, 1>>>(next_gbegin + nag_new, static_cast<std::uint32_t>(m_new));
            }
            m = m_new;
            nag = nag_new;
            if (nag > 0) {
                d_gbegin = next_gbegin;
                d_gparent = next_gparent;
                std::swap(d_work.p, d_work2.p);
                std::swap(d_work.cap, d_work2.cap);
            }
        }
        const double split_s = elapsed(t_split);

        // ---- 合并树 ----
        const auto t_layout = Clock::now();
        DevBuf<int> d_cur, d_cur2;
        DevBuf<int> d_shift;
        d_shift.resize(4);
        d_cur.resize(ncells > 0 ? ncells : 1);
        k_range<<<grid_of(ncells), kTpb>>>(d_cur.p, static_cast<int>(l0_base), ncells);
        int ncur = ncells;
        k_min_cell<<<1, 512>>>(d_nodes.p, l0_base, ncells, d_shift.p);
        int round = 0;
        while (ncur > 1) {
            d_skx.resize(ncur);
            d_sky.resize(ncur);
            d_skz.resize(ncur);
            k_key_shift<<<grid_of(ncur), kTpb>>>(d_nodes.p, d_cur.p, ncur, d_shift.p, round == 0 ? 1 : 0, d_skx.p,
                                                 d_sky.p, d_skz.p);
            {
                DevBuf<std::uint32_t> bakx, baky, bakz, flip, kout;
                DevBuf<int> bakv, idx, idxout;
                sort3(d_skx.p, d_sky.p, d_skz.p, d_cur.p, ncur, bakx, baky, bakz, bakv, flip, kout, idx, idxout, temp);
            }
            k_seg_flags3<<<grid_of(ncur), kTpb>>>(d_skx.p, d_sky.p, d_skz.p, ncur, d_flags.p);
            tb = 0;
            cub::DeviceScan::InclusiveSum(nullptr, tb, d_flags.p, d_seg.p, ncur);
            temp.resize(tb);
            cub::DeviceScan::InclusiveSum(temp.p, tb, d_flags.p, d_seg.p, ncur);
            int npar = 0;
            GB_CHECK(diag_memcpy(&npar, d_seg.p + (ncur - 1), sizeof(int), cudaMemcpyDeviceToHost));
            k_dec<<<grid_of(ncur), kTpb>>>(d_seg.p, ncur);
            d_seg_begin.resize(static_cast<std::size_t>(npar) + 1);
            k_seg_begin<<<grid_of(ncur), kTpb>>>(d_flags.p, d_seg.p, ncur, d_seg_begin.p);
            k_set_u32<<<1, 1>>>(d_seg_begin.p + npar, static_cast<std::uint32_t>(ncur));
            reserve_nodes(static_cast<std::uint32_t>(npar));
            reserve_children(static_cast<std::uint32_t>(ncur));
            k_merge_parents<<<grid_of(npar), kTpb>>>(d_seg_begin.p, npar, node_count, child_count, d_cur.p, d_skx.p,
                                                     d_sky.p, d_skz.p, d_child_buf.p, d_nodes.p);
            d_cur2.resize(npar);
            k_range<<<grid_of(npar), kTpb>>>(d_cur2.p, static_cast<int>(node_count), npar);
            std::swap(d_cur.p, d_cur2.p);
            std::swap(d_cur.cap, d_cur2.cap);
            node_count += static_cast<std::uint32_t>(npar);
            child_count += static_cast<std::uint32_t>(ncur);
            ncur = npar;
            ++round;
        }
        std::uint32_t root = 0;
        GB_CHECK(diag_memcpy(&root, d_cur.p, sizeof(std::uint32_t), cudaMemcpyDeviceToHost));

        // ---- BFS ----
        const int N = static_cast<int>(node_count);
        DevBuf<std::uint32_t> d_bfs, d_pmap, d_counts, d_offsets;
        d_bfs.resize(N > 0 ? N : 1);
        d_pmap.resize(N > 0 ? N : 1);
        k_set_u32<<<1, 1>>>(d_bfs.p, root);
        std::vector<std::pair<int, int>> level_ranges;
        int lb = 0, le = 1;
        while (le > lb) {
            level_ranges.push_back({lb, le});
            const int width = le - lb;
            d_counts.resize(width);
            d_offsets.resize(width);
            k_child_counts<<<grid_of(width), kTpb>>>(d_bfs.p, lb, le, d_nodes.p, d_counts.p);
            tb = 0;
            cub::DeviceScan::ExclusiveSum(nullptr, tb, d_counts.p, d_offsets.p, width);
            temp.resize(tb);
            cub::DeviceScan::ExclusiveSum(temp.p, tb, d_counts.p, d_offsets.p, width);
            std::uint32_t next_total = 0;
            GB_CHECK(diag_memcpy(&next_total, d_offsets.p + (width - 1), sizeof(std::uint32_t),
                                cudaMemcpyDeviceToHost));
            std::uint32_t last_cnt = 0;
            GB_CHECK(diag_memcpy(&last_cnt, d_counts.p + (width - 1), sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
            next_total += last_cnt;
            if (next_total == 0) {
                break;
            }
            k_bfs_scatter<<<grid_of(width), kTpb>>>(d_bfs.p, lb, le, d_offsets.p, d_nodes.p, d_child_buf.p,
                                                    static_cast<std::uint32_t>(le), d_bfs.p);
            lb = le;
            le = le + static_cast<int>(next_total);
        }
        k_pmap<<<grid_of(N), kTpb>>>(d_bfs.p, N, d_pmap.p);

        // ---- 组装 packed TreeNode ----
        TreeNode *d_tree_nodes = nullptr;
        std::uint8_t *d_l0 = nullptr;
        int *d_level = nullptr;
        int *d_cell = nullptr;
        std::uint32_t *d_reason = nullptr;
        GB_CHECK(diag_malloc(&d_tree_nodes, sizeof(TreeNode) * N));
        GB_CHECK(diag_malloc(&d_l0, N));
        GB_CHECK(diag_malloc(&d_level, sizeof(int) * N));
        GB_CHECK(diag_malloc(&d_cell, sizeof(int) * 3 * N));
        GB_CHECK(diag_malloc(&d_reason, sizeof(std::uint32_t) * N));
        k_pack_nodes<<<grid_of(N), kTpb>>>(d_bfs.p, d_pmap.p, d_nodes.p, d_child_buf.p, N, d_tree_nodes, d_l0, d_level,
                                           d_cell, d_reason);
        // 叶 packed 起点前缀
        DevBuf<std::uint32_t> d_w;
        d_w.resize(N > 0 ? N : 1);
        d_offsets.resize(N > 0 ? N : 1);
        k_w_of<<<grid_of(N), kTpb>>>(d_tree_nodes, N, d_w.p);
        tb = 0;
        cub::DeviceScan::ExclusiveSum(nullptr, tb, d_w.p, d_offsets.p, N);
        temp.resize(tb);
        cub::DeviceScan::ExclusiveSum(temp.p, tb, d_w.p, d_offsets.p, N);
        std::uint32_t total_tri = 0;
        GB_CHECK(diag_memcpy(&total_tri, d_offsets.p + (N - 1), sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
        std::uint32_t last_w = 0;
        GB_CHECK(diag_memcpy(&last_w, d_w.p + (N - 1), sizeof(std::uint32_t), cudaMemcpyDeviceToHost));
        total_tri += last_w;
        if (static_cast<int>(total_tri) != n) {
            err = "叶几何前缀总数 != 三角形数";
            diag_free(d_tree_nodes);
            diag_free(d_l0);
            diag_free(d_level);
            diag_free(d_cell);
            diag_free(d_reason);
            return false;
        }
        k_leaf_tri_begin<<<grid_of(N), kTpb>>>(d_offsets.p, N, d_tree_nodes);
        const double layout_s = elapsed(t_layout);

        // ---- packed 几何 ----
        const auto t_pack = Clock::now();
        float *dg[9] = {nullptr};
        for (auto *&gp : dg) {
            GB_CHECK(diag_malloc(&gp, sizeof(float) * n));
        }
        std::uint32_t *d_orig = nullptr;
        std::uint32_t *d_packed = nullptr;
        GB_CHECK(diag_malloc(&d_orig, sizeof(std::uint32_t) * n));
        GB_CHECK(diag_malloc(&d_packed, sizeof(std::uint32_t) * n));
        const int *host_hist[kAdaptiveMaxLevel + 1] = {};
        for (int d = 0; d <= kAdaptiveMaxLevel; ++d) {
            host_hist[d] = d_hist[d].p;
        }
        const int **d_hist_ptrs = nullptr;
        GB_CHECK(diag_malloc(&d_hist_ptrs, sizeof(int *) * (kAdaptiveMaxLevel + 1)));
        GB_CHECK(diag_memcpy(d_hist_ptrs, host_hist, sizeof(int *) * (kAdaptiveMaxLevel + 1),
                            cudaMemcpyHostToDevice));
        k_geom_pack<<<N, 128>>>(d_tree_nodes, N, mesh.d_vx, mesh.d_vy, mesh.d_vz, mesh.d_f0, mesh.d_f1, mesh.d_f2,
                                d_hist_ptrs, d_bfs.p, d_nodes.p, dg[0], dg[1], dg[2], dg[3], dg[4], dg[5], dg[6],
                                dg[7], dg[8], d_orig, d_packed);
        GB_CHECK(diag_free(d_hist_ptrs));
        const double pack_s = elapsed(t_pack);

        // ---- AABB ----
        const auto t_aabb = Clock::now();
        k_leaf_aabb<<<grid_of(N), kTpb>>>(d_tree_nodes, N, d_taabb.p, d_orig);
        for (int lv = static_cast<int>(level_ranges.size()) - 2; lv >= 0; --lv) {
            const int a = level_ranges[static_cast<std::size_t>(lv)].first;
            const int b = level_ranges[static_cast<std::size_t>(lv)].second;
            k_internal_aabb<<<grid_of(b - a), kTpb>>>(d_tree_nodes, a, b);
        }
        GB_CHECK(cudaDeviceSynchronize());
        const double aabb_s = elapsed(t_aabb);

        // ---- 统计 ----
        int hstats[5] = {0, 0, 0, 0, 0};
        DevBuf<int> d_stats;
        d_stats.resize(5);
        GB_CHECK(cudaMemset(d_stats.p, 0, sizeof(int) * 5));
        k_final_stats<<<grid_of(N), kTpb>>>(d_tree_nodes, d_l0, N, d_stats.p);
        GB_CHECK(diag_memcpy(hstats, d_stats.p, sizeof(int) * 5, cudaMemcpyDeviceToHost));

        result.d_nodes = d_tree_nodes;
        result.node_count = N;
        result.root = 0;
        result.leaf_begin = 0;
        result.d_v0x = dg[0];
        result.d_v0y = dg[1];
        result.d_v0z = dg[2];
        result.d_v1x = dg[3];
        result.d_v1y = dg[4];
        result.d_v1z = dg[5];
        result.d_v2x = dg[6];
        result.d_v2y = dg[7];
        result.d_v2z = dg[8];
        result.d_orig = d_orig;
        result.d_packed = d_packed;
        result.tri_count = n;
        result.d_l0 = d_l0;
        result.d_level = d_level;
        result.d_cell = d_cell;
        result.d_reason = d_reason;
        result.leaf_count = hstats[0];
        result.internal_count = hstats[1];
        result.max_fanout = hstats[2];
        result.max_leaf_tris = hstats[3];
        result.l0_count = hstats[4];
        result.resident_bytes = static_cast<std::uint64_t>(N) * sizeof(TreeNode) + N +
                                static_cast<std::uint64_t>(n) * (9 * sizeof(float) + 2 * sizeof(std::uint32_t)) +
                                N * (sizeof(int) * 4 + sizeof(std::uint32_t));
        {
            std::size_t free_b = 0, total_b = 0;
            cudaMemGetInfo(&free_b, &total_b);
            result.workspace_peak_bytes = total_b - free_b;
        }
        gpu_pool_stats().final_cap = d_nodes.cap;
        gpu_pool_stats().used = node_count;
        result.key_s = key_s;
        result.sort_split_s = split_s;
        result.layout_s = layout_s;
        result.aabb_s = aabb_s;
        result.pack_s = pack_s;
        result.total_s = elapsed(t_total);
        out = result;
        return true;
    } catch (const std::exception &ex) {
        err = ex.what();
        gpu_tree_free(result);
        gpu_tree_free(out);
        return false;
    }
}

void gpu_tree_free(DeviceTree &tree) {
    diag_free(tree.d_nodes);
    diag_free(tree.d_v0x);
    diag_free(tree.d_v0y);
    diag_free(tree.d_v0z);
    diag_free(tree.d_v1x);
    diag_free(tree.d_v1y);
    diag_free(tree.d_v1z);
    diag_free(tree.d_v2x);
    diag_free(tree.d_v2y);
    diag_free(tree.d_v2z);
    diag_free(tree.d_orig);
    diag_free(tree.d_packed);
    diag_free(tree.d_l0);
    diag_free(tree.d_level);
    diag_free(tree.d_cell);
    diag_free(tree.d_reason);
    tree = DeviceTree{};
}

bool gpu_tree_to_host(const DeviceTree &tree, const SourceGrid &source, const QueryGrid &query,
                         HostTree &out, std::vector<SpatialLeafRecord> *leaves, std::string &err) {
    try {
        out = HostTree{};
        const int N = tree.node_count;
        const int n = tree.tri_count;
        if (N <= 0 || n <= 0 || tree.d_nodes == nullptr) {
            err = "空设备树";
            return false;
        }
        out.nodes.resize(static_cast<std::size_t>(N));
        GB_CHECK(diag_memcpy(out.nodes.data(), tree.d_nodes, sizeof(TreeNode) * N, cudaMemcpyDeviceToHost));
        std::vector<std::uint8_t> l0(static_cast<std::size_t>(N));
        GB_CHECK(diag_memcpy(l0.data(), tree.d_l0, N, cudaMemcpyDeviceToHost));
        out.node_is_l0 = l0;
        std::vector<int> level(static_cast<std::size_t>(N));
        std::vector<int> cell(static_cast<std::size_t>(N) * 3);
        std::vector<std::uint32_t> reason(static_cast<std::size_t>(N));
        if (tree.d_level) {
            GB_CHECK(diag_memcpy(level.data(), tree.d_level, sizeof(int) * N, cudaMemcpyDeviceToHost));
            GB_CHECK(diag_memcpy(cell.data(), tree.d_cell, sizeof(int) * 3 * N, cudaMemcpyDeviceToHost));
            GB_CHECK(diag_memcpy(reason.data(), tree.d_reason, sizeof(std::uint32_t) * N, cudaMemcpyDeviceToHost));
        }
        out.geometry.resize(static_cast<std::size_t>(n));
        std::vector<float> *g[9] = {&out.geometry.v0x, &out.geometry.v0y, &out.geometry.v0z,
                                    &out.geometry.v1x, &out.geometry.v1y, &out.geometry.v1z,
                                    &out.geometry.v2x, &out.geometry.v2y, &out.geometry.v2z};
        const float *dg[9] = {tree.d_v0x, tree.d_v0y, tree.d_v0z, tree.d_v1x, tree.d_v1y, tree.d_v1z,
                              tree.d_v2x, tree.d_v2y, tree.d_v2z};
        for (int k = 0; k < 9; ++k) {
            GB_CHECK(diag_memcpy(g[k]->data(), dg[k], sizeof(float) * n, cudaMemcpyDeviceToHost));
        }
        GB_CHECK(diag_memcpy(out.geometry.orig_id.data(), tree.d_orig, sizeof(std::uint32_t) * n,
                            cudaMemcpyDeviceToHost));
        out.geometry.packed_of_orig.resize(static_cast<std::size_t>(n));
        GB_CHECK(diag_memcpy(out.geometry.packed_of_orig.data(), tree.d_packed, sizeof(std::uint32_t) * n,
                            cudaMemcpyDeviceToHost));
        out.source = source;
        out.query = query;
        out.plane_count = 1;
        out.leaf_plane = 0;
        out.root_index = tree.root;
        out.plane_begin = {0, static_cast<std::uint32_t>(N)};
        out.leaf_count = tree.leaf_count;
        out.internal_count = tree.internal_count;
        out.max_fanout = tree.max_fanout;
        out.max_leaf_tris = tree.max_leaf_tris;
        // 叶记录（packed 序 = BFS 序）
        if (leaves != nullptr) {
            leaves->clear();
            static const char *kReason[] = {"capacity", "max_depth", "indistinguishable"};
            for (int i = 0; i < N; ++i) {
                const TreeNode &nd = out.nodes[static_cast<std::size_t>(i)];
                if (nd.tri_count == 0) {
                    continue;
                }
                SpatialLeafRecord rec;
                rec.node_index = i;
                rec.tri_begin = static_cast<int>(nd.tri_begin);
                rec.tri_count = static_cast<int>(nd.tri_count);
                rec.spatial_level = tree.d_level ? level[static_cast<std::size_t>(i)] : 0;
                rec.load_blocks = (rec.tri_count + kLeafCap - 1) / kLeafCap;
                if (tree.d_cell) {
                    rec.cell[0] = cell[static_cast<std::size_t>(i) * 3 + 0];
                    rec.cell[1] = cell[static_cast<std::size_t>(i) * 3 + 1];
                    rec.cell[2] = cell[static_cast<std::size_t>(i) * 3 + 2];
                }
                const std::uint32_t rs = reason[static_cast<std::size_t>(i)];
                rec.stop_reason = kReason[rs <= 2 ? rs : 0];
                leaves->push_back(rec);
            }
        }
        return true;
    } catch (const std::exception &ex) {
        err = ex.what();
        return false;
    }
}

} // namespace adaptive_gpu
} // namespace SPH
