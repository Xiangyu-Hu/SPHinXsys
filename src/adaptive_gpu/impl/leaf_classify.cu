#include "leaf_classify.hpp"

#include "arborx_bvh.hpp"
#include "arborx_query.hpp"
#include "point_triangle.cuh"
#include "query_resident.hpp"

#include <cub/cub.cuh>
#include <thrust/device_ptr.h>
#include <thrust/scan.h>
#include <thrust/system/cuda/execution_policy.h>

#include <cuda_runtime.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <exception>
#include <new>
#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{
namespace {

std::atomic<long long> g_live{0};
std::atomic<long long> g_peak{0};

void mem_add(long long bytes) {
    const long long v = g_live.fetch_add(bytes) + bytes;
    long long p = g_peak.load();
    while (v > p && !g_peak.compare_exchange_weak(p, v)) {
    }
}

void hook_alloc(const void *, unsigned long long bytes) { mem_add(static_cast<long long>(bytes)); }
void hook_free(const void *, unsigned long long bytes) { mem_add(-static_cast<long long>(bytes)); }

using Clock = std::chrono::steady_clock;
double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

struct Pool {
    struct Item {
        void *p;
        std::size_t bytes;
    };
    std::vector<Item> items;
    std::string *err = nullptr;

    bool alloc(void **p, std::size_t bytes, const char *what) {
        *p = nullptr;
        if (bytes == 0) {
            return true;
        }
        const cudaError_t e = cudaMalloc(p, bytes);
        if (e != cudaSuccess) {
            *p = nullptr;
            cudaGetLastError();
            *err = std::string("cudaMalloc ") + what + " bytes=" + std::to_string(bytes) + ": " + cudaGetErrorString(e);
            return false;
        }
        items.push_back({*p, bytes});
        mem_add(static_cast<long long>(bytes));
        return true;
    }

    template <typename T> bool get(T *&p, std::size_t n, const char *what) {
        void *v = nullptr;
        const bool ok = alloc(&v, n * sizeof(T), what);
        p = static_cast<T *>(v);
        return ok;
    }

    void release(const void *p) {
        if (p == nullptr) {
            return;
        }
        for (std::size_t i = 0; i < items.size(); ++i) {
            if (items[i].p == p) {
                cudaFree(items[i].p);
                mem_add(-static_cast<long long>(items[i].bytes));
                items.erase(items.begin() + static_cast<std::ptrdiff_t>(i));
                return;
            }
        }
    }

    // 移出池但不释放：返回后仍计入追踪的常驻字节。
    void detach(const void *p) {
        for (std::size_t i = 0; i < items.size(); ++i) {
            if (items[i].p == p) {
                items.erase(items.begin() + static_cast<std::ptrdiff_t>(i));
                return;
            }
        }
    }

    void free_all() {
        for (const Item &it : items) {
            cudaFree(it.p);
            mem_add(-static_cast<long long>(it.bytes));
        }
        items.clear();
    }

    ~Pool() { free_all(); }
};

struct ThrustAlloc {
    using value_type = char;
    char *allocate(std::ptrdiff_t n) {
        void *p = nullptr;
        if (cudaMalloc(&p, static_cast<std::size_t>(n)) != cudaSuccess) {
            cudaGetLastError();
            throw std::bad_alloc();
        }
        mem_add(static_cast<long long>(n));
        return static_cast<char *>(p);
    }
    void deallocate(char *p, std::size_t n) {
        cudaFree(p);
        mem_add(-static_cast<long long>(n));
    }
};

struct NbCounters {
    unsigned long long leaves;
    unsigned long long nonempty;
    unsigned long long volume;
    unsigned long long unique;
    int selected;
    int core;
    int inner;
    int active;
};

int blocks_of(long long n) { return static_cast<int>(std::max(1LL, (n + 255) / 256)); }

// 与 device_packages.cu 的 linear_cell / cell_from_index / 中心表达式逐字一致。
__device__ __forceinline__ int lin(const DeviceGrid &g, int ix, int iy, int iz) {
    return ix * g.ny * g.nz + iy * g.nz + iz;
}

__device__ __forceinline__ void cell_xyz(const DeviceGrid &g, int cell, int &ix, int &iy, int &iz) {
    const int plane = g.ny * g.nz;
    ix = cell / plane;
    const int remainder = cell - ix * plane;
    iy = remainder / g.nz;
    iz = remainder - iy * g.nz;
}

__device__ __forceinline__ bool coarse_is_core(const DeviceGrid &cg, const std::uint8_t *clabel, float x, float y,
                                               float z) {
    const int rx = static_cast<int>(floorf((x - cg.lower_x) / cg.grid_spacing));
    const int ry = static_cast<int>(floorf((y - cg.lower_y) / cg.grid_spacing));
    const int rz = static_cast<int>(floorf((z - cg.lower_z) / cg.grid_spacing));
    const int ix = max(0, min(cg.nx - 1, rx));
    const int iy = max(0, min(cg.ny - 1, ry));
    const int iz = max(0, min(cg.nz - 1, rz));
    return clabel[lin(cg, ix, iy, iz)] == kRoleCore;
}

__device__ __forceinline__ bool fine_cell_coarse_core(const DeviceGrid &g, const DeviceGrid &cg,
                                                      const std::uint8_t *clabel, int cell) {
    int ix = 0, iy = 0, iz = 0;
    cell_xyz(g, cell, ix, iy, iz);
    const float x = g.lower_x + (static_cast<float>(ix) + 0.5f) * g.grid_spacing;
    const float y = g.lower_y + (static_cast<float>(iy) + 0.5f) * g.grid_spacing;
    const float z = g.lower_z + (static_cast<float>(iz) + 0.5f) * g.grid_spacing;
    return coarse_is_core(cg, clabel, x, y, z);
}

__global__ void k_identity(int *cells, int n) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i < n) {
        cells[i] = i;
    }
}

__global__ void k_dense_flags(DeviceGrid g, DeviceGrid cg, const std::uint8_t *clabel, int *flags, int n) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (cell < n) {
        flags[cell] = fine_cell_coarse_core(g, cg, clabel, cell) ? 1 : 0;
    }
}

__global__ void k_scatter(const int *flags, const int *scan, int *selected, int n) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (cell < n && flags[cell]) {
        selected[scan[cell]] = cell;
    }
}

__global__ void k_leaf_collect(const TreeNode *nodes, int n, DeviceGrid g, double mrel, double mcoord, int *ranges,
                               NbCounters *c) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i >= n) {
        return;
    }
    const TreeNode nd = nodes[i];
    if (nd.tri_count == 0) {
        return;
    }
    atomicAdd(&c->leaves, 1ull);
    const double r = classify_radius(g, nd.aabb.lo, nd.aabb.hi, mrel, mcoord);
    const ClassifyRange rg = classify_box_range(g, nd.aabb.lo, nd.aabb.hi, r);
    if (rg.empty) {
        return;
    }
    const unsigned long long slot = atomicAdd(&c->nonempty, 1ull);
    int *out = ranges + slot * 6;
    for (int a = 0; a < 3; ++a) {
        out[a] = static_cast<int>(rg.lo[a]);
        out[3 + a] = static_cast<int>(rg.hi[a]);
    }
    atomicAdd(&c->volume, classify_range_volume(rg));
}

__global__ void k_mark(const int *ranges, int nleaf, DeviceGrid g, unsigned *bitmap) {
    const int lane = static_cast<int>(threadIdx.x & 31u);
    const int warp = static_cast<int>((blockIdx.x * blockDim.x + threadIdx.x) >> 5);
    const int warps = static_cast<int>((gridDim.x * blockDim.x) >> 5);
    for (int l = warp; l < nleaf; l += warps) {
        const int *r = ranges + static_cast<long long>(l) * 6;
        const unsigned long long ex = static_cast<unsigned long long>(r[3] - r[0] + 1);
        const unsigned long long ey = static_cast<unsigned long long>(r[4] - r[1] + 1);
        const unsigned long long ez = static_cast<unsigned long long>(r[5] - r[2] + 1);
        const unsigned long long vol = ex * ey * ez;
        for (unsigned long long k = static_cast<unsigned long long>(lane); k < vol; k += 32ull) {
            const int iz = r[2] + static_cast<int>(k % ez);
            const unsigned long long q = k / ez;
            const int iy = r[1] + static_cast<int>(q % ey);
            const int ix = r[0] + static_cast<int>(q / ey);
            const int cell = lin(g, ix, iy, iz);
            atomicOr(&bitmap[cell >> 5], 1u << (cell & 31));
        }
    }
}

__global__ void k_word_count(const unsigned *bitmap, int words, unsigned long long *count) {
    const int w = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (w < words) {
        count[w] = static_cast<unsigned long long>(__popc(bitmap[w]));
    }
}

__global__ void k_unique_total(const unsigned long long *count, const unsigned long long *offset, int words,
                               NbCounters *c) {
    if (blockIdx.x == 0 && threadIdx.x == 0) {
        c->unique = words > 0 ? offset[words - 1] + count[words - 1] : 0ull;
    }
}

__global__ void k_bitmap_scatter(const unsigned *bitmap, const unsigned long long *offset, int words, int *out) {
    const int w = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (w >= words) {
        return;
    }
    unsigned bits = bitmap[w];
    unsigned long long base = offset[w];
    while (bits != 0u) {
        const int b = __ffs(bits) - 1;
        out[base++] = w * 32 + b;
        bits &= bits - 1u;
    }
}

struct CoarsePred {
    DeviceGrid g;
    DeviceGrid cg;
    const std::uint8_t *clabel;
    __device__ bool operator()(const int &cell) const { return fine_cell_coarse_core(g, cg, clabel, cell); }
};

__global__ void k_core(const int *cells, int n, const float *phi, float h, std::uint8_t *core) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i < n) {
        const int c = cells[i];
        core[c] = fabsf(phi[c]) < h ? 1 : 0;
    }
}

__global__ void k_label(DeviceGrid g, const std::uint8_t *core, std::uint8_t *label, NbCounters *c, int n) {
    const int cell = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (cell >= n) {
        return;
    }
    if (core[cell]) {
        label[cell] = kRoleCore;
        atomicAdd(&c->core, 1);
        return;
    }
    int ix = 0, iy = 0, iz = 0;
    cell_xyz(g, cell, ix, iy, iz);
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                if (dx == 0 && dy == 0 && dz == 0) {
                    continue;
                }
                const int nx = ix + dx, ny = iy + dy, nz = iz + dz;
                if (nx >= 0 && ny >= 0 && nz >= 0 && nx < g.nx && ny < g.ny && nz < g.nz && core[lin(g, nx, ny, nz)]) {
                    label[cell] = kRoleInner;
                    atomicAdd(&c->inner, 1);
                    return;
                }
            }
        }
    }
    label[cell] = kRoleNone;
}

struct IsActive {
    const std::uint8_t *label;
    __device__ bool operator()(const int &cell) const { return label[cell] != kRoleNone; }
};

// dx、dy、dz 依次从 -1 到 1，网格内邻格线性号严格递增，首个 Core 即最小线性号来源。
__global__ void k_records(const int *ids, int n, DeviceGrid g, const std::uint8_t *label, const float *phi,
                          const unsigned *orig, int level, ClassifyRecord *rec) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i >= n) {
        return;
    }
    const int cell = ids[i];
    ClassifyRecord r;
    r.cell_id = cell;
    r.role = label[cell];
    r.level = static_cast<std::uint8_t>(level);
    int src = -1;
    if (r.role == kRoleCore) {
        src = cell;
    } else {
        int ix = 0, iy = 0, iz = 0;
        cell_xyz(g, cell, ix, iy, iz);
        for (int dx = -1; dx <= 1 && src < 0; ++dx) {
            for (int dy = -1; dy <= 1 && src < 0; ++dy) {
                for (int dz = -1; dz <= 1 && src < 0; ++dz) {
                    const int nx = ix + dx, ny = iy + dy, nz = iz + dz;
                    if ((dx | dy | dz) != 0 && nx >= 0 && ny >= 0 && nz >= 0 && nx < g.nx && ny < g.ny && nz < g.nz) {
                        const int nb = lin(g, nx, ny, nz);
                        if (label[nb] == kRoleCore) {
                            src = nb;
                        }
                    }
                }
            }
        }
    }
    r.src_cell = src;
    if (src >= 0) {
        r.tc_orig = orig[src];
        r.src_center_d = fabsf(phi[src]);
    }
    rec[i] = r;
}

bool fetch_counters(const NbCounters *d, NbCounters &h, ClassifyStats &stats, std::string &err) {
    const cudaError_t e = cudaMemcpy(&h, d, sizeof(NbCounters), cudaMemcpyDeviceToHost);
    stats.count_syncs += 1;
    if (e != cudaSuccess) {
        err = std::string("read counters: ") + cudaGetErrorString(e);
        return false;
    }
    return true;
}

bool check_launch(const char *what, std::string &err) {
    const cudaError_t e = cudaGetLastError();
    if (e != cudaSuccess) {
        err = std::string(what) + ": " + cudaGetErrorString(e);
        return false;
    }
    return true;
}

} // namespace

LeafView classify_leaf_view(const DeviceTree &tree) {
    LeafView v;
    v.nodes = tree.d_nodes;
    v.node_count = tree.node_count;
    return v;
}

void classify_level_free(ClassifyLevel &level) {
    if (level.d_label != nullptr) {
        cudaFree(level.d_label);
        mem_add(-static_cast<long long>(level.label_bytes));
    }
    if (level.d_records != nullptr) {
        cudaFree(level.d_records);
        mem_add(-static_cast<long long>(level.record_bytes));
    }
    level = ClassifyLevel{};
}

void classify_install_kokkos_hooks() { arborx_install_memory_hooks(hook_alloc, hook_free); }
std::uint64_t classify_mem_live() { return static_cast<std::uint64_t>(std::max(0LL, g_live.load())); }
std::uint64_t classify_mem_peak() { return static_cast<std::uint64_t>(std::max(0LL, g_peak.load())); }
void classify_mem_reset_peak() { g_peak.store(g_live.load()); }

bool classify_level(ArborxTree &tree, const DeviceTables &tables, const LeafView &leaves,
                          const DeviceGrid &grid, int level, const ClassifyLevel *coarse, const ClassifyConfig &cfg,
                          ClassifyLevel &out, ClassifyStats &stats, ClassifyDebug *debug, std::string &err) {
    const auto t_start = Clock::now();
    stats = ClassifyStats{};
    out = ClassifyLevel{};
    const long long cells64 =
        static_cast<long long>(grid.nx) * static_cast<long long>(grid.ny) * static_cast<long long>(grid.nz);
    if (grid.nx < 1 || grid.ny < 1 || grid.nz < 1 || cells64 > static_cast<long long>(INT_MAX) - 64) {
        err = "grid cell count outside int range: " + std::to_string(cells64);
        return false;
    }
    if (!(grid.grid_spacing > 0.0f)) {
        err = "grid_spacing must be positive";
        return false;
    }
    if (coarse != nullptr && coarse->d_label == nullptr) {
        err = "coarse level has no labels";
        return false;
    }
    if (cfg.path == ClassifyPath::LeafAabb && (leaves.nodes == nullptr || leaves.node_count < 1)) {
        err = "leaf view empty";
        return false;
    }
    const int cells = static_cast<int>(cells64);
    stats.cells = cells64;
    const long long live0 = g_live.load();
    g_peak.store(live0);

    Pool pool;
    pool.err = &err;
    Clock::time_point t = Clock::now();
    auto stage = [&](double &slot) {
        if (cfg.stage_timing) {
            cudaDeviceSynchronize();
            slot += since(t);
            t = Clock::now();
        }
    };
    try {
        NbCounters *d_cnt = nullptr;
        std::uint8_t *d_label = nullptr;
        std::uint8_t *d_core = nullptr;
        float *d_phi = nullptr;
        unsigned *d_orig = nullptr;
        if (!pool.get(d_cnt, 1, "counters") || !pool.get(d_label, static_cast<std::size_t>(cells), "label") ||
            !pool.get(d_core, static_cast<std::size_t>(cells), "core") ||
            !pool.get(d_phi, static_cast<std::size_t>(cells), "center_phi") ||
            !pool.get(d_orig, static_cast<std::size_t>(cells), "center_orig")) {
            return false;
        }
        cudaMemsetAsync(d_cnt, 0, sizeof(NbCounters));
        cudaMemsetAsync(d_core, 0, static_cast<std::size_t>(cells));
        stage(stats.alloc_s);

        NbCounters h{};
        int *d_pre = nullptr;
        long long n_pre = 0;
        int *d_sel = nullptr;
        long long n_sel = 0;
        if (cfg.path == ClassifyPath::Dense) {
            stats.dense_scan = cells64;
            if (coarse == nullptr) {
                if (!pool.get(d_sel, static_cast<std::size_t>(cells), "dense_cells")) {
                    return false;
                }
                k_identity<<<blocks_of(cells), 256>>>(d_sel, cells);
                if (!check_launch("dense identity", err)) {
                    return false;
                }
                n_sel = cells;
                stage(stats.compact_s);
            } else {
                int *flags = nullptr;
                int *scan = nullptr;
                if (!pool.get(flags, static_cast<std::size_t>(cells), "dense_flags") ||
                    !pool.get(scan, static_cast<std::size_t>(cells), "dense_scan")) {
                    return false;
                }
                k_dense_flags<<<blocks_of(cells), 256>>>(grid, coarse->grid, coarse->d_label, flags, cells);
                if (!check_launch("dense flags", err)) {
                    return false;
                }
                stage(stats.coarse_s);
                ThrustAlloc ta;
                thrust::exclusive_scan(thrust::cuda::par(ta), thrust::device_ptr<const int>(flags),
                                       thrust::device_ptr<const int>(flags) + cells, thrust::device_ptr<int>(scan));
                int last_flag = 0, last_scan = 0;
                const cudaError_t e1 =
                    cudaMemcpy(&last_flag, flags + (cells - 1), sizeof(int), cudaMemcpyDeviceToHost);
                const cudaError_t e2 = cudaMemcpy(&last_scan, scan + (cells - 1), sizeof(int), cudaMemcpyDeviceToHost);
                stats.count_syncs += 2;
                if (e1 != cudaSuccess || e2 != cudaSuccess) {
                    err = "dense scan readback";
                    return false;
                }
                n_sel = static_cast<long long>(last_scan) + last_flag;
                if (n_sel > 0) {
                    if (!pool.get(d_sel, static_cast<std::size_t>(n_sel), "dense_selected")) {
                        return false;
                    }
                    k_scatter<<<blocks_of(cells), 256>>>(flags, scan, d_sel, cells);
                    if (!check_launch("dense scatter", err)) {
                        return false;
                    }
                }
                pool.release(scan);
                pool.release(flags);
                stage(stats.compact_s);
            }
            d_pre = d_sel;
            n_pre = n_sel;
            stats.unique = n_sel;
            stats.after_coarse = n_sel;
        } else {
            int *d_ranges = nullptr;
            if (!pool.get(d_ranges, static_cast<std::size_t>(leaves.node_count) * 6, "leaf_ranges")) {
                return false;
            }
            k_leaf_collect<<<blocks_of(leaves.node_count), 256>>>(leaves.nodes, leaves.node_count, grid, cfg.margin_rel,
                                                                  cfg.margin_coord, d_ranges, d_cnt);
            if (!check_launch("leaf collect", err) || !fetch_counters(d_cnt, h, stats, err)) {
                return false;
            }
            stats.nodes_scanned = leaves.node_count;
            stats.leaf_boxes = static_cast<int>(h.leaves);
            stats.leaf_nonempty = static_cast<int>(h.nonempty);
            stats.marks = h.volume;
            stage(stats.leaf_s);

            const int words = (cells + 31) / 32;
            unsigned *bitmap = nullptr;
            if (!pool.get(bitmap, static_cast<std::size_t>(words), "bitmap")) {
                return false;
            }
            cudaMemsetAsync(bitmap, 0, static_cast<std::size_t>(words) * sizeof(unsigned));
            if (h.nonempty > 0) {
                const long long warps_needed = static_cast<long long>(h.nonempty);
                const int blocks = static_cast<int>(std::min<long long>((warps_needed * 32 + 255) / 256, 65535LL));
                k_mark<<<blocks, 256>>>(d_ranges, static_cast<int>(h.nonempty), grid, bitmap);
                if (!check_launch("mark", err)) {
                    return false;
                }
            }
            pool.release(d_ranges);
            stage(stats.mark_s);

            unsigned long long *wc = nullptr;
            unsigned long long *wo = nullptr;
            if (!pool.get(wc, static_cast<std::size_t>(words), "word_count") ||
                !pool.get(wo, static_cast<std::size_t>(words), "word_offset")) {
                return false;
            }
            k_word_count<<<blocks_of(words), 256>>>(bitmap, words, wc);
            std::size_t tb = 0;
            cub::DeviceScan::ExclusiveSum(nullptr, tb, wc, wo, words);
            void *tmp = nullptr;
            if (!pool.alloc(&tmp, tb, "cub_scan_temp")) {
                return false;
            }
            stats.cub_temp_bytes = std::max<std::uint64_t>(stats.cub_temp_bytes, tb);
            cub::DeviceScan::ExclusiveSum(tmp, tb, wc, wo, words);
            k_unique_total<<<1, 1>>>(wc, wo, words, d_cnt);
            if (!check_launch("bitmap scan", err) || !fetch_counters(d_cnt, h, stats, err)) {
                return false;
            }
            pool.release(tmp);
            n_pre = static_cast<long long>(h.unique);
            if (n_pre > cells64) {
                err = "unique candidates exceed cell count";
                return false;
            }
            if (n_pre > 0) {
                if (!pool.get(d_pre, static_cast<std::size_t>(n_pre), "unique_candidates")) {
                    return false;
                }
                k_bitmap_scatter<<<blocks_of(words), 256>>>(bitmap, wo, words, d_pre);
                if (!check_launch("bitmap scatter", err)) {
                    return false;
                }
            }
            pool.release(wo);
            pool.release(wc);
            pool.release(bitmap);
            stats.unique = n_pre;
            stage(stats.compact_s);

            if (coarse == nullptr) {
                d_sel = d_pre;
                n_sel = n_pre;
            } else if (n_pre > 0) {
                if (!pool.get(d_sel, static_cast<std::size_t>(n_pre), "coarse_selected")) {
                    return false;
                }
                CoarsePred pred{grid, coarse->grid, coarse->d_label};
                tb = 0;
                cub::DeviceSelect::If(nullptr, tb, d_pre, d_sel, &d_cnt->selected, static_cast<int>(n_pre), pred);
                if (!pool.alloc(&tmp, tb, "cub_select_temp")) {
                    return false;
                }
                stats.cub_temp_bytes = std::max<std::uint64_t>(stats.cub_temp_bytes, tb);
                cub::DeviceSelect::If(tmp, tb, d_pre, d_sel, &d_cnt->selected, static_cast<int>(n_pre), pred);
                if (!check_launch("coarse select", err) || !fetch_counters(d_cnt, h, stats, err)) {
                    return false;
                }
                pool.release(tmp);
                n_sel = h.selected;
                if (debug == nullptr || !cfg.keep_debug) {
                    pool.release(d_pre);
                    d_pre = nullptr;
                }
            }
            stats.after_coarse = n_sel;
            stage(stats.coarse_s);
        }

        stats.submitted = n_sel;
        if (n_sel > 0) {
            const long long cap = cfg.batch_cap > 0 ? cfg.batch_cap : n_sel;
            for (long long off = 0; off < n_sel; off += cap) {
                const long long nb = std::min(cap, n_sel - off);
                launch_arborx_cell_hits(tree, tables, grid, d_sel + off, static_cast<int>(nb), d_phi, d_orig);
                stats.batches += 1;
            }
            if (!check_launch("center query", err)) {
                return false;
            }
        }
        stage(stats.query_s);

        if (n_sel > 0) {
            k_core<<<blocks_of(n_sel), 256>>>(d_sel, static_cast<int>(n_sel), d_phi, grid.grid_spacing, d_core);
            if (!check_launch("core", err)) {
                return false;
            }
        }
        stage(stats.core_s);
        k_label<<<blocks_of(cells), 256>>>(grid, d_core, d_label, d_cnt, cells);
        if (!check_launch("label", err)) {
            return false;
        }
        stage(stats.inner_s);

        int *d_ids = nullptr;
        if (!pool.get(d_ids, static_cast<std::size_t>(cells), "active_ids")) {
            return false;
        }
        std::size_t tb = 0;
        cub::CountingInputIterator<int> counting(0);
        IsActive active_pred{d_label};
        cub::DeviceSelect::If(nullptr, tb, counting, d_ids, &d_cnt->active, cells, active_pred);
        void *tmp = nullptr;
        if (!pool.alloc(&tmp, tb, "cub_active_temp")) {
            return false;
        }
        stats.cub_temp_bytes = std::max<std::uint64_t>(stats.cub_temp_bytes, tb);
        cub::DeviceSelect::If(tmp, tb, counting, d_ids, &d_cnt->active, cells, active_pred);
        if (!check_launch("active select", err) || !fetch_counters(d_cnt, h, stats, err)) {
            return false;
        }
        pool.release(tmp);
        if (h.active != h.core + h.inner) {
            err = "active != core + inner";
            return false;
        }
        ClassifyRecord *d_rec = nullptr;
        if (h.active > 0) {
            if (!pool.get(d_rec, static_cast<std::size_t>(h.active), "records")) {
                return false;
            }
            k_records<<<blocks_of(h.active), 256>>>(d_ids, h.active, grid, d_label, d_phi, d_orig, level, d_rec);
            if (!check_launch("records", err)) {
                return false;
            }
        }
        stats.core = h.core;
        stats.inner = h.inner;
        stats.active = h.active;
        stage(stats.out_s);

        if (debug != nullptr && cfg.keep_debug) {
            cudaDeviceSynchronize();
            debug->pre_coarse.assign(static_cast<std::size_t>(n_pre), 0);
            debug->submitted.assign(static_cast<std::size_t>(n_sel), 0);
            if (n_pre > 0) {
                cudaMemcpy(debug->pre_coarse.data(), d_pre, static_cast<std::size_t>(n_pre) * sizeof(int),
                           cudaMemcpyDeviceToHost);
            }
            if (n_sel > 0) {
                cudaMemcpy(debug->submitted.data(), d_sel, static_cast<std::size_t>(n_sel) * sizeof(int),
                           cudaMemcpyDeviceToHost);
            }
            std::vector<float> phi(static_cast<std::size_t>(cells));
            std::vector<unsigned> orig(static_cast<std::size_t>(cells));
            cudaMemcpy(phi.data(), d_phi, phi.size() * sizeof(float), cudaMemcpyDeviceToHost);
            cudaMemcpy(orig.data(), d_orig, orig.size() * sizeof(unsigned), cudaMemcpyDeviceToHost);
            debug->phi.resize(debug->submitted.size());
            debug->orig.resize(debug->submitted.size());
            for (std::size_t i = 0; i < debug->submitted.size(); ++i) {
                debug->phi[i] = phi[static_cast<std::size_t>(debug->submitted[i])];
                debug->orig[i] = orig[static_cast<std::size_t>(debug->submitted[i])];
            }
        }

        out.grid = grid;
        out.level = level;
        out.cells = cells64;
        out.d_label = d_label;
        out.label_bytes = static_cast<std::uint64_t>(cells);
        pool.detach(d_label);
        out.d_records = d_rec;
        out.record_bytes = static_cast<std::uint64_t>(h.active) * sizeof(ClassifyRecord);
        if (d_rec != nullptr) {
            pool.detach(d_rec);
        }
        out.active = h.active;
        out.core = h.core;
        out.inner = h.inner;

        const auto t_free = Clock::now();
        pool.free_all();
        const cudaError_t e = cudaDeviceSynchronize();
        stats.free_s = since(t_free);
        if (e != cudaSuccess) {
            err = std::string("classify sync: ") + cudaGetErrorString(e);
            classify_level_free(out);
            return false;
        }
    } catch (const std::exception &ex) {
        err = std::string("exception: ") + ex.what();
        pool.free_all();
        classify_level_free(out);
        cudaGetLastError();
        return false;
    }
    stats.tracked_peak = static_cast<std::uint64_t>(std::max(0LL, g_peak.load() - live0));
    stats.tracked_retained = static_cast<std::uint64_t>(std::max(0LL, g_live.load() - live0));
    stats.total_s = since(t_start);
    return true;
}

bool classify_full_grid_centers(ArborxTree &tree, const DeviceTables &tables, const DeviceGrid &grid,
                             std::vector<float> &phi, std::vector<unsigned> &orig, std::string &err) {
    const long long cells64 =
        static_cast<long long>(grid.nx) * static_cast<long long>(grid.ny) * static_cast<long long>(grid.nz);
    if (cells64 < 1 || cells64 > static_cast<long long>(INT_MAX) - 64) {
        err = "grid cell count outside int range";
        return false;
    }
    const int cells = static_cast<int>(cells64);
    Pool pool;
    pool.err = &err;
    try {
        int *ids = nullptr;
        float *d_phi = nullptr;
        unsigned *d_orig = nullptr;
        if (!pool.get(ids, static_cast<std::size_t>(cells), "full_ids") ||
            !pool.get(d_phi, static_cast<std::size_t>(cells), "full_phi") ||
            !pool.get(d_orig, static_cast<std::size_t>(cells), "full_orig")) {
            return false;
        }
        k_identity<<<blocks_of(cells), 256>>>(ids, cells);
        launch_arborx_cell_hits(tree, tables, grid, ids, cells, d_phi, d_orig);
        phi.assign(static_cast<std::size_t>(cells), 0.0f);
        orig.assign(static_cast<std::size_t>(cells), kInvalidTriangle);
        cudaMemcpy(phi.data(), d_phi, phi.size() * sizeof(float), cudaMemcpyDeviceToHost);
        cudaMemcpy(orig.data(), d_orig, orig.size() * sizeof(unsigned), cudaMemcpyDeviceToHost);
        if (!check_launch("full grid centers", err)) {
            return false;
        }
    } catch (const std::exception &ex) {
        err = std::string("exception: ") + ex.what();
        return false;
    }
    return true;
}

__global__ void k_recompute_core(const ClassifyRecord *rec, int n, DeviceGrid g, DeviceTables tables, float *out) {
    const int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i >= n) {
        return;
    }
    const ClassifyRecord r = rec[i];
    if (r.role != kRoleCore || r.tc_orig >= static_cast<unsigned>(tables.triangles)) {
        out[i] = -1.0f;
        return;
    }
    int ix = 0, iy = 0, iz = 0;
    cell_xyz(g, r.cell_id, ix, iy, iz);
    const float x = g.lower_x + (static_cast<float>(ix) + 0.5f) * g.grid_spacing;
    const float y = g.lower_y + (static_cast<float>(iy) + 0.5f) * g.grid_spacing;
    const float z = g.lower_z + (static_cast<float>(iz) + 0.5f) * g.grid_spacing;
    const int t = static_cast<int>(r.tc_orig);
    const int a = tables.i0[t], b = tables.i1[t], c = tables.i2[t];
    const PtHit<float> hit =
        closest_feature(Pt3<float>{x, y, z}, Pt3<float>{tables.x[a], tables.y[a], tables.z[a]},
                        Pt3<float>{tables.x[b], tables.y[b], tables.z[b]}, Pt3<float>{tables.x[c], tables.y[c], tables.z[c]});
    out[i] = hit.dist2 > 0.0f ? sqrtf(hit.dist2) : 0.0f;
}

bool classify_recompute_core_d(const DeviceTables &tables, const ClassifyLevel &level, std::vector<float> &out,
                            std::string &err) {
    out.assign(static_cast<std::size_t>(level.active), -1.0f);
    if (level.active < 1) {
        return true;
    }
    float *d_out = nullptr;
    if (cudaMalloc(&d_out, static_cast<std::size_t>(level.active) * sizeof(float)) != cudaSuccess) {
        err = "recompute alloc";
        return false;
    }
    mem_add(static_cast<long long>(level.active) * static_cast<long long>(sizeof(float)));
    k_recompute_core<<<blocks_of(level.active), 256>>>(level.d_records, level.active, level.grid, tables, d_out);
    const cudaError_t e1 = cudaGetLastError();
    const cudaError_t e2 =
        cudaMemcpy(out.data(), d_out, out.size() * sizeof(float), cudaMemcpyDeviceToHost);
    cudaFree(d_out);
    mem_add(-static_cast<long long>(level.active) * static_cast<long long>(sizeof(float)));
    if (e1 != cudaSuccess || e2 != cudaSuccess) {
        err = "recompute core distance";
        return false;
    }
    return true;
}

bool classify_download(const ClassifyLevel &level, std::vector<std::uint8_t> &label, std::vector<ClassifyRecord> &records,
                    std::string &err) {
    label.assign(static_cast<std::size_t>(level.cells), 0);
    records.assign(static_cast<std::size_t>(level.active), ClassifyRecord{});
    if (level.cells > 0 &&
        cudaMemcpy(label.data(), level.d_label, label.size(), cudaMemcpyDeviceToHost) != cudaSuccess) {
        err = "download label";
        return false;
    }
    if (level.active > 0 && cudaMemcpy(records.data(), level.d_records, records.size() * sizeof(ClassifyRecord),
                                       cudaMemcpyDeviceToHost) != cudaSuccess) {
        err = "download records";
        return false;
    }
    return true;
}

} // namespace adaptive_gpu
} // namespace SPH
