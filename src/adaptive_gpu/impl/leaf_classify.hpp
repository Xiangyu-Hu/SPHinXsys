#pragma once

#include "device_band.cuh"
#include "device_tables.cuh"
#include "gpu_types.hpp"

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#ifdef __CUDACC__
#ifndef AGPU_HD
#define AGPU_HD __host__ __device__
#endif
#else
#define AGPU_HD
#endif

namespace SPH
{
namespace adaptive_gpu
{

struct ArborxTree;
struct DeviceTree;

// A：L0 全背景网格、L1/L2 原全网格扫描 + 原粗层映射。
// C：Adaptive-Leaf32 设备树几何叶盒按本层 h 外扩后枚举中心，位图去重紧凑；L1/L2 再加同一粗层 Core 谓词。
enum class ClassifyPath : int { Dense = 0, LeafAabb = 1 };
inline const char *classify_path_name(ClassifyPath p) { return p == ClassifyPath::Dense ? "A-Dense" : "C-LeafAABB"; }

inline constexpr std::uint8_t kRoleNone = 0;
inline constexpr std::uint8_t kRoleInner = 2;
inline constexpr std::uint8_t kRoleCore = 3;

// 每个活跃格一条，按 cell_id 升序。
// Core：tc_orig = 中心 nearest-1 原面号，src_cell = 自身，src_center_d = 自身中心 |phi|。
// Inner：借最小线性号相邻 Core 的 Tc；src_center_d 是来源 Core 的中心距离，不是 Inner 中心距离。
struct ClassifyRecord {
    std::int32_t cell_id = -1;
    std::uint32_t tc_orig = kInvalidTriangle;
    std::int32_t src_cell = -1;
    float src_center_d = 0;
    std::uint8_t role = kRoleNone;
    std::uint8_t level = 0;
    std::uint16_t pad = 0;
};
static_assert(sizeof(ClassifyRecord) == 20, "ClassifyRecord 20 bytes");

// 只读叶盒视图。指针归 DeviceTree 所有，三层期间调用方保持树存活。
struct LeafView {
    const TreeNode *nodes = nullptr;
    int node_count = 0;
};
LeafView classify_leaf_view(const DeviceTree &tree);

// 一层的设备端输出，三层期间常驻；下一层的粗层谓词读 d_label == kRoleCore。
struct ClassifyLevel {
    DeviceGrid grid{};
    int level = 0;
    std::int64_t cells = 0;
    std::uint8_t *d_label = nullptr;
    ClassifyRecord *d_records = nullptr;
    int active = 0;
    int core = 0;
    int inner = 0;
    std::uint64_t label_bytes = 0;
    std::uint64_t record_bytes = 0;
};
void classify_level_free(ClassifyLevel &level);

struct ClassifyConfig {
    ClassifyPath path = ClassifyPath::Dense;
    int batch_cap = 0; // 0 = 一批
    bool stage_timing = false;
    bool keep_debug = false;
    double margin_rel = 1.0e-3;   // 相对本层 h
    double margin_coord = 1.0e-5; // 相对坐标量级
};

struct ClassifyStats {
    std::int64_t cells = 0;
    std::int64_t dense_scan = 0; // A：全网格扫描格数；C：0
    int nodes_scanned = 0;
    int leaf_boxes = 0;
    int leaf_nonempty = 0;
    unsigned long long marks = 0; // 裁剪后标记数（含重复）
    std::int64_t unique = 0;      // C：去重后；A：= submitted
    std::int64_t after_coarse = 0;
    std::int64_t submitted = 0;
    int batches = 0;
    int core = 0;
    int inner = 0;
    int active = 0;
    int count_syncs = 0;
    std::uint64_t tracked_peak = 0;   // 本次调用内追踪分配的峰值增量（含 Kokkos View、CUB/thrust 临时）
    std::uint64_t tracked_retained = 0; // 调用返回时仍保留的（标签 + 记录）
    std::uint64_t cub_temp_bytes = 0;
    double alloc_s = 0, leaf_s = 0, mark_s = 0, compact_s = 0, coarse_s = 0, query_s = 0, core_s = 0, inner_s = 0,
           out_s = 0, free_s = 0, total_s = 0;
};

struct ClassifyDebug {
    std::vector<int> pre_coarse; // C：去重紧凑后；A：同 submitted
    std::vector<int> submitted;
    std::vector<float> phi;       // 与 submitted 对齐
    std::vector<unsigned> orig;   // 与 submitted 对齐
};

bool classify_level(ArborxTree &tree, const DeviceTables &tables, const LeafView &leaves,
                          const DeviceGrid &grid, int level, const ClassifyLevel *coarse, const ClassifyConfig &cfg,
                          ClassifyLevel &out, ClassifyStats &stats, ClassifyDebug *debug, std::string &err);

// 诊断：同一中心后端对整层全部格子查询，分离 float 阈值、粗层门控与 AABB 覆盖。
bool classify_full_grid_centers(ArborxTree &tree, const DeviceTables &tables, const DeviceGrid &grid,
                             std::vector<float> &phi, std::vector<unsigned> &orig, std::string &err);

bool classify_download(const ClassifyLevel &level, std::vector<std::uint8_t> &label, std::vector<ClassifyRecord> &records,
                    std::string &err);

// 验证用：在设备上按 signed_phi 同一 float 核对每个 Core 的 Tc 重算 sqrtf(dist2)。不计时。
bool classify_recompute_core_d(const DeviceTables &tables, const ClassifyLevel &level, std::vector<float> &out,
                            std::string &err);

// 追踪分配：本模块 cudaMalloc、thrust/CUB 临时与 Kokkos CudaSpace View（经 Tools 回调）。
void classify_install_kokkos_hooks();
std::uint64_t classify_mem_live();
std::uint64_t classify_mem_peak();
void classify_mem_reset_peak();

// 叶盒外扩后的闭整数中心区间，A/C 共用的设备中心表达式 lower + (i + 0.5f) * g。
struct ClassifyRange {
    long long lo[3]{0, 0, 0};
    long long hi[3]{-1, -1, -1};
    bool empty = true;
};

AGPU_HD double classify_grid_coord_mag(const DeviceGrid &g) {
    const double lx = fabs(static_cast<double>(g.lower_x));
    const double ly = fabs(static_cast<double>(g.lower_y));
    const double lz = fabs(static_cast<double>(g.lower_z));
    const double ux = fabs(static_cast<double>(g.lower_x) + static_cast<double>(g.nx) * g.grid_spacing);
    const double uy = fabs(static_cast<double>(g.lower_y) + static_cast<double>(g.ny) * g.grid_spacing);
    const double uz = fabs(static_cast<double>(g.lower_z) + static_cast<double>(g.nz) * g.grid_spacing);
    double m = lx > ly ? lx : ly;
    m = m > lz ? m : lz;
    m = m > ux ? m : ux;
    m = m > uy ? m : uy;
    return m > uz ? m : uz;
}

// r = h·(1 + margin_rel) + margin_coord·max(网格坐标量级, 盒坐标量级)。
AGPU_HD double classify_radius(const DeviceGrid &g, const float lo[3], const float hi[3], double margin_rel,
                                   double margin_coord) {
    double m = classify_grid_coord_mag(g);
    for (int a = 0; a < 3; ++a) {
        const double l = fabs(static_cast<double>(lo[a]));
        const double u = fabs(static_cast<double>(hi[a]));
        m = m > l ? m : l;
        m = m > u ? m : u;
    }
    const double h = static_cast<double>(g.grid_spacing);
    return h * (1.0 + margin_rel) + margin_coord * m;
}

AGPU_HD ClassifyRange classify_box_range(const DeviceGrid &g, const float lo[3], const float hi[3], double r) {
    ClassifyRange out;
    const float lower[3] = {g.lower_x, g.lower_y, g.lower_z};
    const int n[3] = {g.nx, g.ny, g.nz};
    const double gs = static_cast<double>(g.grid_spacing);
    for (int a = 0; a < 3; ++a) {
        const double le = static_cast<double>(lo[a]) - r;
        const double he = static_cast<double>(hi[a]) + r;
        if (!(le <= he) || !(gs > 0)) {
            return out;
        }
        double tl = (le - static_cast<double>(lower[a])) / gs - 0.5;
        double th = (he - static_cast<double>(lower[a])) / gs - 0.5;
        const double sl = 1.0e-9 * (1.0 + fabs(tl));
        const double sh = 1.0e-9 * (1.0 + fabs(th));
        // 先在 double 上判断与网格是否相交并夹紧，再转整数。
        if (!(th + sh >= 0.0) || !(tl - sl <= static_cast<double>(n[a] - 1))) {
            return out;
        }
        tl = tl - sl < -1.0 ? -1.0 : tl - sl;
        th = th + sh > static_cast<double>(n[a]) ? static_cast<double>(n[a]) : th + sh;
        long long il = static_cast<long long>(ceil(tl));
        long long ih = static_cast<long long>(floor(th));
        il = il < 0 ? 0 : il;
        ih = ih > n[a] - 1 ? n[a] - 1 : ih;
        if (il > ih) {
            return out;
        }
        out.lo[a] = il;
        out.hi[a] = ih;
    }
    out.empty = false;
    return out;
}

AGPU_HD unsigned long long classify_range_volume(const ClassifyRange &r) {
    if (r.empty) {
        return 0ull;
    }
    return static_cast<unsigned long long>(r.hi[0] - r.lo[0] + 1) *
           static_cast<unsigned long long>(r.hi[1] - r.lo[1] + 1) *
           static_cast<unsigned long long>(r.hi[2] - r.lo[2] + 1);
}

} // namespace adaptive_gpu
} // namespace SPH
