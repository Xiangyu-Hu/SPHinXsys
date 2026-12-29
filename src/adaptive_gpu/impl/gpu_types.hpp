#pragma once

#include "band.hpp"
#include "grid.hpp"
#include "point_triangle.hpp"
#include "numeric_guard.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

// Frozen numeric contract from app/run_b8.cpp:197-199
//   |d_test - d_ref| > (1e-5 * h + 1e-5 * d_ref)  => fail
// Same form in app/run_b7.cpp (1e-5 * h + 1e-5 * d0). Distances are non-negative.
// Frozen numeric constants. Do not edit after seeing results.
inline constexpr double kAbsCoeff = 1e-5;
inline constexpr double kRelCoeff = 1e-5;
inline constexpr int kLeafCap = 32;
inline constexpr int kPointsPerPackage = kDataPerPackage;
inline constexpr int kDfsStackCap = 64;
inline constexpr std::uint32_t kInvalidTriangle = 0xffffffffu;

inline bool distance_over_tol(double d_test, double d_ref, double h_cell) {
    return std::abs(d_test - d_ref) > (kAbsCoeff * h_cell + kRelCoeff * d_ref);
}

enum class BoundSource : int { Class = 0, Vertex = 1, Inf = 2 };

inline const char *bound_name(BoundSource source) {
    switch (source) {
    case BoundSource::Class:
        return "class";
    case BoundSource::Vertex:
        return "vertex";
    case BoundSource::Inf:
        return "inf";
    }
    return "unknown";
}

enum class BoundStrategy : int { U0 = 0, U1 = 1, U2 = 2, U3 = 3, U4 = 4 };

inline const char *strategy_name(BoundStrategy strategy) {
    switch (strategy) {
    case BoundStrategy::U0:
        return "U0";
    case BoundStrategy::U1:
        return "U1";
    case BoundStrategy::U2:
        return "U2";
    case BoundStrategy::U3:
        return "U3";
    case BoundStrategy::U4:
        return "U4";
    }
    return "unknown";
}

enum class CenterEvidence : int { None = 0, Reuse = 1, FillIn = 2, Fallback = 3 };

inline const char *evidence_name(CenterEvidence evidence) {
    switch (evidence) {
    case CenterEvidence::None:
        return "none";
    case CenterEvidence::Reuse:
        return "reuse";
    case CenterEvidence::FillIn:
        return "fill_in";
    case CenterEvidence::Fallback:
        return "fallback";
    }
    return "unknown";
}

struct BoundRecord {
    int package_id = 0;
    int cell[3]{0, 0, 0};
    PackageRole role = PackageRole::Inner;
    BoundStrategy requested = BoundStrategy::U0;
    BoundStrategy actual = BoundStrategy::U0;
    BoundSource bound_source = BoundSource::Inf;
    CenterEvidence evidence = CenterEvidence::None;
    double U_raw = std::numeric_limits<double>::infinity();
    float U_safe = std::numeric_limits<float>::infinity();
    float U_gpu = std::numeric_limits<float>::infinity();
    double r = 0;
    double r_ideal = 0;
    double dc = std::numeric_limits<double>::infinity();
    int tc_id = -1;
    bool has_center = false;
    bool has_tc = false;
    int extra_center_queries = 0;
    std::string fallback_reason;
};

struct Aabb3 {
    float lo[3]{1e30f, 1e30f, 1e30f};
    float hi[3]{-1e30f, -1e30f, -1e30f};

    void reset() {
        lo[0] = lo[1] = lo[2] = 1e30f;
        hi[0] = hi[1] = hi[2] = -1e30f;
    }

    bool valid() const { return lo[0] <= hi[0] && lo[1] <= hi[1] && lo[2] <= hi[2]; }

    void include_point(float x, float y, float z) {
        const float p[3] = {x, y, z};
        for (int a = 0; a < 3; ++a) {
            if (p[a] < lo[a]) {
                lo[a] = p[a];
            }
            if (p[a] > hi[a]) {
                hi[a] = p[a];
            }
        }
    }

    void include_box(const Aabb3 &o) {
        if (!o.valid()) {
            return;
        }
        for (int a = 0; a < 3; ++a) {
            if (o.lo[a] < lo[a]) {
                lo[a] = o.lo[a];
            }
            if (o.hi[a] > hi[a]) {
                hi[a] = o.hi[a];
            }
        }
    }

    void make_conservative() {
        for (int a = 0; a < 3; ++a) {
            lo[a] = bump_down(lo[a]);
            hi[a] = bump_up(hi[a]);
        }
    }
};

struct TreeNode {
    Aabb3 aabb;
    std::uint32_t child_begin = 0;
    std::uint32_t child_count = 0;
    std::uint32_t tri_begin = 0;
    std::uint32_t tri_count = 0;
};

static_assert(sizeof(TreeNode) == 40, "TreeNode is 6 floats + 4 uint32 = 40 bytes, no extra padding");
static_assert(alignof(TreeNode) == 4, "TreeNode 4-byte aligned");

struct GpuGeometry {
    std::vector<float> v0x, v0y, v0z;
    std::vector<float> v1x, v1y, v1z;
    std::vector<float> v2x, v2y, v2z;
    std::vector<std::uint32_t> orig_id;
    // packed_of_orig[original_id] = SoA index after leaf reorder. UINT32_MAX if missing.
    std::vector<std::uint32_t> packed_of_orig;
    double packed_map_seconds = 0;
    std::uint64_t packed_map_bytes = 0;

    std::size_t size() const { return orig_id.size(); }

    void resize(std::size_t n) {
        v0x.resize(n);
        v0y.resize(n);
        v0z.resize(n);
        v1x.resize(n);
        v1y.resize(n);
        v1z.resize(n);
        v2x.resize(n);
        v2y.resize(n);
        v2z.resize(n);
        orig_id.resize(n);
    }
};

struct SourceGrid {
    Vec3 origin{};
    double h = 1.0;
};

struct QueryGrid {
    Grid grid;
};

struct HostTree {
    std::vector<TreeNode> nodes;
    std::vector<std::uint32_t> plane_begin;
    int plane_count = 0;
    int root_index = 0;
    int leaf_plane = 0;
    GpuGeometry geometry;
    SourceGrid source;
    QueryGrid query;
    double partition_seconds = 0;
    double sort_seconds = 0;
    double tree_seconds = 0;
    double geometry_seconds = 0;
    int max_fanout = 0;
    int max_leaf_tris = 0;
    int leaf_count = 0;
    int internal_count = 0;
    // Adaptive-Leaf32：与 nodes 对齐。1 表示建树时的 Source L0 入口（叶或内部节点）。
    std::vector<std::uint8_t> node_is_l0;
};

struct QueryPackage {
    int package_id = 0;
    int cell[3]{0, 0, 0};
    PackageRole role = PackageRole::Inner;
    int level = 0;
    double dx = 0;
    double h = 0;
    float qx[kPointsPerPackage]{};
    float qy[kPointsPerPackage]{};
    float qz[kPointsPerPackage]{};
    double qx_d[kPointsPerPackage]{};
    double qy_d[kPointsPerPackage]{};
    double qz_d[kPointsPerPackage]{};
    Aabb3 q_aabb;
    float U = std::numeric_limits<float>::infinity();
    float U2 = std::numeric_limits<float>::infinity();
    BoundSource bound_source = BoundSource::Inf;
    int witness_triangle = -1;
    int witness_vertex = -1;
};

struct LeafCsr {
    std::vector<std::uint64_t> offsets;
    std::vector<std::uint32_t> leaves;
};

struct ClosestHit {
    float dist2 = std::numeric_limits<float>::infinity();
    std::uint32_t orig_id = kInvalidTriangle;
    unsigned int feature = 6;
};

struct RefHit {
    double dist2 = std::numeric_limits<double>::infinity();
    int orig_id = -1;
    TriangleFeature feature = TriangleFeature::Face;
};

struct PackageWorkload {
    int package_id = 0;
    int level = 0;
    double dx = 0;
    double h = 0;
    PackageRole role = PackageRole::Inner;
    BoundSource bound_source = BoundSource::Inf;
    float U = 0;
    double d_ref2_max = 0;
    double d_ref1_max = 0;
    std::uint64_t count_visited_internal = 0;
    std::uint64_t count_tested_aabb = 0;
    std::uint64_t count_rejected_nodes = 0;
    std::uint64_t count_rejected_leaves = 0;
    std::uint64_t fill_visited_internal = 0;
    std::uint64_t fill_tested_aabb = 0;
    std::uint64_t fill_rejected_nodes = 0;
    std::uint64_t fill_rejected_leaves = 0;
    int candidate_leaves = 0;
    int candidate_tris = 0;
    std::uint64_t actual_pt_tests_a = 0;
    std::uint64_t actual_pt_tests_b = 0;
    int max_stack = 0;
    std::uint64_t csr_bytes = 0;
    int overflow = 0;
    std::uint64_t count_ballot_lanes = 0;
    std::uint64_t fill_ballot_lanes = 0;
    std::uint64_t retained_tris = 0;
    std::uint64_t lower_rejected_leaves = 0;
};

struct ScanCheck {
    int batch = 0;
    int n_pkg = 0;
    std::uint64_t cpu_total = 0;
    std::uint64_t gpu_total = 0;
    int offset_mismatches = 0;
    int zero_counts = 0;
    std::uint64_t total_copied_bytes = 0;
    bool ok = true;
};

struct StageTiming {
    double partition_s = 0;
    double tree_s = 0;
    double geometry_s = 0;
    double upload_tree_s = 0;
    double upload_query_s = 0;
    double bound_prep_s = 0;
    double count_s = 0;
    double scan_s = 0;
    double fill_s = 0;
    double eval_a_s = 0;
    double eval_b_s = 0;
    double eval_sl_s = 0;
    double eval_dynl_s = 0;
    double output_sync_s = 0;
    double complete_query_a_s = 0;
    double complete_query_b_s = 0;
    double complete_query_sl_s = 0;
    double complete_query_dynl_s = 0;
    double resident_lower_s = 0;
    double oneshot_e2e_s = 0;
    double oneshot_actual_s = 0;
    double oneshot_preexisting_tc_s = 0;
    double upper_total_s = 0;
    double eval_s = 0;
    double complete_query_s = 0;
    double complete_event_s = 0;
    double wall_s = 0;
    int executed_lower_count = 0;
};

enum class EvalKind : int { A = 0, B = 1, Both = 2, None = 3 };
enum class UpperMap : int { A0 = 0, A1 = 1, A2 = 2 };
enum class LowerEvalKind : int { B = 0, SL = 1, DYNL = 2, None = 3 };

inline const char *upper_name(UpperMap m) {
    switch (m) {
    case UpperMap::A0:
        return "A0";
    case UpperMap::A1:
        return "A1";
    case UpperMap::A2:
        return "A2";
    }
    return "?";
}

inline const char *lower_name(LowerEvalKind k) {
    switch (k) {
    case LowerEvalKind::B:
        return "B";
    case LowerEvalKind::SL:
        return "S-L";
    case LowerEvalKind::DYNL:
        return "DYN-L";
    case LowerEvalKind::None:
        return "None";
    }
    return "?";
}

struct QueryRunConfig {
    int max_batch = 1 << 20;
    bool force_inf = false;
    bool instrument = true;
    bool compare_cpu_scan = true;
    bool return_csr = true;
    bool return_workloads = true;
    bool validate_cpu_ref = true;
    EvalKind eval = EvalKind::Both;
    BoundStrategy bound_strategy = BoundStrategy::U0;
    UpperMap upper = UpperMap::A0;
    LowerEvalKind lower = LowerEvalKind::B;
    bool timing_only = false;
    bool keep_leaf_masks = false;
    bool keep_gpu_prefix = false;
    const int *tc_orig = nullptr;
    bool inject_fill_mismatch = false;
    bool export_resident_guard = false;
    int lower_batch_cap = 0; // 0 = 单叶加载；32/64/128/256 = 多叶合批容量
    bool keep_batch_trace = false;
    bool lower_batch_warp_load = false; // true 且 cap=64 时走 batch64_warp_load
    bool keep_replay_trace = false;
    bool keep_dbuf_stamp = false;
    bool keep_prefix_snap = false;
    int trav_cap = 16384; // 单趟 / L0 入口每包缓冲容量
    bool trav_force_overflow = false;
    int fused_stack_cap = 4096; // 融合根遍历每包栈容量；0 表示默认
    bool fused_force_overflow = false;
};

struct GpuBuildError {
    bool ok = true;
    std::string message;
};

inline float cast_up(double x) {
    if (!(x < std::numeric_limits<double>::infinity())) {
        return std::numeric_limits<float>::infinity();
    }
    if (!(x > -std::numeric_limits<double>::infinity())) {
        return -std::numeric_limits<float>::infinity();
    }
    float f = static_cast<float>(x);
    int guard = 0;
    while (finite_f(f) && static_cast<double>(f) < x && guard < 8) {
        f = bump_up(f);
        ++guard;
    }
    return f;
}

inline float cast_down(double x) {
    if (!(x > -std::numeric_limits<double>::infinity())) {
        return -std::numeric_limits<float>::infinity();
    }
    float f = static_cast<float>(x);
    int guard = 0;
    while (finite_f(f) && static_cast<double>(f) > x && guard < 8) {
        f = bump_down(f);
        ++guard;
    }
    return f;
}

inline float u_to_u2(float u) {
    if (!finite_f(u)) {
        return std::numeric_limits<float>::infinity();
    }
    if (!(u > 0)) {
        return 0;
    }
    return sq_hi_nonneg(u);
}

} // namespace adaptive_gpu
} // namespace SPH
