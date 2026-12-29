#pragma once

#include "tree_device.cuh"
#include "gpu_types.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace SPH::adaptive_gpu {

struct GpuLeafTrace {
    int package_index = 0;
    int original_csr_index = -1;
    std::uint32_t leaf_id = 0;
    int local = 0;
    float initial_w2 = 0;
    float entry_filter_bound2 = 0;
    float entry_best2 = 0;
    float point_box_d2 = 0;
    int vote = 0;
    std::uint64_t block_mask = 0;
    int block_retained = 0;
    float exit_best2 = 0;
    std::uint32_t exit_best_id = 0;
};

struct GpuPrefixSnap {
    int package_index = 0;
    int local = 0;
    int prefix_id = 0;
    int prefix_len = 0;
    int n_cand = 0;
    int has_next = 0;
    float initial_w2 = 0;
    float best2 = 0;
    float next_filter_raw2 = 0;
    float next_filter_safe2 = 0;
};

struct GpuGuardRec {
    int overflow = 0;
    std::uint64_t produced = 0;
};

struct GpuChunkTrace {
    int csr_index = -1;
    int n_chunks = 0;
    int sizes[8] = {};
    std::uint32_t id_lo[8] = {};
    std::uint32_t id_hi[8] = {};
};

struct GpuBatchPkgStats {
    int package_index = 0;
    int n_batch = 0;
    int loaded_tris = 0;
    int loaded_leaves = 0;
    int src_intervals = 0;
    int votes = 0;
    int vote_sync = 0;
    int batch_load_sync = 0;
    int batch_overwrite_sync = 0;
    std::uint64_t pt_tests = 0;
    double fill_rate = 0;
};

struct GpuBatchRec {
    int package_index = 0;
    int batch_index = 0;
    int n_leaf = 0;
    int n_tri = 0;
    int n_src_interval = 0;
    std::uint32_t first_id = 0;
    std::uint32_t last_id = 0;
    std::uint32_t src0_begin = 0;
    int src0_count = 0;
};

struct GpuWarpLoadRec {
    int package_index = 0;
    int batch_index = 0;
    int warp_id = 0;
    int segment = 0;
    int leaf_csr = 0;
    std::uint32_t leaf_id = 0;
    std::uint32_t src_begin = 0;
    int dst = 0;
    int n_tri = 0;
};

struct GpuPassLeaf {
    int package_index = 0;
    int pass_index = 0;
    int source_csr = 0;
    std::uint32_t leaf_id = 0;
    int n_tri = 0;
};

struct GpuReplayTrace {
    int package_index = 0;
    int step = 0;
    int source_csr = 0;
    std::uint32_t leaf_id = 0;
    int chunk_base = 0;
    int buffer = -1;
    int n_tri = 0;
    int load_order = 0;
    int consume_order = 0;
};

struct GpuDbufStamp {
    int package_index = 0;
    int step = 0;
    int warp_id = 0;
    unsigned long long t_begin = 0;
    unsigned long long t_end = 0;
    int buffer = -1;
    int role = 0; // 0 compute, 1 load
};

struct GpuQueryResult {
    bool ok = true;
    std::string message;
    int fail_package = -1;
    std::string fail_stage;
    std::string fail_reason;
    int fill_started = 0;
    int lower_started = 0;
    std::vector<std::uint64_t> count_values;
    std::vector<GpuGuardRec> count_guard;
    std::vector<GpuGuardRec> fill_guard;
    LeafCsr csr;
    std::vector<ClosestHit> hits_a;
    std::vector<ClosestHit> hits_b;
    std::vector<PackageWorkload> workloads;
    std::vector<ScanCheck> scan_checks;
    StageTiming timing;
    std::uint64_t tree_bytes = 0;
    std::uint64_t geometry_bytes = 0;
    std::uint64_t query_bytes = 0;
    std::uint64_t csr_bytes = 0;
    std::uint64_t csr_device_bytes = 0;
    int stack_overflows = 0;
    int empty_candidate_packages = 0;
    int batches = 0;
    int expected_batches = 0;
    bool cpu_gpu_scan_match = true;
    std::uint64_t scan_total_copied_bytes = 0;
    std::uint64_t candidate_leaves_total = 0;
    std::uint64_t candidate_leaves_max = 0;
    int fallbacks = 0;
    std::vector<std::uint64_t> leaf_masks;
    std::vector<std::uint64_t> retained_tris;
    std::vector<std::uint64_t> child_count_hist;
    std::vector<std::uint64_t> pass_count_hist;
    std::uint64_t count_ballot_lanes = 0;
    std::uint64_t fill_ballot_lanes = 0;
    std::vector<GpuLeafTrace> gpu_prefix;
    std::vector<GpuPrefixSnap> prefix_snaps;
    std::vector<std::uint64_t> rejected_leaves;
    std::vector<std::uint64_t> pt_tests;
    std::vector<GpuChunkTrace> chunk_traces;
    std::vector<GpuBatchPkgStats> batch_pkg;
    std::vector<GpuBatchRec> batch_recs;
    std::vector<std::uint64_t> batch_tri_offsets;
    std::vector<std::uint32_t> batch_tri_ids;
    std::vector<GpuWarpLoadRec> warp_loads;
    std::vector<std::uint64_t> pass_offsets;
    std::vector<GpuPassLeaf> pass_leaves;
    std::vector<GpuReplayTrace> replay_traces;
    std::vector<GpuDbufStamp> dbuf_stamps;
    std::vector<std::uint64_t> replay_tri_offsets;
    std::vector<std::uint32_t> replay_tri_ids;
    double pass_vote_s = 0;
    double pass_compact_s = 0;
    double pass_transfer_s = 0;
    double vote_ms = 0;
    double compact_ms = 0;
    double batch64_compute_ms = 0;
    double lower_total_ms = 0;
    std::uint64_t vote_init_pt_tests = 0;
    int lower_batch_cap = 0;
    bool lower_batch_warp_load = false;
    int batch_smem_geom_bytes = 0;
    int batch_smem_meta_bytes = 0;
    int batch_smem_total_bytes = 0;
};

void cpu_dfs_package(const HostTree &tree, const QueryPackage &pkg, std::vector<std::uint32_t> &leaves,
                        TraverseStats &stats);

GpuQueryResult gpu_query(const HostTree &tree, const std::vector<QueryPackage> &packages, const QueryRunConfig &config);
void gpu_ncu_once(const HostTree &tree, const std::vector<QueryPackage> &packages, const char *which);

struct QueryResident {
    bool ok = false;
    std::string message;
    int max_pkg = 0;
    int n_pkg = 0;
    double alloc_s = 0;
    double upload_tree_s = 0;
    double upload_query_s = 0;
    std::uint64_t bytes = 0;
    void *impl = nullptr;
};

bool query_begin_from_host_tree(QueryResident &res, const HostTree &tree, int max_pkg);

// GPU Adaptive-Leaf32 builder 产物：设备树与 packed SoA 几何。
// 由 build_adaptive_tree 产出，交给 query_begin_own_tree 接管所有权。
struct DeviceTree {
    TreeNode *d_nodes = nullptr;
    int node_count = 0;
    int root = 0;
    std::uint32_t leaf_begin = 0; // Adaptive-Leaf32 BFS：单平面，叶按 tri_count>0 识别
    float *d_v0x = nullptr;
    float *d_v0y = nullptr;
    float *d_v0z = nullptr;
    float *d_v1x = nullptr;
    float *d_v1y = nullptr;
    float *d_v1z = nullptr;
    float *d_v2x = nullptr;
    float *d_v2y = nullptr;
    float *d_v2z = nullptr;
    std::uint32_t *d_orig = nullptr;
    std::uint32_t *d_packed = nullptr; // packed_of_orig
    int tri_count = 0;
    std::uint8_t *d_l0 = nullptr;
    std::uint64_t resident_bytes = 0;
    // 诊断镜像（可选，begin_device 不接管；to_host 后由 gpu_tree_free 释放）：与 nodes 对齐
    int *d_level = nullptr;
    int *d_cell = nullptr;
    std::uint32_t *d_reason = nullptr;
    // 诊断镜像（可选）：与 nodes 对齐的叶元数据
    int leaf_count = 0;
    int internal_count = 0;
    int max_fanout = 0;
    int max_leaf_tris = 0;
    int l0_count = 0;
    std::uint64_t workspace_peak_bytes = 0;
    double key_s = 0;
    double sort_split_s = 0;
    double layout_s = 0;
    double aabb_s = 0;
    double pack_s = 0;
    double total_s = 0;
};

// 接管 DeviceTree 的设备缓冲区（置空其指针），其余与 query_begin_from_host_tree 相同。
bool query_begin_own_tree(QueryResident &res, DeviceTree &tree, int max_pkg);
// 借用设备树指针，不接管所有权。分类仍可读同一棵树的叶盒。
bool query_begin_borrow_tree(QueryResident &res, const DeviceTree &tree, int max_pkg);

bool query_bind_host_packages(QueryResident &res, const std::vector<QueryPackage> &packages);
bool query_bind_device_points(QueryResident &res, int n_pkg, const float *qlo, const float *qhi, const float *qx,
                                       const float *qy, const float *qz, bool defer_block_map = false);
bool query_upload_certificates(QueryResident &res, const float *u2, const int *tc);
const ClosestHit *query_device_hits(const QueryResident &res);
GpuQueryResult query_complete(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                     bool download_hits);
enum class TraversePath : int { Baseline = 0, SinglePass = 1, L0Subtree = 2 };
inline const char *traverse_path_name(TraversePath p) {
    switch (p) {
    case TraversePath::Baseline:
        return "BASE";
    case TraversePath::SinglePass:
        return "PASS1";
    case TraversePath::L0Subtree:
        return "L0SUB";
    }
    return "?";
}
struct TraversePkgWork {
    int package_index = 0;
    std::uint64_t upper_aabb = 0;
    std::uint64_t upper_out = 0;
    std::uint64_t lower_internal = 0;
    std::uint64_t lower_leaf_vote = 0;
    std::uint64_t lower_reject_u2 = 0;
    std::uint64_t lower_reject_dyn = 0;
    std::uint64_t lower_pass_leaf = 0;
    std::uint64_t lower_thresh_refresh = 0;
    std::uint64_t loaded_tris = 0;
    std::uint64_t load_batches = 0;
    std::uint64_t pt_tests = 0;
    int overflow = 0;
    int fallback = 0;
    int produced = 0;
};
struct TraverseResult {
    GpuQueryResult gpu;
    TraversePath path = TraversePath::Baseline;
    int trav_cap = 0;
    int overflow_packages = 0;
    int fallback_packages = 0;
    std::uint64_t peak_bytes = 0;
    double fallback_s = 0;
    std::vector<int> produced;
    std::vector<int> overflow;
    std::vector<TraversePkgWork> work;
};
TraverseResult query_traverse_complete(QueryResident &res, const std::vector<QueryPackage> &packages,
                                           const QueryRunConfig &config, TraversePath path, bool download_hits,
                                           bool collect_work);
// 证书已由 query_upload_certs_host 驻留。本入口不再每轮从主机拷贝 U2/Tc。
TraverseResult query_traverse_bound(QueryResident &res, const std::vector<QueryPackage> &packages,
                                                 const QueryRunConfig &config, TraversePath path, bool download_hits,
                                                 bool collect_work);
// 驻留查询：只接收已绑定包数，不构造 Host 占位包。copy_certs 固定为 false。
TraverseResult query_traverse_bound_n(QueryResident &res, int n_pkg, const QueryRunConfig &config,
                                                   TraversePath path, bool download_hits, bool collect_work);
struct FusedPkgWork {
    int package_index = 0;
    std::uint64_t internal_aabb = 0;
    std::uint64_t leaf_aabb = 0;
    std::uint64_t reject_u2 = 0;
    std::uint64_t reject_dyn = 0;
    std::uint64_t leaf_vote = 0;
    std::uint64_t pass_leaf = 0;
    std::uint64_t loaded_tris = 0;
    std::uint64_t load_batches = 0;
    std::uint64_t pt_tests = 0;
    std::uint64_t thresh_init = 0;
    std::uint64_t thresh_refresh = 0;
    int overflow = 0;
    int fail = 0;
};
struct FusedResult {
    GpuQueryResult gpu;
    int stack_cap = 0;
    int fail_packages = 0;
    int launch_count = 0;
    std::vector<int> fail;
    std::vector<FusedPkgWork> work;
};
FusedResult query_fused_complete(QueryResident &res, const std::vector<QueryPackage> &packages,
                                             const QueryRunConfig &config, bool download_hits, bool collect_work);
struct L0PassLeaf {
    int package_index = 0;
    int consume_seq = 0;
    int entry_id = -1;
    int leaf_id = -1;
    int tri_begin = 0;
    int tri_count = 0;
};
struct L0DiagResult {
    TraverseResult trav;
    int lower_overflow_packages = 0;
    std::vector<int> lower_overflow;
    std::vector<int> pass_counts;
    std::vector<L0PassLeaf> pass_leaves;
};
TraverseResult query_lower_replay(QueryResident &res, const std::vector<QueryPackage> &packages,
                                             const QueryRunConfig &config, const LeafCsr &frozen, bool download_hits,
                                             bool collect_work);
enum class PassReplayKind : int { Leaf = 0, Batch64 = 1, Preplanned64 = 2 };
struct PassBatchRec {
    int package_index = 0;
    int batch_index = 0;
    int batch_begin = 0;
    int batch_count = 0;
    int n_leaf = 0;
    int reason = 0;
    int oversized = 0;
};
struct PassBatchDesc {
    int tri_begin = 0;
    int tri_count = 0;
};
struct PassBatchPlan {
    std::vector<std::uint64_t> offsets;
    std::vector<PassBatchDesc> desc;
    std::vector<PassBatchRec> recs;
};
struct KernelLaunchAttr {
    int regs = 0;
    int shared_bytes = 0;
    int block = 64;
    int grid = 0;
    const char *kernel = "";
};
struct PassReplayResult {
    GpuQueryResult gpu;
    std::vector<TraversePkgWork> work;
    std::vector<PassBatchRec> batches;
    KernelLaunchAttr attr;
    double upload_s = 0;
    double lower_s = 0;
    double wall_s = 0;
    std::uint64_t upload_bytes = 0;
};
LeafCsr pass_csr_from_leaves(const std::vector<L0PassLeaf> &pass_leaves, int n_pkg);
std::vector<PassBatchRec> plan_pass_batch64(const HostTree &tree, const LeafCsr &pass, int cap = 64);
PassBatchPlan plan_pass_batch64_desc(const HostTree &tree, const LeafCsr &pass, int cap = 64);
KernelLaunchAttr gpu_pass_replay_attr(PassReplayKind kind, int n_pkg);
PassReplayResult query_pass_replay(QueryResident &res, const std::vector<QueryPackage> &packages,
                                               const QueryRunConfig &config, const LeafCsr &pass, PassReplayKind kind,
                                               bool download_hits, bool collect_work, bool collect_batches,
                                               bool upload_inputs = true);
PassReplayResult query_preplanned_replay(QueryResident &res, const std::vector<QueryPackage> &packages,
                                                     const QueryRunConfig &config, const PassBatchPlan &plan,
                                                     bool download_hits, bool collect_work, bool collect_batches,
                                                     bool upload_inputs = true);
struct L0BlockMapRec {
    int block_idx = 0;
    int pkg_slot = 0;
    int tc = -1;
    int nentry = 0;
    int first_entry = -1;
};
bool query_set_block_map(QueryResident &res, const std::vector<int> &block_to_pkg);
bool query_block_map_ready(const QueryResident &res);
bool query_upload_certs_host(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config);

struct CleanQueryFlags {
    bool drop_dummy = false;
    bool skip_host_hits = false;
    bool defer_map = false;
};
struct CleanQueryStats {
    std::uint64_t dummy_elems = 0;
    std::uint64_t host_hits_elems = 0;
    std::uint64_t host_hits_cap = 0;
    int ident_h2d = 0;
    std::uint64_t ident_h2d_bytes = 0;
    int final_h2d = 0;
    std::uint64_t final_h2d_bytes = 0;
    int gpu_hits = 0;
    int upper_launches = 0;
    int lower_launches = 0;
};
void clean_query_set_flags(CleanQueryFlags flags);
CleanQueryFlags clean_query_flags();
void clean_query_reset_stats();
CleanQueryStats clean_query_stats();

struct CudaAllocStats {
    int mallocs = 0;
    std::uint64_t bytes = 0;
    std::uint64_t live_bytes = 0;
    std::uint64_t peak_bytes = 0;
};
CudaAllocStats cuda_alloc_stats();
void cuda_alloc_stats_reset();
void clean_query_note_dummy(std::uint64_t elems);
bool query_upload_frozen_l0(QueryResident &res, const LeafCsr &frozen, int trav_cap);
struct TraverseBufferInfo {
    int max_pkg = 0;
    int n_pkg = 0;
    int trav_cap = 0;
    std::uint64_t id_bytes = 0;
    std::uint64_t len_bytes = 0;
    std::uint64_t ov_bytes = 0;
    std::uint64_t work_bytes = 0;
    std::uint64_t meta_bytes = 0;
    std::uint64_t total_bytes = 0;
    int extra_staging = 0;
};
bool query_traverse_buffer_info(const QueryResident &res, TraverseBufferInfo &info);
enum class LowerKindQ32 : int {
    Q64All = 0,
    Q64Masked = 1,
    Q32Warp = 2,
    Q16 = 3,
    Q8 = 4,
    Q32SmallStack = 5,
    Q32PointVoteLegacy = 6,
    Q32PointVoteSmallStack = 7,
    Q32PointVote = 8,
    Q32PVL0Near = 9,
    Q32PVNodeNear = 10,
    Q32PVL0NearPatched = 11
};
inline const char *lower_kind_name(LowerKindQ32 k) {
    switch (k) {
    case LowerKindQ32::Q64All:
        return "Q64-All";
    case LowerKindQ32::Q64Masked:
        return "Q64-Masked";
    case LowerKindQ32::Q32Warp:
        return "Q32-Base";
    case LowerKindQ32::Q16:
        return "Q16";
    case LowerKindQ32::Q8:
        return "Q8";
    case LowerKindQ32::Q32SmallStack:
        return "Q32-SmallStack";
    case LowerKindQ32::Q32PointVoteLegacy:
        return "Q32-PointVote";
    case LowerKindQ32::Q32PointVoteSmallStack:
        return "Q32-PointVote-SmallStack";
    case LowerKindQ32::Q32PointVote:
        return "Fixed";
    case LowerKindQ32::Q32PVL0Near:
        return "L0-NearFirst-Legacy";
    case LowerKindQ32::Q32PVNodeNear:
        return "Node-NearFirst";
    case LowerKindQ32::Q32PVL0NearPatched:
        return "L0-NearFirst-Patched";
    }
    return "?";
}
inline bool l0_is_q32_family(LowerKindQ32 k) {
    return k == LowerKindQ32::Q32Warp || k == LowerKindQ32::Q32SmallStack || k == LowerKindQ32::Q32PointVoteLegacy ||
           k == LowerKindQ32::Q32PointVoteSmallStack || k == LowerKindQ32::Q32PointVote ||
           k == LowerKindQ32::Q32PVL0Near || k == LowerKindQ32::Q32PVNodeNear ||
           k == LowerKindQ32::Q32PVL0NearPatched;
}
inline bool l0_is_point_vote(LowerKindQ32 k) {
    return k == LowerKindQ32::Q32PointVoteLegacy || k == LowerKindQ32::Q32PointVoteSmallStack ||
           k == LowerKindQ32::Q32PointVote || k == LowerKindQ32::Q32PVL0Near || k == LowerKindQ32::Q32PVNodeNear ||
           k == LowerKindQ32::Q32PVL0NearPatched;
}
inline bool l0_is_small_stack(LowerKindQ32 k) {
    return k == LowerKindQ32::Q32SmallStack || k == LowerKindQ32::Q32PointVoteSmallStack ||
           k == LowerKindQ32::Q32PointVote || k == LowerKindQ32::Q32PVL0Near || k == LowerKindQ32::Q32PVNodeNear ||
           k == LowerKindQ32::Q32PVL0NearPatched;
}
inline bool l0_is_near_first(LowerKindQ32 k) {
    return k == LowerKindQ32::Q32PointVote || k == LowerKindQ32::Q32PVL0Near || k == LowerKindQ32::Q32PVNodeNear ||
           k == LowerKindQ32::Q32PVL0NearPatched;
}
inline bool l0_is_near_sort(LowerKindQ32 k) {
    return k == LowerKindQ32::Q32PVL0Near || k == LowerKindQ32::Q32PVL0NearPatched;
}
inline int near_next_pow2(int n) {
    if (n <= 1) {
        return n < 0 ? 0 : n;
    }
    int m = 1;
    while (m < n) {
        m <<= 1;
    }
    return m;
}
inline std::uint64_t near_bitonic_pairs(int m) {
    if (m < 2) {
        return 0;
    }
    int logm = 0;
    for (int t = m; t > 1; t >>= 1) {
        ++logm;
    }
    return static_cast<std::uint64_t>(m / 2) * static_cast<std::uint64_t>(logm) *
           static_cast<std::uint64_t>(logm + 1) / 2ull;
}
inline int q32_slot(int warp, int lane) {
    const int iz = warp * 2 + (lane & 1);
    const int iy = (lane >> 1) & 3;
    const int ix = lane >> 3;
    return ix * 16 + iy * 4 + iz;
}
inline int q16_slot(int warp, int lane) {
    const int sub = lane >> 4;
    const int slane = lane & 15;
    const int iz = warp * 2 + (slane & 1);
    const int iy = sub * 2 + ((slane >> 1) & 1);
    const int ix = slane >> 2;
    return ix * 16 + iy * 4 + iz;
}
inline int q8_slot(int warp, int lane) {
    const int sub = lane >> 3;
    const int slane = lane & 7;
    const int y_half = sub >> 1;
    const int x_half = sub & 1;
    const int iz = warp * 2 + (slane & 1);
    const int iy = y_half * 2 + ((slane >> 1) & 1);
    const int ix = x_half * 2 + (slane >> 2);
    return ix * 16 + iy * 4 + iz;
}
inline int l0_groups_per_package(LowerKindQ32 k) {
    if (k == LowerKindQ32::Q8) {
        return 8;
    }
    if (k == LowerKindQ32::Q16) {
        return 4;
    }
    if (l0_is_q32_family(k)) {
        return 2;
    }
    return 1;
}
struct LowerGroupWork {
    int package_index = 0;
    int group_id = 0;
    std::uint64_t internal = 0;
    std::uint64_t leaf_aabb = 0;
    std::uint64_t votes = 0;
    std::uint64_t yes_points = 0;
    std::uint64_t pass_leaf = 0;
    std::uint64_t reject_u2 = 0;
    std::uint64_t reject_dyn = 0;
    std::uint64_t loaded_tris = 0;
    std::uint64_t load_batches = 0;
    std::uint64_t pt_tests = 0;
    std::uint64_t tc_tests = 0;
    std::uint64_t refresh = 0;
    std::uint64_t block_barriers = 0;
    std::uint64_t syncthreads_or = 0;
    std::uint64_t warp_sync = 0;
    std::uint64_t warp_vote = 0;
    std::uint64_t warp_reduce = 0;
    std::uint64_t active_hist[65]{};
    std::uint64_t parent_point_tests = 0;
    std::uint64_t parent_vote = 0;
    std::uint64_t internal_expand = 0;
    std::uint64_t internal_reject = 0;
    std::uint64_t leaf_reject = 0;
    int overflow = 0;
    int max_stack = 0;
    int stack_cap = 0;
};
struct LowerPassRec {
    int package_index = 0;
    int group_id = 0;
    int consume_seq = 0;
    int entry_id = -1;
    int leaf_id = -1;
    int tri_begin = 0;
    int tri_count = 0;
    int yes_points = 0;
    int active_lanes = 0;
};
struct LowerVisitRec {
    int package_index = 0;
    int group_id = 0;
    int node_id = -1;
    int kind = 0;
};
struct LowerStatsResult {
    TraverseResult trav;
    int groups_per_pkg = 1;
    int pass_cap = 0;
    int visit_cap = 0;
    int overflow_groups = 0;
    std::vector<LowerGroupWork> groups;
    std::vector<LowerPassRec> pass_leaves;
    std::vector<LowerVisitRec> visits;
};
struct LowerLaunchAttr {
    KernelLaunchAttr attr;
    int occupancy_blocks = 0;
    int occupancy_warps = 0;
    int max_threads_per_sm = 0;
    int local_bytes = 0;
    int static_shared_bytes = 0;
    int dynamic_shared_bytes = 0;
    const char *limit_resource = "";
};
struct L0StackBound {
    int topo_max = 0;
    int compiled_small = 64;
    int chosen_small = 64;
    int fallback_large = 512;
    int l0_entries = 0;
    int overflow_nodes = 0;
    double prep_s = 0;
    const char *reason = "";
};
L0StackBound l0_subtree_stack_bound(const HostTree &tree);
L0StackBound l0_subtree_stack_bound_any(const HostTree &tree);
bool query_set_stack_capacity(QueryResident &res, int cap);
int query_stack_capacity(const QueryResident &res);
bool query_set_lower_kind(QueryResident &res, LowerKindQ32 kind);
LowerKindQ32 query_lower_kind(const QueryResident &res);
LowerLaunchAttr gpu_lower_attr(LowerKindQ32 kind, int n_pkg, int stack_cap = 64);
LowerStatsResult query_lower_stats(QueryResident &res, const std::vector<QueryPackage> &packages,
                                                    const QueryRunConfig &config, const LeafCsr &frozen, int pass_cap);
struct NearSortGroup {
    int package_index = 0;
    int group_id = 0;
    int n_in = 0;
    int sort_calls = 0;
    std::uint64_t keys = 0;
    std::uint64_t cmps = 0;
    std::uint64_t aabb_reads = 0;
    std::uint64_t cycles = 0;
    int net_width = 0;
};
struct NearHitRec {
    int package_index = 0;
    int local = 0;
    int seq = 0;
    std::uint32_t tested_orig = 0;
    std::uint32_t best_id = 0;
    float dist2 = 0;
    unsigned int feature = 0;
};
struct NearHitTraceResult {
    bool ok = true;
    std::string message;
    int hit_cap = 0;
    std::vector<int> counts;
    std::vector<NearHitRec> recs;
};
struct NearSortLaunchAttr {
    const char *kernel = "";
    int count_cmp = 0;
    int production = 1;
    int regs = 0;
    int shared_bytes = 0;
};
NearSortLaunchAttr gpu_l0_near_sort_attr(LowerKindQ32 kind);
struct NearSortResult {
    bool ok = true;
    std::string message;
    double sort_s = 0;
    int impl = 0; // 0 none, 1 independent L0 kernel, 2 in-Lower node sort
    std::uint64_t scratch_bytes = 0;
    std::vector<NearSortGroup> groups;
};
struct NearPointBound {
    int package_index = 0;
    int local = 0;
    int group_id = 0;
    float ub_init = 0;
    float ub_32 = 0;
    float ub_128 = 0;
    float ub_512 = 0;
    float ub_end = 0;
    int pops = 0;
    int first_tighten_pops = -1;
    int done_32 = 0;
    int done_128 = 0;
    int done_512 = 0;
};
struct NearWarpBound {
    int package_index = 0;
    int group_id = 0;
    int pops = 0;
    int done_32 = 0;
    int done_128 = 0;
    int done_512 = 0;
    int first_tighten_pops = -1;
};
struct NearBoundResult {
    bool ok = true;
    std::string message;
    std::vector<NearPointBound> points;
    std::vector<NearWarpBound> warps;
};
struct NearConsumeResult {
    bool ok = true;
    std::string message;
    int cap = 0;
    int n_pkg = 0;
    std::vector<int> lens;
    std::vector<std::uint32_t> upper;
    std::vector<std::uint32_t> warp_lists;
};
NearSortResult query_near_sort_stats(QueryResident &res);
NearBoundResult query_near_bound_stats(QueryResident &res, const std::vector<QueryPackage> &packages,
                                                   const QueryRunConfig &config, const LeafCsr &frozen);
NearConsumeResult query_near_consume(QueryResident &res);
NearHitTraceResult query_near_hit_trace(QueryResident &res, const std::vector<QueryPackage> &packages,
                                                    const QueryRunConfig &config, const LeafCsr &frozen, int hit_cap);
double query_last_sort_s(const QueryResident &res);
int query_lower_overflow_packages(QueryResident &res);
TraverseResult query_lower_only(QueryResident &res, bool download_hits, bool collect_work);
L0DiagResult query_lower_diag(QueryResident &res, const std::vector<QueryPackage> &packages,
                                             const QueryRunConfig &config, const LeafCsr &frozen);
L0DiagResult query_lower_diag_mapped(QueryResident &res, const std::vector<QueryPackage> &packages,
                                                    const QueryRunConfig &config, const LeafCsr &frozen,
                                                    std::vector<L0BlockMapRec> *block_recs);
GpuQueryResult query_lower(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                  bool download_hits);
GpuQueryResult query_capture_passlist(QueryResident &res, const std::vector<QueryPackage> &packages,
                                             const QueryRunConfig &config, bool download_host = true);
bool query_prepare_vote_batch64(QueryResident &res);
GpuQueryResult query_vote_batch64(QueryResident &res, const std::vector<QueryPackage> &packages,
                                         const QueryRunConfig &config, bool download_hits, bool stage_timing = false);
enum class ReplayPath : int { Serial = 0, Dbuf96 = 1, Dbuf64 = 2 };

GpuQueryResult query_replay(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                   bool double_buffer, bool download_hits);
GpuQueryResult query_replay(QueryResident &res, const std::vector<QueryPackage> &packages, const QueryRunConfig &config,
                                   ReplayPath path, bool download_hits);
bool query_fetch(QueryResident &res, GpuQueryResult &out, bool download_csr);
bool query_reverse_csr(QueryResident &res);
void query_end(QueryResident &res);

void exclusive_scan_cpu(const std::uint64_t *counts, std::uint64_t *offsets, int n);
bool exclusive_scan_self_test(std::string &message);
int witness_shared_bytes(int batch_cap);
int witness_warp_shared_bytes();
int replay_serial_shared_bytes();
int replay_dbuf_shared_bytes();
int replay_dbuf64_shared_bytes();
int dbuf_geom_bytes();
int batch_geom_bytes(int batch_cap);
int batch_meta_bytes(int batch_cap);

} // namespace SPH::adaptive_gpu
