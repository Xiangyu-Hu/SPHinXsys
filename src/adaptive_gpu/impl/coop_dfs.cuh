#pragma once

#include "tree_device.cuh"

#include <cstdint>

namespace SPH
{
namespace adaptive_gpu
{

struct CoopFrame {
    std::uint32_t node;
    std::uint32_t child_begin;
    std::uint32_t child_count;
    std::uint32_t chunk;
    std::uint32_t remain;
    std::uint32_t passed;
    std::uint32_t pad0;
    std::uint32_t pad1;
};

static_assert(sizeof(CoopFrame) == 32, "CoopFrame padded to 32 bytes");

template <int GroupWidth>
struct CoopLaunch {
    static constexpr int kGroup = GroupWidth;
    static constexpr int kThreads = 64;
    static constexpr int kGroups = kThreads / GroupWidth;
};

struct CoopHist {
    unsigned long long *child_count = nullptr;
    unsigned long long *pass_count = nullptr;
};

#if defined(__CUDACC__)

// Scheme B: only the group leader reads/writes the shared DFS stack.
// Other lanes receive a snapshot via __shfl_sync and still run child AABB + ballot.
template <int GroupWidth, bool CollectStats, typename Emit>
__device__ void coop_traverse(const TreeNode *nodes, int node_count, int root, std::uint32_t leaf_begin,
                                 const float qlo[3], const float qhi[3], float u2, Emit emit, TraverseStats &stats,
                                 int &overflow, CoopHist hist, unsigned long long *ballot_lanes) {
    constexpr int GW = GroupWidth;
    constexpr int kGroups = CoopLaunch<GW>::kGroups;
    const int tid = static_cast<int>(threadIdx.x);
    const int g = tid / GW;
    const int lg = tid % GW;
    const unsigned warp_lane = static_cast<unsigned>(tid) & 31u;
    const unsigned group_in_warp = (GW == 8) ? (warp_lane / 8u) : 0u;
    const unsigned mask = (GW == 8) ? (0xFFu << (group_in_warp * 8u)) : 0xFFFFFFFFu;
    const unsigned leader = (GW == 8) ? (group_in_warp * 8u) : 0u;

    __shared__ CoopFrame stk[kDfsStackCap][kGroups];
    __shared__ int spv[kGroups];
    __shared__ int ov[kGroups];

    if (lg == 0) {
        spv[g] = 0;
        ov[g] = 0;
    }
    __syncwarp(mask);

    auto sh_u32 = [&](std::uint32_t v) { return __shfl_sync(mask, v, leader); };
    auto sh_int = [&](int v) { return static_cast<int>(__shfl_sync(mask, v, leader)); };

    auto bcast_frame = [&](CoopFrame src) {
        CoopFrame f;
        f.node = sh_u32(src.node);
        f.child_begin = sh_u32(src.child_begin);
        f.child_count = sh_u32(src.child_count);
        f.chunk = sh_u32(src.chunk);
        f.remain = sh_u32(src.remain);
        f.passed = sh_u32(src.passed);
        f.pad0 = 0;
        f.pad1 = 0;
        return f;
    };

    auto hist_child = [&](std::uint32_t cc) {
        if constexpr (CollectStats) {
            if (hist.child_count) {
                const unsigned bin = cc > 33u ? 33u : cc;
                atomicAdd(hist.child_count + bin, 1ull);
            }
        }
    };
    auto hist_pass = [&](std::uint32_t npass) {
        if constexpr (CollectStats) {
            if (hist.pass_count) {
                const unsigned bin = npass > 32u ? 32u : npass;
                atomicAdd(hist.pass_count + bin, 1ull);
            }
        }
    };

    if (root < 0 || root >= node_count) {
        if (lg == 0) {
            ov[g] = 1;
        }
        __syncwarp(mask);
        overflow = sh_int(lg == 0 ? ov[g] : 0);
        return;
    }

    int root_reject = 0;
    int root_leaf = 0;
    int root_empty = 0;
    int root_cc = 0;
    std::uint32_t root_cb = 0;
    if (lg == 0) {
        const TreeNode n = nodes[root];
        if constexpr (CollectStats) {
            ++stats.tested_aabb;
        }
        root_reject = reject_box(qlo, qhi, n.aabb.lo, n.aabb.hi, u2) ? 1 : 0;
        root_leaf = n.tri_count > 0 ? 1 : 0;
        root_empty = n.child_count == 0 ? 1 : 0;
        root_cc = static_cast<int>(n.child_count);
        root_cb = n.child_begin;
        if (root_reject) {
            if constexpr (CollectStats) {
                ++stats.rejected_nodes;
                if (n.tri_count > 0) {
                    ++stats.rejected_leaves;
                }
            }
        }
    }
    root_reject = sh_int(root_reject);
    root_leaf = sh_int(root_leaf);
    root_empty = sh_int(root_empty);
    root_cc = sh_int(root_cc);
    root_cb = sh_u32(root_cb);
    if (root_reject) {
        overflow = 0;
        return;
    }
    if (root_leaf) {
        if (lg == 0) {
            emit(static_cast<std::uint32_t>(root) - leaf_begin);
            ++stats.produced;
        }
        overflow = 0;
        stats.produced = static_cast<std::uint64_t>(sh_int(lg == 0 ? static_cast<int>(stats.produced) : 0));
        return;
    }
    if (root_empty) {
        overflow = 0;
        return;
    }
    if (lg == 0) {
        if constexpr (CollectStats) {
            ++stats.visited_internal;
            hist_child(static_cast<std::uint32_t>(root_cc));
        }
        stk[0][g].node = static_cast<std::uint32_t>(root);
        stk[0][g].child_begin = root_cb;
        stk[0][g].child_count = static_cast<std::uint32_t>(root_cc);
        stk[0][g].chunk = 0;
        stk[0][g].remain = 0;
        stk[0][g].passed = 0;
        stk[0][g].pad0 = 0;
        stk[0][g].pad1 = 0;
        spv[g] = 1;
        stats.max_stack = 1;
    }
    __syncwarp(mask);

    while (true) {
        int ovf = 0;
        int sp = 0;
        if (lg == 0) {
            ovf = ov[g];
            sp = spv[g];
        }
        ovf = sh_int(ovf);
        sp = sh_int(sp);
        if (ovf) {
            break;
        }
        if (sp <= 0) {
            break;
        }
        CoopFrame leader_f{};
        if (lg == 0) {
            leader_f = stk[sp - 1][g];
        }
        CoopFrame f = bcast_frame(leader_f);

        if (f.remain == 0) {
            if (f.chunk >= f.child_count) {
                if (lg == 0) {
                    if constexpr (CollectStats) {
                        hist_pass(f.passed);
                    }
                    spv[g] = sp - 1;
                }
                __syncwarp(mask);
                continue;
            }
            const int ci = static_cast<int>(f.chunk) + lg;
            int pred = 0;
            int rej_leaf = 0;
            int valid = 0;
            if (ci < static_cast<int>(f.child_count)) {
                const std::uint32_t child = f.child_begin + static_cast<std::uint32_t>(ci);
                if (static_cast<int>(child) < node_count) {
                    valid = 1;
                    const TreeNode c = nodes[child];
                    pred = reject_box(qlo, qhi, c.aabb.lo, c.aabb.hi, u2) ? 0 : 1;
                    rej_leaf = (pred == 0 && c.tri_count > 0) ? 1 : 0;
                }
            }
            const unsigned full_pass = __ballot_sync(mask, pred != 0);
            const unsigned full_leaf = __ballot_sync(mask, rej_leaf != 0);
            const unsigned full_valid = __ballot_sync(mask, valid != 0);
            unsigned local_pass = (GW == 8) ? ((full_pass >> (group_in_warp * 8u)) & 0xFFu) : full_pass;
            unsigned local_leaf = (GW == 8) ? ((full_leaf >> (group_in_warp * 8u)) & 0xFFu) : full_leaf;
            unsigned local_valid = (GW == 8) ? ((full_valid >> (group_in_warp * 8u)) & 0xFFu) : full_valid;
            if (lg == 0) {
                if constexpr (CollectStats) {
                    const unsigned nvalid = __popc(local_valid);
                    const unsigned npass = __popc(local_pass);
                    stats.tested_aabb += nvalid;
                    stats.rejected_nodes += nvalid - npass;
                    stats.rejected_leaves += __popc(local_leaf);
                    if (ballot_lanes) {
                        atomicAdd(ballot_lanes, static_cast<unsigned long long>(GW));
                    }
                }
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
        const int child_idx = static_cast<int>(f.chunk) + c;
        const std::uint32_t child = f.child_begin + static_cast<std::uint32_t>(child_idx);
        if (static_cast<int>(child) >= node_count) {
            if (lg == 0) {
                ov[g] = 1;
            }
            __syncwarp(mask);
            continue;
        }
        const TreeNode cn = nodes[child];
        const unsigned new_remain = bit & (bit - 1u);
        if (cn.tri_count > 0) {
            if (lg == 0) {
                emit(child - leaf_begin);
                ++stats.produced;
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
                if constexpr (CollectStats) {
                    ++stats.visited_internal;
                    hist_child(cn.child_count);
                }
                stk[sp][g].node = child;
                stk[sp][g].child_begin = cn.child_begin;
                stk[sp][g].child_count = cn.child_count;
                stk[sp][g].chunk = 0;
                stk[sp][g].remain = 0;
                stk[sp][g].passed = 0;
                stk[sp][g].pad0 = 0;
                stk[sp][g].pad1 = 0;
                spv[g] = sp + 1;
                if (sp + 1 > stats.max_stack) {
                    stats.max_stack = sp + 1;
                }
            }
        }
        __syncwarp(mask);
    }
    int ovf = 0;
    int produced = 0;
    int max_stack = 0;
    if (lg == 0) {
        ovf = ov[g];
        produced = static_cast<int>(stats.produced);
        max_stack = stats.max_stack;
    }
    overflow = sh_int(ovf);
    stats.produced = static_cast<std::uint64_t>(sh_int(produced));
    stats.max_stack = sh_int(max_stack);
    stats.overflow = overflow;
}

#endif

} // namespace adaptive_gpu
} // namespace SPH
