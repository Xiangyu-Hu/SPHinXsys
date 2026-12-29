#pragma once

#include "numeric_guard.hpp"
#include "gpu_types.hpp"

#include <cstdint>

namespace SPH
{
namespace adaptive_gpu
{

struct DfsFrame {
    std::uint32_t node;
    std::uint32_t next_child;
};

struct TraverseStats {
    std::uint64_t visited_internal = 0;
    std::uint64_t tested_aabb = 0;
    std::uint64_t rejected_nodes = 0;
    std::uint64_t rejected_leaves = 0;
    int max_stack = 0;
    int overflow = 0;
    std::uint64_t produced = 0;
};

template <bool CollectStats, typename Emit>
AGPU_HD void traverse_nodes(const TreeNode *nodes, int node_count, int root, std::uint32_t leaf_begin,
                             const float qlo[3], const float qhi[3], float u2, DfsFrame *stack, int stack_cap,
                             Emit emit, TraverseStats &stats) {
    if (root < 0 || root >= node_count || stack_cap < 1) {
        stats.overflow = 1;
        return;
    }
    int sp = 0;
    stack[0].node = static_cast<std::uint32_t>(root);
    stack[0].next_child = 0;
    sp = 1;
    stats.max_stack = 1;
    while (sp > 0) {
        DfsFrame &f = stack[sp - 1];
        if (static_cast<int>(f.node) >= node_count) {
            stats.overflow = 1;
            return;
        }
        const TreeNode &n = nodes[f.node];
        if (f.next_child == 0) {
            if constexpr (CollectStats) {
                ++stats.tested_aabb;
            }
            if (reject_box(qlo, qhi, n.aabb.lo, n.aabb.hi, u2)) {
                if constexpr (CollectStats) {
                    ++stats.rejected_nodes;
                    if (n.tri_count > 0) {
                        ++stats.rejected_leaves;
                    }
                }
                --sp;
                continue;
            }
            if (n.tri_count > 0) {
                emit(f.node - leaf_begin);
                ++stats.produced;
                --sp;
                continue;
            }
            if (n.child_count == 0) {
                --sp;
                continue;
            }
            if constexpr (CollectStats) {
                ++stats.visited_internal;
            }
            f.next_child = 1;
            if (sp >= stack_cap) {
                stats.overflow = 1;
                return;
            }
            stack[sp].node = n.child_begin;
            stack[sp].next_child = 0;
            ++sp;
            if (sp > stats.max_stack) {
                stats.max_stack = sp;
            }
            continue;
        }
        if (f.next_child >= n.child_count) {
            --sp;
            continue;
        }
        const std::uint32_t child = n.child_begin + f.next_child;
        ++f.next_child;
        if (sp >= stack_cap) {
            stats.overflow = 1;
            return;
        }
        stack[sp].node = child;
        stack[sp].next_child = 0;
        ++sp;
        if (sp > stats.max_stack) {
            stats.max_stack = sp;
        }
    }
}

} // namespace adaptive_gpu
} // namespace SPH
