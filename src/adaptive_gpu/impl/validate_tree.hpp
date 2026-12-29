#pragma once

#include "gpu_types.hpp"

#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

struct PlaneStats {
    int plane_id = 0;
    int node_count = 0;
    int leaf_count = 0;
    int internal_count = 0;
    double child_mean = 0;
    double child_p50 = 0;
    double child_p95 = 0;
    double child_p99 = 0;
    int child_max = 0;
    double subtree_tri_mean = 0;
    double subtree_tri_p95 = 0;
    int subtree_tri_max = 0;
    double single_child_ratio = 0;
    double aabb_extent_mean = 0;
    double aabb_extent_p95 = 0;
    double aabb_extent_max = 0;
    std::uint64_t memory_bytes = 0;
};

struct TreeValidation {
    bool ok = true;
    std::string message;
    int depth = 0;
    int max_fanout = 0;
    std::uint64_t tree_bytes = 0;
    std::uint64_t geometry_bytes = 0;
    std::vector<int> leaf_tri_hist; // count of leaves with k triangles, k=1..32
    std::vector<PlaneStats> planes;
};

TreeValidation validate_tree(const HostTree &tree, int original_triangle_count);

} // namespace adaptive_gpu
} // namespace SPH
