#pragma once

#include "gpu_types.hpp"
#include "validate_tree.hpp"

#include "mesh.hpp"

#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

inline constexpr int kAdaptiveMaxVirtual = 8;
inline constexpr int kAdaptiveMaxLevel = 2 + kAdaptiveMaxVirtual;

enum class SpatialLayout : int { IdLeaf32 = 0, L0Cell = 1, AdaptiveLeaf32 = 2 };

inline const char *spatial_layout_name(SpatialLayout layout) {
    switch (layout) {
    case SpatialLayout::IdLeaf32:
        return "ID-Leaf32";
    case SpatialLayout::L0Cell:
        return "L0-Cell";
    case SpatialLayout::AdaptiveLeaf32:
        return "Adaptive-Leaf32";
    }
    return "?";
}

struct SpatialLeafRecord {
    int node_index = 0;
    int tri_begin = 0;
    int tri_count = 0;
    int spatial_level = 0;
    int load_blocks = 0;
    int cell[3]{0, 0, 0};
    std::string stop_reason;
};

struct SpatialBuild {
    HostTree tree;
    SpatialLayout layout = SpatialLayout::IdLeaf32;
    std::vector<SpatialLeafRecord> leaves;
    int max_spatial_level = 0;
    int oversized_leaves = 0;
    int max_tri_count = 0;
    int unary_splits = 0;
    double l0_h = 0;
    double l1_h = 0;
    double l2_h = 0;
    Vec3 origin{};
    std::string notes;
};

SpatialBuild build_spatial_tree(const Mesh &mesh, const SourceGrid &source, const QueryGrid &query,
                                     SpatialLayout layout);

TreeValidation validate_spatial_tree(const HostTree &tree, int original_triangle_count, bool allow_oversized);

struct NodeGeomMeta {
    int node = 0;
    int parent = -1;
    int depth = 0;
    int spatial_level = -1;
    int is_leaf = 0;
    int is_l0 = 0;
    int tri_begin = 0;
    int tri_end = 0;
    int tri_count_sum = 0;
    int n_segments = 0;
};

struct GeomLayoutMeta {
    std::vector<NodeGeomMeta> nodes;
    double pack_seconds = 0;
    int fragmented_nodes = 0;
    int total_segments = 0;
};

GeomLayoutMeta measure_geom_layout(const HostTree &tree, const std::vector<SpatialLeafRecord> &leaves);
GeomLayoutMeta repack_geometry_dfs(HostTree &tree, std::vector<SpatialLeafRecord> &leaves);
bool verify_dfs_geom_layout(const HostTree &tree, const GeomLayoutMeta &meta, std::string &message);

} // namespace adaptive_gpu
} // namespace SPH
