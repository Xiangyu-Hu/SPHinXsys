#pragma once

#include "cell_detail_mesh.hpp"
#include "cell_detail_search_regions.hpp"
#include "voxelize.h"

#include <cstdint>
#include <limits>
#include <vector>

namespace cell_detail {

enum class CoreMethod { C1, C2 };

// 核心标记，以及核心格子的中心距离。非核心保持无穷大。种子的距离由共用的一步另填。
struct CoreClassification {
    std::vector<char> is_core;
    std::vector<char> is_inner;
    std::vector<double> center_distance;
    std::uint64_t center_queries = 0;
};

class CoreClassifier {
  public:
    virtual ~CoreClassifier() = default;
    virtual CoreClassification classify(const Mesh &mesh, const EigenCandidates &eigen,
                                        const SearchRegions &regions) const = 0;
};

// 26 邻域扩展放在分类计时外面，C1 和 C2 共用。
void expand_inner_ring(const Grid &grid, CoreClassification &cores);

// 种子不再进分类。用它自己的三角形给出合法上界。名单为空时抛出，不用 √3 h。
void fill_seed_distance_bounds(const Mesh &mesh, const EigenCandidates &eigen, CoreClassification &cores);

} // namespace cell_detail
