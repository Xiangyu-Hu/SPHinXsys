#pragma once

#include "gather.h"

#include <cstdint>

namespace cell_detail {

struct InnerFillStats {
    std::uint64_t triangles = 0;
    int max_triangles = 0;
};

// 只填内部包的三角形编号。调用一次包住整段收集。
class InnerCandidateBuilder {
  public:
    virtual ~InnerCandidateBuilder() = default;
    virtual InnerFillStats fill(const Mesh &mesh, const EigenCandidates &eigen, const CoreClassification &cores,
                                const SearchRegions &regions, QueryCandidates &query) const = 0;
};

class InnerA final : public InnerCandidateBuilder {
  public:
    InnerFillStats fill(const Mesh &mesh, const EigenCandidates &eigen, const CoreClassification &cores,
                        const SearchRegions &regions, QueryCandidates &query) const override;
};

} // namespace cell_detail
