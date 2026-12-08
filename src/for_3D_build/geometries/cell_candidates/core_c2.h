#pragma once

#include "cell_detail_classify.hpp"

namespace cell_detail {

// 扫整张网格。区域 II 的收集和中心距离在同一次遍历里完成。
class CoreC2 final : public CoreClassifier {
  public:
    CoreClassification classify(const Mesh &mesh, const EigenCandidates &eigen,
                                const SearchRegions &regions) const override;
};

} // namespace cell_detail
