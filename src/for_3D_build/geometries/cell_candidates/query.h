#pragma once

#include "gather.h"
#include "pseudonormal.h"

#include <cstddef>
#include <cstdint>

namespace cell_detail {

// 按点的坐标定位最粗层格子。越界时与 cell_from_position 一样夹到网格内。
std::size_t coarse_linear_cell(const QueryCandidates &candidates, const Vec3 &point);

const std::vector<int> &candidate_triangles(const QueryCandidates &candidates, const Vec3 &point);

// 列表按三角形编号升序。平方距离相等时保留更小的编号。空列表说明覆盖不成立。
double signed_phi_on_triangles(const Mesh &mesh, const PseudonormalField &field, const std::vector<int> &triangles,
                               const Vec3 &point);

// 同一细格子的点按实际落入的最粗层格子分组，每组扫那一份候选。
void signed_phi_grouped(const Mesh &mesh, const PseudonormalField &field, const QueryCandidates &candidates,
                        const Vec3 *points, double *phi, std::size_t count, std::uint64_t &queries);

} // namespace cell_detail
