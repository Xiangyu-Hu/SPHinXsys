#pragma once

#include "cell_detail_grid.hpp"
#include "cell_detail_mesh.hpp"

#include <vector>

namespace cell_detail {

// 最粗层上和三角形相交的格子。编号指向 Mesh::faces，不另存几何。
struct EigenCandidates {
    Grid grid;
    std::vector<char> is_seed;
    std::vector<std::vector<int>> triangles;
};

// 用三个顶点的轴对齐范围列出格子，再做闭合的三角形与格子相交。面上的接触算相交。
EigenCandidates voxelize(const Mesh &mesh, const Grid &grid);

} // namespace cell_detail
