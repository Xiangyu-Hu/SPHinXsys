#pragma once

#include "point_triangle.hpp"

#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

// 面、边、顶点的 angle-weighted pseudonormal。只留在 CPU，不上传。
// 边上的法向按三角形存，查的时候用三角形编号和命中特征即可。
struct PseudonormalField {
    std::vector<Vec3> face;
    std::vector<Vec3> edge_ab;
    std::vector<Vec3> edge_bc;
    std::vector<Vec3> edge_ca;
    std::vector<Vec3> vertex;
    bool watertight = false;
};

PseudonormalField build_pseudonormals(const Mesh &mesh);

Vec3 pseudonormal(const PseudonormalField &field, int triangle, TriangleFeature feature);

// 长度用传入的平方距离。偏移用这个三角形上重新算出的最近点，法向用传入的命中特征。
double signed_distance_from_hit(const PseudonormalField &field, const Mesh &mesh, const Vec3 &point, int triangle,
                                TriangleFeature feature, double dist2);

} // namespace adaptive_gpu
} // namespace SPH
