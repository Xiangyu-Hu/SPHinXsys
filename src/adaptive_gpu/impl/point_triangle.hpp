#pragma once

#include "mesh.hpp"

namespace SPH
{
namespace adaptive_gpu
{

// 点和一个三角形的最近点落在哪一类特征上。编号和 GPU 归约送回的 feature 一致。
enum class TriangleFeature : unsigned int {
    VertexA = 0,
    VertexB = 1,
    VertexC = 2,
    EdgeAB = 3,
    EdgeBC = 4,
    EdgeCA = 5,
    Face = 6,
};

struct TriangleHit {
    Vec3 closest{};
    double dist2 = 0.0;
    TriangleFeature feature = TriangleFeature::Face;
};

// Ericson point-triangle closest feature. CPU uses double for signing.
TriangleHit closest_on_triangle(const Vec3 &point, const Vec3 &a, const Vec3 &b, const Vec3 &c);

} // namespace adaptive_gpu
} // namespace SPH
