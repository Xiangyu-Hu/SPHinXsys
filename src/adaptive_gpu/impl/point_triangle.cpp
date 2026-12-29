#include "point_triangle.hpp"

#include "point_triangle.cuh"

namespace SPH
{
namespace adaptive_gpu
{
namespace {

Pt3<double> as_pt(const Vec3 &value) { return Pt3<double>{value[0], value[1], value[2]}; }

} // namespace

TriangleHit closest_on_triangle(const Vec3 &point, const Vec3 &a, const Vec3 &b, const Vec3 &c) {
    const PtHit<double> hit = closest_feature(as_pt(point), as_pt(a), as_pt(b), as_pt(c));
    TriangleHit out;
    out.closest = make_vec3(hit.closest.x, hit.closest.y, hit.closest.z);
    out.dist2 = hit.dist2;
    out.feature = hit.feature;
    return out;
}

} // namespace adaptive_gpu
} // namespace SPH
