#pragma once

#include "point_triangle.hpp"

// 点到一个三角形的七类命中。CPU 单测和 cuBQL 的叶子用这一份。
#if defined(__CUDACC__)
#define AGPU_PT_HD __host__ __device__ __forceinline__
#else
#define AGPU_PT_HD inline
#endif

namespace SPH
{
namespace adaptive_gpu
{

template <typename T>
struct Pt3 {
    T x;
    T y;
    T z;
};

template <typename T>
struct PtHit {
    Pt3<T> closest{};
    T dist2{};
    TriangleFeature feature = TriangleFeature::Face;
};

template <typename T>
AGPU_PT_HD T pt_dot(Pt3<T> a, Pt3<T> b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

template <typename T>
AGPU_PT_HD Pt3<T> pt_sub(Pt3<T> a, Pt3<T> b) {
    return Pt3<T>{a.x - b.x, a.y - b.y, a.z - b.z};
}

template <typename T>
AGPU_PT_HD Pt3<T> pt_cross(Pt3<T> a, Pt3<T> b) {
    return Pt3<T>{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

template <typename T>
AGPU_PT_HD Pt3<T> pt_mix(Pt3<T> a, Pt3<T> b, T arc) {
    const T other = T(1) - arc;
    return Pt3<T>{a.x * other + b.x * arc, a.y * other + b.y * arc, a.z * other + b.z * arc};
}

template <typename T>
AGPU_PT_HD Pt3<T> pt_face(Pt3<T> a, Pt3<T> b, Pt3<T> c, T u, T v, T w) {
    return Pt3<T>{a.x * u + b.x * v + c.x * w, a.y * u + b.y * v + c.y * w, a.z * u + b.z * v + c.z * w};
}

template <typename T>
AGPU_PT_HD PtHit<T> pt_hit(Pt3<T> point, Pt3<T> closest, TriangleFeature feature) {
    PtHit<T> hit;
    const Pt3<T> delta = pt_sub(point, closest);
    hit.closest = closest;
    hit.dist2 = pt_dot(delta, delta);
    hit.feature = feature;
    return hit;
}

template <typename T>
AGPU_PT_HD PtHit<T> closest_feature(Pt3<T> point, Pt3<T> a, Pt3<T> b, Pt3<T> c) {
    const Pt3<T> ab = pt_sub(b, a);
    const Pt3<T> ac = pt_sub(c, a);
    const Pt3<T> bc = pt_sub(c, b);

    const T snom = pt_dot(pt_sub(point, a), ab);
    const T sdenom = pt_dot(pt_sub(point, b), pt_sub(a, b));
    const T tnom = pt_dot(pt_sub(point, a), ac);
    const T tdenom = pt_dot(pt_sub(point, c), pt_sub(a, c));
    if (snom <= T(0) && tnom <= T(0)) {
        return pt_hit(point, a, TriangleFeature::VertexA);
    }

    const T unom = pt_dot(pt_sub(point, b), bc);
    const T udenom = pt_dot(pt_sub(point, c), pt_sub(b, c));
    if (sdenom <= T(0) && unom <= T(0)) {
        return pt_hit(point, b, TriangleFeature::VertexB);
    }
    if (tdenom <= T(0) && udenom <= T(0)) {
        return pt_hit(point, c, TriangleFeature::VertexC);
    }

    const Pt3<T> normal = pt_cross(ab, ac);
    const T vc = pt_dot(normal, pt_cross(pt_sub(a, point), pt_sub(b, point)));
    if (vc <= T(0) && snom >= T(0) && sdenom >= T(0)) {
        const T arc = snom / (snom + sdenom);
        return pt_hit(point, pt_mix(a, b, arc), TriangleFeature::EdgeAB);
    }

    const T va = pt_dot(normal, pt_cross(pt_sub(b, point), pt_sub(c, point)));
    if (va <= T(0) && unom >= T(0) && udenom >= T(0)) {
        const T arc = unom / (unom + udenom);
        return pt_hit(point, pt_mix(b, c, arc), TriangleFeature::EdgeBC);
    }

    const T vb = pt_dot(normal, pt_cross(pt_sub(c, point), pt_sub(a, point)));
    if (vb <= T(0) && tnom >= T(0) && tdenom >= T(0)) {
        const T arc = tnom / (tnom + tdenom);
        return pt_hit(point, pt_mix(a, c, arc), TriangleFeature::EdgeCA);
    }

    const T sum = va + vb + vc;
    const T absolute = sum < T(0) ? -sum : sum;
    if (!(absolute > T(0))) {
        return pt_hit(point, a, TriangleFeature::VertexA);
    }
    const T u = va / sum;
    const T v = vb / sum;
    const T w = T(1) - u - v;
    return pt_hit(point, pt_face(a, b, c, u, v, w), TriangleFeature::Face);
}

} // namespace adaptive_gpu
} // namespace SPH
