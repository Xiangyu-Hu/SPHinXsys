#pragma once

#include <array>
#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

// 三个分量，下标 0、1、2 是 x、y、z。
struct Vec3 {
    double v[3]{};

    double &operator[](int axis) { return v[axis]; }
    double operator[](int axis) const { return v[axis]; }
};

inline Vec3 make_vec3(double x, double y, double z) {
    Vec3 out;
    out[0] = x;
    out[1] = y;
    out[2] = z;
    return out;
}

inline Vec3 operator+(Vec3 a, Vec3 b) {
    return make_vec3(a[0] + b[0], a[1] + b[1], a[2] + b[2]);
}

inline Vec3 operator-(Vec3 a, Vec3 b) {
    return make_vec3(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

inline Vec3 operator*(Vec3 a, double scale) {
    return make_vec3(a[0] * scale, a[1] * scale, a[2] * scale);
}

inline Vec3 operator*(double scale, Vec3 a) { return a * scale; }

// 实验的唯一几何输入。顶点已经焊过，面里只有下标。
// 这里没有 BVH，也没有符号距离。
struct Mesh {
    std::vector<Vec3> vertices;
    std::vector<std::array<int, 3>> faces;
    Vec3 lower{};
    Vec3 upper{};
};

struct MeshLoadOptions {
    Vec3 translation = make_vec3(0.0, 0.0, 0.0);
    double scale = 1.0;
};

// 读 STL，焊重复顶点，再做缩放和平移，最后扫包围盒。
// 不调用 TriangleMeshDistance::construct。
Mesh load_stl(const std::string &path, MeshLoadOptions options = {});

} // namespace adaptive_gpu
} // namespace SPH
