#include "pseudonormal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>

namespace SPH
{
namespace adaptive_gpu
{
namespace {

double dot(Vec3 a, Vec3 b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec3 cross(Vec3 a, Vec3 b) {
    return make_vec3(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]);
}

Vec3 unit(Vec3 value) {
    const double length2 = dot(value, value);
    if (!(length2 > 0.0)) {
        return make_vec3(0.0, 0.0, 0.0);
    }
    return value * (1.0 / std::sqrt(length2));
}

double angle_between(Vec3 from, Vec3 to) {
    double cosine = dot(unit(from), unit(to));
    if (cosine > 1.0) {
        cosine = 1.0;
    }
    if (cosine < -1.0) {
        cosine = -1.0;
    }
    return std::acos(cosine);
}

} // namespace

PseudonormalField build_pseudonormals(const Mesh &mesh) {
    PseudonormalField field;
    const std::size_t triangle_count = mesh.faces.size();
    field.face.resize(triangle_count);
    field.edge_ab.resize(triangle_count);
    field.edge_bc.resize(triangle_count);
    field.edge_ca.resize(triangle_count);
    field.vertex.assign(mesh.vertices.size(), make_vec3(0.0, 0.0, 0.0));

    const std::uint64_t vertex_count = static_cast<std::uint64_t>(mesh.vertices.size());
    std::unordered_map<std::uint64_t, Vec3> edge_normals;
    std::unordered_map<std::uint64_t, int> edge_counts;
    auto edge_key = [vertex_count](int i, int j) {
        const std::uint64_t lo = static_cast<std::uint64_t>(std::min(i, j));
        const std::uint64_t hi = static_cast<std::uint64_t>(std::max(i, j));
        return lo * vertex_count + hi;
    };
    auto add_edge = [&](int i, int j, Vec3 normal) {
        const std::uint64_t key = edge_key(i, j);
        const auto found = edge_normals.find(key);
        if (found == edge_normals.end()) {
            edge_normals.emplace(key, normal);
            edge_counts.emplace(key, 1);
        } else {
            found->second = found->second + normal;
            edge_counts[key] += 1;
        }
    };

    for (std::size_t triangle_index = 0; triangle_index < triangle_count; ++triangle_index) {
        const std::array<int, 3> &triangle = mesh.faces[triangle_index];
        const Vec3 &a = mesh.vertices[static_cast<std::size_t>(triangle[0])];
        const Vec3 &b = mesh.vertices[static_cast<std::size_t>(triangle[1])];
        const Vec3 &c = mesh.vertices[static_cast<std::size_t>(triangle[2])];
        const Vec3 face_normal = unit(cross(b - a, c - a));
        field.face[triangle_index] = face_normal;

        field.vertex[static_cast<std::size_t>(triangle[0])] =
            field.vertex[static_cast<std::size_t>(triangle[0])] + face_normal * angle_between(b - a, c - a);
        field.vertex[static_cast<std::size_t>(triangle[1])] =
            field.vertex[static_cast<std::size_t>(triangle[1])] + face_normal * angle_between(a - b, c - b);
        field.vertex[static_cast<std::size_t>(triangle[2])] =
            field.vertex[static_cast<std::size_t>(triangle[2])] + face_normal * angle_between(b - c, a - c);

        add_edge(triangle[0], triangle[1], face_normal);
        add_edge(triangle[1], triangle[2], face_normal);
        add_edge(triangle[0], triangle[2], face_normal);
    }

    for (Vec3 &normal : field.vertex) {
        normal = unit(normal);
    }

    for (std::size_t triangle_index = 0; triangle_index < triangle_count; ++triangle_index) {
        const std::array<int, 3> &triangle = mesh.faces[triangle_index];
        const auto ab = edge_normals.find(edge_key(triangle[0], triangle[1]));
        const auto bc = edge_normals.find(edge_key(triangle[1], triangle[2]));
        const auto ca = edge_normals.find(edge_key(triangle[0], triangle[2]));
        if (ab == edge_normals.end() || bc == edge_normals.end() || ca == edge_normals.end()) {
            throw std::logic_error("三角形的边没有进入邻接表");
        }
        field.edge_ab[triangle_index] = unit(ab->second);
        field.edge_bc[triangle_index] = unit(bc->second);
        field.edge_ca[triangle_index] = unit(ca->second);
    }

    field.watertight = true;
    for (const auto &item : edge_counts) {
        if (item.second != 2) {
            field.watertight = false;
        }
    }
    return field;
}

Vec3 pseudonormal(const PseudonormalField &field, int triangle, TriangleFeature feature) {
    const std::size_t index = static_cast<std::size_t>(triangle);
    switch (feature) {
    case TriangleFeature::VertexA:
    case TriangleFeature::VertexB:
    case TriangleFeature::VertexC:
        break;
    case TriangleFeature::EdgeAB:
        return field.edge_ab.at(index);
    case TriangleFeature::EdgeBC:
        return field.edge_bc.at(index);
    case TriangleFeature::EdgeCA:
        return field.edge_ca.at(index);
    case TriangleFeature::Face:
        return field.face.at(index);
    }
    throw std::invalid_argument("顶点伪法向要先换成顶点下标");
}

double signed_distance_from_hit(const PseudonormalField &field, const Mesh &mesh, const Vec3 &point, int triangle,
                                TriangleFeature feature, double dist2) {
    if (triangle < 0 || static_cast<std::size_t>(triangle) >= mesh.faces.size()) {
        throw std::invalid_argument("没有最近三角形");
    }
    const std::array<int, 3> &face = mesh.faces[static_cast<std::size_t>(triangle)];
    const TriangleHit hit = closest_on_triangle(point, mesh.vertices[static_cast<std::size_t>(face[0])],
                                                mesh.vertices[static_cast<std::size_t>(face[1])],
                                                mesh.vertices[static_cast<std::size_t>(face[2])]);
    if (!(dist2 > 0.0)) {
        return 0.0;
    }

    Vec3 normal = field.face[static_cast<std::size_t>(triangle)];
    if (feature == TriangleFeature::VertexA) {
        normal = field.vertex.at(static_cast<std::size_t>(face[0]));
    } else if (feature == TriangleFeature::VertexB) {
        normal = field.vertex.at(static_cast<std::size_t>(face[1]));
    } else if (feature == TriangleFeature::VertexC) {
        normal = field.vertex.at(static_cast<std::size_t>(face[2]));
    } else {
        normal = pseudonormal(field, triangle, feature);
    }

    const Vec3 offset = point - hit.closest;
    const double projection = dot(offset, normal);
    const double length = std::sqrt(dist2);
    return projection < 0.0 ? -length : length;
}

} // namespace adaptive_gpu
} // namespace SPH
