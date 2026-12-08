#pragma once

#include "device_buffers.hpp"

#include <sycl/sycl.hpp>

namespace cell_detail {
namespace {

struct Float3 {
    float x;
    float y;
    float z;
};

struct Winner {
    float dist2;
    unsigned int triangle_id;
    unsigned int feature;
};

struct Hit {
    Float3 closest;
    float dist2;
    unsigned int feature;
};

inline Float3 float3_of(float x, float y, float z) { return Float3{x, y, z}; }

inline Float3 operator-(Float3 a, Float3 b) { return float3_of(a.x - b.x, a.y - b.y, a.z - b.z); }

inline Float3 operator+(Float3 a, Float3 b) { return float3_of(a.x + b.x, a.y + b.y, a.z + b.z); }

inline Float3 operator*(Float3 a, float scale) { return float3_of(a.x * scale, a.y * scale, a.z * scale); }

inline float dot3(Float3 a, Float3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

inline Float3 cross3(Float3 a, Float3 b) {
    return float3_of(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}

inline float squared_length(Float3 value) { return dot3(value, value); }

inline int clamp_index(int value, int count) {
    if (value < 0) {
        return 0;
    }
    if (value >= count) {
        return count - 1;
    }
    return value;
}

inline int linear_cell(SyclGrid grid, int ix, int iy, int iz) { return ix * grid.ny * grid.nz + iy * grid.nz + iz; }

inline void cell_from_point(SyclGrid grid, Float3 point, int &ix, int &iy, int &iz) {
    const float spacing = grid.grid_spacing;
    ix = clamp_index(static_cast<int>(sycl::floor((point.x - grid.lower_x) / spacing)), grid.nx);
    iy = clamp_index(static_cast<int>(sycl::floor((point.y - grid.lower_y) / spacing)), grid.ny);
    iz = clamp_index(static_cast<int>(sycl::floor((point.z - grid.lower_z) / spacing)), grid.nz);
}

inline void cell_coordinates(SyclGrid grid, int cell, int &ix, int &iy, int &iz) {
    const int plane = grid.ny * grid.nz;
    ix = cell / plane;
    const int remainder = cell - ix * plane;
    iy = remainder / grid.nz;
    iz = remainder - iy * grid.nz;
}

inline Float3 data_point(SyclGrid grid, int cell_x, int cell_y, int cell_z, int ix, int iy, int iz) {
    const float origin_x = grid.lower_x + static_cast<float>(cell_x) * grid.grid_spacing + 0.5f * grid.data_spacing;
    const float origin_y = grid.lower_y + static_cast<float>(cell_y) * grid.grid_spacing + 0.5f * grid.data_spacing;
    const float origin_z = grid.lower_z + static_cast<float>(cell_z) * grid.grid_spacing + 0.5f * grid.data_spacing;
    return float3_of(origin_x + static_cast<float>(ix) * grid.data_spacing,
                     origin_y + static_cast<float>(iy) * grid.data_spacing,
                     origin_z + static_cast<float>(iz) * grid.data_spacing);
}

inline Float3 cell_center_of(SyclGrid grid, int ix, int iy, int iz) {
    return float3_of(grid.lower_x + (static_cast<float>(ix) + 0.5f) * grid.grid_spacing,
                     grid.lower_y + (static_cast<float>(iy) + 0.5f) * grid.grid_spacing,
                     grid.lower_z + (static_cast<float>(iz) + 0.5f) * grid.grid_spacing);
}

inline int round_half_away(float value) {
    if (value >= 0.0f) {
        return static_cast<int>(sycl::floor(value + 0.5f));
    }
    return static_cast<int>(sycl::ceil(value - 0.5f));
}

inline int neighborhood_index(int dx, int dy, int dz) { return (dx + 1) * 9 + (dy + 1) * 3 + (dz + 1); }

inline bool cell_inside(SyclGrid grid, int ix, int iy, int iz) {
    return ix >= 0 && iy >= 0 && iz >= 0 && ix < grid.nx && iy < grid.ny && iz < grid.nz;
}

// 七类命中，和 cuda_device_band 的 closest_feature 同一套分支。
inline Hit closest_hit(Float3 point, Float3 a, Float3 b, Float3 c) {
    const Float3 ab = b - a;
    const Float3 ac = c - a;
    const Float3 bc = c - b;
    const float snom = dot3(point - a, ab);
    const float sdenom = dot3(point - b, a - b);
    const float tnom = dot3(point - a, ac);
    const float tdenom = dot3(point - c, a - c);
    Hit hit;
    if (snom <= 0.0f && tnom <= 0.0f) {
        hit.feature = 0;
        hit.closest = a;
        hit.dist2 = squared_length(point - a);
        return hit;
    }
    const float unom = dot3(point - b, bc);
    const float udenom = dot3(point - c, b - c);
    if (sdenom <= 0.0f && unom <= 0.0f) {
        hit.feature = 1;
        hit.closest = b;
        hit.dist2 = squared_length(point - b);
        return hit;
    }
    if (tdenom <= 0.0f && udenom <= 0.0f) {
        hit.feature = 2;
        hit.closest = c;
        hit.dist2 = squared_length(point - c);
        return hit;
    }
    const Float3 normal = cross3(ab, ac);
    const float vc = dot3(normal, cross3(a - point, b - point));
    if (vc <= 0.0f && snom >= 0.0f && sdenom >= 0.0f) {
        const float arc = snom / (snom + sdenom);
        hit.feature = 3;
        hit.closest = a * (1.0f - arc) + b * arc;
        hit.dist2 = squared_length(point - hit.closest);
        return hit;
    }
    const float va = dot3(normal, cross3(b - point, c - point));
    if (va <= 0.0f && unom >= 0.0f && udenom >= 0.0f) {
        const float arc = unom / (unom + udenom);
        hit.feature = 4;
        hit.closest = b * (1.0f - arc) + c * arc;
        hit.dist2 = squared_length(point - hit.closest);
        return hit;
    }
    const float vb = dot3(normal, cross3(c - point, a - point));
    if (vb <= 0.0f && tnom >= 0.0f && tdenom >= 0.0f) {
        const float arc = tnom / (tnom + tdenom);
        hit.feature = 5;
        hit.closest = a * (1.0f - arc) + c * arc;
        hit.dist2 = squared_length(point - hit.closest);
        return hit;
    }
    const float sum = va + vb + vc;
    if (!(sycl::fabs(sum) > 0.0f)) {
        hit.feature = 0;
        hit.closest = a;
        hit.dist2 = squared_length(point - a);
        return hit;
    }
    const float u = va / sum;
    const float v = vb / sum;
    const float w = 1.0f - u - v;
    hit.feature = 6;
    hit.closest = a * u + b * v + c * w;
    hit.dist2 = squared_length(point - hit.closest);
    return hit;
}

inline Winner blank_winner() {
    Winner winner;
    winner.dist2 = 1.0e30f;
    winner.triangle_id = 0xffffffffu;
    winner.feature = 6;
    return winner;
}

inline void consider_triangle(Float3 point, Float3 a, Float3 b, Float3 c, unsigned int triangle, Winner &winner) {
    const Hit hit = closest_hit(point, a, b, c);
    if (hit.dist2 < winner.dist2 || (hit.dist2 == winner.dist2 && triangle < winner.triangle_id)) {
        winner.dist2 = hit.dist2;
        winner.triangle_id = triangle;
        winner.feature = hit.feature;
    }
}

inline Float3 vertex_at(SyclMesh mesh, int index) { return float3_of(mesh.x[index], mesh.y[index], mesh.z[index]); }

inline void load_normal(SyclNormals normals, SyclMesh mesh, int triangle, unsigned int feature, float &nx, float &ny,
                        float &nz) {
    const int a = mesh.i0[triangle];
    const int b = mesh.i1[triangle];
    const int c = mesh.i2[triangle];
    if (feature == 0) {
        nx = normals.vertex_x[a];
        ny = normals.vertex_y[a];
        nz = normals.vertex_z[a];
    } else if (feature == 1) {
        nx = normals.vertex_x[b];
        ny = normals.vertex_y[b];
        nz = normals.vertex_z[b];
    } else if (feature == 2) {
        nx = normals.vertex_x[c];
        ny = normals.vertex_y[c];
        nz = normals.vertex_z[c];
    } else if (feature == 3) {
        nx = normals.edge_ab_x[triangle];
        ny = normals.edge_ab_y[triangle];
        nz = normals.edge_ab_z[triangle];
    } else if (feature == 4) {
        nx = normals.edge_bc_x[triangle];
        ny = normals.edge_bc_y[triangle];
        nz = normals.edge_bc_z[triangle];
    } else if (feature == 5) {
        nx = normals.edge_ca_x[triangle];
        ny = normals.edge_ca_y[triangle];
        nz = normals.edge_ca_z[triangle];
    } else {
        nx = normals.face_x[triangle];
        ny = normals.face_y[triangle];
        nz = normals.face_z[triangle];
    }
}

inline float signed_from_winner(SyclMesh mesh, SyclNormals normals, Float3 point, Winner winner) {
    if (!(winner.dist2 > 0.0f) || winner.triangle_id >= static_cast<unsigned int>(mesh.triangles)) {
        return 0.0f;
    }
    const int triangle = static_cast<int>(winner.triangle_id);
    const Hit hit = closest_hit(point, vertex_at(mesh, mesh.i0[triangle]), vertex_at(mesh, mesh.i1[triangle]),
                                vertex_at(mesh, mesh.i2[triangle]));
    float nx = 0.0f;
    float ny = 0.0f;
    float nz = 0.0f;
    load_normal(normals, mesh, triangle, winner.feature, nx, ny, nz);
    const float projection =
        (point.x - hit.closest.x) * nx + (point.y - hit.closest.y) * ny + (point.z - hit.closest.z) * nz;
    const float distance = sycl::sqrt(winner.dist2);
    return projection < 0.0f ? -distance : distance;
}

inline void mark_empty(int *empty_error) {
    sycl::atomic_ref<int, sycl::memory_order::relaxed, sycl::memory_scope::device> flag(empty_error[0]);
    flag.store(1);
}

inline void scan_list(const QueryLaunch &launch, int cell, Float3 point, Winner &winner, bool &empty) {
    const int begin = launch.csr.offsets[cell];
    const int end = launch.csr.offsets[cell + 1];
    if (begin == end) {
        empty = true;
        return;
    }
    for (int index = begin; index < end; ++index) {
        const int triangle = launch.csr.triangle_ids[index];
        consider_triangle(point, vertex_at(launch.mesh, launch.mesh.i0[triangle]),
                          vertex_at(launch.mesh, launch.mesh.i1[triangle]),
                          vertex_at(launch.mesh, launch.mesh.i2[triangle]), static_cast<unsigned int>(triangle),
                          winner);
    }
}

inline void write_phi(const QueryLaunch &launch, Float3 point, Winner winner, bool empty, float &phi, int &near) {
    if (empty) {
        mark_empty(launch.empty_error);
        phi = sycl::sqrt(-1.0f);
        near = 2;
        return;
    }
    phi = signed_from_winner(launch.mesh, launch.normals, point, winner);
    near = phi < 0.0f ? -2 : 2;
}

inline int decode_x(int data) { return data / 16; }

inline int decode_y(int data) { return (data / 4) % 4; }

inline int decode_z(int data) { return data % 4; }

} // namespace
} // namespace cell_detail
