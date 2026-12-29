#pragma once

#include <cstdint>
#include <cstring>
#include <limits>

#if defined(__CUDACC__)
#define AGPU_HD __host__ __device__ __forceinline__
#else
#define AGPU_HD inline
#endif

namespace SPH
{
namespace adaptive_gpu
{

// Conservative FP32 helpers. Copied in spirit from cuda_b7_device.cuh
// (bump_up / bump_down / box_box_l2_safe), kept here so query code does not include BVH headers.

AGPU_HD std::uint32_t float_bits(float x) {
    std::uint32_t u = 0;
    memcpy(&u, &x, sizeof(u));
    return u;
}

AGPU_HD float float_from_bits(std::uint32_t u) {
    float x = 0;
    memcpy(&x, &u, sizeof(x));
    return x;
}

AGPU_HD bool finite_f(float x) {
    return (float_bits(x) & 0x7fffffffu) < 0x7f800000u;
}

AGPU_HD float bump_up(float x) {
    std::uint32_t u = float_bits(x);
    if ((u & 0x7fffffffu) > 0x7f800000u || u == 0x7f800000u) {
        return x;
    }
    if (u == 0x80000000u) {
        u = 0;
    }
    if ((u & 0x80000000u) == 0) {
        ++u;
    } else {
        --u;
    }
    return float_from_bits(u);
}

AGPU_HD float bump_down(float x) {
    std::uint32_t u = float_bits(x);
    if ((u & 0x7fffffffu) > 0x7f800000u || u == 0xff800000u) {
        return x;
    }
    if (u == 0 || u == 0x80000000u) {
        return float_from_bits(0x80000001u);
    }
    if ((u & 0x80000000u) == 0) {
        --u;
    } else {
        ++u;
    }
    return float_from_bits(u);
}

AGPU_HD float sq_lo_nonneg(float glo) {
    if (!(glo > 0) || !finite_f(glo)) {
        return 0;
    }
    const float sq = bump_down(glo * glo);
    return (finite_f(sq) && sq > 0) ? sq : 0;
}

AGPU_HD float sq_hi_nonneg(float ghi) {
    if (!finite_f(ghi)) {
        return std::numeric_limits<float>::infinity();
    }
    if (!(ghi > 0)) {
        return 0;
    }
    const float sq = bump_up(ghi * ghi);
    if (!finite_f(sq)) {
        return std::numeric_limits<float>::infinity();
    }
    return sq;
}

AGPU_HD float box_box_l2_lo(const float alo[3], const float ahi[3], const float blo[3],
                                    const float bhi[3]) {
    float sum = 0;
    for (int axis = 0; axis < 3; ++axis) {
        const float left_lo = bump_down(blo[axis] - ahi[axis]);
        const float right_lo = bump_down(alo[axis] - bhi[axis]);
        float gap = 0;
        if (left_lo > gap) {
            gap = left_lo;
        }
        if (right_lo > gap) {
            gap = right_lo;
        }
        sum = bump_down(sum + sq_lo_nonneg(gap));
    }
    return finite_f(sum) && sum > 0 ? sum : 0;
}

AGPU_HD bool reject_box(const float qlo[3], const float qhi[3], const float blo[3], const float bhi[3],
                                float u2) {
    if (!finite_f(u2)) {
        return false;
    }
    const float d2 = box_box_l2_lo(qlo, qhi, blo, bhi);
    return d2 > u2;
}

AGPU_HD float point_box_l2_lo(float px, float py, float pz, const float blo[3], const float bhi[3]) {
    const float qlo[3] = {px, py, pz};
    const float qhi[3] = {px, py, pz};
    return box_box_l2_lo(qlo, qhi, blo, bhi);
}

AGPU_HD float safe_upper2(float bound2) {
    if (!finite_f(bound2)) {
        return bound2;
    }
    return bump_up(bound2);
}

} // namespace adaptive_gpu
} // namespace SPH
