#pragma once

#include <cmath>
#include <stdexcept>
#include <vector>

namespace cell_detail {

struct CellOffset {
    int dx = 0;
    int dy = 0;
    int dz = 0;
};

struct SearchRegions {
    std::vector<CellOffset> region_i;
    std::vector<CellOffset> region_ii;
    std::vector<CellOffset> region_iii;
    std::vector<CellOffset> region_iv;
};

// 格子中心到偏移格子的空隙，已除以 h。Lp/h = sqrt(sum max(0, |δ|-0.5)^2)。
inline double center_clearance_squared(int dx, int dy, int dz) {
    auto axis = [](int delta) {
        const double gap = std::abs(static_cast<double>(delta)) - 0.5;
        return gap > 0.0 ? gap * gap : 0.0;
    };
    return axis(dx) + axis(dy) + axis(dz);
}

// 两个格子盒子之间的空隙，已除以 h。Lb/h = sqrt(sum max(0, |δ|-1)^2)。
inline int box_clearance_squared(int dx, int dy, int dz) {
    auto axis = [](int delta) {
        const int gap = std::abs(delta) - 1;
        return gap > 0 ? gap * gap : 0;
    };
    return axis(dx) + axis(dy) + axis(dz);
}

// 四张偏移表只取决于 X。区域 I 含等号，II / III / IV 是严格小于。
inline SearchRegions make_search_regions(double narrow_band_x) {
    if (!(narrow_band_x > 0.0)) {
        throw std::invalid_argument("X 必须大于 0");
    }
    const double limit_i = 3.0;
    const double limit_ii = narrow_band_x * narrow_band_x;
    const double half_diagonal = 0.5 * std::sqrt(3.0);
    const double limit_iii = (narrow_band_x + half_diagonal) * (narrow_band_x + half_diagonal);
    const double limit_iv = (narrow_band_x + 3.0 * half_diagonal) * (narrow_band_x + 3.0 * half_diagonal);
    const int radius_i = 2;
    const int radius_ii = static_cast<int>(std::ceil(narrow_band_x + 0.5));
    const int radius_iii = static_cast<int>(std::ceil(narrow_band_x + half_diagonal));
    const int radius_iv = static_cast<int>(std::ceil(narrow_band_x + 3.0 * half_diagonal));

    auto collect = [](int radius, auto accept) {
        std::vector<CellOffset> offsets;
        for (int dx = -radius; dx <= radius; ++dx) {
            for (int dy = -radius; dy <= radius; ++dy) {
                for (int dz = -radius; dz <= radius; ++dz) {
                    if (accept(dx, dy, dz)) {
                        offsets.push_back(CellOffset{dx, dy, dz});
                    }
                }
            }
        }
        return offsets;
    };

    SearchRegions regions;
    regions.region_i = collect(radius_i, [&](int dx, int dy, int dz) {
        return static_cast<double>(box_clearance_squared(dx, dy, dz)) <= limit_i + 1e-9;
    });
    regions.region_ii = collect(radius_ii, [&](int dx, int dy, int dz) {
        return center_clearance_squared(dx, dy, dz) < limit_ii - 1e-12;
    });
    regions.region_iii = collect(radius_iii, [&](int dx, int dy, int dz) {
        return static_cast<double>(box_clearance_squared(dx, dy, dz)) < limit_iii - 1e-9;
    });
    regions.region_iv = collect(radius_iv, [&](int dx, int dy, int dz) {
        return static_cast<double>(box_clearance_squared(dx, dy, dz)) < limit_iv - 1e-9;
    });

    if (std::abs(narrow_band_x - 1.0) <= 1e-12) {
        if (regions.region_i.size() != 125 || regions.region_ii.size() != 27 || regions.region_iii.size() != 125 ||
            regions.region_iv.size() != 493) {
            throw std::logic_error("X = 1 时区域偏移数量应为 125、27、125、493");
        }
    }
    return regions;
}

} // namespace cell_detail
