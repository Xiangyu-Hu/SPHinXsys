#pragma once

#include "grid.hpp"

#include <cstdint>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

// 包在窄带里的角色。远场两个包不存变化的 phi，只存常数。
enum class PackageRole : int {
    FarInside = 0,
    FarOutside = 1,
    Inner = 2,
    Core = 3,
};

// 一个 4×4×4 的数据包。
// phi、near_interface_id、neighborhood 由实验写入。
// gradient 由 foundation 在实验返回之后写入，实验结束时保持 0。
struct Package {
    int cell[3]{-1, -1, -1};
    PackageRole role = PackageRole::Inner;
    double phi[kDataPerPackage]{};
    int near_interface_id[kDataPerPackage]{};
    Vec3 gradient[kDataPerPackage]{};
    // 自身和 26 个邻居的包下标。槽位见 neighborhood_slot。
    std::uint32_t neighborhood[kNeighborhoodSize]{};
};

// 一层窄带。第 0 层最粗。
struct Level {
    Grid grid;
    // 长度是格子数。值是 packages 的下标。
    // 没被窄带占据的格子指向 0（内部远场）或 1（外部远场）。
    std::vector<std::uint32_t> cell_package_index;
    // 格子相对界面的号：-1 内部，0 界面穿过，1 外部，2 尚未扩散。
    std::vector<int> cell_contain_id;
    // packages[0] 是内部远场，packages[1] 是外部远场，从 2 起是窄带上的包。
    std::vector<Package> packages;
};

// 实验的唯一场输出。levels 从粗到细，全部保留。
struct Band {
    std::vector<Level> levels;
};

// 实验的控制量。不读 STL，不决定文件路径。
struct BuildRequest {
    // 最粗一层的数据间距。茶壶算例等于粒子间距。
    double coarsest_data_spacing = 1.0;
    // 层数。茶壶是 4。更细的层把数据间距减半。
    int level_count = 1;
};

// 一次建带的计数。不属于场数据，下一次实验不需要复现这些数的存储方式。
struct LevelReport {
    std::uint64_t tmd_queries = 0;
    int core_packages = 0;
    int inner_packages = 0;
};

struct BuildReport {
    // 准备查询结构的时间。baseline 是 TriangleMeshDistance::construct 建 BVH。
    // CUDA 暴力遍历是 CPU 上的邻接、伪法向，加上三角形上传一次。不含读 STL。
    double structure_seconds = 0.0;
    // 用查询结构完成窄带的时间：标记、填 phi、号扩散、邻域。不含读 STL，不含结构构建，不含梯度。
    double band_seconds = 0.0;
    // baseline 一个数据点计 2 次。CUDA 方案一次 phi 计 1 次。字段名仍沿用。
    std::uint64_t tmd_queries = 0;
    std::vector<LevelReport> levels;
};

} // namespace adaptive_gpu
} // namespace SPH
