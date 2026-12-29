#pragma once

#include "query_resident.hpp"
#include "gpu_types.hpp"

#include "mesh.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

struct SpatialLeafRecord;

// GPU Adaptive-Leaf32 builder. Split, stop, order, and AABB rounding match the
// CPU AdaptiveLeaf32 tree. The device tree is borrowed by the query resident.

struct GpuMesh {
    double *d_vx = nullptr;
    double *d_vy = nullptr;
    double *d_vz = nullptr;
    int *d_f0 = nullptr;
    int *d_f1 = nullptr;
    int *d_f2 = nullptr;
    int vert_count = 0;
    int tri_count = 0;
    double upload_s = 0;
    std::uint64_t bytes = 0;
};

bool gpu_mesh_upload(const Mesh &mesh, GpuMesh &out, std::string &err);
void gpu_mesh_free(GpuMesh &mesh);

struct GpuBuildTimes {
    double key_s = 0;        // L0 键 + 初始排序 + 每深度键与分桶
    double sort_split_s = 0; // 深度循环内的排序与划分
    double layout_s = 0;     // L0 合并树 + BFS + TreeNode 写出
    double aabb_s = 0;       // 叶盒与父盒自底向上
    double pack_s = 0;       // packed SoA 几何与映射
    double total_s = 0;
};

bool build_adaptive_tree(const GpuMesh &mesh, const SourceGrid &source, DeviceTree &out, std::string &err);
void gpu_tree_free(DeviceTree &tree);

// 诊断：完整回拷设备树到主机 HostTree（单平面 BFS 布局）。leaves 可为空。
bool gpu_tree_to_host(const DeviceTree &tree, const SourceGrid &source, const QueryGrid &query,
                         HostTree &out, std::vector<SpatialLeafRecord> *leaves, std::string &err);

} // namespace adaptive_gpu
} // namespace SPH
