#pragma once

#include "device_band.cuh"
#include "device_tables.cuh"

namespace SPH
{
namespace adaptive_gpu
{

struct ArborxTree;

void launch_arborx_cell_distances(ArborxTree &tree, const DeviceTables &tables, DeviceGrid grid, const int *cell_ids,
                                  int count, float *phi_at_cell);
// 与 launch_arborx_cell_distances 同一中心坐标、BVH 与 signed phi；另写 nearest-1 原面号（ArborX 索引即 mesh 面号）。
void launch_arborx_cell_hits(ArborxTree &tree, const DeviceTables &tables, DeviceGrid grid, const int *cell_ids,
                             int count, float *phi_at_cell, unsigned *orig_at_cell);
void launch_arborx_data_distances(ArborxTree &tree, const DeviceTables &tables, DeviceGrid grid,
                                  const DeviceLevel &level);
void launch_arborx_explicit_distances(ArborxTree &tree, const DeviceTables &tables, const float *px, const float *py,
                                      const float *pz, int count, float *phi_out);
// 用已有最近面号按 signed_phi 定号。feature_out 可空，只供验证。
void launch_signed_phi_from_orig(const DeviceTables &tables, const float *px, const float *py, const float *pz,
                                 const unsigned *orig, int count, float *phi_out, int *near_out, unsigned *feature_out);
// 布局与 ClosestHit 相同：dist2、orig_id、feature。定号只读 orig_id。
struct ArborxSignHit {
    float dist2 = 0;
    unsigned orig_id = 0xffffffffu;
    unsigned feature = 6;
};
void launch_signed_phi_from_hits(const DeviceTables &tables, const float *px, const float *py, const float *pz,
                                 const ArborxSignHit *hits, int count, float *phi_out, int *near_out,
                                 unsigned *feature_out);
// 返回无效 orig_id 个数。只回读一个计数。
int launch_count_invalid_hits(const ArborxSignHit *hits, int count, int triangles);
// 与 launch_arborx_data_distances 同一 FillData 表达式，写出活动包 64 点坐标。
void launch_fill_package_points(DeviceGrid grid, const DeviceLevel &level, float *qx, float *qy, float *qz);
// 分项：填点+nearest-1 与随后定号写回。额外 fence，只用于关闭转储的分项轮。
void launch_arborx_data_distances_stages(ArborxTree &tree, const DeviceTables &tables, DeviceGrid grid,
                                         const DeviceLevel &level, double *nearest_s, double *sign_s);

struct ArborxHit {
    float dist2 = 0;
    unsigned orig_id = 0xffffffffu;
    unsigned feature = 6;
};

struct ArborxQueryResident {
    void *impl = nullptr;
    int count = 0;
};

bool arborx_query_resident_bind(ArborxQueryResident &res, const float *px, const float *py, const float *pz, int count);
bool arborx_query_nearest_hits(ArborxTree &tree, const DeviceTables &tables, ArborxQueryResident &res);
bool arborx_query_nearest_hits_stages(ArborxTree &tree, const DeviceTables &tables, ArborxQueryResident &res,
                                      double *nearest_s, double *hit_s);
bool arborx_query_resident_download(ArborxQueryResident &res, ArborxHit *host_hits);
void arborx_query_resident_end(ArborxQueryResident &res);

} // namespace adaptive_gpu
} // namespace SPH
