#pragma once

#include "device_band.cuh"
#include "device_tables.cuh"

namespace SPH
{
namespace adaptive_gpu
{

// 按粗层决定哪些格子要问，并写下远场包号。
// 返回要询问的格子数。queried_cells 是这些格子的编号，needs_query 与格子一一对应，1 表示要问。
int select_cell_queries(const DeviceLevel *coarse, DeviceLevel &level, int *&queried_cells, int *&needs_query);

// 由格子中心的 phi 标出核心包和内部包，分配窄带包，远场两个包写常数。
void build_packages(DeviceLevel &level, const int *needs_query, const float *center_phi);

} // namespace adaptive_gpu
} // namespace SPH
