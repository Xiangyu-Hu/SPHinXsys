#pragma once

#include "device_tables.cuh"

namespace SPH
{
namespace adaptive_gpu
{

struct ArborxTree;

// Kokkos::initialize。读网格之前调用，不进 structure_seconds。
void arborx_runtime_start(int argc, char **argv);
void arborx_runtime_stop();

ArborxTree *build_arborx_tree(const DeviceTables &tables);
void free_arborx_tree(ArborxTree *tree);

// Kokkos Tools 分配回调，只转发 Cuda 设备空间的 View 分配/释放字节数。传 nullptr 卸下。
using ArborxMemHook = void (*)(const void *ptr, unsigned long long bytes);
void arborx_install_memory_hooks(ArborxMemHook on_alloc, ArborxMemHook on_free);

} // namespace adaptive_gpu
} // namespace SPH
