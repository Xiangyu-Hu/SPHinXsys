#ifndef ADAPTIVE_GPU_TEST_HOOK_H
#define ADAPTIVE_GPU_TEST_HOOK_H

#include "adaptive_gpu_api.h"

#include <cstdint>

namespace SPH
{
namespace adaptive_gpu
{
enum class TestProducerMode
{
    Disabled = 0,
    CubeAnalytic,
    LayoutScramble,
    MissingCoarse,
    BrokenFarMap,
    FailAfterAlloc,
    NegativeLevel,
    TooLargeLevel,
    WrongOrder,
    BadRole,
    TruncatedPhi,
    FarInsideToOutside,
    SwapActiveIndex,
    SameRoleWrongPackage,
    ShiftedLevelOrigin,
    ShiftedCoarseOrigin
};

void set_test_producer_mode(TestProducerMode mode);
TestProducerMode test_producer_mode();
void set_production_fail_inject(int point);

struct AllocLedger
{
    int live_blocks = 0;
    std::uint64_t live_bytes = 0;
    int alloc_calls = 0;
    int free_calls = 0;
};

struct PrepareTrace
{
    int public_builds = 0;
    int table_prepares = 0;
    int tree_prepares = 0;
    double last_tree_h = 0;
};

AllocLedger alloc_ledger();
void alloc_ledger_reset();
PrepareTrace prepare_trace();
void prepare_trace_reset();

Status test_backend_build(const MeshView &mesh, const GridDesc *levels, int level_count,
                          const CoarseView *external_coarse, HostBand &out);
Status probe_cuda_kokkos_arborx();
} // namespace adaptive_gpu
} // namespace SPH
#endif
