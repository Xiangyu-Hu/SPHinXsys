/**
 * @file gpu_paper_host_sync.h
 * @brief Host-read sync helpers for GPU-paper diagnostics (R5 M1).
 * @note Include AFTER sphinxsys.h (and case-specific CK headers). Call before
 *       CPU loops over getVariableDataByName on SYCL builds.
 */
#ifndef SPHINXSYS_GPU_PAPER_HOST_SYNC_H
#define SPHINXSYS_GPU_PAPER_HOST_SYNC_H

#if SPHINXSYS_USE_SYCL
#include "implementation_sycl.h"
#endif
#include <cstdlib>
#include <iostream>
#include <string>

namespace sphinxsys_gpu_paper
{

/** Sync named discrete variables from device (no-op on host policy). */
template <typename DataType>
inline void prepareNamedVarForHost(SPH::BaseParticles &particles, const std::string &name)
{
    auto *var = particles.getVariableByName<DataType>(name);
    if (var == nullptr)
        return;
    var->prepareForOutput(SPH::MainExecutionPolicy{});
}

inline void prepareFluidStateForHost(SPH::BaseParticles &particles)
{
    prepareNamedVarForHost<SPH::Vecd>(particles, "Position");
    prepareNamedVarForHost<SPH::Vecd>(particles, "Velocity");
    prepareNamedVarForHost<SPH::Real>(particles, "Mass");
    prepareNamedVarForHost<SPH::Real>(particles, "Density");
    prepareNamedVarForHost<SPH::Real>(particles, "Pressure");
}

inline void prepareNamedRealForHost(SPH::BaseParticles &particles, const std::string &name)
{
    prepareNamedVarForHost<SPH::Real>(particles, name);
}

/**
 * Enforce declared backend vs compile-time SYCL / runtime device.
 * expected: "cpu" or "gpu" (from run script / env GPU_PAPER_EXPECT_BACKEND).
 */
inline void assertGpuPaperBackendIdentity(const std::string &expected_in = "")
{
    std::string expected = expected_in;
    if (expected.empty())
    {
        if (const char *v = std::getenv("GPU_PAPER_EXPECT_BACKEND"))
            expected = v;
    }
    if (expected.empty())
        return; // optional unless scripts set it

#if SPHINXSYS_USE_SYCL
    const bool compiled_sycl = true;
#else
    const bool compiled_sycl = false;
#endif

    if (expected == "cpu" || expected == "host")
    {
        if (compiled_sycl)
        {
            std::cerr << "FATAL: GPU_PAPER identity: expected CPU/host but binary compiled with SPHINXSYS_USE_SYCL=ON\n";
            std::exit(71);
        }
        return;
    }
    if (expected == "gpu" || expected == "cuda" || expected == "sycl_gpu")
    {
        if (!compiled_sycl)
        {
            std::cerr << "FATAL: GPU_PAPER identity: expected GPU but binary compiled with SPHINXSYS_USE_SYCL=OFF\n";
            std::exit(72);
        }
#if SPHINXSYS_USE_SYCL
        try
        {
            auto &q = SPH::execution::execution_instance.getQueue();
            auto dev = q.get_device();
            const bool is_gpu = dev.is_gpu();
            const std::string name = dev.get_info<sycl::info::device::name>();
            std::cout << "[gpu_paper] identity: SYCL device='" << name << "' is_gpu=" << is_gpu << "\n";
            if (!is_gpu)
            {
                std::cerr << "FATAL: GPU_PAPER identity: expected GPU device but got non-GPU SYCL device\n";
                std::exit(73);
            }
        }
        catch (const std::exception &e)
        {
            std::cerr << "FATAL: GPU_PAPER identity: SYCL device query failed: " << e.what() << "\n";
            std::exit(74);
        }
#endif
        return;
    }
    std::cerr << "FATAL: GPU_PAPER identity: unknown GPU_PAPER_EXPECT_BACKEND='" << expected << "'\n";
    std::exit(75);
}

} // namespace sphinxsys_gpu_paper

#endif
