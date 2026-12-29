#include "adaptive_gpu_runtime.cuh"

#include <Kokkos_Core.hpp>
#include <cuda_runtime.h>

#include <cstdlib>
#include <mutex>

namespace SPH
{
namespace adaptive_gpu
{
namespace
{
std::mutex g_mutex;
RuntimeStats g_stats;
bool g_owned = false;
bool g_finalized = false;
bool g_saw_external = false;
int g_live = 0;
bool g_atexit_registered = false;

void register_owned_shutdown()
{
    if (!g_atexit_registered)
    {
        std::atexit([]() { runtime_shutdown_owned(); });
        g_atexit_registered = true;
    }
}
} // namespace

RuntimeStats runtime_stats()
{
    std::lock_guard<std::mutex> lock(g_mutex);
    RuntimeStats stats = g_stats;
    stats.finalized = g_finalized ? 1 : 0;
    stats.owned_initialize = g_owned ? 1 : 0;
    return stats;
}

bool cuda_device_available()
{
    int count = 0;
    cudaError_t rc = cudaGetDeviceCount(&count);
    return rc == cudaSuccess && count > 0;
}

Status ensure_cuda_device()
{
    if (!cuda_device_available())
    {
        return {StatusCode::NoDevice, "No CUDA device is available."};
    }
    return {};
}

Status runtime_acquire()
{
    std::lock_guard<std::mutex> lock(g_mutex);
    if (g_finalized || Kokkos::is_finalized())
    {
        g_finalized = true;
        return {StatusCode::RuntimeFinalized, "Kokkos runtime was already finalized and cannot be reinitialized."};
    }
    Status device = ensure_cuda_device();
    if (!device.ok())
    {
        return device;
    }
    if (!Kokkos::is_initialized())
    {
        if (g_saw_external || g_finalized)
        {
            return {StatusCode::RuntimeFinalized,
                    "Kokkos runtime was already finalized and cannot be reinitialized."};
        }
        Kokkos::initialize();
        g_owned = true;
        g_stats.initialize_count += 1;
        g_stats.owned_initialize = 1;
        register_owned_shutdown();
    }
    else
    {
        g_saw_external = !g_owned;
        if (g_saw_external)
            g_stats.borrowed_external = 1;
    }
    g_live += 1;
    g_stats.acquire_count += 1;
    return {};
}

void runtime_release()
{
    std::lock_guard<std::mutex> lock(g_mutex);
    if (g_live > 0)
    {
        g_live -= 1;
        g_stats.release_count += 1;
    }
}

void runtime_shutdown_owned()
{
    std::lock_guard<std::mutex> lock(g_mutex);
    if (g_live != 0)
    {
        return;
    }
    if (g_owned && Kokkos::is_initialized())
    {
        Kokkos::finalize();
        g_stats.finalize_count += 1;
        g_owned = false;
        g_finalized = true;
        g_stats.finalized = 1;
    }
}

} // namespace adaptive_gpu
} // namespace SPH
