#ifndef ADAPTIVE_GPU_RUNTIME_CUH
#define ADAPTIVE_GPU_RUNTIME_CUH

#include "adaptive_gpu_api.h"

namespace SPH
{
namespace adaptive_gpu
{
Status runtime_acquire();
void runtime_release();
Status ensure_cuda_device();
} // namespace adaptive_gpu
} // namespace SPH
#endif
