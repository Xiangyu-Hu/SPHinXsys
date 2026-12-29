#pragma once

#include <cuda_runtime.h>

#include <stdexcept>
#include <string>

namespace SPH
{
namespace adaptive_gpu
{

inline void check_cuda(cudaError_t error, const char *step) {
    if (error != cudaSuccess) {
        throw std::runtime_error(std::string(step) + ": " + cudaGetErrorString(error));
    }
}

} // namespace adaptive_gpu
} // namespace SPH
