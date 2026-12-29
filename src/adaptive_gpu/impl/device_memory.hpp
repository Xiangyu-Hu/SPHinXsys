#pragma once

#include <cuda_runtime.h>

#include <cstddef>
#include <stdexcept>

namespace SPH
{
namespace adaptive_gpu
{
namespace detail
{
#if defined(SPHINXSYS_ADAPTIVE_GPU_TEST)
void note_alloc(void *p, std::size_t bytes);
void note_free(void *p);
void device_free(void *p);
void maybe_fail_inject(int point, const char *message);
void on_public_build();
void on_prepare(const char *what, int level, double h);
#else
inline void note_alloc(void *, std::size_t) {}
inline void note_free(void *) {}
inline void device_free(void *p) { cudaFree(p); }
inline void maybe_fail_inject(int, const char *) {}
inline void on_public_build() {}
inline void on_prepare(const char *, int, double) {}
#endif
} // namespace detail
} // namespace adaptive_gpu
} // namespace SPH
