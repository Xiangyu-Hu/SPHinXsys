#ifndef KOKKOS_EXTERNAL_SESSION_H
#define KOKKOS_EXTERNAL_SESSION_H

namespace adaptive_gpu_test
{
void kokkos_external_initialize();
bool kokkos_external_is_initialized();
int kokkos_external_reduce_sum();
void kokkos_external_finalize();
} // namespace adaptive_gpu_test

#endif
