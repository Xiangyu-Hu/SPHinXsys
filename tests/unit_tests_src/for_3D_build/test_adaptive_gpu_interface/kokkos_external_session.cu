#include "kokkos_external_session.h"

#include <Kokkos_Core.hpp>

namespace adaptive_gpu_test
{
void kokkos_external_initialize()
{
    Kokkos::initialize();
}

bool kokkos_external_is_initialized()
{
    return Kokkos::is_initialized();
}

int kokkos_external_reduce_sum()
{
    int sum = 0;
    Kokkos::parallel_reduce(
        "external_after_backend", 8, KOKKOS_LAMBDA(int i, int &acc) { acc += i; }, sum);
    Kokkos::fence();
    return sum;
}

void kokkos_external_finalize()
{
    Kokkos::finalize();
}
} // namespace adaptive_gpu_test
