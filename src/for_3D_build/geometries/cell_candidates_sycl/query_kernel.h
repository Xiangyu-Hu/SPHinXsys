#pragma once

#include "device_buffers.hpp"

#include <sycl/sycl.hpp>

namespace cell_detail
{

void throw_if_empty(sycl::queue &queue, int *empty_error);

double launch_point_query(sycl::queue &queue, SyclQueryMode mode, const QueryLaunch &launch, const float *px,
                          const float *py, const float *pz, int count, float *phi);

} // namespace cell_detail
