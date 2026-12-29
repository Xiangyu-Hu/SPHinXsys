#ifndef ADAPTIVE_GPU_VALIDATE_H
#define ADAPTIVE_GPU_VALIDATE_H

#include "adaptive_gpu_api.h"

namespace SPH
{
namespace adaptive_gpu
{
const char *last_check_site();
Status validate_grid_desc(const GridDesc &grid, int expected_level);
Status validate_coarse_view(const CoarseView &coarse, const char *site);
Status validate_host_band(const HostBand &band, const GridDesc *levels, int level_count,
                          const CoarseView *external_coarse);
} // namespace adaptive_gpu
} // namespace SPH
#endif
