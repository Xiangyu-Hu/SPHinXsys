#pragma once

#include "device_band.cuh"

namespace SPH
{
namespace adaptive_gpu
{

void write_package_contain(DeviceLevel &level);
void diffuse_contain(DeviceLevel &level);

} // namespace adaptive_gpu
} // namespace SPH
