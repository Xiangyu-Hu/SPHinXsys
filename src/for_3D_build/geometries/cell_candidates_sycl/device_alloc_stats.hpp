#pragma once

#include <cstdint>

namespace cell_detail {

void device_bytes_add(void *pointer, std::uint64_t bytes);
void device_bytes_sub(void *pointer);
std::uint64_t device_bytes_live();
std::uint64_t device_bytes_peak();
void device_bytes_reset_peak();

} // namespace cell_detail
