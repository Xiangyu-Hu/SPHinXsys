#include "device_alloc_stats.hpp"

#include <unordered_map>

namespace cell_detail {
namespace {

std::unordered_map<void *, std::uint64_t> &allocation_sizes()
{
    static std::unordered_map<void *, std::uint64_t> sizes;
    return sizes;
}

std::uint64_t &live_bytes()
{
    static std::uint64_t live = 0;
    return live;
}

std::uint64_t &peak_bytes()
{
    static std::uint64_t peak = 0;
    return peak;
}

} // namespace

void device_bytes_add(void *pointer, std::uint64_t bytes)
{
    if (pointer == nullptr || bytes == 0)
    {
        return;
    }
    allocation_sizes()[pointer] = bytes;
    live_bytes() += bytes;
    if (live_bytes() > peak_bytes())
    {
        peak_bytes() = live_bytes();
    }
}

void device_bytes_sub(void *pointer)
{
    if (pointer == nullptr)
    {
        return;
    }
    const auto found = allocation_sizes().find(pointer);
    if (found == allocation_sizes().end())
    {
        return;
    }
    if (live_bytes() >= found->second)
    {
        live_bytes() -= found->second;
    }
    else
    {
        live_bytes() = 0;
    }
    allocation_sizes().erase(found);
}

std::uint64_t device_bytes_live() { return live_bytes(); }

std::uint64_t device_bytes_peak() { return peak_bytes(); }

void device_bytes_reset_peak() { peak_bytes() = live_bytes(); }

} // namespace cell_detail
