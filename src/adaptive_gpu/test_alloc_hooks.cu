#include "impl/device_memory.hpp"
#include "adaptive_gpu_test_hook.h"

#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace SPH
{
namespace adaptive_gpu
{
namespace detail
{
namespace
{
std::mutex g_mu;
std::unordered_map<void *, std::size_t> g_live;
int g_fail_point = 0;
int g_alloc_calls = 0;
int g_free_calls = 0;
int g_public_builds = 0;
int g_table_prepares = 0;
int g_tree_prepares = 0;
double g_last_tree_h = 0;
} // namespace

void note_alloc(void *p, std::size_t bytes)
{
    if (p == nullptr)
        return;
    std::lock_guard<std::mutex> lock(g_mu);
    g_live[p] = bytes;
    ++g_alloc_calls;
}

void note_free(void *p)
{
    if (p == nullptr)
        return;
    std::lock_guard<std::mutex> lock(g_mu);
    g_live.erase(p);
    ++g_free_calls;
}

void device_free(void *p)
{
    note_free(p);
    cudaFree(p);
}

void maybe_fail_inject(int point, const char *message)
{
    if (g_fail_point == point)
        throw std::runtime_error(message);
}

void on_public_build()
{
    std::lock_guard<std::mutex> lock(g_mu);
    ++g_public_builds;
}

void on_prepare(const char *what, int, double h)
{
    std::lock_guard<std::mutex> lock(g_mu);
    if (what != nullptr && std::string(what) == "tables")
        ++g_table_prepares;
    if (what != nullptr && std::string(what) == "adaptive_tree")
    {
        ++g_tree_prepares;
        g_last_tree_h = h;
    }
}

int fail_point() { return g_fail_point; }
void set_fail_point(int p) { g_fail_point = p; }

AllocLedger snapshot_ledger()
{
    std::lock_guard<std::mutex> lock(g_mu);
    AllocLedger out;
    out.live_blocks = static_cast<int>(g_live.size());
    for (const auto &kv : g_live)
        out.live_bytes += kv.second;
    out.alloc_calls = g_alloc_calls;
    out.free_calls = g_free_calls;
    return out;
}

void reset_ledger()
{
    std::lock_guard<std::mutex> lock(g_mu);
    g_live.clear();
    g_alloc_calls = 0;
    g_free_calls = 0;
}

PrepareTrace snapshot_prepare()
{
    std::lock_guard<std::mutex> lock(g_mu);
    PrepareTrace out;
    out.public_builds = g_public_builds;
    out.table_prepares = g_table_prepares;
    out.tree_prepares = g_tree_prepares;
    out.last_tree_h = g_last_tree_h;
    return out;
}

void reset_prepare()
{
    std::lock_guard<std::mutex> lock(g_mu);
    g_public_builds = 0;
    g_table_prepares = 0;
    g_tree_prepares = 0;
    g_last_tree_h = 0;
}
} // namespace detail

void set_production_fail_inject(int point) { detail::set_fail_point(point); }
AllocLedger alloc_ledger() { return detail::snapshot_ledger(); }
void alloc_ledger_reset() { detail::reset_ledger(); }
PrepareTrace prepare_trace() { return detail::snapshot_prepare(); }
void prepare_trace_reset() { detail::reset_prepare(); }
} // namespace adaptive_gpu
} // namespace SPH
