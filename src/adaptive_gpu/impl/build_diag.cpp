#include "build_diag.hpp"

namespace SPH
{
namespace adaptive_gpu
{
namespace {
bool g_compact_pool = true;
GpuPoolStats g_pool_stats;
} // namespace

BuildDiagState &build_diag() {
    static BuildDiagState s;
    return s;
}

void build_diag_enable(bool on, const std::string &run_id) {
    auto &s = build_diag();
    s.enabled = on;
    s.run_id = run_id;
}

void build_diag_set_stage(const std::string &stage) { build_diag().stage = stage; }

void build_diag_reset_round() {
    auto &s = build_diag();
    s.alloc_seq = 0;
    s.next_gen = 0;
    s.live_bytes = 0;
    s.peak_live_bytes = 0;
    s.alloc_bytes = 0;
    s.free_bytes = 0;
    s.max_alloc = 0;
    s.temp_peak_bytes = 0;
    s.mismatch = 0;
    s.unknown_free = 0;
    s.d2h_count = 0;
    s.h2d_count = 0;
    s.d2d_count = 0;
    s.d2h_bytes = 0;
    s.h2d_bytes = 0;
    s.d2d_bytes = 0;
    s.d2h_s = 0;
    s.h2d_s = 0;
    s.d2d_s = 0;
    s.peak_stage.clear();
    s.allocs.clear();
    s.live.clear();
    s.gens.clear();
}

void build_diag_note_alloc(const char *object, const char *api, std::uint64_t bytes, double wait_s, int rc,
                           const void *ptr) {
    auto &s = build_diag();
    if (!s.enabled) {
        return;
    }
    BuildDiagAlloc a;
    a.seq = ++s.alloc_seq;
    a.stage = s.stage;
    a.object = object;
    a.api = api;
    a.bytes = bytes;
    a.host_wait_s = wait_s;
    a.rc = rc;
    a.ptr = reinterpret_cast<std::uint64_t>(ptr);
    a.matched = 1;
    if (rc == 0 && ptr != nullptr) {
        a.gen = ++s.next_gen;
        if (s.live.count(a.ptr) != 0) {
            a.matched = 0;
            ++s.mismatch;
        }
        s.live[a.ptr] = bytes;
        s.gens[a.ptr] = a.gen;
        s.live_bytes += bytes;
        s.alloc_bytes += bytes;
        if (bytes > s.max_alloc) {
            s.max_alloc = bytes;
        }
        if (s.live_bytes > s.peak_live_bytes) {
            s.peak_live_bytes = s.live_bytes;
            s.peak_stage = s.stage;
        }
        if ((s.stage == "T" || s.stage.find("tree") != std::string::npos) && s.live_bytes > s.temp_peak_bytes) {
            s.temp_peak_bytes = s.live_bytes;
        }
    }
    s.allocs.push_back(a);
}

void build_diag_note_free(const char *object, const char *api, std::uint64_t bytes, double wait_s, int rc,
                          const void *ptr) {
    auto &s = build_diag();
    if (!s.enabled) {
        return;
    }
    BuildDiagAlloc a;
    a.seq = ++s.alloc_seq;
    a.stage = s.stage;
    a.object = object;
    a.api = api;
    a.host_wait_s = wait_s;
    a.rc = rc;
    a.ptr = reinterpret_cast<std::uint64_t>(ptr);
    a.matched = 1;
    if (ptr == nullptr) {
        a.bytes = 0;
        s.allocs.push_back(a);
        return;
    }
    auto it = s.live.find(a.ptr);
    if (it == s.live.end()) {
        a.bytes = bytes;
        a.matched = 0;
        ++s.unknown_free;
        s.allocs.push_back(a);
        return;
    }
    if (bytes == 0) {
        bytes = it->second;
    } else if (bytes != it->second) {
        a.matched = 0;
        ++s.mismatch;
    }
    a.bytes = bytes;
    a.gen = s.gens[a.ptr];
    if (rc == 0) {
        s.live_bytes = s.live_bytes >= it->second ? s.live_bytes - it->second : 0;
        s.free_bytes += it->second;
        s.live.erase(it);
        s.gens.erase(a.ptr);
    }
    s.allocs.push_back(a);
}

void build_diag_note_copy(const char *kind, std::uint64_t bytes, double host_s) {
    auto &s = build_diag();
    if (!s.enabled) {
        return;
    }
    const std::string k = kind;
    if (k == "D2H") {
        ++s.d2h_count;
        s.d2h_bytes += bytes;
        s.d2h_s += host_s;
    } else if (k == "H2D") {
        ++s.h2d_count;
        s.h2d_bytes += bytes;
        s.h2d_s += host_s;
    } else {
        ++s.d2d_count;
        s.d2d_bytes += bytes;
        s.d2d_s += host_s;
    }
}

void gpu_set_compact_pool(bool on) { g_compact_pool = on; }
bool gpu_compact_pool() { return g_compact_pool; }
GpuPoolStats &gpu_pool_stats() { return g_pool_stats; }
void gpu_pool_stats_reset() { g_pool_stats = GpuPoolStats{}; }

} // namespace adaptive_gpu
} // namespace SPH
