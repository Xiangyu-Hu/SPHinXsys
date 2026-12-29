#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

struct BuildDiagAlloc {
    int seq = 0;
    int gen = 0;
    std::string stage;
    std::string object;
    std::string api;
    std::uint64_t bytes = 0;
    double host_wait_s = 0;
    int rc = 0;
    std::uint64_t ptr = 0;
    int matched = 1;
};

struct BuildDiagState {
    bool enabled = false;
    std::string run_id;
    std::string stage = "idle";
    int alloc_seq = 0;
    int next_gen = 0;
    std::uint64_t live_bytes = 0;
    std::uint64_t peak_live_bytes = 0;
    std::uint64_t alloc_bytes = 0;
    std::uint64_t free_bytes = 0;
    std::uint64_t max_alloc = 0;
    std::uint64_t temp_peak_bytes = 0;
    int mismatch = 0;
    int unknown_free = 0;
    int d2h_count = 0;
    int h2d_count = 0;
    int d2d_count = 0;
    std::uint64_t d2h_bytes = 0;
    std::uint64_t h2d_bytes = 0;
    std::uint64_t d2d_bytes = 0;
    double d2h_s = 0;
    double h2d_s = 0;
    double d2d_s = 0;
    std::string peak_stage;
    std::vector<BuildDiagAlloc> allocs;
    std::unordered_map<std::uint64_t, std::uint64_t> live;
    std::unordered_map<std::uint64_t, int> gens;
};

struct GpuPoolGrowth {
    std::string stage;
    std::uint64_t old_cap = 0;
    std::uint64_t new_cap = 0;
    std::uint64_t copy_bytes = 0;
    std::uint64_t coexist_bytes = 0;
    std::uint32_t node_count = 0;
};

struct GpuPoolStats {
    std::size_t request = 0;
    std::size_t init_cap = 0;
    std::size_t final_cap = 0;
    std::uint32_t used = 0;
    int growths = 0;
    int compact = 0;
    std::vector<GpuPoolGrowth> events;
};

BuildDiagState &build_diag();
void build_diag_enable(bool on, const std::string &run_id);
void build_diag_set_stage(const std::string &stage);
void build_diag_reset_round();
void build_diag_note_alloc(const char *object, const char *api, std::uint64_t bytes, double wait_s, int rc,
                           const void *ptr);
void build_diag_note_free(const char *object, const char *api, std::uint64_t bytes, double wait_s, int rc,
                          const void *ptr);
void build_diag_note_copy(const char *kind, std::uint64_t bytes, double host_s);

void gpu_set_compact_pool(bool on);
bool gpu_compact_pool();
GpuPoolStats &gpu_pool_stats();
void gpu_pool_stats_reset();

} // namespace adaptive_gpu
} // namespace SPH
