#pragma once

#include "arborx_bvh.hpp"
#include "band.hpp"
#include "device_band.cuh"
#include "device_tables.cuh"
#include "query_resident.hpp"
#include "adaptive_tree.hpp"
#include "leaf_classify.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{

struct HostBandLevelTimes {
    double far_s = 0;
    double classify_s = 0;
    double package_s = 0;
    double query_s = 0;
    double sign_s = 0;
    double query_sign_s = 0;
    double contain_s = 0;
    double download_s = 0;
    double level_s = 0;
    double grid_s = 0;
    double map_s = 0;
    double query_prep_s = 0;
    double search_s = 0;
    double cleanup_s = 0;
    double old_classify_s = 0;
    double old_package_s = 0;
    double old_query_s = 0;
    double old_query_sign_s = 0;
};

enum class SignPath : int { HostRoundtrip = 0, GpuHits = 1 };

struct HostBandLevelStats {
    int cells = 0;
    int center_submitted = 0;
    int core = 0;
    int inner = 0;
    int packages = 0;
    int points = 0;
    int tc_valid = 0;
    int tc_requery = 0;
    int overflow = 0;
    int fallback = 0;
    int valid_hits = 0;
    int packed_roundtrip_fail = 0;
    std::uint64_t sign_d2h_bytes = 0;
    std::uint64_t sign_h2d_bytes = 0;
    int invalid_hits = 0;
};

struct HostBandLevelDump {
    std::vector<int> tc;
    std::vector<float> u2;
    std::vector<float> init_d2;
    std::vector<unsigned> orig;
    std::vector<unsigned> feature;
    std::vector<float> qx, qy, qz;
    std::vector<ClassifyRecord> records;
};

struct HostBandDump {
    HostBandLevelDump levels[3];
};

struct BandBuildReport {
    double structure_seconds = 0;
    double band_seconds = 0;
    double device_ready_seconds = 0;
    double download_seconds = 0;
    double gradient_seconds = 0;
    double pseudonormal_seconds = 0;
    double table_upload_seconds = 0;
    double arborx_bvh_seconds = 0;
    double adaptive_tree_seconds = 0;
    double mesh_upload_seconds = 0;
    double tree_ready_seconds = 0;
    double host_mirror_seconds = 0;
    double teardown_seconds = 0;
    double download_alloc_seconds = 0;
    double download_copy_seconds = 0;
    double old_download_seconds = 0;
    HostBandLevelTimes levels[3]{};
    HostBandLevelStats stats[3]{};
    std::string message;
};

/** Resident inputs for one public `build`: triangle tables, ArborX BVH, and the
 *  Adaptive-Leaf32 device tree. The query resident borrows the tree. */
struct BandResident {
    DeviceTables tables{};
    ArborxTree *arborx = nullptr;
    DeviceTree tree{};
    QueryResident query{};
    HostTree host_tree{};
    int trav_cap = 0;
    int stack_cap = 64;
    int l0_entries = 0;
    bool tables_owned = false;
    bool tree_owned = false;
};

struct FrameworkGrid {
    int level = 0;
    double mesh_lower[3] = {0, 0, 0};
    double grid_spacing = 0;
    double data_spacing = 0;
    int buffer_width = 4;
    int all_cells[3] = {0, 0, 0};
};

struct HostCoarse {
    FrameworkGrid grid;
    const unsigned *cell_package_index = nullptr;
    int map_length = 0;
    const int *package_role = nullptr;
    int package_count = 0;
    const double *package_phi = nullptr;
    int phi_length = 0;
};

struct HostPackage {
    int cell[3] = {0, 0, 0};
    int role = 2;
    double phi[64] = {};
    int near_id[64] = {};
};

struct HostBandLevel {
    FrameworkGrid grid;
    std::vector<int> cell_far_sign;
    std::vector<HostPackage> packages;
    std::vector<unsigned> coarse_cell_package_index;
    std::vector<int> coarse_package_role;
    std::vector<double> coarse_package_phi;
};

struct DeviceHostBand {
    std::vector<HostBandLevel> levels;
};

struct HostBandStats {
    int tree_prepare_count = 0;
    int arborx_prepare_count = 0;
    int pool_request = 0;
    int pool_init_capacity = 0;
    int pool_capacity = 0;
    int pool_used = 0;
    int pool_growths = 0;
    int center_queries = 0;
    int core = 0;
    int inner = 0;
    int tc_core_reuse = 0;
    int tc_inner_reuse = 0;
    int q32_packages = 0;
    int q32_points = 0;
    int valid_hits = 0;
    int overflow = 0;
    int fallback = 0;
    int host_writebacks = 0;
    int extra_tmd_calls = 0;
    int lower_kind = 8;
    int cuda_mallocs = 0;
    std::uint64_t cuda_bytes = 0;
    std::uint64_t cuda_peak_bytes = 0;
    std::uint64_t sort_scratch_bytes = 0;
};

HostBandStats host_band_stats();
void host_band_stats_reset();

bool build_host_band(BandResident &res, const Mesh &mesh, const FrameworkGrid *levels, int level_count,
                                 const HostCoarse *external_coarse, DeviceHostBand &band, BandBuildReport &rep,
                                 std::string &err);

bool prepare_center_bvh(const Mesh &mesh, BandResident &res, BandBuildReport &rep, std::string &err);
bool prepare_adaptive_tree(const Mesh &mesh, const SourceGrid &source, int max_pkg, BandResident &res,
                                       BandBuildReport &rep, std::string &err);
void free_band_resident(BandResident &res);

} // namespace adaptive_gpu
} // namespace SPH
