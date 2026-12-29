#ifndef ADAPTIVE_GPU_API_H
#define ADAPTIVE_GPU_API_H

#include <string>
#include <vector>

namespace SPH
{
namespace adaptive_gpu
{
/** @file Public Adaptive GPU Level Set entry used by AdaptiveGpuLevelSet{}.
 *
 *  Default LevelSet construction remains TMD. This backend is compiled only
 *  when SPHINXSYS_USE_ADAPTIVE_GPU=ON. Kokkos is initialized once if owned
 *  and is never finalized when borrowed from the application.
 */
enum class StatusCode
{
    Ok = 0,
    NotImplemented,
    NoDevice,
    InvalidInput,
    BuildFailed,
    CoarseStateMissing,
    RuntimeFinalized
};

struct MeshView
{
    const double *vertices = nullptr;
    int vertex_count = 0;
    const int *faces = nullptr;
    int triangle_count = 0;
};

struct GridDesc
{
    int level = 0;
    double mesh_lower[3] = {0, 0, 0};
    double grid_spacing = 0;
    double data_spacing = 0;
    int buffer_width = 0;
    int all_cells[3] = {0, 0, 0};
    int boundary_packages = 2;
};

struct ActivePackage
{
    int cell[3] = {0, 0, 0};
    int role = 2;
    double phi[64] = {};
    int near_id[64] = {};
};

struct CoarseView
{
    GridDesc grid;
    std::vector<unsigned> cell_package_index;
    std::vector<int> package_role;
    std::vector<double> package_phi;
};

struct LevelResult
{
    GridDesc grid;
    std::vector<int> cell_far_sign;
    std::vector<ActivePackage> packages;
    CoarseView coarse_state_for_finer;
};

struct HostBand
{
    std::vector<LevelResult> levels;
};

struct Status
{
    StatusCode code = StatusCode::Ok;
    std::string message;
    bool ok() const { return code == StatusCode::Ok; }
};

struct RuntimeStats
{
    int initialize_count = 0;
    int finalize_count = 0;
    int acquire_count = 0;
    int release_count = 0;
    int owned_initialize = 0;
    int borrowed_external = 0;
    int finalized = 0;
};

Status build(const MeshView &mesh, const GridDesc *levels, int level_count,
             const CoarseView *external_coarse, HostBand &out);

RuntimeStats runtime_stats();
void runtime_shutdown_owned();
bool cuda_device_available();
} // namespace adaptive_gpu
} // namespace SPH
#endif
