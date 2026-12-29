#ifndef LEVEL_SET_BUILD_H
#define LEVEL_SET_BUILD_H

#include "base_data_type_package.h"

#include <stdexcept>
#include <string>
#include <vector>

namespace SPH
{
enum class LevelSetBuildKind
{
    Default = 0,
    AdaptiveGpu = 1
};

/** Distinct user tag. Not convertible to Real or execution policies. */
struct AdaptiveGpuLevelSet
{
    explicit AdaptiveGpuLevelSet() = default;
};

struct LevelSetBuildRequest
{
    LevelSetBuildKind kind = LevelSetBuildKind::Default;

    LevelSetBuildRequest() = default;
    explicit LevelSetBuildRequest(const AdaptiveGpuLevelSet &)
        : kind(LevelSetBuildKind::AdaptiveGpu) {}
};

enum class LevelSetBuildErrorCode
{
    Ok = 0,
    NotCompiled,
    NotImplemented,
    NoDevice,
    UnsupportedShape,
    UnsupportedAdaptation,
    InvalidInput,
    BuildFailed,
    CoarseStateMissing,
    RuntimeFinalized
};

inline const char *levelSetBuildErrorCodeName(LevelSetBuildErrorCode code)
{
    switch (code)
    {
    case LevelSetBuildErrorCode::Ok:
        return "Ok";
    case LevelSetBuildErrorCode::NotCompiled:
        return "NotCompiled";
    case LevelSetBuildErrorCode::NotImplemented:
        return "NotImplemented";
    case LevelSetBuildErrorCode::NoDevice:
        return "NoDevice";
    case LevelSetBuildErrorCode::UnsupportedShape:
        return "UnsupportedShape";
    case LevelSetBuildErrorCode::UnsupportedAdaptation:
        return "UnsupportedAdaptation";
    case LevelSetBuildErrorCode::InvalidInput:
        return "InvalidInput";
    case LevelSetBuildErrorCode::BuildFailed:
        return "BuildFailed";
    case LevelSetBuildErrorCode::CoarseStateMissing:
        return "CoarseStateMissing";
    case LevelSetBuildErrorCode::RuntimeFinalized:
        return "RuntimeFinalized";
    }
    return "Unknown";
}

class LevelSetBuildError : public std::runtime_error
{
  public:
    LevelSetBuildError(LevelSetBuildErrorCode code, const std::string &message)
        : std::runtime_error(std::string(levelSetBuildErrorCodeName(code)) + ": " + message),
          code_(code) {}

    LevelSetBuildErrorCode code() const { return code_; }

  private:
    LevelSetBuildErrorCode code_;
};

struct LevelGridDesc
{
    int level = 0;
    Real mesh_lower[3] = {0, 0, 0};
    Real grid_spacing = 0;
    Real data_spacing = 0;
    int buffer_width = 0;
    int all_cells[3] = {0, 0, 0};
    int boundary_packages = 2;
};

enum class HostPackageRole
{
    FarInside = 0,
    FarOutside = 1,
    Inner = 2,
    Core = 3
};

struct HostActivePackage
{
    int cell[3] = {0, 0, 0};
    HostPackageRole role = HostPackageRole::Inner;
    Real phi[64] = {};
    int near_id[64] = {};
};

/** Coarse-level state consumed by the next finer level. Host owned. */
struct HostCoarseLevelView
{
    LevelGridDesc grid;
    std::vector<UnsignedInt> cell_package_index;
    std::vector<int> package_role;
    std::vector<Real> package_phi; // package_count * 64, slot = ix*16+iy*4+iz
};

struct HostLevelResult
{
    LevelGridDesc grid;
    std::vector<int> cell_far_sign; // -1 inside, +1 outside, 0 occupied
    std::vector<HostActivePackage> packages;
    HostCoarseLevelView coarse_state_for_finer;
};

struct HostLevelSetBand
{
    std::vector<HostLevelResult> levels;
};

struct AdaptiveGpuMeshView
{
    const Real *vertices = nullptr; // xyzxyz...
    int vertex_count = 0;
    const int *faces = nullptr; // 3 * triangle_count
    int triangle_count = 0;
};
} // namespace SPH
#endif
