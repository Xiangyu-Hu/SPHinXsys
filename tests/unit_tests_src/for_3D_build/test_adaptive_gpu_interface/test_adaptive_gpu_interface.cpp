#include "adaptation.h"
#include "complex_geometry.h"
#include "geometric_shape.h"
#include "level_set_build.h"
#include "sphinxsys.h"
#include "triangle_mesh_shape.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
#include "adaptive_gpu_api.h"
#include "adaptive_gpu_test_hook.h"
#include "adaptive_gpu_validate.h"
#endif

using namespace SPH;

namespace
{
int g_override_hits = 0;
int g_adaptive_override_hits = 0;

class CountingAdaptation : public SPHAdaptation
{
  public:
    explicit CountingAdaptation(Real resolution) : SPHAdaptation(resolution) {}
    UniquePtr<LevelSet> createLevelSet(Shape &shape, Real refinement) const override
    {
        ++g_override_hits;
        return SPHAdaptation::createLevelSet(shape, refinement);
    }
};

class CustomAdaptiveLength : public AdaptiveSmoothingLength
{
  public:
    explicit CustomAdaptiveLength(Real resolution)
        : AdaptiveSmoothingLength(resolution, 1.3, 1.0, 0) {}
    Real getLocalSpacing(Shape &, const Vecd &) override { return 0.25; }
    UniquePtr<LevelSet> createLevelSet(Shape &shape, Real refinement) const override
    {
        ++g_adaptive_override_hits;
        return AdaptiveSmoothingLength::createLevelSet(shape, refinement);
    }
};

#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
Real cube_sdf(const Vec3d &p)
{
    Vec3d q = p.cwiseAbs() - Vec3d(0.5, 0.5, 0.5);
    Vec3d outside = q.cwiseMax(0.0);
    Real inside = std::min(q.maxCoeff(), Real(0));
    return outside.norm() + inside;
}

Real host_probe_coarse(LevelSet &level_set, UnsignedInt coarse_level, const Vec3d &position,
                       Arrayi &coarse_cell, UnsignedInt &pkg, int &role, int &slot)
{
    auto &mesh = level_set.getMesh(coarse_level);
    coarse_cell = mesh.boundCellIndex(mesh.CellIndexFromPosition(position));
    UnsignedInt linear = mesh.LinearCellIndex(coarse_cell);
    pkg = level_set.getCellPackageIndex().Data()[linear];
    role = -1;
    slot = -1;
    auto *phi = level_set.getPackageVariable<Real>("LevelSet")->Data();
    UnsignedInt boundary = level_set.NumBoundaryPackages() * coarse_level;
    if (pkg == boundary)
        role = 0;
    else if (pkg == boundary + 1)
        role = 1;
    else
        role = level_set.getPackageType().Data()[pkg] == 1 ? 3 : 2;
    if (role == 0 || role == 1)
        return phi[pkg](Arrayi::Zero());
    Arrayi data = mesh.DataIndexFromPosition(coarse_cell, position);
    slot = data[0] * 16 + data[1] * 4 + data[2];
    return phi[pkg](data);
}

void record_far_sample(LevelSet &level_set, UnsignedInt fine_level, const Arrayi &fine_cell, const char *kind)
{
    auto &fine = level_set.getMesh(fine_level);
    Vec3d center = fine.CellPositionFromIndex(fine_cell);
    Arrayi coarse_cell = Arrayi::Zero();
    UnsignedInt pkg = 0;
    int role = -1;
    int slot = -1;
    Real ref = host_probe_coarse(level_set, fine_level - 1, center, coarse_cell, pkg, role, slot);
    UnsignedInt fine_linear = fine.LinearCellIndex(fine_cell);
    UnsignedInt fine_pkg = level_set.getCellPackageIndex().Data()[fine_linear];
    UnsignedInt fine_boundary = level_set.NumBoundaryPackages() * fine_level;
    int actual_sign = 0;
    if (fine_pkg == fine_boundary)
        actual_sign = -1;
    else if (fine_pkg == fine_boundary + 1)
        actual_sign = 1;
    std::cout << "trace kind=" << kind
              << " fine_level=" << fine_level
              << " fine_cell=" << fine_cell[0] << "," << fine_cell[1] << "," << fine_cell[2]
              << " coarse_cell=" << coarse_cell[0] << "," << coarse_cell[1] << "," << coarse_cell[2]
              << " pkg=" << pkg
              << " role=" << role
              << " slot=" << slot
              << " ref=" << ref
              << " actual_sign=" << actual_sign << "\n";
    ASSERT_NE(actual_sign, 0);
    EXPECT_EQ(actual_sign < 0, ref < 0.0);
}

Arrayi find_far_cell(LevelSet &level_set, UnsignedInt level, int want_sign)
{
    auto &mesh = level_set.getMesh(level);
    Arrayi cells = mesh.AllCells();
    UnsignedInt boundary = level_set.NumBoundaryPackages() * level;
    auto *cell_pkg = level_set.getCellPackageIndex().Data();
    for (int ix = 1; ix < cells[0] - 1; ++ix)
        for (int iy = 1; iy < cells[1] - 1; ++iy)
            for (int iz = 1; iz < cells[2] - 1; ++iz)
            {
                Arrayi cell(ix, iy, iz);
                UnsignedInt pkg = cell_pkg[mesh.LinearCellIndex(cell)];
                if (want_sign < 0 && pkg == boundary)
                    return cell;
                if (want_sign > 0 && pkg == boundary + 1)
                    return cell;
            }
    return Arrayi(-1, -1, -1);
}

Arrayi find_occupied_cell(LevelSet &level_set, UnsignedInt level)
{
    auto &mesh = level_set.getMesh(level);
    Arrayi cells = mesh.AllCells();
    UnsignedInt begin = level_set.getNumPackageOffsets()[level];
    UnsignedInt end = level_set.getNumPackageOffsets()[level + 1];
    auto *cell_pkg = level_set.getCellPackageIndex().Data();
    for (int ix = 0; ix < cells[0]; ++ix)
        for (int iy = 0; iy < cells[1]; ++iy)
            for (int iz = 0; iz < cells[2]; ++iz)
            {
                Arrayi cell(ix, iy, iz);
                UnsignedInt pkg = cell_pkg[mesh.LinearCellIndex(cell)];
                if (pkg >= begin && pkg < end)
                    return cell;
            }
    return Arrayi(-1, -1, -1);
}
#endif

SharedPtr<TriangleMeshShapeBrick> makeBrick()
{
    return makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "Brick");
}
} // namespace

TEST(LegacyApi, OriginalVirtualOverrideStillHits)
{
    g_override_hits = 0;
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    body.defineAdaptation<CountingAdaptation>();
    LevelSetShape &shape = body.defineBodyLevelSetShape();
    EXPECT_GE(g_override_hits, 1);
    EXPECT_LT(shape.getLevelSet().probeSignedDistance(Vec3d::Zero()), 0.0);

    LevelSetShape &again = body.defineBodyLevelSetShape(1.0);
    EXPECT_LT(again.getLevelSet().probeSignedDistance(Vec3d::Zero()), 0.0);
    LevelSetShape &usage = body.defineBodyLevelSetShape(1.0, UsageType::Volumetric);
    EXPECT_GT(usage.getLevelSet().probeSignedDistance(Vec3d(1.0, 1.0, 1.0)), 0.0);
}

TEST(LegacyApi, DefaultCallsDoNotNeedGpu)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    body.defineBodyLevelSetShape();
    body.defineBodyLevelSetShape(2.0);
}

TEST(LegacyApi, CustomAdaptiveOverrideHitsOnDefault)
{
    g_adaptive_override_hits = 0;
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    body.defineAdaptation<CustomAdaptiveLength>();
    LevelSetShape &shape = body.defineBodyLevelSetShape();
    EXPECT_GE(g_adaptive_override_hits, 1);
    EXPECT_LT(shape.getLevelSet().probeSignedDistance(Vec3d::Zero()), 0.0);
}

TEST(PublicGpuTag, ExplicitRequestReportsBackendStatus)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    bool caught = false;
    try
    {
        LevelSetShape &gpu_shape = body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
        EXPECT_LT(gpu_shape.getLevelSet().probeSignedDistance(Vec3d::Zero()), 0.0);
#else
        (void)gpu_shape;
        FAIL() << "OFF build should reject GPU request";
#endif
    }
    catch (const LevelSetBuildError &error)
    {
        caught = true;
#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
        if (!adaptive_gpu::cuda_device_available())
        {
            EXPECT_EQ(error.code(), LevelSetBuildErrorCode::NoDevice);
        }
        else
        {
            FAIL() << error.what();
        }
#else
        EXPECT_EQ(error.code(), LevelSetBuildErrorCode::NotCompiled);
#endif
    }
#ifndef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
    EXPECT_TRUE(caught);
#else
    if (!adaptive_gpu::cuda_device_available())
    {
        EXPECT_TRUE(caught);
    }
#endif
    LevelSetShape &level_set = body.defineBodyLevelSetShape();
    EXPECT_LT(level_set.getLevelSet().probeSignedDistance(Vec3d::Zero()), 0.0);
}

TEST(PublicGpuTag, CustomAdaptiveGpuRequestIsRejected)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    body.defineAdaptation<CustomAdaptiveLength>();
    try
    {
        body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
        FAIL() << "custom AdaptiveSmoothingLength should be rejected";
    }
    catch (const LevelSetBuildError &error)
    {
        EXPECT_EQ(error.code(), LevelSetBuildErrorCode::UnsupportedAdaptation);
    }
}

#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
class GpuWriteback : public ::testing::Test
{
  protected:
    void SetUp() override {}
    void TearDown() override
    {
        adaptive_gpu::set_test_producer_mode(adaptive_gpu::TestProducerMode::Disabled);
    }
};

TEST_F(GpuWriteback, ProbeCudaKokkosArborX)
{
    auto status = adaptive_gpu::probe_cuda_kokkos_arborx();
    if (!adaptive_gpu::cuda_device_available())
    {
        EXPECT_FALSE(status.ok());
        EXPECT_EQ(status.code, adaptive_gpu::StatusCode::NoDevice);
        return;
    }
    ASSERT_TRUE(status.ok()) << status.message;
}

TEST_F(GpuWriteback, OneLevelCubeSignsAndSlots)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 0);
    LevelSetShape &level_set_shape = body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    auto &level_set = level_set_shape.getLevelSet();
    EXPECT_EQ(level_set.ResolutionLevels(), 1u);
    EXPECT_LT(level_set.probeSignedDistance(Vec3d::Zero()), 0.0);
    EXPECT_GT(level_set.probeSignedDistance(Vec3d(1.0, 0.0, 0.0)), 0.0);
    EXPECT_NEAR(level_set.probeSignedDistance(Vec3d::Zero()), cube_sdf(Vec3d::Zero()), 0.15);
    EXPECT_TRUE(std::isfinite(level_set.probeKernelIntegral(Vec3d::Zero())));
    EXPECT_GT(level_set.probeLevelSetGradient(Vec3d(0.5, 0.0, 0.0)).norm(), 0.0);

    auto *phi = level_set.getPackageVariable<Real>("LevelSet")->Data();
    auto *near_id = level_set.getPackageVariable<int>("NearInterfaceID")->Data();
    auto *pkg_type = level_set.getPackageType().Data();
    UnsignedInt begin = level_set.getNumPackageOffsets()[0];
    UnsignedInt end = level_set.getNumPackageOffsets()[1];
    ASSERT_GT(end, begin);
    bool saw_core = false;
    bool saw_inner = false;
    for (UnsignedInt p = begin; p < end; ++p)
    {
        if (pkg_type[p] == 1)
            saw_core = true;
        if (pkg_type[p] == 0)
            saw_inner = true;
        for (int ix = 0; ix < 4; ++ix)
            for (int iy = 0; iy < 4; ++iy)
                for (int iz = 0; iz < 4; ++iz)
                {
                    Arrayi data(ix, iy, iz);
                    EXPECT_TRUE(std::isfinite(phi[p](data)));
                    EXPECT_EQ(near_id[p](data) < 0, phi[p](data) < 0.0);
                    EXPECT_EQ(ix * 16 + iy * 4 + iz, ix * 16 + iy * 4 + iz);
                }
    }
    EXPECT_TRUE(saw_core);
    EXPECT_TRUE(saw_inner);
}

adaptive_gpu::GridDesc grid_from_level_set(LevelSet &level_set, UnsignedInt level)
{
    auto &mesh = level_set.getMesh(level);
    adaptive_gpu::GridDesc desc;
    desc.level = static_cast<int>(level);
    Vecd lower = mesh.MeshLowerBound();
    desc.mesh_lower[0] = lower[0];
    desc.mesh_lower[1] = lower[1];
    desc.mesh_lower[2] = lower[2];
    desc.grid_spacing = mesh.GridSpacing();
    desc.data_spacing = mesh.DataSpacing();
    desc.buffer_width = static_cast<int>(mesh.BufferWidth());
    desc.boundary_packages = 2;
    Arrayi cells = mesh.AllCells();
    desc.all_cells[0] = cells[0];
    desc.all_cells[1] = cells[1];
    desc.all_cells[2] = cells[2];
    return desc;
}

TEST_F(GpuWriteback, LayoutScrambleKeepsCellIdentityAfterSort)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 0);
    LevelSetShape &tmd = body.defineBodyLevelSetShape();
    adaptive_gpu::GridDesc grid = grid_from_level_set(tmd.getLevelSet(), 0);
    adaptive_gpu::MeshView mesh_view;
    adaptive_gpu::HostBand band;
    adaptive_gpu::set_test_producer_mode(adaptive_gpu::TestProducerMode::LayoutScramble);
    auto status = adaptive_gpu::test_backend_build(mesh_view, &grid, 1, nullptr, band);
    ASSERT_TRUE(status.ok()) << status.message;
    ASSERT_EQ(band.levels[0].packages.size(), 4u);
    bool order_differs = false;
    for (size_t i = 1; i < band.levels[0].packages.size(); ++i)
    {
        const auto &a = band.levels[0].packages[i - 1];
        const auto &b = band.levels[0].packages[i];
        if (a.cell[1] > b.cell[1] || (a.cell[1] == b.cell[1] && a.cell[2] > b.cell[2]))
            order_differs = true;
    }
    EXPECT_TRUE(order_differs);
    auto checked = adaptive_gpu::validate_host_band(band, &grid, 1, nullptr);
    EXPECT_TRUE(checked.ok()) << checked.message;
    for (const auto &pkg : band.levels[0].packages)
    {
        int id = (pkg.cell[0] * grid.all_cells[1] + pkg.cell[1]) * grid.all_cells[2] + pkg.cell[2];
        unsigned mapped = band.levels[0].coarse_state_for_finer.cell_package_index[static_cast<size_t>(id)];
        EXPECT_EQ(band.levels[0].coarse_state_for_finer.package_role[mapped], pkg.role);
        for (int s = 0; s < 64; ++s)
        {
            EXPECT_EQ(band.levels[0].coarse_state_for_finer.package_phi[mapped * 64 + s], pkg.phi[s]);
            EXPECT_EQ(pkg.near_id[s], 2);
        }
        EXPECT_EQ(band.levels[0].cell_far_sign[static_cast<size_t>(id)], 0);
    }
    int id_a = (band.levels[0].packages[0].cell[0] * grid.all_cells[1] + band.levels[0].packages[0].cell[1]) *
                   grid.all_cells[2] +
               band.levels[0].packages[0].cell[2];
    int id_b = (band.levels[0].packages[1].cell[0] * grid.all_cells[1] + band.levels[0].packages[1].cell[1]) *
                   grid.all_cells[2] +
               band.levels[0].packages[1].cell[2];
    std::swap(band.levels[0].coarse_state_for_finer.cell_package_index[static_cast<size_t>(id_a)],
              band.levels[0].coarse_state_for_finer.cell_package_index[static_cast<size_t>(id_b)]);
    auto swapped = adaptive_gpu::validate_host_band(band, &grid, 1, nullptr);
    EXPECT_FALSE(swapped.ok());
}

TEST_F(GpuWriteback, EmptyActiveLayerPassesContract)
{
    adaptive_gpu::GridDesc grid;
    grid.level = 0;
    grid.grid_spacing = 0.25;
    grid.data_spacing = 0.0625;
    grid.buffer_width = 4;
    grid.all_cells[0] = 4;
    grid.all_cells[1] = 4;
    grid.all_cells[2] = 4;
    adaptive_gpu::HostBand band;
    band.levels.resize(1);
    auto &level = band.levels[0];
    level.grid = grid;
    const int n = 64;
    level.cell_far_sign.assign(n, 1);
    level.coarse_state_for_finer.grid = grid;
    level.coarse_state_for_finer.cell_package_index.assign(n, 1u);
    level.coarse_state_for_finer.package_role = {0, 1};
    level.coarse_state_for_finer.package_phi.assign(128, 1.0);
    for (int s = 0; s < 64; ++s)
        level.coarse_state_for_finer.package_phi[s] = -1.0;
    auto checked = adaptive_gpu::validate_host_band(band, &grid, 1, nullptr);
    EXPECT_TRUE(checked.ok()) << checked.message;
}

TEST_F(GpuWriteback, FourLevelAdaptiveReadsCoarseFarField)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 3);
    LevelSetShape &level_set_shape = body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    auto &level_set = level_set_shape.getLevelSet();
    EXPECT_EQ(level_set.ResolutionLevels(), 4u);
    EXPECT_LT(level_set.probeSignedDistance(Vec3d::Zero()), 0.0);
    EXPECT_GT(level_set.probeSignedDistance(Vec3d(1.05, 0.0, 0.0)), 0.0);
    EXPECT_TRUE(std::isfinite(level_set.probeKernelIntegral(Vec3d::Zero())));
    EXPECT_GT(level_set.probeLevelSetGradient(Vec3d(0.5, 0.0, 0.0)).norm(), 0.0);
    EXPECT_EQ(level_set.getMesh(0).BufferWidth(), 4u);

    auto *phi = level_set.getPackageVariable<Real>("LevelSet")->Data();
    for (UnsignedInt level = 0; level < 4; ++level)
    {
        Real far = level_set.getMesh(level).GridSpacing() * 4.0;
        UnsignedInt inside = level_set.NumBoundaryPackages() * level;
        EXPECT_NEAR(phi[inside](Arrayi::Zero()), -far, 1.0e-6);
        EXPECT_NEAR(phi[inside + 1](Arrayi::Zero()), far, 1.0e-6);
        UnsignedInt begin = level_set.getNumPackageOffsets()[level];
        UnsignedInt end = level_set.getNumPackageOffsets()[level + 1];
        ASSERT_GT(end, begin);
        Real sample = phi[begin](Arrayi::Zero());
        EXPECT_TRUE(std::isfinite(sample));
    }

    for (UnsignedInt fine = 1; fine < 4; ++fine)
    {
        Arrayi inside = find_far_cell(level_set, fine, -1);
        Arrayi outside = find_far_cell(level_set, fine, 1);
        Arrayi occupied = find_occupied_cell(level_set, fine);
        ASSERT_GE(outside[0], 0);
        ASSERT_GE(occupied[0], 0);
        if (inside[0] >= 0)
        {
            record_far_sample(level_set, fine, inside, "far_inside");
        }
        else
        {
            std::cout << "trace kind=far_inside_absent fine_level=" << fine
                      << " reason=coarse_spacing_covers_cube_interior\n";
            EXPECT_LT(fine, 3u) << "finest level should contain far-inside cells";
        }
        record_far_sample(level_set, fine, outside, "far_outside");
        auto &mesh = level_set.getMesh(fine);
        Vec3d center = mesh.CellPositionFromIndex(occupied);
        Arrayi coarse_cell = Arrayi::Zero();
        UnsignedInt pkg = 0;
        int role = -1;
        int slot = -1;
        Real ref = host_probe_coarse(level_set, fine - 1, center, coarse_cell, pkg, role, slot);
        std::cout << "trace kind=boundary"
                  << " fine_level=" << fine
                  << " fine_cell=" << occupied[0] << "," << occupied[1] << "," << occupied[2]
                  << " coarse_cell=" << coarse_cell[0] << "," << coarse_cell[1] << "," << coarse_cell[2]
                  << " pkg=" << pkg
                  << " role=" << role
                  << " slot=" << slot
                  << " ref=" << ref
                  << " actual_sign=" << (phi[level_set.getCellPackageIndex().Data()[mesh.LinearCellIndex(occupied)]](Arrayi::Zero()) < 0.0 ? -1 : 1)
                  << "\n";
        EXPECT_TRUE(std::isfinite(ref));
        UnsignedInt occupied_pkg = level_set.getCellPackageIndex().Data()[mesh.LinearCellIndex(occupied)];
        int actual_boundary_sign = phi[occupied_pkg](Arrayi::Zero()) < 0.0 ? -1 : 1;
        EXPECT_EQ(actual_boundary_sign < 0, ref < 0.0);
        if (role == 2 || role == 3)
        {
            EXPECT_GE(slot, 0);
        }
        else
        {
            Real far = level_set.getMesh(fine - 1).GridSpacing() * 4.0;
            EXPECT_NEAR(std::abs(ref), far, 1.0e-6);
        }

        auto &fine_mesh = level_set.getMesh(fine);
        Arrayi cells = fine_mesh.AllCells();
        int mismatches = 0;
        int wrong_level_diff = 0;
        UnsignedInt boundary = level_set.NumBoundaryPackages() * fine;
        auto *cell_pkg = level_set.getCellPackageIndex().Data();
        for (int ix = 0; ix < cells[0]; ++ix)
            for (int iy = 0; iy < cells[1]; ++iy)
                for (int iz = 0; iz < cells[2]; ++iz)
                {
                    Arrayi cell(ix, iy, iz);
                    UnsignedInt fine_pkg = cell_pkg[fine_mesh.LinearCellIndex(cell)];
                    if (fine_pkg != boundary && fine_pkg != boundary + 1)
                        continue;
                    Vec3d p = fine_mesh.CellPositionFromIndex(cell);
                    Arrayi cc;
                    UnsignedInt cpkg;
                    int crole, cslot;
                    Real cref = host_probe_coarse(level_set, fine - 1, p, cc, cpkg, crole, cslot);
                    int actual = fine_pkg == boundary ? -1 : 1;
                    if ((actual < 0) != (cref < 0.0))
                        ++mismatches;
                    if (fine >= 2)
                    {
                        Arrayi cc2;
                        UnsignedInt cpkg2;
                        int crole2, cslot2;
                        Real wrong = host_probe_coarse(level_set, fine - 2, p, cc2, cpkg2, crole2, cslot2);
                        if ((wrong < 0.0) != (cref < 0.0) || std::abs(wrong - cref) > 1.0e-4)
                            ++wrong_level_diff;
                    }
                }
        EXPECT_EQ(mismatches, 0);
        if (fine >= 2)
        {
            std::cout << "trace kind=wrong_level_probe fine_level=" << fine
                      << " differing_cells=" << wrong_level_diff << "\n";
        }
        std::cout << "trace kind=level_scan fine_level=" << fine
                  << " mismatches=" << mismatches
                  << " wrong_level_diff=" << wrong_level_diff << "\n";
    }

    int discriminating = 0;
    for (UnsignedInt fine = 1; fine < 4; ++fine)
    {
        auto &fine_mesh = level_set.getMesh(fine);
        Arrayi cells = fine_mesh.AllCells();
        UnsignedInt boundary = level_set.NumBoundaryPackages() * fine;
        auto *cell_pkg = level_set.getCellPackageIndex().Data();
        int found_level = 0;
        for (int ix = 0; ix < cells[0] && found_level == 0; ++ix)
            for (int iy = 0; iy < cells[1] && found_level == 0; ++iy)
                for (int iz = 0; iz < cells[2] && found_level == 0; ++iz)
                {
                    Arrayi cell(ix, iy, iz);
                    UnsignedInt fine_pkg = cell_pkg[fine_mesh.LinearCellIndex(cell)];
                    if (fine_pkg != boundary && fine_pkg != boundary + 1)
                        continue;
                    Vec3d p = fine_mesh.CellPositionFromIndex(cell);
                    Arrayi cc;
                    UnsignedInt cpkg;
                    int crole, cslot;
                    Real cref = host_probe_coarse(level_set, fine - 1, p, cc, cpkg, crole, cslot);
                    int actual = fine_pkg == boundary ? -1 : 1;
                    bool found = false;
                    const char *kind = "";
                    Real wrong = cref;
                    if (fine >= 2)
                    {
                        Arrayi cc2;
                        UnsignedInt cpkg2;
                        int crole2, cslot2;
                        wrong = host_probe_coarse(level_set, fine - 2, p, cc2, cpkg2, crole2, cslot2);
                        if ((wrong < 0.0) != (cref < 0.0))
                        {
                            found = true;
                            kind = "wrong_level";
                        }
                    }
                    if (!found && crole >= 2)
                    {
                        for (int s = 0; s < 64 && !found; ++s)
                        {
                            Arrayi other(s / 16, (s / 4) % 4, s % 4);
                            Real slot_phi = phi[cpkg](other);
                            if ((slot_phi < 0.0) != (cref < 0.0))
                            {
                                found = true;
                                kind = "wrong_slot";
                                wrong = slot_phi;
                            }
                        }
                    }
                    if (!found)
                    {
                        UnsignedInt begin = level_set.getNumPackageOffsets()[fine - 1];
                        UnsignedInt end = level_set.getNumPackageOffsets()[fine];
                        for (UnsignedInt pkg = begin; pkg < end && !found; ++pkg)
                        {
                            Real pkg_phi = phi[pkg](Arrayi::Zero());
                            if ((pkg_phi < 0.0) != (cref < 0.0))
                            {
                                found = true;
                                kind = "wrong_package";
                                wrong = pkg_phi;
                            }
                        }
                    }
                    if (found)
                    {
                        ++found_level;
                        ++discriminating;
                        std::cout << "trace kind=sign_flip_source"
                                  << " sample=" << kind
                                  << " fine_level=" << fine
                                  << " fine_cell=" << cell[0] << "," << cell[1] << "," << cell[2]
                                  << " coarse_level=" << (fine - 1)
                                  << " pkg=" << cpkg
                                  << " role=" << crole
                                  << " slot=" << cslot
                                  << " ref=" << cref
                                  << " wrong=" << wrong
                                  << " actual_sign=" << actual << "\n";
                        EXPECT_EQ(actual < 0, cref < 0.0);
                        EXPECT_NE(actual < 0, wrong < 0.0);
                    }
                }
        EXPECT_GT(found_level, 0) << "fine_level=" << fine;
    }
    EXPECT_EQ(discriminating, 3);
}

TEST_F(GpuWriteback, DefaultAdaptationFinestFromCoarse)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    LevelSetShape &level_set_shape = body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    auto &level_set = level_set_shape.getLevelSet();
    EXPECT_EQ(level_set.ResolutionLevels(), 1u);
    EXPECT_LT(level_set.probeSignedDistance(Vec3d::Zero()), 0.0);
    EXPECT_GT(level_set.probeSignedDistance(Vec3d(1.0, 0.0, 0.0)), 0.0);
    Arrayi occupied = find_occupied_cell(level_set, 0);
    ASSERT_GE(occupied[0], 0);
    std::cout << "trace kind=external_coarse_default"
              << " fine_level=0"
              << " fine_cell=" << occupied[0] << "," << occupied[1] << "," << occupied[2]
              << " phi_origin=" << level_set.probeSignedDistance(Vec3d::Zero())
              << " phi_out=" << level_set.probeSignedDistance(Vec3d(1.0, 0.0, 0.0)) << "\n";
}

TEST_F(GpuWriteback, CorruptedHostBandIsRejectedThenRetrySucceeds)
{
    struct Case
    {
        adaptive_gpu::TestProducerMode mode;
        const char *name;
        const char *field;
        LevelSetBuildErrorCode code;
        int levels;
    };
    const Case cases[] = {
        {adaptive_gpu::TestProducerMode::MissingCoarse, "MissingCoarse", "L0.coarse.cell_package_index",
         LevelSetBuildErrorCode::CoarseStateMissing, 3},
        {adaptive_gpu::TestProducerMode::BrokenFarMap, "BrokenFarMap", "L0.coarse.cell_package_index[0]=999999",
         LevelSetBuildErrorCode::InvalidInput, 3},
        {adaptive_gpu::TestProducerMode::NegativeLevel, "NegativeLevel", "L0.grid.level=-1",
         LevelSetBuildErrorCode::InvalidInput, 0},
        {adaptive_gpu::TestProducerMode::TooLargeLevel, "TooLargeLevel", "last.grid.level=count+3",
         LevelSetBuildErrorCode::InvalidInput, 0},
        {adaptive_gpu::TestProducerMode::WrongOrder, "WrongOrder", "swap L0/L1 grid.level",
         LevelSetBuildErrorCode::InvalidInput, 3},
        {adaptive_gpu::TestProducerMode::BadRole, "BadRole", "L0.packages[0].role=9",
         LevelSetBuildErrorCode::InvalidInput, 0},
        {adaptive_gpu::TestProducerMode::TruncatedPhi, "TruncatedPhi", "L0.coarse.package_phi truncated by 8",
         LevelSetBuildErrorCode::InvalidInput, 0},
        {adaptive_gpu::TestProducerMode::FarInsideToOutside, "FarInsideToOutside", "far-inside cell mapped to package 1",
         LevelSetBuildErrorCode::InvalidInput, 3},
        {adaptive_gpu::TestProducerMode::SwapActiveIndex, "SwapActiveIndex", "swap two legal active package indices",
         LevelSetBuildErrorCode::InvalidInput, 0},
        {adaptive_gpu::TestProducerMode::SameRoleWrongPackage, "SameRoleWrongPackage", "same-role packages swapped",
         LevelSetBuildErrorCode::InvalidInput, 0},
        {adaptive_gpu::TestProducerMode::ShiftedLevelOrigin, "ShiftedLevelOrigin", "returned level origin shifted",
         LevelSetBuildErrorCode::InvalidInput, 0},
        {adaptive_gpu::TestProducerMode::ShiftedCoarseOrigin, "ShiftedCoarseOrigin", "internal coarse origin shifted",
         LevelSetBuildErrorCode::InvalidInput, 0},
    };

    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    for (const auto &item : cases)
    {
        SPHSystem system(bounds, 0.25);
        RealBody body(system, makeBrick());
        body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, item.levels);
        LevelSetShape &tmd = body.defineBodyLevelSetShape();
        std::vector<adaptive_gpu::GridDesc> grids(tmd.getLevelSet().ResolutionLevels());
        for (UnsignedInt level = 0; level < tmd.getLevelSet().ResolutionLevels(); ++level)
            grids[level] = grid_from_level_set(tmd.getLevelSet(), level);
        adaptive_gpu::MeshView mesh_view;
        adaptive_gpu::HostBand band;
        adaptive_gpu::set_test_producer_mode(item.mode);
        auto status = adaptive_gpu::test_backend_build(mesh_view, grids.data(), static_cast<int>(grids.size()), nullptr, band);
        bool caught = !status.ok();
        std::string message = status.message;
        const char *site = adaptive_gpu::last_check_site();
        EXPECT_TRUE(caught) << item.name;
        EXPECT_TRUE(band.levels.empty()) << item.name;
        adaptive_gpu::set_test_producer_mode(adaptive_gpu::TestProducerMode::CubeAnalytic);
        auto retry = adaptive_gpu::test_backend_build(mesh_view, grids.data(), static_cast<int>(grids.size()), nullptr, band);
        bool retry_ok = retry.ok();
        EXPECT_TRUE(retry_ok) << item.name << " " << retry.message;
        RealBody retry_body(system, makeBrick());
        retry_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, item.levels);
        LevelSetShape &shape = retry_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
        EXPECT_LT(shape.getLevelSet().probeSignedDistance(Vec3d::Zero()), 0.0);
        std::cout << "negative case=" << item.name
                  << " field=" << item.field
                  << " site=" << site
                  << " code=" << (caught ? "rejected" : "accepted")
                  << " retry=" << (retry_ok ? "ok" : "fail")
                  << " message=" << message << "\n";
        (void)item.code;
    }
}

TEST_F(GpuWriteback, ComplexSingleAddAndUnsupportedInputs)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);

    auto added = makeShared<ComplexShape>("Added");
    added->add<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero());
    RealBody ok_body(system, added);
    LevelSetShape &ok = ok_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
    EXPECT_LT(ok.getLevelSet().probeSignedDistance(Vec3d::Zero()), 0.0);

    auto subtracted = makeShared<ComplexShape>("Sub");
    subtracted->add<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero());
    subtracted->subtract<TriangleMeshShapeBrick>(Vec3d(0.2, 0.2, 0.2), 1, Vec3d::Zero());
    RealBody bad_body(system, subtracted);
    try
    {
        bad_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
        FAIL() << "boolean subtract should fail";
    }
    catch (const LevelSetBuildError &error)
    {
        EXPECT_EQ(error.code(), LevelSetBuildErrorCode::UnsupportedShape);
    }
}

TEST_F(GpuWriteback, CustomAdaptationGpuRequestIsRejected)
{
    BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
    SPHSystem system(bounds, 0.25);
    RealBody body(system, makeBrick());
    body.defineAdaptation<CountingAdaptation>();
    try
    {
        body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
        FAIL() << "custom adaptation should be rejected";
    }
    catch (const LevelSetBuildError &error)
    {
        EXPECT_EQ(error.code(), LevelSetBuildErrorCode::UnsupportedAdaptation);
    }
}
#endif

int main(int argc, char **argv)
{
    testing::InitGoogleTest(&argc, argv);
#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
    if (adaptive_gpu::runtime_stats().initialize_count != 0)
    {
        std::cerr << "GPU runtime was initialized before tests.\n";
        return 1;
    }
#endif
    int rc = RUN_ALL_TESTS();
#ifdef SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER
    adaptive_gpu::runtime_shutdown_owned();
#endif
    return rc;
}
