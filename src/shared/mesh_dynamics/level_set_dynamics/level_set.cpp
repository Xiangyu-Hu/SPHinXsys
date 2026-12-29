#include "level_set.hpp"

#include "adaptation.h"
#include "base_geometry.h"
#include "base_kernel.h"
#include "level_set_build_dispatch.h"
#include "level_set_initialization.hpp"
#include "mesh_data_package_sort.h"

#include <unordered_map>

namespace SPH
{
//=================================================================================================//
LevelSet::LevelSet(
    BoundingBoxd tentative_bounds, SparseMeshField<4> *coarse_data,
    Shape &shape, const SPHAdaptation &sph_adaptation, Real refinement)
    : SparseMeshField<4>(
          "LevelSet_" + shape.Name(), 1, tentative_bounds,
          coarse_data->getFinestMesh().GridSpacing() * 0.5, 4, 2),
      shape_(shape), refinement_(refinement), ca_global_h_ratio_(nullptr)
{
    StdVec<Real> global_h_ratio_vec;
    Real data_spacing = coarse_data->getFinestMesh().DataSpacing() * 0.5;
    Real global_h_ratio = sph_adaptation.ReferenceSpacing() / data_spacing / refinement;
    Real smoothing_length = sph_adaptation.ReferenceSmoothingLength() / global_h_ratio;
    global_h_ratio_vec.push_back(global_h_ratio);
    neighbor_method_set_.push_back(
        neighbor_method_keeper_.template createPtr<Neighbor<SPHAdaptation, SPHAdaptation>>(
            sph_adaptation.getKernelPtr(), smoothing_length, data_spacing));

    initializeLevel(0, coarse_data, coarse_data->ResolutionLevels() - 1);
    ca_global_h_ratio_ = createUniqueQuantity<Real, ConstantArray>("GlobalHRatio", global_h_ratio_vec);
}
//=================================================================================================//
LevelSet::LevelSet(
    BoundingBoxd tentative_bounds, SparseMeshField<4> *coarse_data,
    Shape &shape, const SPHAdaptation &sph_adaptation, Real refinement,
    const LevelSetBuildRequest &request)
    : SparseMeshField<4>(
          "LevelSet_" + shape.Name(), 1, tentative_bounds,
          coarse_data->getFinestMesh().GridSpacing() * 0.5, 4, 2),
      shape_(shape), refinement_(refinement), ca_global_h_ratio_(nullptr)
{
    StdVec<Real> global_h_ratio_vec;
    Real data_spacing = coarse_data->getFinestMesh().DataSpacing() * 0.5;
    Real global_h_ratio = sph_adaptation.ReferenceSpacing() / data_spacing / refinement;
    Real smoothing_length = sph_adaptation.ReferenceSmoothingLength() / global_h_ratio;
    global_h_ratio_vec.push_back(global_h_ratio);
    neighbor_method_set_.push_back(
        neighbor_method_keeper_.template createPtr<Neighbor<SPHAdaptation, SPHAdaptation>>(
            sph_adaptation.getKernelPtr(), smoothing_length, data_spacing));

    if (request.kind == LevelSetBuildKind::Default)
    {
        initializeLevel(0, coarse_data, coarse_data->ResolutionLevels() - 1);
    }
    else
    {
        std::vector<LevelGridDesc> levels;
        collectLevelGridDescs(*this, levels);
        HostCoarseLevelView coarse_view =
            extractCoarseLevelView(*coarse_data, coarse_data->ResolutionLevels() - 1);
        HostLevelSetBand band = buildAdaptiveGpuLevelSetBand(shape, levels, &coarse_view);
        initializeFromHostBand(band);
    }
    ca_global_h_ratio_ = createUniqueQuantity<Real, ConstantArray>("GlobalHRatio", global_h_ratio_vec);
}
//=================================================================================================//
LevelSet::LevelSet(
    BoundingBoxd tentative_bounds, Real data_spacing,
    size_t total_levels, Shape &shape, const SPHAdaptation &sph_adaptation, Real refinement)
    : SparseMeshField<4>(
          "LevelSet_" + shape.Name(), total_levels, tentative_bounds,
          data_spacing * Real(4), 4, 2),
      shape_(shape), refinement_(refinement), ca_global_h_ratio_(nullptr)
{
    StdVec<Real> global_h_ratio_vec;
    Real global_h_ratio = sph_adaptation.ReferenceSpacing() / data_spacing / refinement;
    Real smoothing_length = sph_adaptation.ReferenceSmoothingLength() / global_h_ratio;
    global_h_ratio_vec.push_back(global_h_ratio);
    neighbor_method_set_.push_back(
        neighbor_method_keeper_.template createPtr<Neighbor<SPHAdaptation, SPHAdaptation>>(
            sph_adaptation.getKernelPtr(), smoothing_length, data_spacing));

    initializeLevel(0);
    for (size_t level = 1; level < resolution_levels_; ++level)
    {
        data_spacing *= 0.5;     // Halve the data spacing
        global_h_ratio *= 2;     // Double the ratio
        smoothing_length *= 0.5; // Halve the smoothing length
        global_h_ratio_vec.push_back(global_h_ratio);
        neighbor_method_set_.push_back(
            neighbor_method_keeper_.template createPtr<Neighbor<SPHAdaptation, SPHAdaptation>>(
                sph_adaptation.getKernelPtr(), smoothing_length, data_spacing));

        initializeLevel(level, this, level - 1);
    }
    ca_global_h_ratio_ = createUniqueQuantity<Real, ConstantArray>("GlobalHRatio", global_h_ratio_vec);
}
//=================================================================================================//
LevelSet::LevelSet(
    BoundingBoxd tentative_bounds, Real data_spacing,
    size_t total_levels, Shape &shape, const SPHAdaptation &sph_adaptation, Real refinement,
    const LevelSetBuildRequest &request)
    : SparseMeshField<4>(
          "LevelSet_" + shape.Name(), total_levels, tentative_bounds,
          data_spacing * Real(4), 4, 2),
      shape_(shape), refinement_(refinement), ca_global_h_ratio_(nullptr)
{
    StdVec<Real> global_h_ratio_vec;
    Real global_h_ratio = sph_adaptation.ReferenceSpacing() / data_spacing / refinement;
    Real smoothing_length = sph_adaptation.ReferenceSmoothingLength() / global_h_ratio;
    global_h_ratio_vec.push_back(global_h_ratio);
    neighbor_method_set_.push_back(
        neighbor_method_keeper_.template createPtr<Neighbor<SPHAdaptation, SPHAdaptation>>(
            sph_adaptation.getKernelPtr(), smoothing_length, data_spacing));

    for (size_t level = 1; level < resolution_levels_; ++level)
    {
        data_spacing *= 0.5;
        global_h_ratio *= 2;
        smoothing_length *= 0.5;
        global_h_ratio_vec.push_back(global_h_ratio);
        neighbor_method_set_.push_back(
            neighbor_method_keeper_.template createPtr<Neighbor<SPHAdaptation, SPHAdaptation>>(
                sph_adaptation.getKernelPtr(), smoothing_length, data_spacing));
    }

    if (request.kind == LevelSetBuildKind::Default)
    {
        initializeLevel(0);
        for (size_t level = 1; level < resolution_levels_; ++level)
        {
            initializeLevel(level, this, level - 1);
        }
    }
    else
    {
        std::vector<LevelGridDesc> levels;
        collectLevelGridDescs(*this, levels);
        HostLevelSetBand band = buildAdaptiveGpuLevelSetBand(shape, levels, nullptr);
        initializeFromHostBand(band);
    }
    ca_global_h_ratio_ = createUniqueQuantity<Real, ConstantArray>("GlobalHRatio", global_h_ratio_vec);
}
//=================================================================================================//
void LevelSet::initializeLevel(
    UnsignedInt level, SparseMeshField<4> *coarse_data, UnsignedInt coarse_level)
{
    if (level == 0)
    {
        MeshAllDynamics<execution::ParallelPolicy, InitialCellTagging>
            initial_cell_tagging(*this, shape_);
        initial_cell_tagging.exec();
    }
    else
    {
        MeshAllDynamics<execution::ParallelPolicy, InitialCellTaggingFromCoarse>
            initial_cell_tagging_from_coarse(*this, level, *coarse_data, coarse_level, shape_);
        initial_cell_tagging_from_coarse.exec();
    }

    MeshAllDynamics<execution::ParallelPolicy, InnerCellTagging> tag_a_cell_is_inner_package(*this, level);
    tag_a_cell_is_inner_package.exec();
    organizeOccupiedPackages(level);
    PackageSort<execution::ParallelPolicy> pkg_sort(*this, level);
    pkg_sort.exec();

    /* All initializations in `FinishPackageDatas` are achieved on CPU. */
    FinishPackageDatas finish_data_packages(*this, level, shape_);
    finish_data_packages.exec();
}
//=================================================================================================//
void LevelSet::initializeFromHostBand(const HostLevelSetBand &band)
{
    std::vector<LevelGridDesc> levels;
    collectLevelGridDescs(*this, levels);
    validateHostLevelSetBand(band, levels);
    for (UnsignedInt level = 0; level < resolution_levels_; ++level)
    {
        initializeLevelFromHost(level, band.levels[level]);
    }
}
//=================================================================================================//
void LevelSet::initializeLevelFromHost(UnsignedInt level, const HostLevelResult &host_level)
{
#if SPH_NDIM != 3
    (void)level;
    (void)host_level;
    throw LevelSetBuildError(LevelSetBuildErrorCode::UnsupportedShape,
                             "Adaptive GPU Level Set writeback requires a 3D build.");
#else
    auto &mesh = getMesh(level);
    auto *cell_pkg = getCellPackageIndex().Data();
    auto &occupied = getOccupiedPackageDatas();
    CellVariable<int> *contain_var = nullptr;
    if (level == 0)
    {
        contain_var = registerCellVariable<int>(
            "CellContainID",
            [&](UnsignedInt)
            { return 2; });
        addCellVariableToWrite<int>("CellContainID");
    }
    else
    {
        contain_var = getCellVariable<int>("CellContainID");
    }
    auto *contain = contain_var->Data();
    UnsignedInt boundary_offset = NumBoundaryPackages() * level;
    Arrayi cells = mesh.AllCells();
    int nx = cells[0];
    int ny = cells[1];
    int nz = cells[2];

    std::unordered_map<int, const HostActivePackage *> by_cell;
    for (const auto &pkg : host_level.packages)
    {
        int id = (pkg.cell[0] * ny + pkg.cell[1]) * nz + pkg.cell[2];
        by_cell[id] = &pkg;
    }

    for (int ix = 0; ix < nx; ++ix)
        for (int iy = 0; iy < ny; ++iy)
            for (int iz = 0; iz < nz; ++iz)
            {
                Arrayi cell_index;
                cell_index[0] = ix;
                cell_index[1] = iy;
                cell_index[2] = iz;
                UnsignedInt linear = mesh.LinearCellIndex(cell_index);
                int id = (ix * ny + iy) * nz + iz;
                auto found = by_cell.find(id);
                if (found != by_cell.end())
                {
                    cell_pkg[linear] = MaxUnsignedInt;
                    occupied.push_back(std::make_pair(
                        linear, found->second->role == HostPackageRole::Core ? 1 : 0));
                    contain[linear] = 2;
                }
                else
                {
                    int far_sign = host_level.cell_far_sign[static_cast<size_t>(id)];
                    cell_pkg[linear] = far_sign < 0 ? boundary_offset : boundary_offset + 1;
                    contain[linear] = far_sign < 0 ? -1 : 1;
                }
            }

    organizeOccupiedPackages(level);
    PackageSort<execution::ParallelPolicy> pkg_sort(*this, level);
    pkg_sort.exec();

    auto *phi_var = registerPackageVariable<Real>("LevelSet");
    auto *grad_var = registerPackageVariable<Vecd>("LevelSetGradient");
    auto *near_var = registerPackageVariable<int>("NearInterfaceID");
    addPackageVariableToWrite<Real>("LevelSet");
    Real far_field_distance = mesh.GridSpacing() * Real(mesh.BufferWidth());
    setBoundaryData(phi_var, level, [&](UnsignedInt k)
                    { return SparseMeshField<4>::PackageVariableData<Real>::Constant(k == 0 ? -far_field_distance : far_field_distance); });
    setBoundaryData(near_var, level, [&](UnsignedInt k)
                    { return SparseMeshField<4>::PackageVariableData<int>::Constant(k == 0 ? -2 : 2); });
    setBoundaryData(grad_var, level, [&](UnsignedInt)
                    { return SparseMeshField<4>::PackageVariableData<Vecd>::Constant(Vecd::Ones()); });

    auto *phi = phi_var->Data();
    auto *near_id = near_var->Data();
    auto *pkg_cells = getPackage1DCellIndex().Data();
    UnsignedInt begin = getNumPackageOffsets()[level];
    UnsignedInt end = getNumPackageOffsets()[level + 1];
    for (UnsignedInt p = begin; p < end; ++p)
    {
        Arrayi cell_index = mesh.DimensionalCellIndex(pkg_cells[p]);
        int id = (cell_index[0] * ny + cell_index[1]) * nz + cell_index[2];
        auto found = by_cell.find(id);
        if (found == by_cell.end())
        {
            throw LevelSetBuildError(LevelSetBuildErrorCode::BuildFailed,
                                     "Sorted package cell is missing from the host band.");
        }
        const HostActivePackage &src = *found->second;
        for (int dx = 0; dx < 4; ++dx)
            for (int dy = 0; dy < 4; ++dy)
                for (int dz = 0; dz < 4; ++dz)
                {
                    Arrayi data(dx, dy, dz);
                    int slot = dx * 16 + dy * 4 + dz;
                    phi[p](data) = src.phi[slot];
                    near_id[p](data) = src.near_id[slot];
                }
    }

    MeshInnerDynamics<execution::ParallelPolicy, NearInterfaceCellTagging>
        near_interface_cell_tagging(*this, level);
    near_interface_cell_tagging.exec();
    SingleVariable<UnsignedInt> count_modified("CountModifiedCell", 1);
    MeshAllDynamics<execution::ParallelPolicy, CellContainDiffusion>
        cell_contain_diffusion(*this, level, count_modified);
    while (count_modified.getValue() > 0)
    {
        count_modified.setValue(0);
        cell_contain_diffusion.exec();
    }
    MeshInnerDynamics<execution::ParallelPolicy, InitializeCellNeighborhood>
        initialize_cell_neighborhood(*this, level);
    initialize_cell_neighborhood.exec();
#endif
}
//=================================================================================================//
void LevelSet::cleanInterface(UnsignedInt repeat_times)
{
    DynamicCast<RepeatTimes>(this, *clean_interface_keeper_.get())(repeat_times);
    clean_interface_keeper_->exec();
    sync_mesh_variables_to_probe_();
}
//=============================================================================================//
void LevelSet::correctTopology()
{
    correct_topology_keeper_->exec();
    sync_mesh_variables_to_probe_();
}
//=============================================================================================//
Real LevelSet::probeSignedDistance(const Vecd &position)
{
    return (*probe_signed_distance_)(position);
}
//=============================================================================================//
Vecd LevelSet::probeNormalDirection(const Vecd &position)
{
    return (*probe_level_set_gradient_)(position).normalized();
}
//=============================================================================================//
Vecd LevelSet::probeLevelSetGradient(const Vecd &position)
{
    return (*probe_level_set_gradient_)(position);
}
//=================================================================================================//
Real LevelSet::probeKernelIntegral(const Vecd &position, Real h_ratio)
{
    return (*probe_kernel_integral_)(position, h_ratio);
}
//=================================================================================================//
Vecd LevelSet::probeKernelGradientIntegral(const Vecd &position, Real h_ratio)
{
    return (*probe_kernel_gradient_integral_)(position, h_ratio);
}
//=================================================================================================//
Matd LevelSet::probeKernelSecondGradientIntegral(const Vecd &position, Real h_ratio)
{
    return (*probe_kernel_second_gradient_integral_)(position, h_ratio);
}
//=================================================================================================//
void LevelSet::writeMeshFieldToPlt(const std::string &partial_file_name, size_t sequence)
{
    sync_mesh_variables_to_write_();
    SparseMeshField<4>::writeMeshFieldToPlt(partial_file_name, sequence);
}
//=============================================================================================//
} // namespace SPH
