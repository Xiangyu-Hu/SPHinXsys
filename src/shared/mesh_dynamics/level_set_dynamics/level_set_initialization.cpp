#include "level_set_initialization.hpp"

namespace SPH
{
//=================================================================================================//
InitialCellTagging::InitialCellTagging(SparseMeshField<4> &data_mesh, Shape &shape)
    : BaseMeshLocalDynamics(data_mesh, 0), shape_(shape),
      occupied_data_pkgs_(data_mesh.getOccupiedPackageDatas()),
      mcv_cell_pkg_index_(data_mesh.getCellPackageIndex()),
      mcv_cell_contain_id_(*data_mesh.registerCellVariable<int>(
          "CellContainID", // default value is 2, indicating not near interface
          [&](UnsignedInt index)
          { return 2; })) // the value is not touched in this class
{
    data_mesh.addCellVariableToWrite<int>("CellContainID");
}
//=================================================================================================//
void InitialCellTagging::UpdateKernel::update(const Arrayi &cell_index)
{
    UnsignedInt index_1d = index_handler_.LinearCellIndex(cell_index);
    cell_pkg_index_[index_1d] = 1;  // outside far field by default
    cell_contain_id_[index_1d] = 2; // default value is 2, indicating not near interface
    Vecd cell_position = index_handler_.CellPositionFromIndex(cell_index);
    CoarseCellCandidates *candidates = shape_->coarseCellCandidates();
    const bool is_core = candidates != nullptr
                             ? candidates->isCoarseCore(cell_index)
                             : ABS(shape_->findSignedDistance(cell_position)) < grid_spacing_;
    if (is_core)
    {
        cell_pkg_index_[index_1d] = MaxUnsignedInt;                  // indicate initially tagged temporarily
        occupied_data_pkgs_->push_back(std::make_pair(index_1d, 1)); // core package
    }
}
//=================================================================================================//
InitialCellTaggingFromCoarse::InitialCellTaggingFromCoarse(
    SparseMeshField<4> &data_mesh, UnsignedInt resolution_level,
    SparseMeshField<4> &coarse_mesh, UnsignedInt coarse_resolution_level, Shape &shape)
    : BaseMeshLocalDynamics(data_mesh, resolution_level),
      coarse_mesh_(coarse_mesh), coarse_resolution_level_(coarse_resolution_level), shape_(shape),
      occupied_data_pkgs_(data_mesh.getOccupiedPackageDatas()),
      boundary_pkg_index_offset_(data_mesh.NumBoundaryPackages() * resolution_level),
      mcv_cell_pkg_index_(data_mesh.getCellPackageIndex()),
      mcv_cell_contain_id_(*data_mesh.registerCellVariable<int>(
          "CellContainID", // default value is 2, indicating not near interface
          [&](UnsignedInt index)
          { return 2; })),
      mcv_cell_pkg_index_coarse_(coarse_mesh.getCellPackageIndex()),
      dv_pkg_type_coarse_(coarse_mesh.getPackageType())
{
    data_mesh.addCellVariableToWrite<int>("CellContainID");
}
//=================================================================================================//
void InitialCellTaggingFromCoarse::UpdateKernel::update(const Arrayi &cell_index)
{
    Vecd cell_position = index_handler_.CellPositionFromIndex(cell_index);
    Real phi = probe_coarse_phi_(coarse_index_handler_, cell_position);
    UnsignedInt index_1d = index_handler_.LinearCellIndex(cell_index);
    cell_pkg_index_[index_1d] = phi < 0.0 ? boundary_pkg_index_offset_ : boundary_pkg_index_offset_ + 1;
    cell_contain_id_[index_1d] = 2;
    if (ABS(phi) > far_field_distance_)
    {
        cell_contain_id_[index_1d] = phi < 0.0 ? -1 : 1;
    }

    if (coarse_index_handler_.isWithinPackageType(1, cell_pkg_index_coarse_, pkg_type_coarse_, cell_position))
    {
        CoarseCellCandidates *candidates = shape_->coarseCellCandidates();
        Real distance = 0.0;
        if (center_ready_)
        {
            UnsignedInt local = index_handler_.transferMeshIndexTo1D(index_handler_.AllCells(), cell_index);
            distance = center_phi_[local];
        }
        else if (candidates != nullptr)
        {
            distance = candidates->signedDistance(cell_position);
        }
        else
        {
            distance = shape_->findSignedDistance(cell_position);
        }
        if (ABS(distance) < grid_spacing_)
        {
            cell_pkg_index_[index_1d] = MaxUnsignedInt;                  // indicate initially tagged temporarily
            occupied_data_pkgs_->push_back(std::make_pair(index_1d, 1)); // core package
        }
    }
}
//=================================================================================================//
InnerCellTagging::InnerCellTagging(SparseMeshField<4> &data_mesh, UnsignedInt resolution_level)
    : BaseMeshLocalDynamics(data_mesh, resolution_level),
      occupied_data_pkgs_(data_mesh.getOccupiedPackageDatas()),
      mcv_cell_pkg_index_(data_mesh.getCellPackageIndex()) {}
//=================================================================================================//
void InnerCellTagging::UpdateKernel::update(const Arrayi &cell_index)
{
    if (isNearInitiallyTagged(cell_index) && !isInitiallyTagged(cell_index))
    {
        UnsignedInt index_1d = index_handler_.LinearCellIndex(cell_index);
        occupied_data_pkgs_->push_back(std::make_pair(index_1d, 0)); // inner package
    }
}
//=============================================================================================//
bool InnerCellTagging::UpdateKernel::isInitiallyTagged(const Arrayi &cell_index)
{
    UnsignedInt index_1d = index_handler_.LinearCellIndex(cell_index);
    return cell_pkg_index_[index_1d] == MaxUnsignedInt;
}
//=============================================================================================//
bool InnerCellTagging::UpdateKernel::isNearInitiallyTagged(const Arrayi &cell_index)
{
    return mesh_any_of(
        Arrayi::Zero().max(cell_index - Arrayi::Ones()),
        index_handler_.AllCells().min(cell_index + 2 * Arrayi::Ones()),
        [&](const Arrayi &index)
        {
            return isInitiallyTagged(index);
        });
}
//=================================================================================================//
InitializeCellNeighborhood::InitializeCellNeighborhood(
    SparseMeshField<4> &data_mesh, UnsignedInt resolution_level)
    : BaseMeshLocalDynamics(data_mesh, resolution_level),
      dv_pkg_1d_cell_index_(data_mesh.getPackage1DCellIndex()),
      dv_cell_neighborhood_(data_mesh.getCellNeighborhood()),
      mcv_cell_pkg_index_(data_mesh.getCellPackageIndex())
{
    UnsignedInt boundary_pkg_index_offset = data_mesh.NumBoundaryPackages() * resolution_level;
    data_mesh.setBoundaryData(
        &dv_cell_neighborhood_, resolution_level,
        [&](UnsignedInt k)
        { return CellNeighborhood::Constant(boundary_pkg_index_offset + k); });
}
//=============================================================================================//
void InitializeCellNeighborhood::UpdateKernel::update(const UnsignedInt &package_index)
{
    CellNeighborhood &current = cell_neighborhood_[package_index];
    Arrayi cell_index = index_handler_.DimensionalCellIndex(pkg_1d_cell_index_[package_index]);
    mesh_for_each(
        -Arrayi::Ones(), Arrayi::Ones() * 2,
        [&](const Arrayi &index)
        {
            current(index + Arrayi::Ones()) =
                index_handler_.PackageIndexFromCellIndex(cell_pkg_index_, cell_index + index);
        });
}
//=============================================================================================//
InitializeBasicPackageData::InitializeBasicPackageData(
    SparseMeshField<4> &data_mesh, UnsignedInt resolution_level, Shape &shape)
    : BaseMeshLocalDynamics(data_mesh, resolution_level), shape_(shape),
      dv_pkg_1d_cell_index_(data_mesh.getPackage1DCellIndex()),
      pmv_phi_(*data_mesh.registerPackageVariable<Real>("LevelSet")),
      pmv_phi_gradient_(*data_mesh.registerPackageVariable<Vecd>("LevelSetGradient")),
      pmv_near_interface_id_(*data_mesh.registerPackageVariable<int>("NearInterfaceID"))
{
    Real far_field_distance = index_handler_.GridSpacing() * (Real)index_handler_.BufferWidth();
    data_mesh.addPackageVariableToWrite<Real>("LevelSet");
    data_mesh.setBoundaryData(&pmv_phi_, resolution_level, [&](UnsignedInt k)
                              { Real phi = k == 0 ? -far_field_distance : far_field_distance; 
                                return PackageVariableData<Real>::Constant(phi); });
    data_mesh.setBoundaryData(&pmv_near_interface_id_, resolution_level, [&](UnsignedInt k)
                              { return PackageVariableData<int>::Constant(k == 0 ? -2 : 2); });
    data_mesh.setBoundaryData(&pmv_phi_gradient_, resolution_level, [&](UnsignedInt k)
                              { return PackageVariableData<Vecd>::Constant(Vecd::Ones()); });
}
//=============================================================================================//
void InitialCellTaggingFromCoarse::setupDynamics(Real dt)
{
    (void)dt;
    center_ready_ = false;
    center_phi_.clear();
    CoarseCellCandidates *candidates = shape_.coarseCellCandidates();
    if (candidates == nullptr || !candidates->prefersBatch())
    {
        return;
    }
    IndexHandler &coarse_mesh = coarse_mesh_.getMesh(coarse_resolution_level_);
    UnsignedInt *cell_pkg_index_coarse = mcv_cell_pkg_index_coarse_.DelegatedData(execution::SequencedPolicy{});
    int *pkg_type_coarse = dv_pkg_type_coarse_.DelegatedData(execution::SequencedPolicy{});
    StdVec<Vecd> points;
    StdVec<UnsignedInt> locals;
    mesh_for_each(Arrayi::Zero(), index_handler_.AllCells(),
                  [&](const Arrayi &cell_index)
                  {
                      Vecd position = index_handler_.CellPositionFromIndex(cell_index);
                      if (!coarse_mesh.isWithinPackageType(1, cell_pkg_index_coarse, pkg_type_coarse, position))
                      {
                          return;
                      }
                      points.push_back(position);
                      locals.push_back(index_handler_.transferMeshIndexTo1D(index_handler_.AllCells(), cell_index));
                  });
    StdVec<Real> values(points.size());
    if (!points.empty())
    {
        candidates->queryCenters(points.data(), values.data(), points.size());
    }
    center_phi_.assign(index_handler_.NumberOfCells(), 0.0);
    for (size_t index = 0; index < locals.size(); ++index)
    {
        center_phi_[locals[index]] = values[index];
    }
    center_ready_ = true;
}
//=================================================================================================//
void InitializeBasicPackageData::setupDynamics(Real dt)
{
    (void)dt;
    batch_written_ = false;
    CoarseCellCandidates *candidates = shape_.coarseCellCandidates();
    if (candidates == nullptr || !candidates->prefersBatch())
    {
        return;
    }
    UnsignedInt start = data_mesh_.getNumPackageOffsets()[resolution_level_];
    UnsignedInt end = data_mesh_.getNumPackageOffsets()[resolution_level_ + 1];
    UnsignedInt *pkg_cell = dv_pkg_1d_cell_index_.DelegatedData(execution::SequencedPolicy{});
    PackageVariableData<Real> *phi = pmv_phi_.DelegatedData(execution::SequencedPolicy{});
    PackageVariableData<int> *near_interface_id =
        pmv_near_interface_id_.DelegatedData(execution::SequencedPolicy{});
    StdVec<Vecd> points;
    points.reserve(static_cast<size_t>(end - start) * static_cast<size_t>(pkg_size * pkg_size * pkg_size));
    for (UnsignedInt package_index = start; package_index != end; ++package_index)
    {
        Arrayi cell_index = index_handler_.DimensionalCellIndex(pkg_cell[package_index]);
        mesh_for_each(Arrayi::Zero(), Arrayi::Constant(pkg_size),
                      [&](const Arrayi &data_index)
                      { points.push_back(index_handler_.DataPositionFromIndex(cell_index, data_index)); });
    }
    StdVec<Real> values(points.size());
    if (!points.empty())
    {
        candidates->queryBatch(points.data(), values.data(), points.size());
    }
    size_t cursor = 0;
    for (UnsignedInt package_index = start; package_index != end; ++package_index)
    {
        auto &phi_package = phi[package_index];
        auto &near_package = near_interface_id[package_index];
        mesh_for_each(Arrayi::Zero(), Arrayi::Constant(pkg_size),
                      [&](const Arrayi &data_index)
                      {
                          phi_package(data_index) = values[cursor];
                          near_package(data_index) = values[cursor] < 0.0 ? -2 : 2;
                          ++cursor;
                      });
    }
    batch_written_ = true;
}
//=============================================================================================//
void InitializeBasicPackageData::UpdateKernel::update(const UnsignedInt &package_index)
{
    if (batch_written_)
    {
        return;
    }
    auto &phi = phi_[package_index];
    auto &near_interface_id = near_interface_id_[package_index];
    Arrayi cell_index = index_handler_.DimensionalCellIndex(pkg_1d_cell_index_[package_index]);
    CoarseCellCandidates *candidates = shape_->coarseCellCandidates();
    mesh_for_each(Arrayi::Zero(), Arrayi::Constant(pkg_size),
                  [&](const Arrayi &data_index)
                  {
                      Vecd position = index_handler_.DataPositionFromIndex(cell_index, data_index);
                      phi(data_index) = candidates != nullptr ? candidates->signedDistance(position)
                                                              : shape_->findSignedDistance(position);
                      near_interface_id(data_index) = phi(data_index) < 0.0 ? -2 : 2;
                  });
}
//=============================================================================================//
NearInterfaceCellTagging::NearInterfaceCellTagging(
    SparseMeshField<4> &data_mesh, UnsignedInt resolution_level)
    : BaseMeshLocalDynamics(data_mesh, resolution_level),
      dv_pkg_1d_cell_index_(data_mesh.getPackage1DCellIndex()),
      mcv_cell_contain_id_(*data_mesh.getCellVariable<int>("CellContainID")),
      pmv_phi_(*data_mesh.getPackageVariable<Real>("LevelSet")) {}
//=============================================================================================//
CellContainDiffusion::CellContainDiffusion(
    SparseMeshField<4> &data_mesh, UnsignedInt resolution_level,
    SingleVariable<UnsignedInt> &sv_count_modified)
    : BaseMeshLocalDynamics(data_mesh, resolution_level),
      boundary_pkg_index_offset_(data_mesh.NumBoundaryPackages() * resolution_level),
      mcv_cell_contain_id_(*data_mesh.getCellVariable<int>("CellContainID")),
      mcv_cell_package_index_(data_mesh.getCellPackageIndex()),
      sv_count_modified_(sv_count_modified) {}
//=============================================================================================//
FinishPackageDatas::FinishPackageDatas(
    SparseMeshField<4> &mesh_data, UnsignedInt resolution_level, Shape &shape)
    : BaseDynamics<void>(), mesh_data_(mesh_data), resolution_level_(resolution_level), shape_(shape),
      initialize_cell_neighborhood{mesh_data_, resolution_level_},
      initialize_basic_data_for_a_package{mesh_data_, resolution_level_, shape_},
      near_interface_cell_tagging{mesh_data_, resolution_level_},
      cell_contain_diffusion{mesh_data_, resolution_level_, sv_count_modified_} {}
//=============================================================================================//
void FinishPackageDatas::exec(Real dt)
{
    initialize_basic_data_for_a_package.exec();

    near_interface_cell_tagging.exec();
    while (sv_count_modified_.getValue() > 0)
    {
        sv_count_modified_.setValue(0);
        cell_contain_diffusion.exec();
    }

    initialize_cell_neighborhood.exec();
}
//=================================================================================================//
} // namespace SPH
