#ifndef PARTICLE_DYNAMICS_DISSIPATION_CK_HPP
#define PARTICLE_DYNAMICS_DISSIPATION_CK_HPP

#include "particle_dynamics_dissipation_ck.h"

#include "interaction_ck.hpp"
#include "particle_iterators_ck.h"

namespace SPH
{
//=================================================================================================//
template <class ExecutionPolicy, typename DataType, class InnerRelationType>
DampingPairwiseInnerCK<ExecutionPolicy, DataType, InnerRelationType>::DampingPairwiseInnerCK(
    InnerRelationType &inner_relation, const std::string &name, Real eta, Real c)
    : BaseInteraction(inner_relation), BaseDynamics<void>(),
      cell_linked_list_(DynamicCast<CellLinkedList<SPHAdaptation>>(
          this, DynamicCast<RealBody>(this, this->getSPHBody()).getCellLinkedList())),
      cell_linked_list_mesh_(cell_linked_list_), eta_(eta), c_(c),
      dv_mass_(this->particles_->template getVariableByName<Real>("Mass")),
      dv_data_field_(this->particles_->template getVariableByName<DataType>(name)),
      dv_particle_index_(cell_linked_list_.dvParticleIndex()),
      dv_cell_offset_(cell_linked_list_.dvCellOffset()),
      number_of_colours_(1), kernel_implementation_(*this)
{
    const Arrayi array3s = 3 * Arrayi::Ones();
    number_of_colours_ = array3s.prod();
    for (UnsignedInt k = 0; k != number_of_colours_; ++k)
    {
        const Arrayi split_cell_index = Mesh::transfer1DtoMeshIndex(array3s, k);
        const Arrayi all_cells_k = (cell_linked_list_mesh_.AllCells() - split_cell_index - Arrayi::Ones()) / 3 + Arrayi::Ones();
        number_of_cells_of_colour_.push_back(all_cells_k.prod());
    }
    this->registerComputingKernel(&kernel_implementation_);
}
//=================================================================================================//
template <class ExecutionPolicy, typename DataType, class InnerRelationType>
DampingPairwiseInnerCK<ExecutionPolicy, DataType, InnerRelationType>::ComputingKernel::
    ComputingKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      mesh_(encloser.cell_linked_list_mesh_), eta_(encloser.eta_), c_(encloser.c_),
      Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
      mass_(encloser.dv_mass_->DelegatedData(ex_policy)),
      data_field_(encloser.dv_data_field_->DelegatedData(ex_policy)),
      particle_index_(encloser.dv_particle_index_->DelegatedData(ex_policy)),
      cell_offset_(encloser.dv_cell_offset_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <class ExecutionPolicy, typename DataType, class InnerRelationType>
void DampingPairwiseInnerCK<ExecutionPolicy, DataType, InnerRelationType>::ComputingKernel::
    sweepCell(UnsignedInt colour, UnsignedInt l, bool forward, Real dt)
{
    const Arrayi array3s = 3 * Arrayi::Ones();
    const Arrayi split_cell_index = Mesh::transfer1DtoMeshIndex(array3s, colour);
    const Arrayi all_cells_k = (mesh_.AllCells() - split_cell_index - Arrayi::Ones()) / 3 + Arrayi::Ones();
    const Arrayi cell_index = split_cell_index + 3 * Mesh::transfer1DtoMeshIndex(all_cells_k, l);
    const UnsignedInt linear_index = mesh_.LinearCellIndex(cell_index);
    const UnsignedInt first = cell_offset_[linear_index], last = cell_offset_[linear_index + 1];
    if (forward)
    {
        for (UnsignedInt n = first; n != last; ++n)
            pairwiseUpdate(particle_index_[n], dt);
    }
    else
    {
        for (UnsignedInt n = last; n != first; --n)
            pairwiseUpdate(particle_index_[n - 1], dt);
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename DataType, class InnerRelationType>
void DampingPairwiseInnerCK<ExecutionPolicy, DataType, InnerRelationType>::ComputingKernel::
    pairwiseUpdate(UnsignedInt index_i, Real dt)
{
    Real Vol_i = Vol_[index_i];
    Real capacity_i = c_ * mass_[index_i];
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n) // forward sweep
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Real capacity_j = c_ * mass_[index_j];
        DataType pair_difference = data_field_[index_i] - data_field_[index_j];
        Real parameter_b = eta_ * this->dW_ij(index_i, index_j) * Vol_i * Vol_[index_j] * dt /
                           this->vec_r_ij(index_i, index_j).norm();
        DataType increment = parameter_b * pair_difference /
                             (capacity_i * capacity_j - parameter_b * (capacity_i + capacity_j));
        data_field_[index_i] += increment * capacity_j;
        data_field_[index_j] -= increment * capacity_i;
    }
    for (UnsignedInt n = this->LastNeighbor(index_i); n != this->FirstNeighbor(index_i); --n) // backward sweep
    {
        UnsignedInt index_j = this->neighbor_index_[n - 1];
        Real capacity_j = c_ * mass_[index_j];
        DataType pair_difference = data_field_[index_i] - data_field_[index_j];
        Real parameter_b = eta_ * this->dW_ij(index_i, index_j) * Vol_i * Vol_[index_j] * dt /
                           this->vec_r_ij(index_i, index_j).norm();
        DataType increment = parameter_b * pair_difference /
                             (capacity_i * capacity_j - parameter_b * (capacity_i + capacity_j));
        data_field_[index_i] += increment * capacity_j;
        data_field_[index_j] -= increment * capacity_i;
    }
}
//=================================================================================================//
template <class ExecutionPolicy, typename DataType, class InnerRelationType>
void DampingPairwiseInnerCK<ExecutionPolicy, DataType, InnerRelationType>::exec(Real dt)
{
    ComputingKernel *computing_kernel = kernel_implementation_.getComputingKernel();
    Real half_dt = dt * 0.5;
    for (UnsignedInt m = 0; m != number_of_colours_; ++m) // forward over the colours
    {
        UnsignedInt colour = m;
        particle_for(ExecutionPolicy{}, IndexRange(0, number_of_cells_of_colour_[colour]),
                     [=](size_t l)
                     { computing_kernel->sweepCell(colour, l, true, half_dt); });
    }
    for (UnsignedInt m = 0; m != number_of_colours_; ++m) // backward over the colours
    {
        UnsignedInt colour = number_of_colours_ - 1 - m;
        particle_for(ExecutionPolicy{}, IndexRange(0, number_of_cells_of_colour_[colour]),
                     [=](size_t l)
                     { computing_kernel->sweepCell(colour, l, false, half_dt); });
    }
}
//=================================================================================================//
template <class DampingAlgorithmType>
template <typename... Args>
DampingWithRandomChoiceCK<DampingAlgorithmType>::
    DampingWithRandomChoiceCK(Real random_ratio, unsigned int seed, Args &&...args)
    : DampingAlgorithmType(std::forward<Args>(args)...),
      random_ratio_(random_ratio), generator_(seed), distribution_(0.0, 1.0) {}
//=================================================================================================//
template <class DampingAlgorithmType>
void DampingWithRandomChoiceCK<DampingAlgorithmType>::exec(Real dt)
{
    if (distribution_(generator_) < random_ratio_)
    {
        DampingAlgorithmType::exec(dt / random_ratio_);
    }
}
//=================================================================================================//
} // namespace SPH
#endif // PARTICLE_DYNAMICS_DISSIPATION_CK_HPP
