#ifndef GENERAL_SOLID_DYNAMICS_CK_HPP
#define GENERAL_SOLID_DYNAMICS_CK_HPP

#include "general_solid_dynamics_ck.h"

namespace SPH
{
namespace solid_dynamics
{
//=================================================================================================//
template <class ExecutionPolicy, class EncloserType>
DistributingPointForcesCK::UpdateKernel::UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : number_of_forces_(encloser.number_of_forces_),
      time_to_full_external_force_(encloser.time_to_full_external_force_),
      physical_time_(encloser.sv_physical_time_->DelegatedData(ex_policy)),
      force_prior_(encloser.dv_force_prior_->DelegatedData(ex_policy))
{
    for (int i = 0; i < max_point_forces_; ++i)
    {
        point_forces_[i] = encloser.point_forces_[i];
        sum_of_weight_[i] = encloser.sum_of_weight_[i];
        weight_[i] = i < number_of_forces_ ? encloser.dv_weight_[i]->DelegatedData(ex_policy) : nullptr;
    }
}
//=================================================================================================//
inline void DistributingPointForcesCK::UpdateKernel::update(size_t index_i, Real dt)
{
    Real current_time = *physical_time_;
    force_prior_[index_i] = Vecd::Zero();
    for (int i = 0; i < number_of_forces_; ++i)
    {
        Vecd time_dependent_point_force = current_time < time_to_full_external_force_
                                              ? Vecd(current_time * point_forces_[i] / time_to_full_external_force_)
                                              : point_forces_[i];
        Vecd force = weight_[i][index_i] / (sum_of_weight_[i] + TinyReal) * time_dependent_point_force;
        force_prior_[index_i] += force;
    }
}
//=================================================================================================//
} // namespace solid_dynamics
} // namespace SPH
#endif // GENERAL_SOLID_DYNAMICS_CK_HPP
