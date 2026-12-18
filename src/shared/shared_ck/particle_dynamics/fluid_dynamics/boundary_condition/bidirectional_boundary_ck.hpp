#ifndef BIDIRECTIONAL_BOUNDARY_CK_HPP
#define BIDIRECTIONAL_BOUNDARY_CK_HPP

#include "bidirectional_boundary_ck.h"

#include "complex_geometry.h"
#include "particle_method_container.h"

namespace SPH
{
namespace fluid_dynamics
{
//=================================================================================================//
template <class ExecutionPolicy, class EncloserType>
BufferIndicationCK::UpdateKernel::
    UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : oriented_box_(encloser.sv_oriented_box_->DelegatedData(ex_policy)),
      pos_(encloser.dv_pos_->DelegatedData(ex_policy)),
      buffer_mask_(ex_policy, encloser.particle_group_manager_, encloser.buffer_indication_) {}
//=================================================================================================//
inline void BufferIndicationCK::UpdateKernel::update(size_t index_i, Real dt)
{
    if (oriented_box_->checkContain(pos_[index_i]))
    {
        buffer_mask_.add(index_i);
    }
}
//=================================================================================================//
template <class ConditionType>
template <typename... Args>
BufferInflowInjectionCK<ConditionType>::
    BufferInflowInjectionCK(OrientedBoxByCell &oriented_box_part, Args &&...args)
    : BaseLocalDynamics<OrientedBoxByCell>(oriented_box_part),
      fluid_(DynamicCast<FluidType>(this, sph_body_->getMatterMaterial())),
      condition_method_(this->particles_, std::forward<Args>(args)...),
      sv_oriented_box_(oriented_box_part.svOrientedBox()),
      sv_total_real_particles_(this->particles_->svTotalRealParticles()),
      spawn_real_particle_method_(this->particles_),
      dv_pos_(this->particles_->template getVariableByName<Vecd>("Position")),
      particle_group_manager_(particles_->getParticleGroupManager()),
      buffer_indication_(particle_group_manager_.getGroupMask(oriented_box_part.PartIDName())),
      sv_physical_time_(this->sph_system_->template getSystemVariableByName<Real>("PhysicalTime")),
      dv_p_(this->particles_->template getVariableByName<Real>("Pressure")),
      dv_rho_(this->particles_->template getVariableByName<Real>("Density")),
      upper_bound_fringe_(0.5 * this->sph_body_->getSPHBodyResolutionRef())
{
    particles_->checkEnoughReserve();
}
//=================================================================================================//
template <class ConditionType>
template <class ExecutionPolicy, class EncloserType>
BufferInflowInjectionCK<ConditionType>::
    UpdateKernel::UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : eos_(ex_policy, encloser.fluid_), condition_(ex_policy, encloser.condition_method_),
      oriented_box_(encloser.sv_oriented_box_->DelegatedData(ex_policy)),
      total_real_particles_(encloser.sv_total_real_particles_->DelegatedData(ex_policy)),
      spawn_real_particle_(ex_policy, encloser.spawn_real_particle_method_),
      pos_(encloser.dv_pos_->DelegatedData(ex_policy)),
      buffer_mask_(ex_policy, encloser.particle_group_manager_, encloser.buffer_indication_),
      physical_time_(encloser.sv_physical_time_->DelegatedData(ex_policy)),
      p_(encloser.dv_p_->DelegatedData(ex_policy)),
      rho_(encloser.dv_rho_->DelegatedData(ex_policy)),
      upper_bound_fringe_(encloser.upper_bound_fringe_) {}
//=================================================================================================//
template <class ConditionType>
void BufferInflowInjectionCK<ConditionType>::UpdateKernel::update(size_t index_i, Real dt)
{
    if (!oriented_box_->checkInBounds(pos_[index_i]))
    {
        if (oriented_box_->checkUpperBound(pos_[index_i], upper_bound_fringe_) &&
            buffer_mask_.check(index_i) && index_i < *total_real_particles_)
        {
            UnsignedInt new_particle_index = spawn_real_particle_(index_i);
            buffer_mask_.remove(new_particle_index);
            pos_[index_i] = oriented_box_->getUpperPeriodic(pos_[index_i]);
            p_[index_i] = condition_.getPressure(p_[index_i], *physical_time_);
            rho_[index_i] = eos_.DensityFromPressure(index_i, p_[index_i]);
        }
    }
}
//=================================================================================================//
template <class ExecutionPolicy, class EncloserType>
BufferOutflowIndication::UpdateKernel::
    UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : oriented_box_(encloser.sv_oriented_box_->DelegatedData(ex_policy)),
      pos_(encloser.dv_pos_->DelegatedData(ex_policy)),
      life_status_mask_(ex_policy, encloser.particle_group_manager_, encloser.life_status_),
      buffer_mask_(ex_policy, encloser.particle_group_manager_, encloser.buffer_indication_),
      total_real_particles_(encloser.sv_total_real_particles_->DelegatedData(ex_policy)) {}
//=================================================================================================//
inline bool BufferOutflowIndication::UpdateKernel::isDeletable(size_t index_i) const
{
    return buffer_mask_.check(index_i) && oriented_box_->checkLowerBound(pos_[index_i]);
}
//=================================================================================================//
inline void BufferOutflowIndication::UpdateKernel::update(size_t index_i, Real dt)
{
    if (!oriented_box_->checkInBounds(pos_[index_i]))
    {
        if (isDeletable(index_i) && index_i < *total_real_particles_)
        {
            life_status_mask_.add(index_i); // mark as to delete but will not delete immediately
        }
    }
}
//=================================================================================================//
template <class ExecutionPolicy, class EncloserType>
OutflowParticleDeletion::UpdateKernel::
    UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : remove_real_particle_(ex_policy, encloser.remove_real_particle_method_),
      life_status_mask_(ex_policy, encloser.particle_group_manager_, encloser.life_status_) {}
//=================================================================================================//
inline void OutflowParticleDeletion::UpdateKernel::update(UnsignedInt index_i, Real dt)
{
    if (life_status_mask_.check(index_i)) // to delete
    {
        remove_real_particle_(index_i);
    }
}
//=================================================================================================//
template <class KernelCorrectionType, typename ConditionType>
template <typename... Args>
PressureVelocityCondition<KernelCorrectionType, ConditionType>::
    PressureVelocityCondition(OrientedBoxByCell &oriented_box_part, Args &&...args)
    : BaseLocalDynamics<OrientedBoxByCell>(oriented_box_part),
      BaseStateCondition(this->particles_),
      sv_oriented_box_(oriented_box_part.svOrientedBox()),
      kernel_correction_method_(this->particles_),
      condition_method_(this->particles_, std::forward<Args>(args)...),
      sv_physical_time_(this->sph_system_->template getSystemVariableByName<Real>("PhysicalTime")),
      dv_kernel_gradient_integral_(this->particles_->template getVariableByName<Vecd>("KernelGradientIntegral")) {}
//=================================================================================================//
template <class KernelCorrectionType, typename ConditionType>
template <class ExecutionPolicy, class EncloserType>
PressureVelocityCondition<KernelCorrectionType, ConditionType>::UpdateKernel::
    UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseStateCondition::ComputingKernel(ex_policy, encloser),
      oriented_box_(encloser.sv_oriented_box_->DelegatedData(ex_policy)),
      correction_kernel_(ex_policy, encloser.kernel_correction_method_),
      condition_(ex_policy, encloser.condition_method_),
      physical_time_(encloser.sv_physical_time_->DelegatedData(ex_policy)),
      kernel_gradient_integral_(encloser.dv_kernel_gradient_integral_->DelegatedData(ex_policy)),
      axis_(oriented_box_->ReferenceAxis()), transform_(&oriented_box_->getTransform()) {}
//=================================================================================================//
template <class KernelCorrectionType, typename ConditionType>
void PressureVelocityCondition<KernelCorrectionType, ConditionType>::
    UpdateKernel::update(size_t index_i, Real dt)
{
    if (oriented_box_->checkContain(pos_[index_i]))
    {
        Vecd corrected_residual = correction_kernel_(index_i) * kernel_gradient_integral_[index_i];
        vel_[index_i] -= dt * condition_.getPressure(p_[index_i], *physical_time_) /
                         rho_[index_i] * corrected_residual;

        Vecd frame_velocity = Vecd::Zero();
        frame_velocity[axis_] = transform_->xformBaseVecToFrame(vel_[index_i])[axis_];
        Vecd frame_position = transform_->shiftBaseStationToFrame(pos_[index_i]);
        frame_velocity[axis_] = condition_.getAxisVelocity(frame_position, frame_velocity[axis_], *physical_time_);
        vel_[index_i] = transform_->xformFrameVecToBase(frame_velocity);
    }
}
//=================================================================================================//
template <typename ExecutionPolicy, class KernelCorrectionType, class ConditionType>
template <typename... Args>
BidirectionalBoundaryCK<ExecutionPolicy, KernelCorrectionType, ConditionType>::
    BidirectionalBoundaryCK(OrientedBoxByCell &oriented_box_part, Args &&...args)
    : AbstractBidirectionalBoundary(), tag_buffer_particles_(oriented_box_part),
      boundary_condition_(oriented_box_part, std::forward<Args>(args)...),
      inflow_injection_(oriented_box_part, std::forward<Args>(args)...),
      outflow_indication_(oriented_box_part) {}
//=================================================================================================//
} // namespace fluid_dynamics
} // namespace SPH
#endif // BIDIRECTIONAL_BOUNDARY_CK_HPP
