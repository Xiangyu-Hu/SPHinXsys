#ifndef SURFACE_TENSION_DYNAMICS_HPP
#define SURFACE_TENSION_DYNAMICS_HPP

#include "surface_tension_dynamics.h"

namespace SPH
{
namespace fluid_dynamics
{
//=================================================================================================//
template <typename... Parameters>
SurfaceTensionTimeStepCK::SurfaceTensionTimeStepCK(
    Contact<Parameters...> &single_contact_relation, Real surface_tension_coeff, Real CFL)
    : BaseDynamics<Real>()
{
    StdVec<SPHBody *> contact_bodies = single_contact_relation.getContactBodies();
    if (contact_bodies.size() > 1)
    {
        std::cout << "\n Error: " << type_name<SurfaceTensionTimeStepCK>()
                  << "only works for single contact body!" << std::endl;
        exit(1);
    }
    SPHBody &sph_body = single_contact_relation.getSPHBody();
    Real rho0 = sph_body.getMatterMaterial().ReferenceDensity();
    Real contact_rho0 = contact_bodies[0]->getMatterMaterial().ReferenceDensity();
    Real rho_average = 2.0 * rho0 * contact_rho0 / (rho0 + contact_rho0);
    Real h_min = sph_body.getSPHAdaptation().MinimumSmoothingLength();
    surface_tension_time_step_ = CFL * h_min /
                                 sqrt(2.0 * Pi * surface_tension_coeff / (rho_average * h_min));
}
//=================================================================================================//
template <class BaseInteractionType>
template <class DynamicsIdentifier>
SurfaceTensionBase<BaseInteractionType>::SurfaceTensionBase(
    DynamicsIdentifier &identifier, Real surface_tension_coeff)
    : BaseInteractionType(identifier), surface_tension_coeff_(surface_tension_coeff),
      dv_color_gradient_(this->particles_->template registerStateVariable<Vecd>("ColorGradient")),
      dv_normal_tensor_(this->particles_->template registerStateVariable<Matd>("NormalTensor")),
      dv_surface_stress_(this->particles_->template registerStateVariable<Matd>("SurfaceStress")) {}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
SurfaceStressCK<Contact<KernelCorrectionType, Parameters...>>::SurfaceStressCK(
    Contact<Parameters...> &single_contact_relation, Real surface_tension_coeff)
    : BaseInteraction(single_contact_relation, surface_tension_coeff),
      kernel_correction_(this->particles_)
{
    if (this->contact_particles_.size() > 1)
    {
        std::cout << "\n Error: " << type_name<SurfaceStressForceCK<Contact<KernelCorrectionType, Parameters...>>>()
                  << "only works for single contact body!" << std::endl;
        exit(1);
    }
    Real rho0 = this->sph_body_->getMatterMaterial().ReferenceDensity();
    Real contact_rho0 = this->contact_bodies_[0]->getMatterMaterial().ReferenceDensity();
    contact_fraction_ = rho0 / (rho0 + contact_rho0);
}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
SurfaceStressCK<Contact<KernelCorrectionType, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser, UnsignedInt contact_index)
    : BaseInteraction::InteractKernel(ex_policy, encloser, contact_index),
      correction_(ex_policy, encloser.kernel_correction_),
      surface_tension_coeff_(encloser.surface_tension_coeff_),
      contact_fraction_(encloser.contact_fraction_),
      contact_Vol_(encloser.dv_contact_Vol_[contact_index]->DelegatedData(ex_policy)),
      color_gradient_(encloser.dv_color_gradient_->DelegatedData(ex_policy)),
      normal_tensor_(encloser.dv_normal_tensor_->DelegatedData(ex_policy)),
      surface_stress_(encloser.dv_surface_stress_->DelegatedData(ex_policy))
{
}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
void SurfaceStressCK<Contact<KernelCorrectionType, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    Vecd weighted_color_gradient = Vecd::Zero();
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Real dW_ijV_j = this->dW_ij(index_i, index_j) * contact_Vol_[index_j];
        Vecd e_ij = this->e_ij(index_i, index_j);

        weighted_color_gradient -= 2.0 * contact_fraction_ * dW_ijV_j * e_ij;
    }
    color_gradient_[index_i] = correction_(index_i) * weighted_color_gradient;
    Real color_gradient_norm = color_gradient_[index_i].norm();
    Vecd interface_normal = color_gradient_[index_i] / (color_gradient_norm + Eps);
    normal_tensor_[index_i] = interface_normal * interface_normal.transpose();
    Matd tangential_tensor = Matd::Identity() - normal_tensor_[index_i];
    surface_stress_[index_i] = surface_tension_coeff_ * color_gradient_norm * tangential_tensor;
}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
SurfaceStressForceCK<Inner<WithUpdate, KernelCorrectionType, Parameters...>>::SurfaceStressForceCK(
    Inner<Parameters...> &inner_relation, Real surface_tension_coeff, Real hour_glass_coeff)
    : BaseInteraction(inner_relation, surface_tension_coeff),
      ForcePriorCK(this->particles_, "SurfaceForce"), kernel_correction_(this->particles_),
      hourglass_coeff_(hour_glass_coeff), dv_surface_force_(ForcePriorCK::getCurrentForce()) {}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
SurfaceStressForceCK<Inner<WithUpdate, KernelCorrectionType, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      correction_(ex_policy, encloser.kernel_correction_),
      surface_tension_coeff_(encloser.surface_tension_coeff_),
      hourglass_coeff_(encloser.hourglass_coeff_),
      Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
      color_gradient_(encloser.dv_color_gradient_->DelegatedData(ex_policy)),
      surface_force_(encloser.dv_surface_force_->DelegatedData(ex_policy)),
      normal_tensor_(encloser.dv_normal_tensor_->DelegatedData(ex_policy)),
      surface_stress_(encloser.dv_surface_stress_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
void SurfaceStressForceCK<Inner<WithUpdate, KernelCorrectionType, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    Vecd summation = Vecd::Zero();
    Matd tangential_tensor_i = Matd::Identity() - normal_tensor_[index_i];
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Real dW_ijV_j = this->dW_ij(index_i, index_j) * Vol_[index_j];
        Vecd e_ij = this->e_ij(index_i, index_j);
        Vecd r_ij = this->vec_r_ij(index_i, index_j);

        Matd tangential_tensor_ave = 0.5 * (tangential_tensor_i + Matd::Identity() - normal_tensor_[index_j]);
        Vecd color_gradient_average = 0.5 * (color_gradient_[index_i] + color_gradient_[index_j]); // note the plus sign
        Matd color_diff_tensor = color_gradient_average * r_ij.transpose();
        Matd mismatch = Matd::Zero() - color_diff_tensor * color_diff_tensor / (color_diff_tensor.norm() + Eps);
        Matd hourglass_correction = hourglass_coeff_ * surface_tension_coeff_ * tangential_tensor_ave * mismatch / (r_ij.norm() + Eps);
        Matd stress_sum = correction_(index_j) * surface_stress_[index_i] + correction_(index_i) * surface_stress_[index_j];
        summation += (stress_sum + hourglass_correction) * e_ij * dW_ijV_j;
    }
    surface_force_[index_i] = Vol_[index_i] * summation;
}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
SurfaceStressForceCK<Contact<KernelCorrectionType, Parameters...>>::SurfaceStressForceCK(
    Contact<Parameters...> &single_contact_relation, Real surface_tension_coeff, Real hour_glass_coeff)
    : BaseInteraction(single_contact_relation, surface_tension_coeff),
      kernel_correction_(this->particles_), hourglass_coeff_(hour_glass_coeff),
      dv_surface_force_(this->particles_->template getVariableByName<Vecd>("SurfaceForce")),
      single_contact_particles_(this->contact_particles_.front()),
      contact_kernel_correction_(single_contact_particles_)
{
    if (this->contact_particles_.size() > 1)
    {
        std::cout << "\n Error: " << type_name<SurfaceStressForceCK<Contact<KernelCorrectionType, Parameters...>>>()
                  << "only works for single contact body!" << std::endl;
        exit(1);
    }

    SPHBody *single_contact_body = this->contact_bodies_.front();
    Real rho0 = this->sph_body_->getMatterMaterial().ReferenceDensity();
    Real contact_rho0 = single_contact_body->getMatterMaterial().ReferenceDensity();
    contact_fraction_ = rho0 / (rho0 + contact_rho0);
    dv_contact_color_gradient_ = single_contact_particles_->template registerStateVariable<Vecd>("ColorGradient");
    dv_contact_normal_tensor_ = single_contact_particles_->template registerStateVariable<Matd>("NormalTensor");
    dv_contact_surface_stress_ = single_contact_particles_->template registerStateVariable<Matd>("SurfaceStress");
}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
SurfaceStressForceCK<Contact<KernelCorrectionType, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser, UnsignedInt contact_index)
    : BaseInteraction::InteractKernel(ex_policy, encloser, contact_index),
      correction_(ex_policy, encloser.kernel_correction_),
      contact_correction_(ex_policy, encloser.contact_kernel_correction_),
      surface_tension_coeff_(encloser.surface_tension_coeff_),
      hourglass_coeff_(encloser.hourglass_coeff_),
      contact_fraction_(encloser.contact_fraction_),
      Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
      contact_Vol_(encloser.dv_contact_Vol_[contact_index]->DelegatedData(ex_policy)),
      color_gradient_(encloser.dv_color_gradient_->DelegatedData(ex_policy)),
      contact_color_gradient_(encloser.dv_contact_color_gradient_->DelegatedData(ex_policy)),
      normal_tensor_(encloser.dv_normal_tensor_->DelegatedData(ex_policy)),
      contact_normal_tensor_(encloser.dv_contact_normal_tensor_->DelegatedData(ex_policy)),
      surface_stress_(encloser.dv_surface_stress_->DelegatedData(ex_policy)),
      contact_surface_stress_(encloser.dv_contact_surface_stress_->DelegatedData(ex_policy)),
      surface_force_(encloser.dv_surface_force_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename KernelCorrectionType, typename... Parameters>
void SurfaceStressForceCK<Contact<KernelCorrectionType, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    Vecd summation = Vecd::Zero();
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Real dW_ijV_j = this->dW_ij(index_i, index_j) * contact_Vol_[index_j];
        Vecd e_ij = this->e_ij(index_i, index_j);
        Vecd r_ij = this->vec_r_ij(index_i, index_j);

        Matd interfacial_normal_tensor_ave = 0.5 * (normal_tensor_[index_i] + contact_normal_tensor_[index_j]);
        Vecd color_gradient_average = 0.5 * (color_gradient_[index_i] - contact_color_gradient_[index_j]); // note the minus sign
        Matd color_diff_tensor = color_gradient_average * r_ij.transpose();
        Matd mismatch = Matd::Identity() - color_diff_tensor * color_diff_tensor / (color_diff_tensor.norm() + Eps);
        Matd hourglass_correction = -4.0 * contact_fraction_ * (1.0 - contact_fraction_) * hourglass_coeff_ *
                                    interfacial_normal_tensor_ave * mismatch * surface_tension_coeff_ / (r_ij.norm() + Eps);
        Matd stress_sum = (1.0 - contact_fraction_) * contact_correction_(index_j) * surface_stress_[index_i] +
                          contact_fraction_ * correction_(index_i) * contact_surface_stress_[index_j];
        summation += (stress_sum + hourglass_correction) * e_ij * dW_ijV_j;
    }
    surface_force_[index_i] += Vol_[index_i] * summation;
}
//=================================================================================================//
} // namespace fluid_dynamics
} // namespace SPH
#endif // SURFACE_TENSION_DYNAMICS_HPP