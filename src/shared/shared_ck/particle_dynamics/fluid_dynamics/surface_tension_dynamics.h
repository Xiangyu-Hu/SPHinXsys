/* ------------------------------------------------------------------------- *
 *                                SPHinXsys                                  *
 * ------------------------------------------------------------------------- *
 * SPDX-License-Identifier: Apache-2.0
 * ------------------------------------------------------------------------- */
/**
 * @file surface_tension_dynamics.h
 * @brief Here, we define the algorithm classes for computing surface tension forces in fluids.
 * @details TBD.
 * @author	Xiangyu Hu
 */
#ifndef SURFACE_TENSION_DYNAMICS_H
#define SURFACE_TENSION_DYNAMICS_H

#include "base_fluid_dynamics.h"
#include "force_prior_ck.h"
#include "interaction_ck.hpp"
#include "kernel_correction_ck.hpp"

namespace SPH
{
namespace fluid_dynamics
{
class SurfaceTensionTimeStepCK : public BaseDynamics<Real>
{
  public:
    template <typename... Parameters>
    SurfaceTensionTimeStepCK(Contact<Parameters...> &single_contact_relation, Real surface_tension_coeff, Real CFL = 0.6);
    virtual ~SurfaceTensionTimeStepCK() {};

    virtual Real exec(Real dt = 0.0) override { return surface_tension_time_step_; };

  protected:
    Real surface_tension_time_step_;
};

template <typename BaseInteractionType>
class SurfaceTensionBase : public BaseInteractionType
{
  public:
    template <class DynamicsIdentifier>
    explicit SurfaceTensionBase(DynamicsIdentifier &identifier, Real surface_tension_coeff);
    virtual ~SurfaceTensionBase() {};

  protected:
    Real surface_tension_coeff_;
    DiscreteVariable<Vecd> *dv_color_gradient_;
    DiscreteVariable<Matd> *dv_normal_tensor_, *dv_surface_stress_;
};

template <typename...>
class SurfaceStressCK;

template <typename KernelCorrectionType, typename... Parameters>
class SurfaceStressCK<Contact<KernelCorrectionType, Parameters...>>
    : public SurfaceTensionBase<Interaction<Contact<Parameters...>>>
{
    using CorrectionKernel = typename KernelCorrectionType::ComputingKernel;
    using BaseInteraction = SurfaceTensionBase<Interaction<Contact<Parameters...>>>;

  public:
    explicit SurfaceStressCK(Contact<Parameters...> &single_contact_relation, Real surface_tension_coeff);
    virtual ~SurfaceStressCK() {};

    class InteractKernel : public BaseInteraction::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser, UnsignedInt contact_index);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        CorrectionKernel correction_;
        Real surface_tension_coeff_;
        Real contact_fraction_;
        Real *contact_Vol_;
        Vecd *color_gradient_;
        Matd *normal_tensor_, *surface_stress_;
    };

  protected:
    KernelCorrectionType kernel_correction_;
    Real contact_fraction_;
};

template <typename...>
class SurfaceStressForceCK;

template <typename KernelCorrectionType, typename... Parameters>
class SurfaceStressForceCK<Inner<WithUpdate, KernelCorrectionType, Parameters...>>
    : public SurfaceTensionBase<Interaction<Inner<Parameters...>>>, public ForcePriorCK
{
    using CorrectionKernel = typename KernelCorrectionType::ComputingKernel;
    using BaseInteraction = SurfaceTensionBase<Interaction<Inner<Parameters...>>>;

  public:
    SurfaceStressForceCK(Inner<Parameters...> &inner_relation, Real surface_tension_coeff, Real hourglass_coeff = 4.5);
    virtual ~SurfaceStressForceCK() {};

    class InteractKernel : public BaseInteraction::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        CorrectionKernel correction_;
        Real surface_tension_coeff_;
        Real hourglass_coeff_;
        Real *Vol_;
        Vecd *color_gradient_, *surface_force_;
        Matd *normal_tensor_, *surface_stress_;
    };

  protected:
    KernelCorrectionType kernel_correction_;
    Real hourglass_coeff_;
    DiscreteVariable<Vecd> *dv_surface_force_;
};

template <typename KernelCorrectionType, typename... Parameters>
class SurfaceStressForceCK<Contact<KernelCorrectionType, Parameters...>>
    : public SurfaceTensionBase<Interaction<Contact<Parameters...>>>
{
    using CorrectionKernel = typename KernelCorrectionType::ComputingKernel;
    using BaseInteraction = SurfaceTensionBase<Interaction<Contact<Parameters...>>>;

  public:
    SurfaceStressForceCK(Contact<Parameters...> &single_contact_relation, Real surface_tension_coeff, Real hourglass_coeff = 4.5);
    virtual ~SurfaceStressForceCK() {};

    class InteractKernel : public BaseInteraction::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser, UnsignedInt contact_index);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        CorrectionKernel correction_, contact_correction_;
        Real surface_tension_coeff_, hourglass_coeff_, contact_fraction_;
        Real *Vol_, *contact_Vol_;
        Vecd *color_gradient_, *contact_color_gradient_; // contact color gradient in opposite direction
        Matd *normal_tensor_, *contact_normal_tensor_;
        Matd *surface_stress_, *contact_surface_stress_;
        Vecd *surface_force_;
    };

  protected:
    KernelCorrectionType kernel_correction_;
    Real hourglass_coeff_;
    DiscreteVariable<Vecd> *dv_surface_force_;
    BaseParticles *single_contact_particles_;
    KernelCorrectionType contact_kernel_correction_;
    Real contact_fraction_;
    DiscreteVariable<Vecd> *dv_contact_color_gradient_;
    DiscreteVariable<Matd> *dv_contact_normal_tensor_, *dv_contact_surface_stress_;
};
} // namespace fluid_dynamics
} // namespace SPH
#endif // SURFACE_TENSION_DYNAMICS_H