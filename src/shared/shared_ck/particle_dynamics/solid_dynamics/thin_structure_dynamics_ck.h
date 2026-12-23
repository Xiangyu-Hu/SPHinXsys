/* ------------------------------------------------------------------------- *
 *                                SPHinXsys                                  *
 * ------------------------------------------------------------------------- *
 * SPHinXsys (pronunciation: s'finksis) is an acronym from Smoothed Particle *
 * Hydrodynamics for industrial compleX systems. It provides C++ APIs for    *
 * physical accurate simulation and aims to model coupled industrial dynamic *
 * systems including fluid, solid, multi-body dynamics and beyond with SPH   *
 * (smoothed particle hydrodynamics), a meshless computational method using  *
 * particle discretization.                                                  *
 *                                                                           *
 * SPHinXsys is partially funded by German Research Foundation               *
 * (Deutsche Forschungsgemeinschaft) DFG HU1527/6-1, HU1527/10-1,            *
 *  HU1527/12-1 and HU1527/12-4.                                             *
 *                                                                           *
 * Portions copyright (c) 2017-2025 Technical University of Munich and       *
 * the authors' affiliations.                                                *
 *                                                                           *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may   *
 * not use this file except in compliance with the License. You may obtain a *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.        *
 *                                                                           *
 * ------------------------------------------------------------------------- */
/**
 * @file 	thin_structure_dynamics_ck.h
 * @brief 	Shell dynamics with computing kernels.
 * @author	Pruthvik Arasikere Mallikarjuna and Xiangyu Hu
 */

#ifndef THIN_STRUCTURE_DYNAMICS_CK_H
#define THIN_STRUCTURE_DYNAMICS_CK_H

#include "base_local_dynamics.h"
#include "elastic_solid.h"
#include "interaction_ck.hpp"
#include "thin_structure_math.h"

namespace SPH
{
namespace thin_structure_dynamics
{
/** Local pseudo normal before rotation. local_pseudo_n_0 is a dynamically initialized global
 * and cannot be read in a device kernel. */
template <class VecType>
inline VecType localPseudoNormalCK();
template <>
inline Vec2d localPseudoNormalCK<Vec2d>() { return Vec2d(0.0, 1.0); }
template <>
inline Vec3d localPseudoNormalCK<Vec3d>() { return Vec3d(0.0, 0.0, 1.0); }

/**
 * @class ShellAcousticTimeStepCK
 * @brief Time step size of shell dynamics.
 */
class ShellAcousticTimeStepCK : public LocalDynamicsReduce<ReduceMin<Real>>
{
  public:
    explicit ShellAcousticTimeStepCK(SPHBody &sph_body, Real CFL = 0.6);
    virtual ~ShellAcousticTimeStepCK() {};

    class FinishDynamics
    {
      public:
        using OutputType = Real;
        FinishDynamics(ShellAcousticTimeStepCK &encloser) {};
        Real Result(Real reduced_value) { return reduced_value; };
    };

    class ReduceKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ReduceKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        Real reduce(size_t index_i, Real dt = 0.0);

      protected:
        Real CFL_, rho0_, E0_, nu_, c0_, smoothing_length_;
        Vecd *vel_, *force_, *angular_vel_, *dangular_vel_dt_, *force_prior_;
        Real *thickness_, *mass_;
    };

  protected:
    Real CFL_, rho0_, E0_, nu_, c0_, smoothing_length_;
    DiscreteVariable<Vecd> *dv_vel_, *dv_force_, *dv_angular_vel_, *dv_dangular_vel_dt_, *dv_force_prior_;
    DiscreteVariable<Real> *dv_thickness_, *dv_mass_;
};

template <typename...>
class ShellCorrectConfigurationCK;

/**
 * @class ShellCorrectConfigurationCK
 * @brief Correction matrix of the initial shell configuration.
 */
template <typename... Parameters>
class ShellCorrectConfigurationCK<Inner<Parameters...>>
    : public Interaction<Inner<Parameters...>>
{
    using BaseInteraction = Interaction<Inner<Parameters...>>;

  public:
    explicit ShellCorrectConfigurationCK(Inner<Parameters...> &inner_relation);
    virtual ~ShellCorrectConfigurationCK() {};

    class InteractKernel : public BaseInteraction::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        Real *Vol_;
        Matd *transformation_matrix0_;
        Matd *B_;
    };

  protected:
    DiscreteVariable<Matd> *dv_transformation_matrix0_;
    DiscreteVariable<Matd> *dv_B_;
};

/**
 * @class BaseShellRelaxationCK
 * @brief Variables of shell relaxation.
 */
class BaseShellRelaxationCK
{
  public:
    explicit BaseShellRelaxationCK(BaseParticles *particles);
    virtual ~BaseShellRelaxationCK() {};

  protected:
    DiscreteVariable<Real> *dv_thickness_, *dv_mass_;
    DiscreteVariable<Vecd> *dv_pos_, *dv_vel_, *dv_force_, *dv_force_prior_;
    DiscreteVariable<Vecd> *dv_n0_, *dv_pseudo_n_, *dv_dpseudo_n_dt_, *dv_dpseudo_n_d2t_,
        *dv_rotation_, *dv_angular_vel_, *dv_dangular_vel_dt_;
    DiscreteVariable<Matd> *dv_transformation_matrix0_;
    DiscreteVariable<Matd> *dv_F_, *dv_dF_dt_, *dv_F_bending_, *dv_dF_bending_dt_;
};

template <typename...>
class ShellStressRelaxationFirstHalfCK;

/**
 * @class ShellStressRelaxationFirstHalfCK
 * @brief First half of the shell stress relaxation by Verlet time stepping.
 * The Cauchy stress is the linear one of LinearElasticSolid, as for SaintVenantKirchhoffSolid on CPU.
 */
template <typename... Parameters>
class ShellStressRelaxationFirstHalfCK<Inner<OneLevel, Parameters...>>
    : public Interaction<Inner<Parameters...>>, public BaseShellRelaxationCK
{
    using BaseInteraction = Interaction<Inner<Parameters...>>;

  public:
    explicit ShellStressRelaxationFirstHalfCK(Inner<Parameters...> &inner_relation,
                                              int number_of_gaussian_points = 3, bool hourglass_control = false,
                                              Real hourglass_control_factor = 0.002);
    virtual ~ShellStressRelaxationFirstHalfCK() {};

    class InitializeKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InitializeKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void initialize(size_t index_i, Real dt = 0.0);

      protected:
        LinearElasticSolid::ConstituteKernel constitute_;
        Real rho0_, E0_;
        Real smoothing_length_;
        Real shear_correction_factor_;
        int number_of_gaussian_points_;
        Real gaussian_point_[5];
        Real gaussian_weight_[5];

        Real *thickness_, *rho_;
        Vecd *pos_, *vel_, *rotation_, *angular_vel_, *pseudo_n_;
        Matd *transformation_matrix0_, *F_, *dF_dt_, *F_bending_, *dF_bending_dt_;
        Matd *global_F_, *global_F_bending_;
        Matd *global_stress_, *global_moment_, *mid_surface_cauchy_stress_;
        Vecd *global_shear_stress_;
    };

    class InteractKernel : public BaseInteraction::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        Real inv_rho0_, G0_, hourglass_control_factor_;
        bool hourglass_control_;
        Vecd zero_;
        Real *Vol_, *mass_, *thickness_;
        Vecd *pos_, *n0_, *pseudo_n_, *rotation_, *angular_vel_;
        Vecd *force_, *dpseudo_n_d2t_, *dangular_vel_dt_, *global_shear_stress_;
        Matd *transformation_matrix0_, *global_stress_, *global_moment_, *global_F_, *global_F_bending_;
    };

    class UpdateKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void update(size_t index_i, Real dt = 0.0);

      protected:
        Real *mass_;
        Vecd *vel_, *force_, *force_prior_, *angular_vel_, *dangular_vel_dt_;
    };

  protected:
    LinearElasticSolid &material_;
    Real rho0_, E0_, G0_;
    Real smoothing_length_;
    const Real shear_correction_factor_ = 5.0 / 6.0;
    Real hourglass_control_factor_;
    bool hourglass_control_;
    int number_of_gaussian_points_;
    Real gaussian_point_[5];
    Real gaussian_weight_[5];
    DiscreteVariable<Real> *dv_rho_;
    DiscreteVariable<Matd> *dv_global_F_, *dv_global_F_bending_;
    DiscreteVariable<Matd> *dv_global_stress_, *dv_global_moment_, *dv_mid_surface_cauchy_stress_;
    DiscreteVariable<Vecd> *dv_global_shear_stress_;
};

template <typename...>
class ShellStressRelaxationSecondHalfCK;

/**
 * @class ShellStressRelaxationSecondHalfCK
 * @brief Second half of the shell stress relaxation by Verlet time stepping.
 */
template <typename... Parameters>
class ShellStressRelaxationSecondHalfCK<Inner<OneLevel, Parameters...>>
    : public Interaction<Inner<Parameters...>>, public BaseShellRelaxationCK
{
    using BaseInteraction = Interaction<Inner<Parameters...>>;

  public:
    explicit ShellStressRelaxationSecondHalfCK(Inner<Parameters...> &inner_relation);
    virtual ~ShellStressRelaxationSecondHalfCK() {};

    class InitializeKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InitializeKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void initialize(size_t index_i, Real dt = 0.0);

      protected:
        Vecd *pos_, *vel_, *rotation_, *angular_vel_, *dpseudo_n_dt_, *pseudo_n_;
        Matd *transformation_matrix0_;
    };

    class InteractKernel : public BaseInteraction::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        Real *Vol_;
        Vecd *vel_, *dpseudo_n_dt_;
        Matd *transformation_matrix0_, *B_, *dF_dt_, *dF_bending_dt_;
    };

    class UpdateKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void update(size_t index_i, Real dt = 0.0);

      protected:
        Matd *F_, *dF_dt_, *F_bending_, *dF_bending_dt_;
    };

  protected:
    DiscreteVariable<Matd> *dv_B_;
};

} // namespace thin_structure_dynamics
} // namespace SPH
#endif // THIN_STRUCTURE_DYNAMICS_CK_H
