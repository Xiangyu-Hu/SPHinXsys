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
 * @file 	fluid_boundary_state.h
 * @brief 	tbd
 * @author	Xiangyu Hu
 */

#ifndef FLUID_BOUNDARY_STATE_H
#define FLUID_BOUNDARY_STATE_H

#include "base_particles.hpp"
#include "data_type.h"
#include "weakly_compressible_fluid.h"
namespace SPH
{

class BaseStateCondition
{
  public:
    BaseStateCondition(BaseParticles *particles);

    class ComputingKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ComputingKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);

      protected:
        Vecd *pos_, *vel_;
        Real *p_, *rho_;
    };

  protected:
    DiscreteVariable<Vecd> *dv_pos_, *dv_vel_;
    DiscreteVariable<Real> *dv_p_, *dv_rho_;
};

/**
 * The conditions used by the bidirectional boundary have two layers.
 * The outer class is constructed on host from the particles (followed by its own parameters)
 * and may hold single or discrete variables.
 * The inner ComputingKernel is constructed from the outer one with the execution policy
 * when the computing begins, so that it can hold the delegated data of these variables.
 */
template <class FluidType>
class PressurePrescribed
{
  public:
    typedef FluidType Fluid;
    PressurePrescribed(BaseParticles *particles, Real target_pressure)
        : target_pressure_(target_pressure) {};

    class ComputingKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ComputingKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : target_pressure_(encloser.target_pressure_){};
        Real getPressure(const Real &input_pressure, Real time) { return target_pressure_; };
        Real getAxisVelocity(const Vecd &input_position, const Real &input_axis_velocity, Real time)
        {
            return input_axis_velocity;
        };

      protected:
        Real target_pressure_;
    };

  protected:
    Real target_pressure_;
};

template <class FluidType>
class VelocityPrescribed
{
  public:
    typedef FluidType Fluid;
    VelocityPrescribed(BaseParticles *particles) {};

    class ComputingKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ComputingKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser) {};
        Real getPressure(const Real &input_pressure, Real time) { return input_pressure; };
        // Real getAxisVelocity(const Vecd &input_position, const Real &input_axis_velocity, Real time)
        // to be implemented in the computing kernel of derived class
    };
};

struct ConstantInflowSpeed
{
    Real speed_;
    ConstantInflowSpeed(Real speed) : speed_(speed) {};

    Real getAxisVelocity(const Vecd &, const Real &, Real)
    {
        return speed_;
    };
};

struct StartupToConstantInflowSpeed
{
    Real speed_, startup_time_;

    StartupToConstantInflowSpeed(Real speed, Real startup_time)
        : speed_(speed), startup_time_(startup_time) {};
    Real getAxisVelocity(const Vecd &, const Real &, Real time)
    {
        return time < startup_time_
                   ? 0.5 * speed_ * (1.0 - math::cos(Pi * time / startup_time_))
                   : speed_;
    };
};
} // namespace SPH
#endif // FLUID_BOUNDARY_STATE_H
