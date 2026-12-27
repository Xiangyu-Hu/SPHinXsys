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
 * @file 	general_solid_dynamics_ck.h
 * @brief 	General solid dynamics with computing kernels.
 * @author	Pruthvik Arasikere Mallikarjuna and Xiangyu Hu
 */

#ifndef GENERAL_SOLID_DYNAMICS_CK_H
#define GENERAL_SOLID_DYNAMICS_CK_H

#include "base_local_dynamics.h"

#include <vector>

namespace SPH
{
namespace solid_dynamics
{
/**
 * @class DistributingPointForcesCK
 * @brief Distribute a series of point forces to the particles of a shell body.
 * The weights are computed once at construction. At most max_point_forces_ point forces.
 */
class DistributingPointForcesCK : public LocalDynamics
{
  public:
    static constexpr int max_point_forces_ = 4;
    DistributingPointForcesCK(SPHBody &sph_body, std::vector<Vecd> point_forces,
                              std::vector<Vecd> reference_positions, Real time_to_full_external_force,
                              Real particle_spacing_ref, Real h_spacing_ratio = 1.6);
    virtual ~DistributingPointForcesCK() {};

    class UpdateKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void update(size_t index_i, Real dt = 0.0);

      protected:
        int number_of_forces_;
        Real time_to_full_external_force_;
        Real *physical_time_;
        Vecd *force_prior_;
        Vecd point_forces_[max_point_forces_];
        Real sum_of_weight_[max_point_forces_];
        Real *weight_[max_point_forces_];
    };

  protected:
    int number_of_forces_;
    Real time_to_full_external_force_;
    SingleVariable<Real> *sv_physical_time_;
    DiscreteVariable<Vecd> *dv_force_prior_;
    Vecd point_forces_[max_point_forces_];
    Real sum_of_weight_[max_point_forces_];
    DiscreteVariable<Real> *dv_weight_[max_point_forces_];
};
} // namespace solid_dynamics
} // namespace SPH
#endif // GENERAL_SOLID_DYNAMICS_CK_H
