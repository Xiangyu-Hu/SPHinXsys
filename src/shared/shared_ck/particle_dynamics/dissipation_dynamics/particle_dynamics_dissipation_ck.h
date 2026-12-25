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
 * @file 	particle_dynamics_dissipation_ck.h
 * @brief 	Pairwise damping with computing kernels, run as a split over cell colours.
 * @details The cells are split into 3^d colours. Cells of one colour do not share
 *          neighbours, so the particles of one colour can be updated in parallel.
 *          Note that, currently, these classes work only in single resolution.
 * @author	Pruthvik Arasikere Mallikarjuna and Xiangyu Hu
 */

#ifndef PARTICLE_DYNAMICS_DISSIPATION_CK_H
#define PARTICLE_DYNAMICS_DISSIPATION_CK_H

#include "base_particle_dynamics.h"
#include "cell_linked_list.h"
#include "implementation.h"
#include "interaction_ck.h"

#include <random>

namespace SPH
{
/**
 * @class DampingPairwiseInnerCK
 * @brief Damping with fixed rate by a pairwise backward Euler update.
 * Each colour is one launch with one work item per cell. The colours are swept
 * forward and then backward, each sweep with half of the time step.
 */
template <class ExecutionPolicy, typename DataType, class InnerRelationType>
class DampingPairwiseInnerCK : public Interaction<InnerRelationType>, public BaseDynamics<void>
{
    using BaseInteraction = Interaction<InnerRelationType>;
    using EncloserType = DampingPairwiseInnerCK<ExecutionPolicy, DataType, InnerRelationType>;
    using CellLinkedListMesh = typename CellLinkedList<SPHAdaptation>::CellLinkedListMesh;

  public:
    DampingPairwiseInnerCK(InnerRelationType &inner_relation, const std::string &name, Real eta, Real c = 1.0);
    virtual ~DampingPairwiseInnerCK() {};

    class ComputingKernel : public BaseInteraction::InteractKernel
    {
      public:
        ComputingKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void sweepCell(UnsignedInt colour, UnsignedInt l, bool forward, Real dt);
        void pairwiseUpdate(UnsignedInt index_i, Real dt);

      protected:
        CellLinkedListMesh mesh_;
        Real eta_, c_;
        Real *Vol_, *mass_;
        DataType *data_field_;
        UnsignedInt *particle_index_, *cell_offset_;
    };

    virtual void exec(Real dt = 0.0) override;

  protected:
    CellLinkedList<SPHAdaptation> &cell_linked_list_;
    CellLinkedListMesh cell_linked_list_mesh_;
    Real eta_, c_;
    DiscreteVariable<Real> *dv_mass_;
    DiscreteVariable<DataType> *dv_data_field_;
    DiscreteVariable<UnsignedInt> *dv_particle_index_, *dv_cell_offset_;
    UnsignedInt number_of_colours_;
    StdVec<UnsignedInt> number_of_cells_of_colour_;
    Implementation<ExecutionPolicy, EncloserType, ComputingKernel> kernel_implementation_;
};

/**
 * @class DampingWithRandomChoiceCK
 * @brief A random choice method for obtaining static equilibrium state.
 * With probability random_ratio the damping runs with dt / random_ratio.
 * The random numbers come from a seeded generator, so a run is reproducible.
 */
template <class DampingAlgorithmType>
class DampingWithRandomChoiceCK : public DampingAlgorithmType
{
  public:
    template <typename... Args>
    DampingWithRandomChoiceCK(Real random_ratio, unsigned int seed, Args &&...args);
    virtual ~DampingWithRandomChoiceCK() {};

    virtual void exec(Real dt = 0.0) override;

  protected:
    Real random_ratio_;
    std::mt19937 generator_;
    std::uniform_real_distribution<double> distribution_;
};
} // namespace SPH
#endif // PARTICLE_DYNAMICS_DISSIPATION_CK_H
