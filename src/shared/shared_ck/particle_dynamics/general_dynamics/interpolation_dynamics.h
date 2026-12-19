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
 * @file 	interpolation_dynamics.h
 * @brief 	There are the classes for interpolation algorithm.
 * @author	Xiangyu Hu and Chi Zhang
 */

#ifndef INTERPOLATION_DYNAMICS_H
#define INTERPOLATION_DYNAMICS_H

#include "interaction_algorithms_ck.hpp"
#include "scalar_numerics.h"
#include "simbody_system.h"

#include <string>
#include <tuple>
#include <utility>

namespace SPH
{

template <typename...>
class Interpolation;

template <typename...>
class Interpolation;
/**
 * @class Interpolation
 * @brief Base class for interpolation.
 */
template <typename DataType, typename... Parameters>
class Interpolation<Contact<Base, DataType, Parameters...>> : public Interaction<Contact<Parameters...>>
{
  public:
    template <class DynamicsIdentifier>
    Interpolation(DynamicsIdentifier &identifier, const std::string &variable_name);
    template <class DynamicsIdentifier>
    Interpolation(DynamicsIdentifier &identifier,
                  const std::string &variable_name, const std::string &entry_name);
    template <typename BodyRelationType, typename FirstArg>
    explicit Interpolation(DynamicsArgs<BodyRelationType, FirstArg> parameters)
        : Interpolation(parameters.identifier_, std::get<0>(parameters.others_)) {};
    virtual ~Interpolation() {};
    DiscreteVariable<DataType> *dvInterpolatedQuantities() { return dv_interpolated_quantities_; };

  protected:
    DiscreteVariable<DataType> *dv_interpolated_quantities_;
    DiscreteVariable<DataType> *dv_contact_data_;
    UnsignedInt entry_ = 0;
};

template <typename DataType, typename... Parameters>
class Interpolation<Contact<DataType, Parameters...>> : public Interpolation<Contact<Base, DataType, Parameters...>>
{
    using BaseDynamicsType = Interpolation<Contact<Base, DataType, Parameters...>>;

  public:
    template <typename... Args>
    Interpolation(Args &&...args) : BaseDynamicsType(std::forward<Args>(args)...) {};

    class InteractKernel : public BaseDynamicsType::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        DataType zero_value_;
        DataType *interpolated_quantities_;
        Real *contact_Vol_;
        EntryView<DataType> contact_data_;
    };
};
/**
 * @class Interpolation
 * @brief The interpolation is corrected based on the finite particle method.
 * Liu, M.B., Liu, G.R. Smoothed Particle Hydrodynamics (SPH): an Overview and
 * Recent Developments. Arch Computat Methods Eng 17, 25-76 (2010).
 * doi.org/10.1007/s11831-010-9040-7
 */
class RestoringCorrection;
template <typename DataType, typename... Parameters>
class Interpolation<Contact<DataType, RestoringCorrection, Parameters...>> : public Interpolation<Contact<Base, DataType, Parameters...>>
{
    using BaseDynamicsType = Interpolation<Contact<Base, DataType, Parameters...>>;
    static constexpr int RestoringSize = Dimensions + 1;
    using RestoreMatd = Eigen::Matrix<Real, RestoringSize, RestoringSize>;
    using RestoreVecd = Eigen::Matrix<Real, RestoringSize, 1>;
    using PredictVecd = ScalarVec<DataType, RestoringSize>;

  public:
    template <typename... Args>
    Interpolation(Args &&...args) : BaseDynamicsType(std::forward<Args>(args)...) {};

    class InteractKernel : public BaseDynamicsType::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        PredictVecd zero_prediction_;
        DataType *interpolated_quantities_;
        Real *contact_Vol_;
        EntryView<DataType> contact_data_;
    };
};

template <class ExecutionPolicy, typename DataType, typename... Parameters>
class ObservingQuantityCK : public InteractionDynamicsCK<ExecutionPolicy, Interpolation<Contact<DataType, Parameters...>>>
{
    using BaseDynamicsType = InteractionDynamicsCK<ExecutionPolicy, Interpolation<Contact<DataType, Parameters...>>>;

  public:
    template <typename... Args>
    ObservingQuantityCK(Args &&...args) : BaseDynamicsType(std::forward<Args>(args)...) {};
    virtual ~ObservingQuantityCK() {};
};

class ReducedCorrection;
template <typename DataType, typename... Parameters>
class Interpolation<Contact<DataType, ReducedCorrection, Parameters...>>
    : public Interpolation<Contact<Base, DataType, Parameters...>>
{
    using BaseDynamicsType = Interpolation<Contact<Base, DataType, Parameters...>>;

  public:
    template <typename... Args>
    Interpolation(Args &&...args) : BaseDynamicsType(std::forward<Args>(args)...) {};

    class InteractKernel : public BaseDynamicsType::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        DataType zero_prediction_;
        DataType *interpolated_quantities_;
        Real *contact_Vol_;
        DataType *contact_data_;
    };
};

template <typename...>
class InterpolationPosition;

template <typename TransformType, typename... Parameters>
class InterpolationPosition<Contact<TransformType, Parameters...>>
    : public Interpolation<Contact<Base, Vecd, Parameters...>>
{
    using Transform = typename TransformType::ComputingKernel;
    using BaseDynamicsType = Interpolation<Contact<Base, Vecd, Parameters...>>;

  public:
    InterpolationPosition(Contact<Parameters...> &single_contact_relation, const TransformType &contact_transform_method);
    virtual ~InterpolationPosition() {};

    class InteractKernel : public BaseDynamicsType::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void interact(size_t index_i, Real dt = 0.0);

      protected:
        Transform contact_transform_;
        Vecd *pos_;
        Real *contact_Vol_;
        Vecd *contact_pos_;
    };

  protected:
    TransformType contact_transform_method_;
};

class SimbodyTransform
{
  public:
    SimbodyTransform(SingleVariable<SimbodyState> *sim_body_state)
        : sv_simbody_state_(sim_body_state) {};

    class ComputingKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ComputingKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : simbody_state_(encloser.sv_simbody_state_->DelegatedData(ex_policy)) {};

        Mat3d &operator()(size_t index_i)
        {
            return simbody_state_->rotation_;
        }

      protected:
        SimbodyState *simbody_state_;
    };

  protected:
    SingleVariable<SimbodyState> *sv_simbody_state_;
};

class DeformationTransform
{
  public:
    DeformationTransform(BaseParticles &particles)
        : dv_F_(particles.getVariableByName<Matd>("DeformationGradient")) {};

    class ComputingKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ComputingKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : F_(encloser.dv_F_->DelegatedData(ex_policy)) {};

        Matd &operator()(size_t index_i)
        {
            return F_[index_i];
        }

      protected:
        Matd *F_;
    };

  protected:
    DiscreteVariable<Matd> *dv_F_;
};
} // namespace SPH
#endif // INTERPOLATION_DYNAMICS_H
