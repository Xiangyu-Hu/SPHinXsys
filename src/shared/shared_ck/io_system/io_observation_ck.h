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
 * @file 	io_observation_ck.h
 * @brief 	TBD.
 * @author	Xiangyu Hu
 */

#ifndef IO_OBSERVATION_CK_H
#define IO_OBSERVATION_CK_H

#include "io_observation.h"

#include "execution_policy.h"
#include "interpolation_dynamics.hpp"

#include <type_traits>

namespace SPH
{
template <class ExecutionPolicy, typename DataType, typename... Parameters>
class ObservedQuantityRecording<ExecutionPolicy, DataType, Parameters...>
    : public BaseQuantityRecording
{
  protected:
    SPHBody &observer_;
    BaseParticles &base_particles_;
    ObservingQuantityCK<ExecutionPolicy, DataType, Parameters...> observation_method_;
    DiscreteVariable<DataType> *dv_interpolated_quantities_;
    size_t number_of_observe_;

  public:
    DataType type_indicator_; /*< this is an indicator to identify the variable type. */

  public:
    template <typename... RelationParameters, typename... Args>
    ObservedQuantityRecording(Contact<RelationParameters...> &contact_relation, Args &&...args)
        : BaseQuantityRecording(
              contact_relation.getSPHBody().getSPHSystem(), contact_relation.getSPHBody().Name()),
          observer_(contact_relation.getSPHBody()),
          base_particles_(observer_.getBaseParticles()),
          observation_method_(contact_relation, std::forward<Args>(args)...),
          dv_interpolated_quantities_(observation_method_.dvInterpolatedQuantities()),
          number_of_observe_(base_particles_.TotalRealParticles())
    {
        setFullPath(dv_interpolated_quantities_->Name());
    };
    virtual ~ObservedQuantityRecording() {};

    virtual void writeToFile(size_t iteration_step = 0) override
    {
        if (!header_written_)
        {
            std::ofstream out_file(filefullpath_output_.c_str(), std::ios::out);
            out_file << "run_time" << "   ";
            for (size_t i = 0; i != number_of_observe_; ++i)
            {
                std::string quantity_name_i = quantity_name_ + "[" + std::to_string(i) + "]";
                plt_engine_.writeAQuantityHeader(
                    out_file, dv_interpolated_quantities_->getValueWithScalingRef(i), quantity_name_i);
            }
            out_file << "\n";
            out_file.close();
            header_written_ = true;
        }
        std::ofstream out_file(filefullpath_output_.c_str(), std::ios::app);
        out_file << sv_physical_time_->getValueWithScalingRef() << "   ";
        observation_method_.exec();
        dv_interpolated_quantities_->prepareForOutput(ExecutionPolicy{});
        for (size_t i = 0; i != number_of_observe_; ++i)
        {
            plt_engine_.writeAQuantity(
                out_file, dv_interpolated_quantities_->getValueWithScalingRef(i));
        }
        out_file << "\n";
        out_file.close();
    };

    DataType *getObservedQuantity()
    {
        return this->dv_interpolated_quantities_->Data();
    };

    size_t NumberOfObservedQuantity()
    {
        return number_of_observe_;
    };

    DiscreteVariable<DataType> &getObservedVariable()
    {
        return *dv_interpolated_quantities_;
    };
};

template <class ExecutionPolicy, class LocalReduceMethodType>
class ReducedQuantityRecording<ExecutionPolicy, LocalReduceMethodType> : public BaseQuantityRecording
{
  protected:
    ReduceDynamicsCK<ExecutionPolicy, LocalReduceMethodType> reduce_method_;

  public:
    /*< deduce variable type from reduce method. */
    using VariableType = typename LocalReduceMethodType::FinishDynamics::OutputType;
    VariableType type_indicator_; /*< this is an indicator to identify the variable type. */
    VariableType reduced_quantity_;
    Real physical_scaling_ref_{1.0};

  public:
    template <class DynamicsIdentifier, typename... Args>
    ReducedQuantityRecording(DynamicsIdentifier &identifier, Args &&...args)
        : BaseQuantityRecording(identifier.getSPHBody().getSPHSystem(),
                                identifier.Name()),
          reduce_method_(identifier, std::forward<Args>(args)...),
          reduced_quantity_(ZeroData<VariableType>::value)
    {
        quantity_name_ = reduce_method_.QuantityName();
        setFullPath(quantity_name_);
    };
    virtual ~ReducedQuantityRecording() {};

    void setPhysicalScalingRef(Real physical_scaling_ref)
    {
        physical_scaling_ref_ = physical_scaling_ref;
    };

    void setQuantityName(const std::string &quantity_name)
    {
        quantity_name_ = quantity_name;
        setFullPath(quantity_name);
    };

    virtual void writeToFile(size_t iteration_step = 0) override
    {
        const VariableType reduced_value = reduce_method_.exec();
        if (!reduce_method_.isValidReducedValue(reduce_method_.ReducedValue()))
            return;
        reduced_quantity_ = reduced_value;
        VariableType physical_quantity = reduced_quantity_;
        if constexpr (std::is_arithmetic_v<VariableType> || std::is_same_v<VariableType, Vecd>)
        {
            physical_quantity *= physical_scaling_ref_;
        }

        if (!header_written_)
        {
            std::ofstream out_file(filefullpath_output_.c_str(), std::ios::out);
            out_file << "\"run_time\"" << "   ";
            plt_engine_.writeAQuantityHeader(out_file, physical_quantity, quantity_name_);
            out_file << "\n";
            out_file.close();
            header_written_ = true;
        }
        std::ofstream out_file(filefullpath_output_.c_str(), std::ios::app);
        out_file << sv_physical_time_->getValueWithScalingRef() << "   ";
        plt_engine_.writeAQuantity(out_file, physical_quantity);
        out_file << "\n";
        out_file.close();
        header_written_ = true;
    };

    VariableType *getObservedQuantity()
    {
        return &reduced_quantity_;
    };

    size_t NumberOfObservedQuantity()
    {
        return 1;
    };
};
} // namespace SPH
#endif // IO_OBSERVATION_CK_H
