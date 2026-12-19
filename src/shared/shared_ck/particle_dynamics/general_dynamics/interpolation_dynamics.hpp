#ifndef INTERPOLATION_DYNAMICS_HPP
#define INTERPOLATION_DYNAMICS_HPP

#include "interpolation_dynamics.h"

#include "general_gradient.h"

namespace SPH
{
//=================================================================================================//
template <typename DataType, typename... Parameters>
template <class DynamicsIdentifier>
Interpolation<Contact<Base, DataType, Parameters...>>::Interpolation(
    DynamicsIdentifier &identifier, const std::string &variable_name)
    : Interaction<Contact<Parameters...>>(identifier),
      dv_interpolated_quantities_(this->particles_->template registerStateVariable<DataType>(variable_name)),
      dv_contact_data_(this->contact_particles_->template getVariableByName<DataType>(variable_name)) {}
//=================================================================================================//
template <typename DataType, typename... Parameters>
template <class DynamicsIdentifier>
Interpolation<Contact<Base, DataType, Parameters...>>::Interpolation(
    DynamicsIdentifier &identifier, const std::string &variable_name, const std::string &entry_name)
    : Interpolation(identifier, variable_name)
{
    dv_interpolated_quantities_->setName(variable_name + entry_name);
    entry_ = dv_contact_data_->getEntryIndexByName(entry_name);
}
//=================================================================================================//
template <typename DataType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
Interpolation<Contact<DataType, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseDynamicsType::InteractKernel(ex_policy, encloser),
      zero_value_(ZeroData<DataType>::value),
      interpolated_quantities_(encloser.dv_interpolated_quantities_->DelegatedData(ex_policy)),
      contact_Vol_(encloser.dv_contact_Vol_->DelegatedData(ex_policy)),
      contact_data_(encloser.dv_contact_data_->DelegatedEntryView(ex_policy, encloser.entry_)) {}
//=================================================================================================//
template <typename DataType, typename... Parameters>
void Interpolation<Contact<DataType, Parameters...>>::InteractKernel::interact(size_t index_i, Real dt)
{
    DataType interpolated_quantity(zero_value_);
    Real ttl_weight(0);

    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Real weight_j = this->W_ij(index_i, index_j) * contact_Vol_[index_j];

        interpolated_quantity += weight_j * contact_data_[index_j];
        ttl_weight += weight_j;
    }
    interpolated_quantities_[index_i] = interpolated_quantity / (ttl_weight + TinyReal);
}
//=================================================================================================//
template <typename DataType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
Interpolation<Contact<DataType, RestoringCorrection, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseDynamicsType::InteractKernel(ex_policy, encloser),
      zero_prediction_(ZeroData<PredictVecd>::value),
      interpolated_quantities_(encloser.dv_interpolated_quantities_->DelegatedData(ex_policy)),
      contact_Vol_(encloser.dv_contact_Vol_->DelegatedData(ex_policy)),
      contact_data_(encloser.dv_contact_data_->DelegatedEntryView(ex_policy, encloser.entry_)) {}
//=================================================================================================//
template <typename DataType, typename... Parameters>
void Interpolation<Contact<DataType, RestoringCorrection, Parameters...>>::InteractKernel::
    interact(size_t index_i, Real dt)
{
    PredictVecd prediction = zero_prediction_;
    RestoreMatd restoring_matrix = Eps * RestoreMatd::Identity();

    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Vecd e_ij = this->e_ij(index_i, index_j);
        Vecd r_ij = this->vec_r_ij(index_i, index_j);
        Real W_ijV_j = this->W_ij(index_i, index_j) * contact_Vol_[index_j];
        Real dW_ijV_j = this->dW_ij(index_i, index_j) * contact_Vol_[index_j];

        RestoreMatd approximation_matrix = RestoreMatd::Zero();
        approximation_matrix(0, 0) = W_ijV_j;
        approximation_matrix.block(0, 1, 1, Dimensions) = -W_ijV_j * r_ij.transpose();
        approximation_matrix.block(1, 0, Dimensions, 1) = dW_ijV_j * e_ij;
        approximation_matrix.block(1, 1, Dimensions, Dimensions) = -dW_ijV_j * r_ij * e_ij.transpose();

        RestoreVecd approximation_vector = approximation_matrix.col(0);
        prediction += scalarProduct(approximation_vector, Scalar<DataType>(contact_data_[index_j]));
        restoring_matrix += approximation_matrix;
    }

    RestoreVecd restoring_vector = restoring_matrix.inverse().row(0).transpose();
    interpolated_quantities_[index_i] = dotProduct(restoring_vector, prediction).get();
}
//=================================================================================================//
template <typename Vecd, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
Interpolation<Contact<Vecd, ReducedCorrection, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseDynamicsType::InteractKernel(ex_policy, encloser),
      zero_prediction_(ZeroData<Vecd>::value),
      interpolated_quantities_(encloser.dv_interpolated_quantities_->DelegatedData(ex_policy)),
      contact_Vol_(encloser.dv_contact_Vol_->DelegatedData(ex_policy)),
      contact_data_(encloser.dv_contact_data_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename Vecd, typename... Parameters>
void Interpolation<Contact<Vecd, ReducedCorrection, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    Real total_weight = 0.0;
    Vecd prediction = zero_prediction_;
    Vecd average_r_ij = Vecd::Zero();

    Grad<Vecd> gradient_prediction = Grad<Vecd>::Zero();
    Matd local_configuration = Matd::Zero();
    Eigen::Matrix<Real, 1, Dimensions> total_kernel_gradient = Eigen::Matrix<Real, 1, Dimensions>::Zero();
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Vecd r_ij = this->vec_r_ij(index_i, index_j);

        Real W_ijV_ij = this->W_ij(index_i, index_j) * contact_Vol_[index_j];
        total_weight += W_ijV_ij;
        prediction += contact_data_[index_j] * W_ijV_ij;
        average_r_ij += r_ij * W_ijV_ij;

        Vecd gradW_ij = this->dW_ij(index_i, index_j) * contact_Vol_[index_j] * this->e_ij(index_i, index_j);
        gradient_prediction -= -contact_data_[index_j] * gradW_ij.transpose();
        local_configuration -= r_ij * gradW_ij.transpose();
        total_kernel_gradient -= gradW_ij.transpose();
    }
    prediction /= (total_weight + Eps);
    average_r_ij /= (total_weight + Eps);
    // first order prediction
    interpolated_quantities_[index_i] = prediction;
    // second order correction if there are enough neighbors
    if (this->LastNeighbor(index_i) - this->FirstNeighbor(index_i) >= Dimensions)
    {
        Vecd corrected_r_ij = local_configuration.inverse() * average_r_ij;
        Vecd prediction_correction =
            (prediction * total_kernel_gradient + gradient_prediction) * corrected_r_ij;
        Real restore_factor = 1.0 - total_kernel_gradient * corrected_r_ij;
        interpolated_quantities_[index_i] += // degrade to first order when restore_factor is too small
            prediction_correction * restore_factor / (restore_factor * restore_factor + Eps);
    }
}
//=================================================================================================//
template <typename TransformType, typename... Parameters>
InterpolationPosition<Contact<TransformType, Parameters...>>::
    InterpolationPosition(
        Contact<Parameters...> &single_contact_relation, const TransformType &contact_transform_method)
    : Interpolation<Contact<Base, Vecd, Parameters...>>(single_contact_relation, "Position"),
      contact_transform_method_(contact_transform_method) {}
//=================================================================================================//
template <typename TransformType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
InterpolationPosition<Contact<TransformType, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseDynamicsType::InteractKernel(ex_policy, encloser),
      contact_transform_(ex_policy, encloser.contact_transform_method_),
      pos_(encloser.dv_interpolated_quantities_->DelegatedData(ex_policy)),
      contact_Vol_(encloser.dv_contact_Vol_->DelegatedData(ex_policy)),
      contact_pos_(encloser.dv_contact_data_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename TransformType, typename... Parameters>
void InterpolationPosition<Contact<TransformType, Parameters...>>::InteractKernel::
    InteractKernel::interact(size_t index_i, Real dt)
{
    Real total_weight = 0.0;
    Vecd prediction = Vecd::Zero();
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Vecd r_ij = this->vec_r_ij(index_i, index_j);

        Real W_ijV_ij = this->W_ij(index_i, index_j) * contact_Vol_[index_j];
        total_weight += W_ijV_ij;
        prediction += (contact_pos_[index_j] + contact_transform_(index_j) * r_ij) * W_ijV_ij;
    }
    pos_[index_i] = prediction / (total_weight + Eps);
}
//=================================================================================================//
} // namespace SPH
#endif // INTERPOLATION_DYNAMICS_HPP
