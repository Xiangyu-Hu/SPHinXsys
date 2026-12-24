#ifndef THIN_STRUCTURE_DYNAMICS_CK_HPP
#define THIN_STRUCTURE_DYNAMICS_CK_HPP

#include "thin_structure_dynamics_ck.h"

namespace SPH
{
namespace thin_structure_dynamics
{
//=================================================================================================//
template <class ExecutionPolicy, class EncloserType>
ShellAcousticTimeStepCK::ReduceKernel::ReduceKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : CFL_(encloser.CFL_), rho0_(encloser.rho0_), E0_(encloser.E0_), nu_(encloser.nu_),
      c0_(encloser.c0_), smoothing_length_(encloser.smoothing_length_),
      vel_(encloser.dv_vel_->DelegatedData(ex_policy)),
      force_(encloser.dv_force_->DelegatedData(ex_policy)),
      angular_vel_(encloser.dv_angular_vel_->DelegatedData(ex_policy)),
      dangular_vel_dt_(encloser.dv_dangular_vel_dt_->DelegatedData(ex_policy)),
      force_prior_(encloser.dv_force_prior_->DelegatedData(ex_policy)),
      thickness_(encloser.dv_thickness_->DelegatedData(ex_policy)),
      mass_(encloser.dv_mass_->DelegatedData(ex_policy)) {}
//=================================================================================================//
inline Real ShellAcousticTimeStepCK::ReduceKernel::reduce(size_t index_i, Real dt)
{
    Real time_setp_0 = SMIN((Real)math::sqrt(smoothing_length_ / ((force_[index_i] + force_prior_[index_i]).norm() / mass_[index_i] + TinyReal)),
                            smoothing_length_ / (c0_ + vel_[index_i].norm()));
    Real time_setp_1 = SMIN((Real)math::sqrt(1.0 / (dangular_vel_dt_[index_i].norm() + TinyReal)),
                            Real(1.0) / (angular_vel_[index_i].norm() + TinyReal));
    Real time_setp_2 = smoothing_length_ * (Real)math::sqrt(rho0_ * (1.0 - nu_ * nu_) / E0_ /
                                                            (2.0 + (Pi * Pi / 12.0) * (1.0 - nu_) *
                                                                       (1.0 + 1.5 * math::pow(smoothing_length_ / thickness_[index_i], 2))));
    return CFL_ * SMIN(time_setp_0, time_setp_1, time_setp_2);
}
//=================================================================================================//
template <typename... Parameters>
ShellCorrectConfigurationCK<Inner<Parameters...>>::
    ShellCorrectConfigurationCK(Inner<Parameters...> &inner_relation)
    : BaseInteraction(inner_relation),
      dv_transformation_matrix0_(this->particles_->template getVariableByName<Matd>("TransformationMatrix")),
      dv_B_(this->particles_->template registerStateVariable<Matd>(
          "LinearGradientCorrectionMatrix", IdentityMatrix<Matd>::value)) {}
//=================================================================================================//
template <typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
ShellCorrectConfigurationCK<Inner<Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
      transformation_matrix0_(encloser.dv_transformation_matrix0_->DelegatedData(ex_policy)),
      B_(encloser.dv_B_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename... Parameters>
void ShellCorrectConfigurationCK<Inner<Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    /** A small number is added to diagonal to avoid dividing by zero. */
    Matd global_configuration = Eps * Matd::Identity();
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Vecd nablaW_ijV_j = this->nablaW_ij(index_i, index_j) * Vol_[index_j];
        /** vec_r_ij = r_i - r_j. */
        global_configuration -= this->vec_r_ij(index_i, index_j) * nablaW_ijV_j.transpose();
    }
    const Matd &T = transformation_matrix0_[index_i];
    Matd local_configuration = T * global_configuration * T.transpose();
    B_[index_i] = getCorrectionMatrix(local_configuration);
}
//=================================================================================================//
template <typename... Parameters>
ShellStressRelaxationFirstHalfCK<Inner<OneLevel, Parameters...>>::
    ShellStressRelaxationFirstHalfCK(Inner<Parameters...> &inner_relation, int number_of_gaussian_points,
                                     bool hourglass_control, Real hourglass_control_factor)
    : BaseInteraction(inner_relation), BaseShellRelaxationCK(this->particles_),
      material_(DynamicCast<LinearElasticSolid>(this, this->sph_body_->getMatterMaterial())),
      rho0_(material_.ReferenceDensity()), E0_(material_.YoungsModulus()), G0_(material_.ShearModulus()),
      smoothing_length_(this->sph_body_->getSPHAdaptation().ReferenceSmoothingLength()),
      hourglass_control_factor_(hourglass_control_factor), hourglass_control_(hourglass_control),
      number_of_gaussian_points_(number_of_gaussian_points),
      dv_rho_(this->particles_->template registerStateVariable<Real>("Density")),
      dv_global_F_(this->particles_->template registerStateVariable<Matd>("GlobalDeformationGradient")),
      dv_global_F_bending_(this->particles_->template registerStateVariable<Matd>("GlobalBendingDeformationGradient")),
      dv_global_stress_(this->particles_->template registerStateVariable<Matd>("GlobalStress")),
      dv_global_moment_(this->particles_->template registerStateVariable<Matd>("GlobalMoment")),
      dv_mid_surface_cauchy_stress_(this->particles_->template registerStateVariable<Matd>("MidSurfaceCauchyStress")),
      dv_global_shear_stress_(this->particles_->template registerStateVariable<Vecd>("GlobalShearStress"))
{
    /** Only one-, three- and five-point Gaussian quadrature rules are defined, three by default. */
    const Real one_points[1] = {0.0};
    const Real one_weights[1] = {2.0};
    const Real three_points[3] = {0.0, 0.7745966692414834, -0.7745966692414834};
    const Real three_weights[3] = {0.8888888888888889, 0.5555555555555556, 0.5555555555555556};
    const Real five_points[5] = {0.0, 0.5384693101056831, -0.5384693101056831, 0.9061798459386640, -0.9061798459386640};
    const Real five_weights[5] = {0.5688888888888889, 0.4786286704993665, 0.4786286704993665, 0.2369268850561891, 0.2369268850561891};
    const Real *points = three_points;
    const Real *weights = three_weights;
    switch (number_of_gaussian_points)
    {
    case 1:
        points = one_points;
        weights = one_weights;
        break;
    case 5:
        points = five_points;
        weights = five_weights;
        break;
    default:
        number_of_gaussian_points_ = 3;
    }
    for (int k = 0; k != 5; ++k)
    {
        gaussian_point_[k] = k < number_of_gaussian_points_ ? points[k] : 0.0;
        gaussian_weight_[k] = k < number_of_gaussian_points_ ? weights[k] : 0.0;
    }
}
//=================================================================================================//
template <typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
ShellStressRelaxationFirstHalfCK<Inner<OneLevel, Parameters...>>::InitializeKernel::
    InitializeKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : constitute_(ex_policy, encloser.material_), rho0_(encloser.rho0_), E0_(encloser.E0_),
      smoothing_length_(encloser.smoothing_length_),
      shear_correction_factor_(encloser.shear_correction_factor_),
      number_of_gaussian_points_(encloser.number_of_gaussian_points_),
      thickness_(encloser.dv_thickness_->DelegatedData(ex_policy)),
      rho_(encloser.dv_rho_->DelegatedData(ex_policy)),
      pos_(encloser.dv_pos_->DelegatedData(ex_policy)),
      vel_(encloser.dv_vel_->DelegatedData(ex_policy)),
      rotation_(encloser.dv_rotation_->DelegatedData(ex_policy)),
      angular_vel_(encloser.dv_angular_vel_->DelegatedData(ex_policy)),
      pseudo_n_(encloser.dv_pseudo_n_->DelegatedData(ex_policy)),
      transformation_matrix0_(encloser.dv_transformation_matrix0_->DelegatedData(ex_policy)),
      F_(encloser.dv_F_->DelegatedData(ex_policy)),
      dF_dt_(encloser.dv_dF_dt_->DelegatedData(ex_policy)),
      F_bending_(encloser.dv_F_bending_->DelegatedData(ex_policy)),
      dF_bending_dt_(encloser.dv_dF_bending_dt_->DelegatedData(ex_policy)),
      global_F_(encloser.dv_global_F_->DelegatedData(ex_policy)),
      global_F_bending_(encloser.dv_global_F_bending_->DelegatedData(ex_policy)),
      global_stress_(encloser.dv_global_stress_->DelegatedData(ex_policy)),
      global_moment_(encloser.dv_global_moment_->DelegatedData(ex_policy)),
      mid_surface_cauchy_stress_(encloser.dv_mid_surface_cauchy_stress_->DelegatedData(ex_policy)),
      global_shear_stress_(encloser.dv_global_shear_stress_->DelegatedData(ex_policy))
{
    for (int k = 0; k != 5; ++k)
    {
        gaussian_point_[k] = encloser.gaussian_point_[k];
        gaussian_weight_[k] = encloser.gaussian_weight_[k];
    }
}
//=================================================================================================//
template <typename... Parameters>
void ShellStressRelaxationFirstHalfCK<Inner<OneLevel, Parameters...>>::
    InitializeKernel::initialize(size_t index_i, Real dt)
{
    // Note that F_[index_i], F_bending_[index_i], dF_dt_[index_i], dF_bending_dt_[index_i]
    // and rotation_[index_i], angular_vel_[index_i] are defined in local coordinates,
    // while others in global coordinates.
    pos_[index_i] += vel_[index_i] * dt * 0.5;
    rotation_[index_i] += angular_vel_[index_i] * dt * 0.5;
    pseudo_n_[index_i] = transformation_matrix0_[index_i].transpose() *
                         getVectorAfterThinStructureRotation(localPseudoNormalCK<Vecd>(), rotation_[index_i]);

    F_[index_i] += dF_dt_[index_i] * dt * 0.5;
    F_bending_[index_i] += dF_bending_dt_[index_i] * dt * 0.5;

    global_F_[index_i] = transformation_matrix0_[index_i].transpose() * F_[index_i] * transformation_matrix0_[index_i];
    global_F_bending_[index_i] = transformation_matrix0_[index_i].transpose() * F_bending_[index_i] * transformation_matrix0_[index_i];

    Real J = F_[index_i].determinant();
    Matd inverse_transpose_global_F = global_F_[index_i].inverse().transpose();

    rho_[index_i] = rho0_ / J;

    /** Get transformation matrix from global coordinates to current local coordinates. */
    Matd current_transformation_matrix = getTransformationMatrix(pseudo_n_[index_i]);
    /** Get transformation matrix from initial local coordinates to current local coordinates. */
    Matd transformation_matrix_0_to_current = current_transformation_matrix * transformation_matrix0_[index_i].transpose();

    Matd resultant_stress = Matd::Zero();
    Matd resultant_moment = Matd::Zero();
    Vecd resultant_shear_stress = Vecd::Zero();

    /** correct out-plane numerical damping. */
    Matd numerical_damping_scaling_matrix = Matd::Identity() * smoothing_length_;
    numerical_damping_scaling_matrix(Dimensions - 1, Dimensions - 1) =
        thickness_[index_i] < smoothing_length_ ? thickness_[index_i] : smoothing_length_;

    for (int i = 0; i != number_of_gaussian_points_; ++i)
    {
        Matd F_gaussian_point = F_[index_i] + gaussian_point_[i] * F_bending_[index_i] * thickness_[index_i] * 0.5;
        Matd dF_gaussian_point_dt = dF_dt_[index_i] + gaussian_point_[i] * dF_bending_dt_[index_i] * thickness_[index_i] * 0.5;
        Matd inverse_F_gaussian_point = F_gaussian_point.inverse();
        Matd current_local_almansi_strain = transformation_matrix_0_to_current * 0.5 *
                                            (Matd::Identity() - inverse_F_gaussian_point.transpose() * inverse_F_gaussian_point) *
                                            transformation_matrix_0_to_current.transpose();

        current_local_almansi_strain(Dimensions - 1, Dimensions - 1) = 0;
        Matd cauchy_stress = constitute_.StressCauchy(current_local_almansi_strain, index_i);
        { /// Enforce plane stress condition adapting algorithm from Sec. 5.4.1 from http://dx.doi.org/10.18419/opus-14215
          /// The CPU version throws if this fails; this is not possible in a kernel.
            Real E = E0_;
            int it = 0;
            const int max_iterations = 20;
            const Real large_value = 1.0e15;
            Real tolerance_sqr = SMAX(Real(Eps), Real(Eps * cauchy_stress.block<Dimensions - 1, Dimensions - 1>(0, 0).colwise().squaredNorm().minCoeff()));
            for (Real s_next = large_value;
                 s_next * s_next > tolerance_sqr && it < max_iterations;
                 ++it)
            {
                Real e_prev = current_local_almansi_strain(Dimensions - 1, Dimensions - 1);
                Real s_prev = cauchy_stress(Dimensions - 1, Dimensions - 1);
                Real e_next = e_prev - s_prev / E;
                current_local_almansi_strain(Dimensions - 1, Dimensions - 1) = e_next;
                cauchy_stress = constitute_.StressCauchy(current_local_almansi_strain, index_i);
                s_next = cauchy_stress(Dimensions - 1, Dimensions - 1);
                E = (s_next - s_prev) / (e_next - e_prev);
                tolerance_sqr = SMAX(Real(Eps), Real(Eps * cauchy_stress.block<Dimensions - 1, Dimensions - 1>(0, 0).colwise().squaredNorm().minCoeff()));
            }
        }

        Matd damping = transformation_matrix_0_to_current * F_gaussian_point *
                       constitute_.NumericalDampingRightCauchy(F_gaussian_point, dF_gaussian_point_dt, numerical_damping_scaling_matrix, index_i) *
                       F_gaussian_point.transpose() * transformation_matrix_0_to_current.transpose() / F_gaussian_point.determinant();
        cauchy_stress += damping;

        /** Impose modeling assumptions. */
        cauchy_stress.col(Dimensions - 1) *= shear_correction_factor_;
        cauchy_stress.row(Dimensions - 1) *= shear_correction_factor_;
        cauchy_stress(Dimensions - 1, Dimensions - 1) = 0.0;

        if (i == 0)
        {
            mid_surface_cauchy_stress_[index_i] = cauchy_stress;
        }

        /** Integrate Cauchy stress along thickness. */
        resultant_stress +=
            0.5 * thickness_[index_i] * gaussian_weight_[i] * cauchy_stress;
        resultant_moment +=
            0.5 * thickness_[index_i] * gaussian_weight_[i] * (cauchy_stress * gaussian_point_[i] * thickness_[index_i] * 0.5);
        resultant_shear_stress -=
            0.5 * thickness_[index_i] * gaussian_weight_[i] * cauchy_stress.col(Dimensions - 1);

        /** Element-wise, as column assignment here crashes the SYCL CPU AOT compiler (oneAPI 2026.3). */
        for (int k = 0; k != Dimensions; ++k)
        {
            resultant_stress(k, Dimensions - 1) = 0.0;
            resultant_moment(k, Dimensions - 1) = 0.0;
        }
    }

    /** stress and moment in global coordinates for pair interaction */
    global_stress_[index_i] = J * current_transformation_matrix.transpose() *
                              resultant_stress * current_transformation_matrix * inverse_transpose_global_F;
    global_moment_[index_i] = J * current_transformation_matrix.transpose() *
                              resultant_moment * current_transformation_matrix * inverse_transpose_global_F;
    global_shear_stress_[index_i] = J * current_transformation_matrix.transpose() * resultant_shear_stress;
}
//=================================================================================================//
template <typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
ShellStressRelaxationFirstHalfCK<Inner<OneLevel, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      inv_rho0_(1.0 / encloser.rho0_), G0_(encloser.G0_),
      hourglass_control_factor_(encloser.hourglass_control_factor_),
      hourglass_control_(encloser.hourglass_control_), zero_(Vecd::Zero()),
      Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
      mass_(encloser.dv_mass_->DelegatedData(ex_policy)),
      thickness_(encloser.dv_thickness_->DelegatedData(ex_policy)),
      pos_(encloser.dv_pos_->DelegatedData(ex_policy)),
      n0_(encloser.dv_n0_->DelegatedData(ex_policy)),
      pseudo_n_(encloser.dv_pseudo_n_->DelegatedData(ex_policy)),
      rotation_(encloser.dv_rotation_->DelegatedData(ex_policy)),
      angular_vel_(encloser.dv_angular_vel_->DelegatedData(ex_policy)),
      force_(encloser.dv_force_->DelegatedData(ex_policy)),
      dpseudo_n_d2t_(encloser.dv_dpseudo_n_d2t_->DelegatedData(ex_policy)),
      dangular_vel_dt_(encloser.dv_dangular_vel_dt_->DelegatedData(ex_policy)),
      global_shear_stress_(encloser.dv_global_shear_stress_->DelegatedData(ex_policy)),
      transformation_matrix0_(encloser.dv_transformation_matrix0_->DelegatedData(ex_policy)),
      global_stress_(encloser.dv_global_stress_->DelegatedData(ex_policy)),
      global_moment_(encloser.dv_global_moment_->DelegatedData(ex_policy)),
      global_F_(encloser.dv_global_F_->DelegatedData(ex_policy)),
      global_F_bending_(encloser.dv_global_F_bending_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename... Parameters>
void ShellStressRelaxationFirstHalfCK<Inner<OneLevel, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    const Vecd &global_shear_stress_i = global_shear_stress_[index_i];
    const Matd &global_stress_i = global_stress_[index_i];
    const Matd &global_moment_i = global_moment_[index_i];
    const Real inv_W0 = 1.0 / this->W0(index_i, zero_);

    Vecd force = Vecd::Zero();
    Vecd pseudo_normal_acceleration = global_shear_stress_i;
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Vecd e_ij = this->e_ij(index_i, index_j);
        Real dW_ij = this->dW_ij(index_i, index_j);

        if (hourglass_control_)
        {
            Real r_ij = this->vec_r_ij(index_i, index_j).norm();
            Real weight = this->W_ij(index_i, index_j) * inv_W0;
            Vecd pos_jump = getLinearVariableJump(e_ij, r_ij, pos_[index_i], global_F_[index_i], pos_[index_j], global_F_[index_j]);
            Real limiter_pos = SMIN(2.0 * pos_jump.norm() / r_ij, 1.0);
            force += mass_[index_i] * hourglass_control_factor_ * weight * G0_ * pos_jump * Dimensions *
                     dW_ij * Vol_[index_j] * limiter_pos;

            Vecd pseudo_n_variation_i = pseudo_n_[index_i] - n0_[index_i];
            Vecd pseudo_n_variation_j = pseudo_n_[index_j] - n0_[index_j];
            Vecd pseudo_n_jump = getLinearVariableJump(e_ij, r_ij, pseudo_n_variation_i, global_F_bending_[index_i],
                                                       pseudo_n_variation_j, global_F_bending_[index_j]);
            Real limiter_pseudo_n = SMIN(2.0 * pseudo_n_jump.norm() / ((pseudo_n_variation_i - pseudo_n_variation_j).norm() + Eps), 1.0);
            pseudo_normal_acceleration += hourglass_control_factor_ * weight * G0_ * pseudo_n_jump * Dimensions *
                                          dW_ij * Vol_[index_j] * math::pow(thickness_[index_i], 2) * limiter_pseudo_n;
        }

        force += mass_[index_i] * (global_stress_i + global_stress_[index_j]) * dW_ij * Vol_[index_j] * e_ij;
        pseudo_normal_acceleration += (global_moment_i + global_moment_[index_j]) * dW_ij * Vol_[index_j] * e_ij;
    }

    force_[index_i] = force * inv_rho0_ / thickness_[index_i];
    dpseudo_n_d2t_[index_i] = pseudo_normal_acceleration * inv_rho0_ * 12.0 /
                              math::pow(thickness_[index_i], 3);

    /** the relation between pseudo-normal and rotations */
    Vecd local_dpseudo_n_d2t = transformation_matrix0_[index_i] * dpseudo_n_d2t_[index_i];
    dangular_vel_dt_[index_i] = getRotationFromPseudoNormal(local_dpseudo_n_d2t, rotation_[index_i], angular_vel_[index_i], dt);
}
//=================================================================================================//
template <typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
ShellStressRelaxationFirstHalfCK<Inner<OneLevel, Parameters...>>::UpdateKernel::
    UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : mass_(encloser.dv_mass_->DelegatedData(ex_policy)),
      vel_(encloser.dv_vel_->DelegatedData(ex_policy)),
      force_(encloser.dv_force_->DelegatedData(ex_policy)),
      force_prior_(encloser.dv_force_prior_->DelegatedData(ex_policy)),
      angular_vel_(encloser.dv_angular_vel_->DelegatedData(ex_policy)),
      dangular_vel_dt_(encloser.dv_dangular_vel_dt_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename... Parameters>
void ShellStressRelaxationFirstHalfCK<Inner<OneLevel, Parameters...>>::
    UpdateKernel::update(size_t index_i, Real dt)
{
    vel_[index_i] += (force_prior_[index_i] + force_[index_i]) / mass_[index_i] * dt;
    angular_vel_[index_i] += dangular_vel_dt_[index_i] * dt;
}
//=================================================================================================//
template <typename... Parameters>
ShellStressRelaxationSecondHalfCK<Inner<OneLevel, Parameters...>>::
    ShellStressRelaxationSecondHalfCK(Inner<Parameters...> &inner_relation)
    : BaseInteraction(inner_relation), BaseShellRelaxationCK(this->particles_),
      dv_B_(this->particles_->template getVariableByName<Matd>("LinearGradientCorrectionMatrix")) {}
//=================================================================================================//
template <typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
ShellStressRelaxationSecondHalfCK<Inner<OneLevel, Parameters...>>::InitializeKernel::
    InitializeKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : pos_(encloser.dv_pos_->DelegatedData(ex_policy)),
      vel_(encloser.dv_vel_->DelegatedData(ex_policy)),
      rotation_(encloser.dv_rotation_->DelegatedData(ex_policy)),
      angular_vel_(encloser.dv_angular_vel_->DelegatedData(ex_policy)),
      dpseudo_n_dt_(encloser.dv_dpseudo_n_dt_->DelegatedData(ex_policy)),
      pseudo_n_(encloser.dv_pseudo_n_->DelegatedData(ex_policy)),
      transformation_matrix0_(encloser.dv_transformation_matrix0_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename... Parameters>
void ShellStressRelaxationSecondHalfCK<Inner<OneLevel, Parameters...>>::
    InitializeKernel::initialize(size_t index_i, Real dt)
{
    pos_[index_i] += vel_[index_i] * dt * 0.5;
    rotation_[index_i] += angular_vel_[index_i] * dt * 0.5;
    dpseudo_n_dt_[index_i] = transformation_matrix0_[index_i].transpose() *
                             getVectorChangeRateAfterThinStructureRotation(localPseudoNormalCK<Vecd>(), rotation_[index_i], angular_vel_[index_i]);
    pseudo_n_[index_i] = transformation_matrix0_[index_i].transpose() *
                         getVectorAfterThinStructureRotation(localPseudoNormalCK<Vecd>(), rotation_[index_i]);
}
//=================================================================================================//
template <typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
ShellStressRelaxationSecondHalfCK<Inner<OneLevel, Parameters...>>::InteractKernel::
    InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
      vel_(encloser.dv_vel_->DelegatedData(ex_policy)),
      dpseudo_n_dt_(encloser.dv_dpseudo_n_dt_->DelegatedData(ex_policy)),
      transformation_matrix0_(encloser.dv_transformation_matrix0_->DelegatedData(ex_policy)),
      B_(encloser.dv_B_->DelegatedData(ex_policy)),
      dF_dt_(encloser.dv_dF_dt_->DelegatedData(ex_policy)),
      dF_bending_dt_(encloser.dv_dF_bending_dt_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename... Parameters>
void ShellStressRelaxationSecondHalfCK<Inner<OneLevel, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    const Vecd &vel_n_i = vel_[index_i];
    const Vecd &dpseudo_n_dt_i = dpseudo_n_dt_[index_i];
    const Matd &transformation_matrix_i = transformation_matrix0_[index_i];

    Matd deformation_gradient_change_rate_part_one = Matd::Zero();
    Matd deformation_gradient_change_rate_part_two = Matd::Zero();
    for (UnsignedInt n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];

        Vecd gradW_ijV_j = this->dW_ij(index_i, index_j) * Vol_[index_j] * this->e_ij(index_i, index_j);
        deformation_gradient_change_rate_part_one -= (vel_n_i - vel_[index_j]) * gradW_ijV_j.transpose();
        deformation_gradient_change_rate_part_two -= (dpseudo_n_dt_i - dpseudo_n_dt_[index_j]) * gradW_ijV_j.transpose();
    }
    dF_dt_[index_i] = transformation_matrix_i * deformation_gradient_change_rate_part_one *
                      transformation_matrix_i.transpose() * B_[index_i];
    dF_dt_[index_i].col(Dimensions - 1) = transformation_matrix_i * dpseudo_n_dt_[index_i];
    dF_bending_dt_[index_i] = transformation_matrix_i * deformation_gradient_change_rate_part_two *
                              transformation_matrix_i.transpose() * B_[index_i];
}
//=================================================================================================//
template <typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
ShellStressRelaxationSecondHalfCK<Inner<OneLevel, Parameters...>>::UpdateKernel::
    UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : F_(encloser.dv_F_->DelegatedData(ex_policy)),
      dF_dt_(encloser.dv_dF_dt_->DelegatedData(ex_policy)),
      F_bending_(encloser.dv_F_bending_->DelegatedData(ex_policy)),
      dF_bending_dt_(encloser.dv_dF_bending_dt_->DelegatedData(ex_policy)) {}
//=================================================================================================//
template <typename... Parameters>
void ShellStressRelaxationSecondHalfCK<Inner<OneLevel, Parameters...>>::
    UpdateKernel::update(size_t index_i, Real dt)
{
    F_[index_i] += dF_dt_[index_i] * dt * 0.5;
    F_bending_[index_i] += dF_bending_dt_[index_i] * dt * 0.5;
}
//=================================================================================================//
} // namespace thin_structure_dynamics
} // namespace SPH
#endif // THIN_STRUCTURE_DYNAMICS_CK_HPP
