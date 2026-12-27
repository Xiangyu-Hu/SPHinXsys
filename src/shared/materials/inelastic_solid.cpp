#include "inelastic_solid.h"
#include "base_particles.hpp"

namespace SPH
{
//=================================================================================================//
HardeningPlasticSolid::HardeningPlasticSolid(
    Real rho0, Real youngs_modulus, Real poisson_ratio, Real yield_stress, Real hardening_modulus)
    : PlasticSolid(rho0, youngs_modulus, poisson_ratio, yield_stress),
      dv_inverse_plastic_strain_(nullptr), dv_hardening_parameter_(nullptr),
      hardening_modulus_(hardening_modulus),
      inverse_plastic_strain_(nullptr), hardening_parameter_(nullptr)
{
    material_type_name_ = "HardeningPlasticSolid";
}
//=================================================================================================//
void HardeningPlasticSolid::initializeLocalParameters(BaseParticles *base_particles)
{
    PlasticSolid::initializeLocalParameters(base_particles);
    dv_inverse_plastic_strain_ = base_particles->registerStateVariable<Matd>(
        "InversePlasticRightCauchyStrain",
        [&](size_t i) -> Matd
        { return Matd::Identity(); });
    inverse_plastic_strain_ = dv_inverse_plastic_strain_->Data();
    dv_hardening_parameter_ = base_particles->registerStateVariable<Real>("HardeningParameter");
    hardening_parameter_ = dv_hardening_parameter_->Data();
    base_particles->addEvolvingVariable<Matd>(dv_inverse_plastic_strain_);
    base_particles->addEvolvingVariable<Real>(dv_hardening_parameter_);
}
//=================================================================================================//
Matd HardeningPlasticSolid::ElasticLeftCauchy(const Matd &F, size_t index_i, Real dt)
{
    Matd be = F * inverse_plastic_strain_[index_i] * F.transpose();
    Matd normalized_be = be * math::pow(be.determinant(), -Real(OneOverDimensions));
    Real normalized_be_isentropic = normalized_be.trace() * OneOverDimensions;
    Matd deviatoric_Kirchhoff = DeviatoricKirchhoff(normalized_be - normalized_be_isentropic * Matd::Identity());
    Real deviatoric_Kirchhoff_norm = deviatoric_Kirchhoff.norm();
    Real trial_function = deviatoric_Kirchhoff_norm -
                          sqrt_2_over_3_ * (hardening_modulus_ * hardening_parameter_[index_i] + yield_stress_);
    if (trial_function > 0.0)
    {
        Real renormalized_shear_modulus = normalized_be_isentropic * G0_;
        Real relax_increment = 0.5 * trial_function / (renormalized_shear_modulus + hardening_modulus_ / 3.0);
        hardening_parameter_[index_i] += sqrt_2_over_3_ * relax_increment;
        deviatoric_Kirchhoff -= 2.0 * renormalized_shear_modulus * relax_increment * deviatoric_Kirchhoff / deviatoric_Kirchhoff_norm;
        Matd relaxed_be = deviatoric_Kirchhoff / G0_ + normalized_be_isentropic * Matd::Identity();
        normalized_be = relaxed_be * math::pow(relaxed_be.determinant(), -Real(OneOverDimensions));
    }
    Matd inverse_F = F.inverse();
    Matd inverse_F_T = inverse_F.transpose();
    inverse_plastic_strain_[index_i] = inverse_F * normalized_be * inverse_F_T;

    return normalized_be;
}
//=================================================================================================//
Matd NonLinearHardeningPlasticSolid::ElasticLeftCauchy(const Matd &F, size_t index_i, Real dt)
{
    Matd normalized_F = F * math::pow(F.determinant(), -Real(OneOverDimensions));
    Matd normalized_be = normalized_F * inverse_plastic_strain_[index_i] * normalized_F.transpose();
    Real normalized_be_isentropic = normalized_be.trace() * OneOverDimensions;
    Matd deviatoric_Kirchhoff = DeviatoricKirchhoff(normalized_be - normalized_be_isentropic * Matd::Identity());
    Real deviatoric_Kirchhoff_norm = deviatoric_Kirchhoff.norm();

    Real relax_increment = 0.0;
    Real trial_function = deviatoric_Kirchhoff_norm - sqrt_2_over_3_ * NonlinearHardening(hardening_parameter_[index_i]);
    if (trial_function > 0.0)
    {
        Real renormalized_shear_modulus = normalized_be_isentropic * G0_;
        while (trial_function > Eps * deviatoric_Kirchhoff_norm)
        {
            Real function_relax_increment_derivative = -2.0 * renormalized_shear_modulus *
                                                       (1.0 + NonlinearHardeningDerivative(hardening_parameter_[index_i] + sqrt_2_over_3_ * relax_increment) /
                                                                  3.0 / renormalized_shear_modulus);
            relax_increment -= trial_function / function_relax_increment_derivative;

            trial_function = deviatoric_Kirchhoff_norm - sqrt_2_over_3_ * NonlinearHardening(hardening_parameter_[index_i] + sqrt_2_over_3_ * relax_increment) -
                             2.0 * renormalized_shear_modulus * relax_increment;
        }
        hardening_parameter_[index_i] += sqrt_2_over_3_ * relax_increment;
        deviatoric_Kirchhoff -= 2.0 * renormalized_shear_modulus * relax_increment * deviatoric_Kirchhoff / deviatoric_Kirchhoff_norm;
        Matd relaxed_be = deviatoric_Kirchhoff / G0_ + normalized_be_isentropic * Matd::Identity();
        normalized_be = relaxed_be * math::pow(relaxed_be.determinant(), -Real(OneOverDimensions));
    }

    Matd inverse_normalized_F = normalized_F.inverse();
    Matd inverse_normalized_F_T = inverse_normalized_F.transpose();
    inverse_plastic_strain_[index_i] = inverse_normalized_F * normalized_be * inverse_normalized_F_T;

    return normalized_be;
}
//=================================================================================================//
void ViscousPlasticSolid::initializeLocalParameters(BaseParticles *base_particles)
{
    PlasticSolid::initializeLocalParameters(base_particles);
    inverse_plastic_strain_ = base_particles->registerStateVariableData<Matd>(
        "InversePlasticRightCauchyStrain",
        [&](size_t i) -> Matd
        { return Matd::Identity(); });
    base_particles->addEvolvingVariable<Matd>("InversePlasticRightCauchyStrain");
};
//=================================================================================================//
Matd ViscousPlasticSolid::ElasticLeftCauchy(const Matd &F, size_t index_i, Real dt)
{
    Matd be = F * inverse_plastic_strain_[index_i] * F.transpose();
    Matd normalized_be = be * math::pow(be.determinant(), -Real(OneOverDimensions));
    Real normalized_be_isentropic = normalized_be.trace() * OneOverDimensions;
    Matd deviatoric_Kirchhoff = DeviatoricKirchhoff(normalized_be - normalized_be_isentropic * Matd::Identity());
    Real deviatoric_Kirchhoff_norm = deviatoric_Kirchhoff.norm();
    Real trial_function = deviatoric_Kirchhoff_norm - sqrt_2_over_3_ * yield_stress_;
    if (trial_function > 0.0)
    {
        Real renormalized_shear_modulus = normalized_be_isentropic * G0_;
        Real deviatoric_Kirchhoff_norm_Mid = 0.0;
        Real deviatoric_Kirchhoff_norm_Max = deviatoric_Kirchhoff_norm;
        Real deviatoric_Kirchhoff_norm_Min = sqrt_2_over_3_ * yield_stress_;
        Real predicted_func = 0.0;
        Real Precision = 1.0e-6;
        Real Relative_Error;
        Real inverse_power = Real(1.0f) / Real(Herschel_Bulkley_power_);
        do
        {
            deviatoric_Kirchhoff_norm_Mid = (deviatoric_Kirchhoff_norm_Max + deviatoric_Kirchhoff_norm_Min) / 2.0;
            predicted_func = math::pow(viscous_modulus_, inverse_power) * (deviatoric_Kirchhoff_norm_Mid - deviatoric_Kirchhoff_norm) +
                             2.0 * renormalized_shear_modulus * dt * math::pow((deviatoric_Kirchhoff_norm_Mid - sqrt_2_over_3_ * yield_stress_), inverse_power);
            if (predicted_func < 0.0)
            {
                deviatoric_Kirchhoff_norm_Min = deviatoric_Kirchhoff_norm_Mid;
            }
            else
            {
                deviatoric_Kirchhoff_norm_Max = deviatoric_Kirchhoff_norm_Mid;
            }
            Relative_Error = predicted_func / deviatoric_Kirchhoff_norm;
        } while (fabs(Relative_Error) >= Precision);

        deviatoric_Kirchhoff = deviatoric_Kirchhoff_norm_Mid * deviatoric_Kirchhoff / deviatoric_Kirchhoff_norm;
        Matd relaxed_be = deviatoric_Kirchhoff / G0_ + normalized_be_isentropic * Matd::Identity();
        normalized_be = relaxed_be * math::pow(relaxed_be.determinant(), -Real(OneOverDimensions));
    }

    Matd inverse_F = F.inverse();
    Matd inverse_F_T = inverse_F.transpose();
    inverse_plastic_strain_[index_i] = inverse_F * normalized_be * inverse_F_T;

    return normalized_be;
};
//=================================================================================================//
} // namespace SPH
