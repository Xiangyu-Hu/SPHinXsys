#ifndef ELASTIC_SOLID_HPP
#define ELASTIC_SOLID_HPP

#include "elastic_solid.h"

namespace SPH
{
//=================================================================================================//
template <typename ExecutionPolicy>
LinearElasticSolid::ConstituteKernel::ConstituteKernel(
    const ExecutionPolicy &ex_policy, LinearElasticSolid &encloser)
    : rho0_(encloser.ReferenceDensity()), K0_(encloser.BulkModulus()), G0_(encloser.ShearModulus()),
      c0_(encloser.ReferenceSoundSpeed()), cs0_(encloser.ShearWaveSpeed()),
      lambda0_(encloser.lambda0_) {}
//=================================================================================================//
inline Matd LinearElasticSolid::ConstituteKernel::ElasticLeftCauchy(
    const Matd &F, size_t index_i, Real dt)
{
    Matd be = F * F.transpose();
    return be * math::pow(be.determinant(), -Real(OneOverDimensions));
}
//=================================================================================================//
inline Real LinearElasticSolid::ConstituteKernel::VolumetricKirchhoff(Real J)
{
    return K0_ * J * (J - 1);
}
//=================================================================================================//
inline Matd LinearElasticSolid::ConstituteKernel::DeviatoricKirchhoff(const Matd &deviatoric_be)
{
    return G0_ * deviatoric_be;
}
//=================================================================================================//
template <typename ScalingType>
Matd LinearElasticSolid::ConstituteKernel::NumericalDampingLeftCauchy(
    const Matd &deformation, const Matd &deformation_rate, const ScalingType &scaling, size_t index_i)
{
    Matd strain_rate = 0.5 * (deformation_rate * deformation.transpose() +
                              deformation * deformation_rate.transpose());
    Matd normal_rate = strain_rate.diagonal().asDiagonal();
    return 0.5 * rho0_ * (cs0_ * (strain_rate - normal_rate) + c0_ * normal_rate) * scaling;
}
//=================================================================================================//
inline Real LinearElasticSolid::ConstituteKernel::PairNumericalDamping(Real dE_dt_ij, Real smoothing_length)
{
    return 0.5 * rho0_ * c0_ * dE_dt_ij * smoothing_length;
}
//=================================================================================================//
inline Matd LinearElasticSolid::ConstituteKernel::StressPK1(const Matd &F, size_t index_i)
{
    Matd strain = 0.5 * (F.transpose() + F) - Matd::Identity();
    return F * (lambda0_ * strain.trace() * Matd::Identity() + 2.0 * G0_ * strain);
}
//=================================================================================================//
inline Matd LinearElasticSolid::ConstituteKernel::StressCauchy(const Matd &almansi_strain, size_t index_i)
{
    return lambda0_ * almansi_strain.trace() * Matd::Identity() + 2.0 * G0_ * almansi_strain;
}
//=================================================================================================//
template <typename ScalingType>
Matd LinearElasticSolid::ConstituteKernel::NumericalDampingRightCauchy(
    const Matd &deformation, const Matd &deformation_rate, const ScalingType &scaling, size_t index_i)
{
    Matd strain_rate = 0.5 * (deformation_rate.transpose() * deformation +
                              deformation.transpose() * deformation_rate);
    Matd normal_rate = strain_rate.diagonal().asDiagonal();
    return 0.5 * rho0_ * (cs0_ * (strain_rate - normal_rate) + c0_ * normal_rate) * scaling;
}
//=================================================================================================//
template <typename ExecutionPolicy>
SaintVenantKirchhoffSolid::ConstituteKernel::ConstituteKernel(
    const ExecutionPolicy &ex_policy, SaintVenantKirchhoffSolid &encloser)
    : LinearElasticSolid::ConstituteKernel(ex_policy, encloser) {}
//=================================================================================================//
inline Matd SaintVenantKirchhoffSolid::ConstituteKernel::StressPK1(const Matd &F, size_t index_i)
{
    Matd strain = 0.5 * (F.transpose() * F - Matd::Identity());
    return F * (lambda0_ * strain.trace() * Matd::Identity() + 2.0 * G0_ * strain);
}
//=================================================================================================//
template <typename ExecutionPolicy>
NeoHookeanSolid::ConstituteKernel::ConstituteKernel(
    const ExecutionPolicy &ex_policy, NeoHookeanSolid &encloser)
    : LinearElasticSolid::ConstituteKernel(ex_policy, encloser) {}
//=================================================================================================//
inline Real NeoHookeanSolid::ConstituteKernel::VolumetricKirchhoff(Real J)
{
    return 0.5 * K0_ * (J * J - 1);
}
//=================================================================================================//
} // namespace SPH
#endif // ELASTIC_SOLID_HPP