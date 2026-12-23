#include "thin_structure_dynamics_ck.h"

#include "adaptation.h"
#include "base_particles.hpp"

namespace SPH
{
namespace thin_structure_dynamics
{
//=================================================================================================//
ShellAcousticTimeStepCK::ShellAcousticTimeStepCK(SPHBody &sph_body, Real CFL)
    : LocalDynamicsReduce<ReduceMin<Real>>(sph_body), CFL_(CFL),
      dv_vel_(particles_->registerStateVariable<Vecd>("Velocity")),
      dv_force_(particles_->registerStateVariable<Vecd>("Force")),
      dv_angular_vel_(particles_->registerStateVariable<Vecd>("AngularVelocity")),
      dv_dangular_vel_dt_(particles_->registerStateVariable<Vecd>("AngularAcceleration")),
      dv_force_prior_(particles_->registerStateVariable<Vecd>("ForcePrior")),
      dv_thickness_(particles_->getVariableByName<Real>("Thickness")),
      dv_mass_(particles_->getVariableByName<Real>("Mass"))
{
    ElasticSolid &elastic_solid = DynamicCast<ElasticSolid>(this, sph_body.getMatterMaterial());
    rho0_ = elastic_solid.ReferenceDensity();
    E0_ = elastic_solid.YoungsModulus();
    nu_ = elastic_solid.PoissonRatio();
    c0_ = elastic_solid.ReferenceSoundSpeed();
    smoothing_length_ = sph_body.getSPHAdaptation().ReferenceSmoothingLength();
}
//=================================================================================================//
BaseShellRelaxationCK::BaseShellRelaxationCK(BaseParticles *particles)
    : dv_thickness_(particles->getVariableByName<Real>("Thickness")),
      dv_mass_(particles->getVariableByName<Real>("Mass")),
      dv_pos_(particles->getVariableByName<Vecd>("Position")),
      dv_vel_(particles->registerStateVariable<Vecd>("Velocity")),
      dv_force_(particles->registerStateVariable<Vecd>("Force")),
      dv_force_prior_(particles->registerStateVariable<Vecd>("ForcePrior")),
      dv_n0_(particles->registerStateVariableFrom<Vecd>("InitialNormalDirection", "NormalDirection")),
      dv_pseudo_n_(particles->registerStateVariableFrom<Vecd>("PseudoNormal", "NormalDirection")),
      dv_dpseudo_n_dt_(particles->registerStateVariable<Vecd>("PseudoNormalChangeRate")),
      dv_dpseudo_n_d2t_(particles->registerStateVariable<Vecd>("PseudoNormal2ndOrderTimeDerivative")),
      dv_rotation_(particles->registerStateVariable<Vecd>("Rotation")),
      dv_angular_vel_(particles->registerStateVariable<Vecd>("AngularVelocity")),
      dv_dangular_vel_dt_(particles->registerStateVariable<Vecd>("AngularAcceleration")),
      dv_transformation_matrix0_(particles->getVariableByName<Matd>("TransformationMatrix")),
      dv_F_(particles->registerStateVariable<Matd>("DeformationGradient", IdentityMatrix<Matd>::value)),
      dv_dF_dt_(particles->registerStateVariable<Matd>("DeformationRate")),
      dv_F_bending_(particles->registerStateVariable<Matd>("BendingDeformationGradient")),
      dv_dF_bending_dt_(particles->registerStateVariable<Matd>("BendingDeformationRate")) {}
//=================================================================================================//
} // namespace thin_structure_dynamics
} // namespace SPH
