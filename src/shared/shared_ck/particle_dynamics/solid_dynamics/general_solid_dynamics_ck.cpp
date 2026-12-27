#include "general_solid_dynamics_ck.h"

#include "adaptation.h"
#include "base_kernel.h"
#include "base_particles.hpp"
#include "sph_system.h"

namespace SPH
{
namespace solid_dynamics
{
//=================================================================================================//
DistributingPointForcesCK::DistributingPointForcesCK(
    SPHBody &sph_body, std::vector<Vecd> point_forces, std::vector<Vecd> reference_positions,
    Real time_to_full_external_force, Real particle_spacing_ref, Real h_spacing_ratio)
    : LocalDynamics(sph_body),
      number_of_forces_(int(point_forces.size())),
      time_to_full_external_force_(time_to_full_external_force),
      sv_physical_time_(&sph_system_->svPhysicalTime()),
      dv_force_prior_(particles_->registerStateVariable<Vecd>("ForcePrior"))
{
    if (number_of_forces_ > max_point_forces_)
    {
        std::cout << "\n Error: DistributingPointForcesCK supports at most "
                  << max_point_forces_ << " point forces!" << std::endl;
        std::cout << __FILE__ << ':' << __LINE__ << std::endl;
        exit(1);
    }
    Kernel *kernel = getSPHAdaptation().getKernel();
    Real reference_smoothing_length = getSPHAdaptation().ReferenceSmoothingLength();
    Real smoothing_length = h_spacing_ratio * particle_spacing_ref;
    Real h_ratio = reference_smoothing_length / smoothing_length;
    Real cutoff_radius_sqr = pow(2.0 * smoothing_length, 2);
    Vecd *pos = particles_->getVariableDataByName<Vecd>("Position");
    for (int i = 0; i < max_point_forces_; ++i)
    {
        point_forces_[i] = Vecd::Zero();
        sum_of_weight_[i] = 0.0;
        dv_weight_[i] = nullptr;
    }
    for (int i = 0; i < number_of_forces_; ++i)
    {
        point_forces_[i] = point_forces[i];
        dv_weight_[i] = particles_->registerStateVariable<Real>("Weight_" + std::to_string(i));
        Real *weight = dv_weight_[i]->Data();
        for (size_t index = 0; index < particles_->TotalRealParticles(); ++index)
        {
            weight[index] = 0.0;
            Vecd displacement = reference_positions[i] - pos[index];
            if (displacement.squaredNorm() <= cutoff_radius_sqr)
            {
                weight[index] = kernel->W(h_ratio, displacement.norm(), displacement);
                sum_of_weight_[i] += weight[index];
            }
        }
    }
}
//=================================================================================================//
} // namespace solid_dynamics
} // namespace SPH
