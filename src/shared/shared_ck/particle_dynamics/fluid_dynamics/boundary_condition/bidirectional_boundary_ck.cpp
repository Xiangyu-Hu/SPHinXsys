#include "bidirectional_boundary_ck.h"

#include "adaptation.h"

namespace SPH
{
namespace fluid_dynamics
{
//=================================================================================================//
BufferIndicationCK::BufferIndicationCK(OrientedBoxByCell &oriented_box_part)
    : BaseLocalDynamics<OrientedBoxByCell>(oriented_box_part),
      sv_oriented_box_(oriented_box_part.svOrientedBox()),
      dv_pos_(particles_->getVariableByName<Vecd>("Position")),
      particle_group_manager_(particles_->getParticleGroupManager()),
      buffer_indication_(particle_group_manager_.registerGroup(oriented_box_part.PartIDName()))
{
    particle_group_manager_.registerUnionGroup("AllBufferParticles");
    particle_group_manager_.addToUnionGroup("AllBufferParticles", oriented_box_part.PartIDName());
}
//=================================================================================================//
BufferOutflowIndication::BufferOutflowIndication(OrientedBoxByCell &oriented_box_part)
    : BaseLocalDynamics<OrientedBoxByCell>(oriented_box_part),
      part_id_(oriented_box_part.getPartID()),
      sv_oriented_box_(oriented_box_part.svOrientedBox()),
      sv_total_real_particles_(particles_->svTotalRealParticles()),
      dv_buffer_indicator_(particles_->registerStateVariable<int>("BufferIndicator")),
      dv_pos_(particles_->getVariableByName<Vecd>("Position")),
      particle_group_manager_(particles_->getParticleGroupManager()),
      life_status_(particle_group_manager_.registerGroup("LifeStatus")),
      buffer_indication_(particle_group_manager_.getGroupMask(oriented_box_part.PartIDName())){}
//=================================================================================================//
OutflowParticleDeletion::OutflowParticleDeletion(SPHBody &sph_body)
    : LocalDynamics(sph_body),
      remove_real_particle_method_(particles_),
      particle_group_manager_(particles_->getParticleGroupManager()),
      life_status_(particle_group_manager_.getGroupMask("LifeStatus")) {}
//=================================================================================================//
} // namespace fluid_dynamics
} // namespace SPH
