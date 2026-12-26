#ifndef BASE_PARTICLE_GENERATOR_HPP
#define BASE_PARTICLE_GENERATOR_HPP

#include "base_particle_generator.h"

#include "base_body.h"
#include "base_particles.hpp"
#include "io_environment.h"
#include "sph_system.h"

namespace SPH
{
//=================================================================================================//
template <typename ParticlesType>
ParticleGenerator<ParticlesType, Reload>::
    ParticleGenerator(SPHBody &sph_body, ParticlesType &particles, const std::string &reload_body_name)
    : ParticleGenerator<ParticlesType>(sph_body, particles)
{
    std::string reload_folder = IO::getEnvironment().ReloadFolder();
    if (!fs::exists(reload_folder))
    {
        std::cout << "\n Error: the particle reload folder:" << reload_folder << " is not exists" << std::endl;
        std::cout << __FILE__ << ':' << __LINE__ << std::endl;
        exit(1);
    }

    file_path_ = reload_folder + "/Reload.xml";
    body_name_ = reload_body_name;
}
//=================================================================================================//
template <typename ParticlesType>
void ParticleGenerator<ParticlesType, Reload>::prepareGeometricData()
{
    this->base_particles_.readReloadXmlFile(file_path_, body_name_);
}
//=================================================================================================//
template <typename ParticlesType>
void ParticleGenerator<ParticlesType, Reload>::setAllParticleBounds()
{
    this->base_particles_.initializeAllParticlesBoundsFromReload();
};
//=================================================================================================//
template <typename ParticlesType>
void ParticleGenerator<ParticlesType, Reload>::initializeDiscreteVariables()
{
    ParticleGenerator<ParticlesType>::initializeDiscreteVariablesFromReload();
}
//=================================================================================================//
} // namespace SPH
#endif // BASE_PARTICLE_GENERATOR_HPP
