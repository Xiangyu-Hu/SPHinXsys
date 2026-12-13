/**
 * @file test_3d_fzg_typec_piv_relax.cpp
 * @brief FZG Type C — relax gear/pinion/wall → Reload (oil is lattice at runtime).
 */
#include "fzg_typec_geometry.h"
#include "io_environment.h"

#include <cstring>
#include <filesystem>
#include <iostream>
#include <string>

namespace fs = std::filesystem;
using namespace SPH;
using namespace SPH::fzg_typec;

namespace
{
FzgTypeCParams g;
std::string reload_dir = "./reload";

void applyCli(int ac, char *av[], StdVec<char *> &sph_av)
{
    sph_av.push_back(av[0]);
    for (int i = 1; i < ac; ++i)
    {
        const char *arg = av[i];
        if (std::strncmp(arg, "--dp=", 5) == 0)
            g.particle_spacing_m = static_cast<Real>(std::atof(arg + 5));
        else if (std::strncmp(arg, "--gear-refine=", 14) == 0)
            g.gear_refine = static_cast<Real>(std::atof(arg + 14));
        else if (std::strncmp(arg, "--relax-steps=", 14) == 0)
            g.relax_steps = std::atoi(arg + 14);
        else if (std::strncmp(arg, "--reload-dir=", 13) == 0)
            reload_dir = arg + 13;
        else if (std::strncmp(arg, "--gear-stl=", 11) == 0)
            g.gear_stl = arg + 11;
        else if (std::strncmp(arg, "--pinion-stl=", 13) == 0)
            g.pinion_stl = arg + 13;
        else if (std::strncmp(arg, "--housing-stl=", 14) == 0)
            g.housing_stl = arg + 14;
        else if (std::strcmp(arg, "--help") == 0)
        {
            std::cout << "FZG Type C relax:\n"
                         "  --dp=0.0012 --gear-refine=1 --relax-steps=200 --reload-dir=\n"
                         "  --gear-stl= --pinion-stl= --housing-stl=\n";
            std::exit(0);
        }
        else
            sph_av.push_back(const_cast<char *>(arg));
    }
}
} // namespace

int main(int ac, char *av[])
{
#if !SPHINXSYS_USE_SYCL
    (void)ac;
    (void)av;
    std::cerr << "test_3d_fzg_typec_piv_relax requires SYCL build.\n";
    return 1;
#else
    StdVec<char *> sph_av;
    applyCli(ac, av, sph_av);

    for (const std::string &p : {g.gear_stl, g.pinion_stl, g.housing_stl})
    {
        if (!fs::exists(p))
        {
            std::cerr << "[fzg][relax] FATAL: missing STL \"" << p << "\"\n";
            return 2;
        }
    }

    SPHSystem sph_system(systemDomain(g), g.particle_spacing_m);
    sph_system.handleCommandlineOptions(static_cast<int>(sph_av.size()), sph_av.data());
    fs::create_directories(reload_dir);
    IO::getEnvironment().resetReloadFolder(reload_dir, true);

    printGeometryAudit(g, std::cout);
    std::cout << "[fzg][relax] reload_dir=" << reload_dir << " steps=" << g.relax_steps << "\n";

    SPHSolver sph_solver(sph_system);
    auto &main_methods = sph_solver.addParticleMethodContainer(par_ck);
    auto &host_methods = sph_solver.addParticleMethodContainer(par_host);

    StdVec<RealBody *> relax_bodies;
    StdVec<SPHBody *> reload_bodies;
    ParticleDynamicsGroup update_relation;
    ParticleDynamicsGroup relaxation_residual;
    ParticleDynamicsGroup surface_bounding;

    SolidBody gear(sph_system, makeShared<Gear24Shape>("Gear24", g));
    gear.defineAdaptationRatios(1.3, g.gear_refine);
    gear.defineMatterMaterial<Solid>(Real(7800));
    LevelSetShape &gear_ls = gear.defineBodyLevelSetShape(par_ck, g.gear_refine).correctLevelSetSign().cleanLevelSet();
    gear.generateParticles<BaseParticles, Lattice>();
    Inner<> gear_inner(gear);
    NearShapeSurface gear_near(gear);

    SolidBody pinion(sph_system, makeShared<Pinion16Shape>("Pinion16", g));
    pinion.defineAdaptationRatios(1.3, g.gear_refine);
    pinion.defineMatterMaterial<Solid>(Real(7800));
    LevelSetShape &pinion_ls =
        pinion.defineBodyLevelSetShape(par_ck, g.gear_refine).correctLevelSetSign().cleanLevelSet();
    pinion.generateParticles<BaseParticles, Lattice>();
    Inner<> pinion_inner(pinion);
    NearShapeSurface pinion_near(pinion);

    SolidBody wall(sph_system, makeShared<HousingWallShape>("WallBoundary", g));
    wall.defineAdaptationRatios(1.3, 1.0);
    wall.defineMatterMaterial<Solid>();
    LevelSetShape &wall_ls = wall.defineBodyLevelSetShape(par_ck).correctLevelSetSign().cleanLevelSet();
    wall.generateParticles<BaseParticles, Lattice>();
    Inner<> wall_inner(wall);
    NearShapeSurface wall_near(wall);

    // Avoid identifier `near`: Windows SDK defines it as an empty macro (minwindef.h).
    auto add_relax = [&](SolidBody &body, Inner<> &inner, NearShapeSurface &near_surface, LevelSetShape &ls) {
        reload_bodies.push_back(&body);
        relax_bodies.push_back(&body);
        host_methods.addStateDynamics<RandomizeParticlePositionCK>(body).exec();
        update_relation.add(&main_methods.addRelationDynamics(inner));
        relaxation_residual.add(
            &main_methods.addInteractionDynamics<KernelGradientIntegral, NoKernelCorrectionCK>(inner)
                 .addPostStateDynamics<LevelsetKernelGradientIntegral>(body, ls));
        surface_bounding.add(&main_methods.addStateDynamics<LevelsetBounding>(near_surface));
    };
    add_relax(gear, gear_inner, gear_near, gear_ls);
    add_relax(pinion, pinion_inner, pinion_near, pinion_ls);
    add_relax(wall, wall_inner, wall_near, wall_ls);

    auto &body_state_recorder = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(sph_system);
    auto &write_reload = main_methods.addIODynamics<ReloadParticleIOCK>(reload_bodies);

    std::cout << "[fzg][relax] n_gear=" << gear.getBaseParticles().TotalRealParticles()
              << " n_pinion=" << pinion.getBaseParticles().TotalRealParticles()
              << " n_wall=" << wall.getBaseParticles().TotalRealParticles() << "\n";
    if (gear.getBaseParticles().TotalRealParticles() == 0 || pinion.getBaseParticles().TotalRealParticles() == 0 ||
        wall.getBaseParticles().TotalRealParticles() == 0)
    {
        std::cerr << "[fzg][relax] FATAL: zero particles on a solid body\n";
        return 3;
    }

    body_state_recorder.writeToFile(0);
    if (g.relax_steps > 0)
    {
        ParticleDynamicsGroup update_configuration =
            main_methods.addCellLinkedListDynamics(relax_bodies) + update_relation;
        ReduceDynamicsGroup relaxation_scaling =
            main_methods.addReduceDynamics<ReduceMin, RelaxationScalingCK>(relax_bodies);
        ParticleDynamicsGroup update_particle_position =
            main_methods.addStateDynamics<PositionRelaxationCK>(relax_bodies) + surface_bounding;

        update_configuration.exec();
        for (int ite = 0; ite < g.relax_steps; ++ite)
        {
            update_configuration.exec();
            relaxation_residual.exec();
            const Real step = relaxation_scaling.exec();
            update_particle_position.exec(step);
            if (g.relax_vtp_every > 0 && ite > 0 && (ite % g.relax_vtp_every == 0))
            {
                std::cout << "[fzg][relax] step " << ite << "\n";
                body_state_recorder.writeToFile(ite);
            }
        }
    }
    body_state_recorder.writeToFile(g.relax_steps);
    write_reload.writeToFile(0);
    std::cout << "[fzg][relax] done; " << reload_dir << "/Reload.xml\n";
    return 0;
#endif
}
