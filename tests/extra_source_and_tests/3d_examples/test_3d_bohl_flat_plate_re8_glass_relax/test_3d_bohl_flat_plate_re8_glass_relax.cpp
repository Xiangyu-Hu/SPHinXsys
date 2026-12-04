/**
 * @file test_3d_bohl_flat_plate_re8_glass_relax.cpp
 * @brief Bohl Re≈8 flat-plate — lattice seed / relax → Reload.xml (open cup).
 */
#include "electromagnetic_ophelie_bohl_flat_plate_geometry.h"
#include "io_environment.h"
#include "sphinxsys.h"

#include <cstring>
#include <filesystem>
#include <iostream>
#include <string>

namespace fs = std::filesystem;
using namespace SPH;
using namespace SPH::electromagnetics::ophelie;

namespace
{
BohlFlatPlateCaseParams g_case = makeBohlRe8Params();
bool build_rotor = true;
bool build_glass = true;
bool build_wall = true;
bool relax_glass = false;
std::string reload_dir = "./reload";

void applyCli(int ac, char *av[], StdVec<char *> &sph_av)
{
    sph_av.push_back(av[0]);
    for (int i = 1; i < ac; ++i)
    {
        const char *arg = av[i];
        if (std::strncmp(arg, "--rotor-stl=", 12) == 0)
        {
            g_case.rotor_stl = arg + 12;
            continue;
        }
        if (std::strncmp(arg, "--fluid-stl=", 12) == 0)
        {
            g_case.fluid_stl = arg + 12;
            continue;
        }
        if (std::strncmp(arg, "--vessel-stl=", 13) == 0)
        {
            g_case.vessel_stl = arg + 13;
            continue;
        }
        if (std::strncmp(arg, "--dp=", 5) == 0)
        {
            g_case.particle_spacing_m = static_cast<Real>(std::atof(arg + 5));
            continue;
        }
        if (std::strncmp(arg, "--dp-rotor=", 11) == 0)
        {
            g_case.rotor_spacing_m = static_cast<Real>(std::atof(arg + 11));
            continue;
        }
        if (std::strncmp(arg, "--relax-steps=", 14) == 0)
        {
            g_case.relax_steps = std::atoi(arg + 14);
            continue;
        }
        if (std::strncmp(arg, "--relax-vtp-every=", 18) == 0)
        {
            g_case.relax_vtp_every = std::atoi(arg + 18);
            continue;
        }
        if (std::strcmp(arg, "--relax-glass") == 0)
        {
            relax_glass = true;
            continue;
        }
        if (std::strncmp(arg, "--bodies=", 9) == 0)
        {
            const std::string s = arg + 9;
            if (s == "all")
                build_rotor = build_glass = build_wall = true;
            else
            {
                build_rotor = s.find("rotor") != std::string::npos;
                build_glass = s.find("glass") != std::string::npos;
                build_wall = s.find("wall") != std::string::npos;
            }
            continue;
        }
        if (std::strncmp(arg, "--reload-dir=", 13) == 0)
        {
            reload_dir = arg + 13;
            continue;
        }
        if (std::strcmp(arg, "--help") == 0)
        {
            std::cout << "Bohl flat-plate relax (open cup):\n"
                         "  --dp=0.0012 --dp-rotor=0.00035 --relax-steps=200\n"
                         "  --bodies=all|glass,rotor,wall --reload-dir=\n"
                         "  --rotor-stl= --fluid-stl= --vessel-stl=\n";
            std::exit(0);
        }
        sph_av.push_back(const_cast<char *>(arg));
    }
}
} // namespace

int main(int ac, char *av[])
{
#if !SPHINXSYS_USE_SYCL
    (void)ac;
    (void)av;
    std::cerr << "test_3d_bohl_flat_plate_re8_glass_relax requires SYCL build.\n";
    return 1;
#else
    StdVec<char *> sph_av;
    applyCli(ac, av, sph_av);

    if (!build_rotor && !build_glass && !build_wall)
    {
        std::cerr << "[bohl][relax] --bodies must be all or subset of glass,rotor,wall\n";
        return 2;
    }
    for (const std::string &p : {g_case.rotor_stl, g_case.fluid_stl, g_case.vessel_stl})
    {
        if (!fs::exists(p))
        {
            std::cerr << "[bohl][relax] FATAL: missing STL \"" << p << "\" (cwd expects ./data)\n";
            return 2;
        }
    }

    const BoundingBoxd system_domain_bounds = bohlRelaxDomainBounds(g_case);
    SPHSystem sph_system(system_domain_bounds, g_case.particle_spacing_m);
    sph_system.handleCommandlineOptions(static_cast<int>(sph_av.size()), sph_av.data());
    fs::create_directories(reload_dir);
    IO::getEnvironment().resetReloadFolder(reload_dir, true);

    const Real rotor_refine = g_case.resolved_rotor_adaptation_ratio();
    const Real rotor_dp_eff = g_case.particle_spacing_m / rotor_refine;
    std::cout << "[bohl][relax] open_cup dp_global=" << g_case.particle_spacing_m
              << " rotor_refine=" << rotor_refine << " dp_rotor_eff=" << rotor_dp_eff
              << " Re~" << g_case.Re_nominal() << " period_s=" << g_case.period_s()
              << " reload_dir=" << reload_dir << "\n";
    bohlPrintGeometryAudit(g_case, std::cout);

    SPHSolver sph_solver(sph_system);
    auto &main_methods = sph_solver.addParticleMethodContainer(par_ck);
    auto &host_methods = sph_solver.addParticleMethodContainer(par_host);

    StdVec<RealBody *> relax_bodies;
    StdVec<SPHBody *> reload_bodies;
    ParticleDynamicsGroup update_relation;
    ParticleDynamicsGroup relaxation_residual;
    ParticleDynamicsGroup surface_bounding;

    UniquePtr<SolidBody> rotor_keeper;
    UniquePtr<SolidBody> glass_keeper;
    UniquePtr<SolidBody> wall_keeper;
    UniquePtr<Inner<>> rotor_inner_keeper;
    UniquePtr<Inner<>> glass_inner_keeper;
    UniquePtr<Inner<>> wall_inner_keeper;
    UniquePtr<NearShapeSurface> rotor_near_surface_keeper;
    UniquePtr<NearShapeSurface> glass_near_surface_keeper;
    UniquePtr<NearShapeSurface> wall_near_surface_keeper;

    auto add_relax_body = [&](SolidBody &body, Inner<> &inner, NearShapeSurface &near, LevelSetShape &ls,
                              bool do_relax) {
        reload_bodies.push_back(&body);
        if (!do_relax)
            return;
        relax_bodies.push_back(&body);
        host_methods.addStateDynamics<RandomizeParticlePositionCK>(body).exec();
        update_relation.add(&main_methods.addRelationDynamics(inner));
        relaxation_residual.add(
            &main_methods.addInteractionDynamics<KernelGradientIntegral, NoKernelCorrectionCK>(inner)
                 .addPostStateDynamics<LevelsetKernelGradientIntegral>(body, ls));
        surface_bounding.add(&main_methods.addStateDynamics<LevelsetBounding>(near));
    };

    if (build_rotor)
    {
        rotor_keeper = makeUnique<SolidBody>(sph_system, makeShared<BohlFlatPlateRotorShape>("Rotor", g_case));
        SolidBody &rotor = *rotor_keeper;
        rotor.defineAdaptationRatios(1.3, rotor_refine);
        rotor.defineMatterMaterial<Solid>(Real(7800));
        LevelSetShape &rotor_ls =
            rotor.defineBodyLevelSetShape(par_ck, rotor_refine).correctLevelSetSign().cleanLevelSet();
        rotor.generateParticles<BaseParticles, Lattice>();
        rotor_inner_keeper = makeUnique<Inner<>>(rotor);
        rotor_near_surface_keeper = makeUnique<NearShapeSurface>(rotor);
        add_relax_body(rotor, *rotor_inner_keeper, *rotor_near_surface_keeper, rotor_ls, /*do_relax=*/true);
    }

    if (build_glass)
    {
        glass_keeper =
            makeUnique<SolidBody>(sph_system, makeShared<BohlFlatPlateFluidShape>("GlassBody", g_case));
        SolidBody &glass = *glass_keeper;
        glass.defineAdaptation<SPHAdaptation>(1.0, 1.0);
        glass.defineMatterMaterial<Solid>();
        LevelSetShape &glass_ls = glass.defineBodyLevelSetShape(par_ck).correctLevelSetSign().cleanLevelSet();
        glass.generateParticles<BaseParticles, Lattice>();
        glass_inner_keeper = makeUnique<Inner<>>(glass);
        glass_near_surface_keeper = makeUnique<NearShapeSurface>(glass);
        add_relax_body(glass, *glass_inner_keeper, *glass_near_surface_keeper, glass_ls, relax_glass);
    }

    if (build_wall)
    {
        wall_keeper =
            makeUnique<SolidBody>(sph_system, makeShared<BohlFlatPlateWallShape>("WallBoundary", g_case));
        SolidBody &wall = *wall_keeper;
        wall.defineAdaptationRatios(1.3, 1.0);
        wall.defineMatterMaterial<Solid>();
        LevelSetShape &wall_ls = wall.defineBodyLevelSetShape(par_ck).correctLevelSetSign().cleanLevelSet();
        wall.generateParticles<BaseParticles, Lattice>();
        wall_inner_keeper = makeUnique<Inner<>>(wall);
        wall_near_surface_keeper = makeUnique<NearShapeSurface>(wall);
        add_relax_body(wall, *wall_inner_keeper, *wall_near_surface_keeper, wall_ls, /*do_relax=*/true);
    }

    auto &body_state_recorder = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(sph_system);
    auto &write_particle_reload_files = main_methods.addIODynamics<ReloadParticleIOCK>(reload_bodies);

    const size_t n_rotor = build_rotor ? rotor_keeper->getBaseParticles().TotalRealParticles() : 0;
    const size_t n_glass = build_glass ? glass_keeper->getBaseParticles().TotalRealParticles() : 0;
    const size_t n_wall = build_wall ? wall_keeper->getBaseParticles().TotalRealParticles() : 0;
    std::cout << "[bohl][relax] n_rotor=" << n_rotor << " n_glass=" << n_glass << " n_wall=" << n_wall
              << " n_lid=0 steps=" << g_case.relax_steps << "\n";

    if (build_rotor && n_rotor == 0)
    {
        std::cerr << "[bohl][relax] FATAL: rotor has 0 particles\n";
        return 3;
    }
    if (build_wall && build_rotor)
    {
        BaseParticles *glass_ptr = build_glass ? &glass_keeper->getBaseParticles() : nullptr;
        const bool ok = bohlCheckSeedCoverage(wall_keeper->getBaseParticles(), rotor_keeper->getBaseParticles(),
                                              glass_ptr, g_case, std::cout);
        if (!ok)
        {
            std::cerr << "[bohl][relax] FATAL: seed_coverage_pass=0 "
                         "(need plate thickness layers and near-zero glass inside plate AABB).\n";
            return 4;
        }
    }

    body_state_recorder.writeToFile(0);

    if (!relax_bodies.empty() && g_case.relax_steps > 0)
    {
        ParticleDynamicsGroup update_configuration =
            main_methods.addCellLinkedListDynamics(relax_bodies) + update_relation;
        ReduceDynamicsGroup relaxation_scaling =
            main_methods.addReduceDynamics<ReduceMin, RelaxationScalingCK>(relax_bodies);
        ParticleDynamicsGroup update_particle_position =
            main_methods.addStateDynamics<PositionRelaxationCK>(relax_bodies);
        update_particle_position = update_particle_position + surface_bounding;

        update_configuration.exec();
        for (int ite = 0; ite < g_case.relax_steps; ++ite)
        {
            update_configuration.exec();
            relaxation_residual.exec();
            const Real relaxation_step = relaxation_scaling.exec();
            update_particle_position.exec(relaxation_step);
            if (g_case.relax_vtp_every > 0 && ite > 0 && (ite % g_case.relax_vtp_every == 0))
            {
                std::cout << "[bohl][relax] step " << ite << "\n";
                body_state_recorder.writeToFile(ite);
            }
        }
    }

    body_state_recorder.writeToFile(g_case.relax_steps);
    write_particle_reload_files.writeToFile(0);
    std::cout << "[bohl][relax] done; " << reload_dir << "/Reload.xml\n";
    return 0;
#endif
}
