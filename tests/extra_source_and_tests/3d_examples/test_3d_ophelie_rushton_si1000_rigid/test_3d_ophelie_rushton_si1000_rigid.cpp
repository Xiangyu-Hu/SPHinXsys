/**
 * @file test_3d_ophelie_rushton_si1000_rigid.cpp
 * @brief Si1000 Rushton — isothermal prescribed-rigid rotor (Hall / client CAD).
 *
 * Single-phase Newtonian laminar; no heat / EM / elastic FSI.
 * Prerequisite: test_3d_ophelie_rushton_si1000_glass_relax --bodies=all → Reload.xml
 *
 * Acceptance sampling (phase Vr vs Hall LDA) is post-processed separately with
 * docs/.../rushton_si1000/tools/compare_velocity.py — this binary focuses on flow.
 */
#include "electromagnetic_ophelie_boussinesq.h"
#include "electromagnetic_ophelie_device_sync.h"
#include "electromagnetic_ophelie_rushton_phase_probe.h"
#include "electromagnetic_ophelie_rushton_si1000_geometry.h"
#include "io_environment.h"
#include "sphinxsys.h"

#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

namespace fs = std::filesystem;

using namespace SPH;
using namespace SPH::electromagnetics::ophelie;

namespace
{
inline bool reloadXmlExists(const std::string &folder)
{
    return fs::exists(fs::path(folder) / "Reload.xml");
}

inline std::string resolveDefaultReloadFolder()
{
    const StdVec<std::string> candidates = {
        "./reload",
        "../reload",
        "../../test_3d_ophelie_rushton_si1000_glass_relax/bin/reload",
        "../../../test_3d_ophelie_rushton_si1000_glass_relax/bin/reload",
    };
    for (const std::string &candidate : candidates)
        if (reloadXmlExists(candidate))
            return candidate;
    return candidates.front();
}

struct RigidCli
{
    std::string reload_dir = resolveDefaultReloadFolder();
    std::string rotor_stl = "./data/rotor_union_m.stl";
    std::string geometry = "hall_nominal"; // or client_cad
    Real end_time = Real(0.5);             // 20 rev at 40 rps; override for long windows
    Real c0 = Real(20);
    Real omega_ramp_s = Real(0.05); // 2 rev ramp
    Real rpm = Real(-1);            // <0 → use geometry default 2400
    Real dp = Real(-1);             // <0 → use geometry default
    Real freeboard = Real(-1);      // <0 → use geometry default (5 mm air under lid)
    /** SPHinXsys still-water style: seed hydrostatic ρ/p before gravity (default ON). */
    bool hydrostatic_ic = true;
    /**
     * Optional gravity-only prefix (rotor held still), like still_water relax_time.
     * Spin ramp uses max(0, t - hydro_settle). Default 0; G1 may use e.g. 0.05.
     */
    Real hydro_settle = Real(0);
    Real state_record_interval = Real(0.025);
    int screen_every = 50;
    Real max_wall_hours = Real(24.0);
    bool state_recording = true;
    std::string summary_json = "rushton_si1000_rigid_summary.json";
    /** Phase Vr sampling window in impeller revolutions (steady-state). */
    Real sample_start_revs = Real(5);
    Real sample_stop_revs = Real(1.0e9); // effectively end_time
    int sample_every_adv = 2;            // host sample stride
    std::string phase_csv_hall = "./output/sph_hall_height.csv";
    std::string phase_csv_rice = "./output/sph_rice_height.csv";
    /** +1 = CCW about +Z (RH); kit says top-view CW → use -1. */
    Real omega_sign = Real(-1);
    /** Advection stride for cavity breach census (0 disables). */
    int breach_every = 50;
};

struct BreachCensus
{
    size_t n_total = 0;
    size_t n_inside = 0;
    size_t n_below_floor = 0;
    size_t n_above_lid = 0;
    size_t n_outside_radius = 0;
    size_t n_baffle_solid = 0;
    Real max_penetration_m = 0;
    Real first_z = 0, first_r = 0;
    bool have_first = false;
};

inline BreachCensus hostRushtonBreachCensus(BaseParticles &particles, const RushtonSi1000CaseParams &c, Real tol)
{
    syncVariableToHost<Vecd>(particles, "Position");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const size_t n = particles.TotalRealParticles();
    BreachCensus s;
    s.n_total = n;
    const Real z0 = c.z_floor_face_m();
    const Real z1 = c.z_lid_face_m();
    const Real R = c.R_inner_m();
    const Real tw = Real(0.5) * c.baffle_thickness_m;
    const Real ww = c.baffle_width_m;
    const Real r_baffle_lo = R - ww;
    for (size_t i = 0; i < n; ++i)
    {
        if (!std::isfinite(static_cast<double>(pos[i][0])))
            continue;
        const Real x = pos[i][0], y = pos[i][1], z = pos[i][2];
        const Real r = std::hypot(x, y);
        Real pen = 0;
        bool bad = false;
        if (z < z0 - tol)
        {
            ++s.n_below_floor;
            pen = std::max(pen, z0 - z);
            bad = true;
        }
        if (z > z1 + tol)
        {
            ++s.n_above_lid;
            pen = std::max(pen, z - z1);
            bad = true;
        }
        if (r > R + tol)
        {
            ++s.n_outside_radius;
            pen = std::max(pen, r - R);
            bad = true;
        }
        // Axis-aligned baffle slabs (parametric wall bricks).
        const bool in_radial = (r >= r_baffle_lo - tol) && (r <= R + tol);
        if (in_radial && ((std::abs(y) <= tw + tol && std::abs(x) >= r_baffle_lo - tol) ||
                          (std::abs(x) <= tw + tol && std::abs(y) >= r_baffle_lo - tol)))
        {
            // Interior of baffle plate (away from free fluid by >tol into solid).
            const bool in_solid_y = (std::abs(y) < tw - Real(0.25) * tol) && (std::abs(x) >= r_baffle_lo);
            const bool in_solid_x = (std::abs(x) < tw - Real(0.25) * tol) && (std::abs(y) >= r_baffle_lo);
            if (in_solid_y || in_solid_x)
            {
                ++s.n_baffle_solid;
                pen = std::max(pen, tw - std::min(std::abs(x), std::abs(y)));
                bad = true;
            }
        }
        if (!bad)
            ++s.n_inside;
        else
        {
            s.max_penetration_m = std::max(s.max_penetration_m, pen);
            if (!s.have_first)
            {
                s.have_first = true;
                s.first_z = z;
                s.first_r = r;
            }
        }
    }
    return s;
}

inline Vecd rotateAboutAxis(const Vecd &rel, const Vecd &axis, Real c, Real s)
{
    return rel * c + axis.cross(rel) * s + axis * (axis.dot(rel) * (Real(1) - c));
}

inline void omegaThetaRamp(Real t, Real tramp, Real omega_max, Real &omega, Real &theta)
{
    if (tramp <= TinyReal)
    {
        omega = omega_max;
        theta = omega_max * t;
        return;
    }
    if (t < tramp)
    {
        omega = omega_max * (t / tramp);
        theta = omega_max * (t * t) / (Real(2) * tramp);
    }
    else
    {
        omega = omega_max;
        theta = omega_max * (Real(0.5) * tramp + (t - tramp));
    }
}

inline void applyRigidSpinDrive(BaseParticles &particles, const StdVec<size_t> &ids, const StdVec<Vecd> &pos0,
                                const StdVec<Vecd> &n0, const Vecd &center, const Vecd &axis, Real theta, Real omega)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, "Velocity");
    syncVariableToHost<Vecd>(particles, "AverageVelocity");
    syncVariableToHost<Vecd>(particles, "NormalDirection");

    Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    Vecd *vel = particles.getVariableDataByName<Vecd>("Velocity");
    Vecd *vel_ave = particles.getVariableDataByName<Vecd>("AverageVelocity");
    Vecd *n_dir = particles.getVariableDataByName<Vecd>("NormalDirection");
    const Vecd e = axis.normalized();
    const Real c = std::cos(theta);
    const Real s = std::sin(theta);
    for (size_t k = 0; k < ids.size(); ++k)
    {
        const size_t i = ids[k];
        const Vecd rotated = rotateAboutAxis(pos0[i] - center, e, c, s);
        pos[i] = center + rotated;
        vel[i] = e.cross(rotated) * omega;
        vel_ave[i] = vel[i];
        n_dir[i] = rotateAboutAxis(n0[i], e, c, s);
    }
    syncVariableToDevice<Vecd>(particles, "Position");
    syncVariableToDevice<Vecd>(particles, "Velocity");
    syncVariableToDevice<Vecd>(particles, "AverageVelocity");
    syncVariableToDevice<Vecd>(particles, "NormalDirection");
}

void applyCli(int ac, char *av[], RigidCli &cli, StdVec<char *> &sph_av)
{
    sph_av.push_back(av[0]);
    for (int i = 1; i < ac; ++i)
    {
        const char *arg = av[i];
        if (std::strncmp(arg, "--reload-dir=", 13) == 0)
            cli.reload_dir = arg + 13;
        else if (std::strncmp(arg, "--rotor-stl=", 12) == 0)
            cli.rotor_stl = arg + 12;
        else if (std::strncmp(arg, "--geometry=", 11) == 0)
            cli.geometry = arg + 11;
        else if (std::strncmp(arg, "--end-time=", 11) == 0)
            cli.end_time = static_cast<Real>(std::atof(arg + 11));
        else if (std::strncmp(arg, "--c0=", 5) == 0)
            cli.c0 = static_cast<Real>(std::atof(arg + 5));
        else if (std::strncmp(arg, "--omega-ramp=", 13) == 0)
            cli.omega_ramp_s = static_cast<Real>(std::atof(arg + 13));
        else if (std::strncmp(arg, "--rpm=", 6) == 0)
            cli.rpm = static_cast<Real>(std::atof(arg + 6));
        else if (std::strncmp(arg, "--dp=", 5) == 0)
            cli.dp = static_cast<Real>(std::atof(arg + 5));
        else if (std::strncmp(arg, "--freeboard=", 12) == 0)
            cli.freeboard = static_cast<Real>(std::atof(arg + 12));
        else if (std::strcmp(arg, "--hydrostatic-ic") == 0)
            cli.hydrostatic_ic = true;
        else if (std::strcmp(arg, "--no-hydrostatic-ic") == 0)
            cli.hydrostatic_ic = false;
        else if (std::strncmp(arg, "--hydro-settle=", 15) == 0)
            cli.hydro_settle = static_cast<Real>(std::atof(arg + 15));
        else if (std::strncmp(arg, "--state-record-interval=", 24) == 0)
            cli.state_record_interval = static_cast<Real>(std::atof(arg + 24));
        else if (std::strncmp(arg, "--max-wall-hours=", 17) == 0)
            cli.max_wall_hours = static_cast<Real>(std::atof(arg + 17));
        else if (std::strncmp(arg, "--summary-json=", 15) == 0)
            cli.summary_json = arg + 15;
        else if (std::strncmp(arg, "--sample-start-revs=", 20) == 0)
            cli.sample_start_revs = static_cast<Real>(std::atof(arg + 20));
        else if (std::strncmp(arg, "--sample-stop-revs=", 19) == 0)
            cli.sample_stop_revs = static_cast<Real>(std::atof(arg + 19));
        else if (std::strncmp(arg, "--sample-every=", 15) == 0)
            cli.sample_every_adv = std::max(1, std::atoi(arg + 15));
        else if (std::strncmp(arg, "--phase-csv-hall=", 17) == 0)
            cli.phase_csv_hall = arg + 17;
        else if (std::strncmp(arg, "--phase-csv-rice=", 17) == 0)
            cli.phase_csv_rice = arg + 17;
        else if (std::strncmp(arg, "--omega-sign=", 13) == 0)
            cli.omega_sign = static_cast<Real>(std::atof(arg + 13));
        else if (std::strncmp(arg, "--breach-every=", 15) == 0)
            cli.breach_every = std::max(0, std::atoi(arg + 15));
        else if (std::strcmp(arg, "--no-state-recording") == 0)
            cli.state_recording = false;
        else if (std::strcmp(arg, "--help") == 0)
        {
            std::cout << "Rushton Si1000 isothermal rigid:\n"
                         "  --geometry=hall_nominal|client_cad --reload-dir= --rotor-stl=\n"
                         "  --end-time= --rpm= --dp= --freeboard= (air under lid; default 0.005)\n"
                         "  --hydrostatic-ic / --no-hydrostatic-ic  (default ON; still-water ρ/p)\n"
                         "  --hydro-settle= (rotor-still gravity prefix; default 0)\n"
                         "  --c0= --omega-ramp= --state-record-interval=\n"
                         "  --sample-start-revs= --sample-stop-revs= --sample-every=\n"
                         "  --phase-csv-hall= --phase-csv-rice= --omega-sign=+1|-1\n"
                         "  --breach-every= (default 50; 0 off)\n";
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
    std::cerr << "test_3d_ophelie_rushton_si1000_rigid requires SYCL build.\n";
    return 1;
#else
    RigidCli cli;
    StdVec<char *> sph_av;
    applyCli(ac, av, cli, sph_av);
    fs::create_directories("./output");

    RushtonSi1000CaseParams g_case =
        (cli.geometry == "client_cad") ? makeRushtonClientCadParams() : makeRushtonHallNominalParams();
    g_case.rotor_stl = cli.rotor_stl;
    if (cli.rpm >= 0)
        g_case.rpm = cli.rpm; // allow --rpm=0 for G1 hydrostatic
    if (cli.dp > 0)
        g_case.particle_spacing_m = cli.dp;
    if (cli.freeboard >= 0)
        g_case.freeboard_m = cli.freeboard;

    if (!reloadXmlExists(cli.reload_dir))
    {
        std::cerr << "[rushton][rigid] FATAL: missing " << cli.reload_dir
                  << "/Reload.xml. Run test_3d_ophelie_rushton_si1000_glass_relax --bodies=all.\n";
        return 2;
    }
    if (!fs::exists(cli.rotor_stl))
    {
        std::cerr << "[rushton][rigid] FATAL: missing rotor STL \"" << cli.rotor_stl << "\"\n";
        return 2;
    }

    const Real rho0 = g_case.rho_kg_m3;
    const Real mu = g_case.mu_Pa_s;
    const Real omega_sign = (cli.omega_sign >= 0) ? Real(1) : Real(-1);
    const Real omega_max = omega_sign * g_case.omega_rad_s();
    const Vecd axis = g_case.rotation_axis();
    const Vecd center = g_case.rotation_center();
    const Real dp = g_case.particle_spacing_m;
    const Real Vtip = g_case.tip_speed_mps();

    const BoundingBoxd flow_bounds = rushtonRelaxDomainBounds(g_case);
    SPHSystem sph_system(flow_bounds, dp);
    sph_system.setReloadParticles(true);
    sph_system.handleCommandlineOptions(static_cast<int>(sph_av.size()), sph_av.data());
    IO::getEnvironment().resetReloadFolder(cli.reload_dir, true);

    const Real rotor_refine = g_case.resolved_rotor_adaptation_ratio();
    SolidBody rotor(sph_system, makeShared<RushtonSi1000RotorShape>("Rotor", g_case));
    rotor.defineAdaptationRatios(1.3, rotor_refine);
    rotor.defineMatterMaterial<Solid>(Real(7800));
    rotor.generateParticles<BaseParticles, Reload>(rotor.Name());
    rotor.getBaseParticles().registerStateVariable<Vecd>("Velocity");
    rotor.getBaseParticles().registerStateVariable<Vecd>("AverageVelocity");
    rotor.getBaseParticles().registerStateVariable<Vecd>("AverageAcceleration");
    rotor.getBaseParticles().addEvolvingVariable<Vecd>("Velocity");
    rotor.getBaseParticles().addEvolvingVariable<Vecd>("AverageVelocity");

    const Real wall_thickness = Real(4) * dp;
    SolidBody wall(sph_system,
                   makeShared<RushtonSi1000ParametricWallShape>("WallBoundary", g_case, wall_thickness));
    wall.defineAdaptationRatios(1.3, 1.0);
    wall.defineMatterMaterial<Solid>();
    (void)wall.defineBodyLevelSetShape(par_ck).correctLevelSetSign().cleanLevelSet();
    wall.generateParticles<BaseParticles, Reload>(wall.Name());

    SolidBody lid(sph_system, makeShared<RushtonSi1000FlatLidWallShape>("LidBoundary", g_case, wall_thickness));
    lid.defineAdaptationRatios(1.3, 1.0);
    lid.defineMatterMaterial<Solid>();
    (void)lid.defineBodyLevelSetShape(par_ck).correctLevelSetSign().cleanLevelSet();
    lid.generateParticles<BaseParticles, Reload>(lid.Name());

    FluidBody glass(sph_system, makeShared<RushtonSi1000GlassFluidShape>("GlassBody", g_case));
    glass.defineAdaptation<SPHAdaptation>(1.15, 1.0);
    glass.defineMatterMaterial<WeaklyCompressibleFluid>(rho0, cli.c0);
    glass.addMaterialProperty<Viscosity>(mu);
    glass.generateParticles<BaseParticles, Reload>(glass.Name());

    const size_t n_rotor = rotor.getBaseParticles().TotalRealParticles();
    const size_t n_wall = wall.getBaseParticles().TotalRealParticles();
    const size_t n_lid = lid.getBaseParticles().TotalRealParticles();
    const size_t n_glass = glass.getBaseParticles().TotalRealParticles();
    const Real dp_reload = inferParticleSpacingFromVolume(glass.getBaseParticles());
    const Real dp_rotor_reload = inferParticleSpacingFromVolume(rotor.getBaseParticles());
    std::cout << "[rushton][rigid] geometry=" << rushtonGeometryVersionName(g_case.geometry_version)
              << " reload n_glass=" << n_glass << " n_rotor=" << n_rotor << " n_wall=" << n_wall
              << " n_lid=" << n_lid << " Re~" << g_case.Re_nominal() << " Vtip=" << Vtip << " m/s"
              << " dp_cli=" << dp << " dp_reload_glass=" << dp_reload << " dp_reload_rotor=" << dp_rotor_reload
              << " rotor_refine=" << rotor_refine << " z_floor=" << g_case.z_floor_face_m()
              << " z_fs=" << g_case.z_free_surface_m() << " z_lid=" << g_case.z_lid_face_m()
              << " freeboard=" << g_case.freeboard_m << "\n";
    if (n_rotor == 0 || n_wall == 0 || n_lid == 0 || n_glass == 0)
    {
        std::cerr << "[rushton][rigid] empty body in Reload.xml (need WallBoundary+LidBoundary from new relax)\n";
        return 1;
    }
    if (!(dp_reload > TinyReal))
    {
        std::cerr << "[rushton][rigid] FATAL: could not infer glass spacing from Reload VolumetricMeasure\n";
        return 2;
    }
    {
        const Real rel = std::abs(dp_reload - dp) / std::max(dp, TinyReal);
        if (rel > Real(0.05))
        {
            std::cerr << "[rushton][rigid] FATAL: --dp=" << dp << " disagrees with Reload glass spacing "
                      << dp_reload << " (rel=" << rel << " > 5%). Re-relax at matching dp or fix --dp.\n";
            return 2;
        }
    }

    StdVec<size_t> clamp_ids(n_rotor);
    for (size_t i = 0; i < n_rotor; ++i)
        clamp_ids[i] = i;

    Inner<> glass_inner(glass);
    // Acoustic / density: wall + free-slip lid + rotor. Viscous no-slip: wall + rotor only (omit lid shear).
    Contact<> glass_solid_contact(glass, {&wall, &lid, &rotor});
    Contact<> glass_viscous_contact(glass, {&wall, &rotor});
    Contact<> rotor_fluid_contact(rotor, {&glass});

    SPHSolver sph_solver(sph_system);
    auto &main_methods = sph_solver.addParticleMethodContainer(par_ck);
    auto &host_methods = sph_solver.addParticleMethodContainer(par_host);

    host_methods.addStateDynamics<NormalFromBodyShapeCK>(wall).exec();
    host_methods.addStateDynamics<NormalFromBodyShapeCK>(lid).exec();
    host_methods.addStateDynamics<NormalFromBodyShapeCK>(rotor).exec();

    auto &update_glass_cell_linked_list = main_methods.addCellLinkedListDynamics(glass);
    auto &update_wall_cell_linked_list = main_methods.addCellLinkedListDynamics(wall);
    auto &update_lid_cell_linked_list = main_methods.addCellLinkedListDynamics(lid);
    auto &update_rotor_cell_linked_list = main_methods.addCellLinkedListDynamics(rotor);
    auto &update_glass_relations = main_methods.addRelationDynamics(glass_inner, glass_solid_contact);
    auto &update_glass_viscous_contact = main_methods.addRelationDynamics(glass_viscous_contact);
    auto &update_rotor_fluid_contact = main_methods.addRelationDynamics(rotor_fluid_contact);
    auto &fluid_particle_sorting = main_methods.addSortDynamics(glass);

    Gravity gravity(Vecd(0.0, 0.0, -Real(9.81)));
    auto &constant_gravity = main_methods.addStateDynamics<GravityForceCK<Gravity>>(glass, gravity);
    auto &fluid_advection_step_setup = main_methods.addStateDynamics<fluid_dynamics::AdvectionStepSetup>(glass);
    auto &fluid_update_particle_position = main_methods.addStateDynamics<fluid_dynamics::UpdateParticlePosition>(glass);

    auto &acoustic_step_1st_half =
        main_methods
            .addInteractionDynamicsOneLevel<fluid_dynamics::AcousticStep1stHalf, AcousticRiemannSolverCK,
                                            NoKernelCorrectionCK>(glass_inner)
            .addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(glass_solid_contact);
    auto &acoustic_step_2nd_half =
        main_methods.addInteractionDynamicsOneLevel<fluid_dynamics::AcousticStep2ndHalf, AcousticRiemannSolverCK,
                                                    NoKernelCorrectionCK>(glass_inner);
    auto &acoustic_step_2nd_half_wall =
        main_methods.addInteractionDynamics<fluid_dynamics::AcousticStep2ndHalf, Wall, AcousticRiemannSolverCK,
                                            NoKernelCorrectionCK>(glass_solid_contact);
    acoustic_step_2nd_half.addPostContactInteraction(acoustic_step_2nd_half_wall);
    // Air freeboard → FreeSurface dens; fill-to-lid (freeboard=0) → Internal closed-cup dens.
    ParticleDynamicsGroup density_regularization;
    if (g_case.has_air_freeboard())
    {
        density_regularization.add(
            &main_methods.addInteractionDynamics<fluid_dynamics::DensitySummationCK>(glass_inner)
                 .addPostContactInteraction(glass_solid_contact)
                 .addPostStateDynamics<fluid_dynamics::DensityRegularization, FreeSurface>(glass));
    }
    else
    {
        density_regularization.add(
            &main_methods.addInteractionDynamics<fluid_dynamics::DensitySummationCK>(glass_inner)
                 .addPostContactInteraction(glass_solid_contact)
                 .addPostStateDynamics<fluid_dynamics::DensityRegularization, Internal>(glass));
    }

    auto &fluid_viscous_force =
        main_methods.addInteractionDynamicsWithUpdate<fluid_dynamics::ViscousForceCK, Viscosity, NoKernelCorrectionCK>(
            glass_inner);
    auto &fluid_viscous_force_from_wall =
        main_methods.addInteractionDynamics<fluid_dynamics::ViscousForceCK, Wall, Viscosity, NoKernelCorrectionCK>(
            glass_viscous_contact);
    fluid_viscous_force.addPostContactInteraction(fluid_viscous_force_from_wall);
    auto &viscous_force_from_fluid_on_rotor =
        main_methods.addInteractionDynamicsWithUpdate<
            FSI::ViscousForceFromFluid, std::remove_reference_t<decltype(fluid_viscous_force_from_wall)>>(
            rotor_fluid_contact);
    auto &pressure_force_from_fluid_on_rotor =
        main_methods.addInteractionDynamicsWithUpdate<
            FSI::PressureForceFromFluid, std::remove_reference_t<decltype(acoustic_step_2nd_half_wall)>>(
            rotor_fluid_contact);

    const Real u_ref = std::max(Vtip, Real(0.5));
    auto &advection_time_step = main_methods.addReduceDynamics<fluid_dynamics::AdvectionTimeStepCK>(glass, u_ref);
    auto &acoustic_time_step = main_methods.addReduceDynamics<fluid_dynamics::AcousticTimeStepCK<>>(glass, 0.55);
    auto &u_max_reduce = main_methods.addReduceDynamics<OphelieVelocityMaxReduceCK>(glass);

    auto &glass_state_recorder = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(glass);
    glass_state_recorder.addToWrite<Vecd>(glass, "Velocity");
    glass_state_recorder.addToWrite<Real>(glass, "Pressure");
    auto &rotor_state_recorder = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(rotor);
    rotor_state_recorder.addToWrite<Vecd>(rotor, "Velocity");

    StdVec<Vecd> pos0(n_rotor);
    StdVec<Vecd> n0(n_rotor);
    {
        const Vecd *pos = rotor.getBaseParticles().getVariableDataByName<Vecd>("Position");
        const Vecd *n_dir = rotor.getBaseParticles().getVariableDataByName<Vecd>("NormalDirection");
        for (size_t i = 0; i < n_rotor; ++i)
        {
            pos0[i] = pos[i];
            n0[i] = n_dir[i];
        }
    }

    update_rotor_cell_linked_list.exec();
    update_glass_cell_linked_list.exec();
    update_wall_cell_linked_list.exec();
    update_lid_cell_linked_list.exec();
    update_glass_relations.exec();
    update_glass_viscous_contact.exec();
    update_rotor_fluid_contact.exec();

    // AcousticWallFreeSlip registered by AcousticStep Contact<Wall> ctor — tag lid after that.
    {
        const size_t n_tag =
            hostTagRushtonLidWallField(lid.getBaseParticles(), g_case.z_lid_face_m(), wall_thickness,
                                       "AcousticWallFreeSlip");
        const size_t n_keep =
            hostTagRushtonLidWallField(lid.getBaseParticles(), g_case.z_lid_face_m(), wall_thickness,
                                       "AcousticWallKeepDensJump");
        std::cout << "[rushton][rigid] lid AcousticWallFreeSlip tags=" << n_tag
                  << " KeepDensJump=" << n_keep << " (COMSOL-style free-slip top)\n";
        if (n_tag == 0)
            std::cerr << "[rushton][rigid] WARNING: zero lid free-slip tags — check LidBoundary normals\n";
    }

    // Still-water package: freeboard + FreeSurface dens (above) + hydrostatic ρ/p IC (SPHinXsys
    // still_water BC scheme; IC is the WCSPH consistent init used by Ophelie client-f0).
    const Real gravity_g = Real(9.81);
    const Real z_fs = g_case.z_free_surface_m();
    if (cli.hydrostatic_ic)
    {
        hostApplyRushtonHydrostaticIc(glass.getBaseParticles(), rho0, cli.c0, gravity_g, z_fs);
        hostZeroRushtonFluidVelocity(glass.getBaseParticles());
        std::cout << "[rushton][rigid] hydrostatic_ic=1 z_fs=" << z_fs << " c0=" << cli.c0
                  << " (ρ=ρ0(1+g·depth/c0²), p=c0²(ρ−ρ0))\n";
    }
    else
    {
        std::cout << "[rushton][rigid] hydrostatic_ic=0 (legacy: uniform ρ0, p~0 + gravity)\n";
    }

    density_regularization.exec();
    fluid_advection_step_setup.exec();
    constant_gravity.exec();
    fluid_viscous_force.exec();
    viscous_force_from_fluid_on_rotor.exec();

    TimeStepper &time_stepper = sph_solver.getTimeStepper();
    auto &advection_step = time_stepper.addTriggerByInterval(advection_time_step.exec());
    auto &state_recording = time_stepper.addTriggerByInterval(std::max(cli.state_record_interval, Real(1.0e-6)));

    std::ofstream monitor("./output/rushton_si1000_rigid_monitor.csv");
    monitor << "advection_step,physical_time_s,omega,theta_rad,revolutions,acoustic_dt_s,u_max_mps,u_max_over_Vtip,"
               "wall_clock_s,n_below_floor,n_above_lid,n_outside_r,n_baffle_solid,max_penetration_m\n";
    monitor << std::setprecision(10);
    std::ofstream probe_ts("./output/probe_timeseries.csv");
    probe_ts << "advection_step,revs,phase_deg,r_index,height,Vr_over_Vtip,U_over_Vtip,Vt_over_Vtip,n_neighbors,"
                "nearest_dist,used_fallback\n";
    probe_ts << std::setprecision(10);

    if (cli.state_recording)
    {
        glass_state_recorder.writeToFile(0);
        rotor_state_recorder.writeToFile(0);
    }

    const Real probe_az = g_case.probe_azimuth_rad();
    const Real blade0_az = g_case.blade0_rest_azimuth_rad();
    const Real z_hall = g_case.probe_z_hall_m();
    const Real z_rice = g_case.probe_z_rice_m();
    // Probe kernel follows Reload glass spacing (never a mismatched CLI fine-dp).
    const Real kernel_h = Real(2.0) * dp_reload;
    StdVec<Vecd> probe_pos_hall(kRushtonNRadii);
    StdVec<Vecd> probe_pos_rice(kRushtonNRadii);
    for (int ir = 0; ir < kRushtonNRadii; ++ir)
    {
        const Real r = g_case.probe_r_over_T[ir] * g_case.T_m;
        probe_pos_hall[ir] = Vecd(r * std::cos(probe_az), r * std::sin(probe_az), z_hall);
        probe_pos_rice[ir] = Vecd(r * std::cos(probe_az), r * std::sin(probe_az), z_rice);
    }
    RushtonPhaseAccumulator phase_acc;
    const Vecd e_r = Vecd(std::cos(probe_az), std::sin(probe_az), 0);
    const Vecd e_t = Vecd(-std::sin(probe_az), std::cos(probe_az), 0); // azimuthal
    bool wrote_mid_radial = false;
    Real rotor_tip_over_vtip = Real(-1);

    std::cout << "[rushton][rigid] start rpm=" << g_case.rpm << " omega=" << omega_max << " rad/s (sign="
              << omega_sign << ") ramp=" << cli.omega_ramp_s << " s end=" << cli.end_time << " s c0=" << cli.c0
              << " dp=" << dp << " dp_reload=" << dp_reload << " kernel_h=" << kernel_h
              << " Re(ND2)=" << g_case.Re_nominal() << " Vtip=" << Vtip
              << " H_liquid=" << g_case.liquid_fill_height_m() << " freeboard=" << g_case.freeboard_m
              << " top=free_slip_lid@z=" << g_case.z_lid_face_m()
              << " dens=" << (g_case.has_air_freeboard() ? "FreeSurface" : "Internal")
              << " hydro_ic=" << (cli.hydrostatic_ic ? 1 : 0) << " hydro_settle=" << cli.hydro_settle
              << "\n"
              << "  phase sample revs=[" << cli.sample_start_revs << "," << cli.sample_stop_revs
              << "] every=" << cli.sample_every_adv
              << " probe_az_deg=" << (probe_az * Real(180) / Real(3.14159265358979323846))
              << " blade0_rest_deg=" << (blade0_az * Real(180) / Real(3.14159265358979323846)) << "\n";

    const auto wall_clock_start = std::chrono::steady_clock::now();
    const double wall_clock_budget_s = static_cast<double>(cli.max_wall_hours) * 3600.0;
    auto elapsed_s = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_clock_start).count();
    };

    size_t advection_steps = 0;
    size_t acoustic_steps = 0;
    bool budget_exhausted = false;
    bool diverged = false;
    Real last_omega = 0;
    Real last_theta = 0;

    auto apply_rigid_pose = [&](Real physical_time) {
        Real omega = 0;
        Real theta = 0;
        // still_water-style gravity prefix: hold rotor until hydro_settle, then ramp.
        const Real t_spin = std::max(Real(0), physical_time - std::max(cli.hydro_settle, Real(0)));
        omegaThetaRamp(t_spin, cli.omega_ramp_s, omega_max, omega, theta);
        applyRigidSpinDrive(rotor.getBaseParticles(), clamp_ids, pos0, n0, center, axis, theta, omega);
        rotor.setNewlyUpdated();
        last_omega = omega;
        last_theta = theta;
    };

    // Tip-speed sanity at end of ramp (prescribed rigid |Ω×r|_max / Vtip ≈ 1). Skip when rpm=0.
    if (std::abs(omega_max) > TinyReal)
    {
        apply_rigid_pose(std::max(cli.omega_ramp_s, Real(1.0e-3)));
        syncVariableToHost<Vecd>(rotor.getBaseParticles(), "Velocity");
        const Vecd *rvel = rotor.getBaseParticles().getVariableDataByName<Vecd>("Velocity");
        Real vmax = 0;
        for (size_t i = 0; i < n_rotor; ++i)
            vmax = std::max(vmax, rvel[i].norm());
        rotor_tip_over_vtip = vmax / std::max(Vtip, TinyReal);
        std::cout << "[rushton][rigid] rotor |v|_max/Vtip=" << rotor_tip_over_vtip << " (expect ~1)\n";
        apply_rigid_pose(Real(0)); // reset to t=0 pose before time loop
    }
    else
    {
        rotor_tip_over_vtip = 0;
        std::cout << "[rushton][rigid] rpm=0 hydrostatic (G1) — rotor held still\n";
    }

    {
        const BreachCensus b0 = hostRushtonBreachCensus(glass.getBaseParticles(), g_case, Real(0.5) * dp_reload);
        std::cout << "[rushton][rigid] breach@t0 inside=" << b0.n_inside << "/" << b0.n_total
                  << " below=" << b0.n_below_floor << " above=" << b0.n_above_lid
                  << " outR=" << b0.n_outside_radius << " baffle=" << b0.n_baffle_solid
                  << " max_pen=" << b0.max_penetration_m << "\n";
    }

    while (!time_stepper.isEndTime(cli.end_time))
    {
        if (elapsed_s() > wall_clock_budget_s)
        {
            budget_exhausted = true;
            break;
        }

        const Real dt = time_stepper.incrementPhysicalTime(acoustic_time_step);
        ++acoustic_steps;
        if (!std::isfinite(dt) || dt < Real(1.0e-12) || !std::isfinite(time_stepper.getPhysicalTime()))
        {
            std::cerr << "[rushton][rigid] diverged at acoustic step " << acoustic_steps
                      << " t=" << time_stepper.getPhysicalTime() << " dt=" << dt << "\n";
            diverged = true;
            break;
        }

        acoustic_step_1st_half.exec(dt);
        pressure_force_from_fluid_on_rotor.exec(dt);
        acoustic_step_2nd_half.exec(dt);
        apply_rigid_pose(time_stepper.getPhysicalTime());

        if (advection_step(advection_time_step))
        {
            ++advection_steps;
            fluid_update_particle_position.exec();

            if (cli.state_recording && state_recording())
            {
                glass_state_recorder.writeToFile(advection_steps);
                rotor_state_recorder.writeToFile(advection_steps);
            }

            update_glass_cell_linked_list.exec();
            update_rotor_cell_linked_list.exec();
            if (advection_steps % 100 == 0)
                fluid_particle_sorting.exec();
            update_glass_relations.exec();
            update_glass_viscous_contact.exec();
            update_rotor_fluid_contact.exec();
            density_regularization.exec();
            fluid_advection_step_setup.exec();
            constant_gravity.exec();
            fluid_viscous_force.exec();
            viscous_force_from_fluid_on_rotor.exec();

            const Real t = time_stepper.getPhysicalTime();
            // revolutions use |θ|/(2π) so CW (negative ω) still counts forward.
            const Real revs = std::abs(last_theta) / (Real(2) * Real(3.14159265358979323846));
            const Real u_max = u_max_reduce.exec();
            BreachCensus breach{};
            if (cli.breach_every > 0 &&
                (advection_steps % static_cast<size_t>(cli.breach_every) == 0 || advection_steps == 1))
            {
                breach = hostRushtonBreachCensus(glass.getBaseParticles(), g_case, Real(0.5) * dp_reload);
                if (breach.n_below_floor + breach.n_above_lid + breach.n_outside_radius + breach.n_baffle_solid > 0)
                    std::cout << "[rushton][rigid] BREACH step=" << advection_steps << " t=" << t
                              << " below=" << breach.n_below_floor << " above=" << breach.n_above_lid
                              << " outR=" << breach.n_outside_radius << " baffle=" << breach.n_baffle_solid
                              << " max_pen=" << breach.max_penetration_m << " first_r=" << breach.first_r
                              << " first_z=" << breach.first_z << "\n";
            }
            monitor << advection_steps << "," << t << "," << last_omega << "," << last_theta << "," << revs << ","
                    << dt << "," << u_max << "," << (u_max / std::max(Vtip, TinyReal)) << "," << elapsed_s() << ","
                    << breach.n_below_floor << "," << breach.n_above_lid << "," << breach.n_outside_radius << ","
                    << breach.n_baffle_solid << "," << breach.max_penetration_m << "\n";

            if (revs >= cli.sample_start_revs && revs <= cli.sample_stop_revs &&
                (advection_steps % static_cast<size_t>(cli.sample_every_adv) == 0))
            {
                ++phase_acc.n_samples_attempted;
                const auto candidates = hostCollectProbeCandidates(glass.getBaseParticles(), g_case.T_m,
                                                                   std::min(z_hall, z_rice), std::max(z_hall, z_rice),
                                                                   kernel_h);
                if (phase_acc.n_samples_attempted == 1)
                    std::cout << "[rushton][rigid] first probe pass n_candidates=" << candidates.size()
                              << " kernel_h=" << kernel_h << "\n";
                if (!wrote_mid_radial)
                {
                    const Real band = std::max(Real(2) * dp_reload, Real(0.5) * g_case.D_impeller_m / Real(5));
                    writeDiskHeightRadialProfile(glass.getBaseParticles(), g_case, Vtip,
                                                 "./output/disk_height_radial_profile_mid.csv", band);
                    wrote_mid_radial = true;
                    std::cout << "[rushton][rigid] wrote ./output/disk_height_radial_profile_mid.csv\n";
                }
                const Real phase_cont = rushtonRicePhaseDeg(last_theta, probe_az, blade0_az);
                const int phase_bin = rushtonPhaseBinDeg(phase_cont);
                auto accumulate_one = [&](int height_id, int ir, const RushtonVelSample &s) {
                    if (!s.valid)
                    {
                        ++phase_acc.n_reject;
                        return;
                    }
                    const Real inv_v = Real(1) / std::max(Vtip, TinyReal);
                    const Real vr = s.vel.dot(e_r) * inv_v;
                    const Real vt = s.vel.dot(e_t) * inv_v;
                    const Real uu = s.vel.norm() * inv_v;
                    phase_acc.add(height_id, ir, phase_bin, vr, uu, vt, s.used_fallback);
                    if (height_id == 0 && (advection_steps % 20 == 0))
                    {
                        probe_ts << advection_steps << "," << revs << "," << phase_bin << "," << ir << "," << height_id
                                 << "," << vr << "," << uu << "," << vt << "," << s.n_neighbors << ","
                                 << s.nearest_dist << "," << (s.used_fallback ? 1 : 0) << "\n";
                    }
                };
                for (int ir = 0; ir < kRushtonNRadii; ++ir)
                {
                    accumulate_one(
                        0, ir,
                        hostSampleFixedSpaceVelocity(glass.getBaseParticles(), probe_pos_hall[ir], kernel_h, candidates));
                    accumulate_one(
                        1, ir,
                        hostSampleFixedSpaceVelocity(glass.getBaseParticles(), probe_pos_rice[ir], kernel_h, candidates));
                }
            }

            if (advection_steps % static_cast<size_t>(std::max(cli.screen_every, 1)) == 0)
            {
                std::cout << "[rushton][rigid] step=" << advection_steps << " t=" << t << " s revs=" << revs
                          << " omega=" << last_omega << " u_max/Vtip=" << (u_max / std::max(Vtip, TinyReal))
                          << " phase_valid=" << phase_acc.n_samples_valid << " fallback=" << phase_acc.n_fallback
                          << "\n";
            }
        }
    }

    const Real t_final = time_stepper.getPhysicalTime();
    fs::create_directories("./output");
    const bool hall_ok = phase_acc.writeCsv(cli.phase_csv_hall, 0, g_case);
    const bool rice_ok = phase_acc.writeCsv(cli.phase_csv_rice, 1, g_case);
    phase_acc.writeCoverage("./output/phase_bin_coverage.csv");
    {
        const Real band = std::max(Real(2) * dp_reload, Real(0.5) * g_case.D_impeller_m / Real(5));
        writeDiskHeightRadialProfile(glass.getBaseParticles(), g_case, Vtip,
                                     "./output/disk_height_radial_profile_final.csv", band);
    }
    const double fallback_frac =
        phase_acc.n_samples_valid > 0
            ? static_cast<double>(phase_acc.n_fallback) / static_cast<double>(phase_acc.n_samples_valid)
            : 0.0;

    {
        std::ofstream js(cli.summary_json);
        js << std::setprecision(10) << "{\n"
           << "  \"case\": \"rushton_si1000_rigid\",\n"
           << "  \"geometry\": \"" << rushtonGeometryVersionName(g_case.geometry_version) << "\",\n"
           << "  \"T_m\": " << g_case.T_m << ",\n"
           << "  \"H_m\": " << g_case.H_m << ",\n"
           << "  \"H_liquid_m\": " << g_case.liquid_fill_height_m() << ",\n"
           << "  \"freeboard_m\": " << g_case.freeboard_m << ",\n"
           << "  \"hydrostatic_ic\": " << (cli.hydrostatic_ic ? "true" : "false") << ",\n"
           << "  \"hydro_settle_s\": " << cli.hydro_settle << ",\n"
           << "  \"rpm\": " << g_case.rpm << ",\n"
           << "  \"omega_sign\": " << omega_sign << ",\n"
           << "  \"Re_nominal\": " << g_case.Re_nominal() << ",\n"
           << "  \"Re_definition\": \"rho*N*D^2/mu\",\n"
           << "  \"Vtip_mps\": " << Vtip << ",\n"
           << "  \"dp_m\": " << dp << ",\n"
           << "  \"dp_reload_glass_m\": " << dp_reload << ",\n"
           << "  \"dp_reload_rotor_m\": " << dp_rotor_reload << ",\n"
           << "  \"probe_kernel_h_m\": " << kernel_h << ",\n"
           << "  \"rotor_tip_over_Vtip\": " << rotor_tip_over_vtip << ",\n"
           << "  \"end_time_s\": " << cli.end_time << ",\n"
           << "  \"t_final_s\": " << t_final << ",\n"
           << "  \"revolutions\": " << std::abs(last_theta) / (Real(2) * Real(3.14159265358979323846)) << ",\n"
           << "  \"n_glass\": " << n_glass << ",\n"
           << "  \"n_rotor\": " << n_rotor << ",\n"
           << "  \"n_wall\": " << n_wall << ",\n"
           << "  \"n_lid\": " << n_lid << ",\n"
           << "  \"z_floor_m\": " << g_case.z_floor_face_m() << ",\n"
           << "  \"z_free_surface_m\": " << g_case.z_free_surface_m() << ",\n"
           << "  \"z_lid_m\": " << g_case.z_lid_face_m() << ",\n"
           << "  \"top_bc\": \"AcousticWallFreeSlip+KeepDensJump\",\n"
           << "  \"density_reg\": \"" << (g_case.has_air_freeboard() ? "FreeSurface" : "Internal") << "\",\n"
           << "  \"diverged\": " << (diverged ? "true" : "false") << ",\n"
           << "  \"budget_exhausted\": " << (budget_exhausted ? "true" : "false") << ",\n"
           << "  \"probe_z_hall_m\": " << g_case.probe_z_hall_m() << ",\n"
           << "  \"probe_z_rice_m\": " << g_case.probe_z_rice_m() << ",\n"
           << "  \"sample_start_revs\": " << cli.sample_start_revs << ",\n"
           << "  \"sample_stop_revs\": " << cli.sample_stop_revs << ",\n"
           << "  \"phase_samples_attempted\": " << phase_acc.n_samples_attempted << ",\n"
           << "  \"phase_samples_valid\": " << phase_acc.n_samples_valid << ",\n"
           << "  \"phase_samples_fallback\": " << phase_acc.n_fallback << ",\n"
           << "  \"phase_samples_reject\": " << phase_acc.n_reject << ",\n"
           << "  \"phase_fallback_fraction\": " << fallback_frac << ",\n"
           << "  \"phase_csv_hall\": \"" << cli.phase_csv_hall << "\",\n"
           << "  \"phase_csv_rice\": \"" << cli.phase_csv_rice << "\",\n"
           << "  \"phase_csv_hall_ok\": " << (hall_ok ? "true" : "false") << ",\n"
           << "  \"phase_csv_rice_ok\": " << (rice_ok ? "true" : "false") << ",\n"
           << "  \"note\": \"isothermal rigid; primary accept = Hall height vs tools/compare_velocity.py\"\n"
           << "}\n";
    }

    std::cout << "[rushton][rigid] done t=" << t_final << " s revs="
              << std::abs(last_theta) / (Real(2) * Real(3.14159265358979323846)) << " summary=" << cli.summary_json
              << "\n  wrote " << cli.phase_csv_hall << " (" << (hall_ok ? "ok" : "FAIL") << ") and "
              << cli.phase_csv_rice << " (" << (rice_ok ? "ok" : "FAIL")
              << ") phase_valid=" << phase_acc.n_samples_valid << " fallback=" << phase_acc.n_fallback
              << " reject=" << phase_acc.n_reject << "\n";
    return diverged ? 1 : 0;
#endif
}
