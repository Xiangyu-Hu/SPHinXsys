/**
 * @file test_3d_bohl_flat_plate_re8_rigid.cpp
 * @brief Bohl Re≈8 flat-plate — isothermal prescribed-rigid open-cup transient.
 *
 * Prerequisite: test_3d_bohl_flat_plate_re8_glass_relax → Reload.xml
 * Samples +X ray at z=PIV when integrated angle crosses four paper phases.
 */
#include "diagnostics/electromagnetic_ophelie_boussinesq.h"
#include "electromagnetic_ophelie_bohl_flat_plate_geometry.h"
#include "electromagnetic_ophelie_bohl_r5_diag.h"
#include "electromagnetic_ophelie_device_sync.h"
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
#include <vector>

namespace fs = std::filesystem;
using namespace SPH;
using namespace SPH::electromagnetics::ophelie;

namespace
{
bool reloadXmlExists(const std::string &folder) { return fs::exists(fs::path(folder) / "Reload.xml"); }

struct RigidCli
{
    std::string reload_dir = "./reload";
    std::string rotor_stl = "./data/rotor_flat_plate_draft_m.stl";
    std::string fluid_stl;  // empty → case default
    std::string vessel_stl; // empty → case default
    Real end_time = Real(4.237); // one period
    Real c0 = Real(15);
    Real omega_ramp_s = Real(0.05);
    Real dp = Real(-1);
    Real dp_rotor = Real(-1);
    Real omega_sign = Real(1); // paper: CCW positive looking down +Z
    bool hydrostatic_ic = true;
    Real hydro_settle = Real(0);
    Real state_record_interval = Real(0.25);
    Real max_wall_hours = Real(24);
    bool state_recording = true;
    int screen_every = 50;
    int sample_phases = 1; // how many half-turn hits per φ to write (1=startup only)
    Real ray_y_offset = Real(-1); // lab +Y offset of +X ray; <0 → auto = half_th+2*dp
    std::string summary_json = "bohl_flat_plate_re8_rigid_summary.json";
    // R5 (default off): observation and single-variable fixes
    int r5_diag = 0;
    int r5_fix_rotor_acc = 0;
    int r5_fix_hydro_after_reg = 0;
    std::string r5_diag_dir = "./r5_diag";
};

inline Real inferDpFromVolume(BaseParticles &particles, size_t sample_cap = 2000)
{
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const size_t n = particles.TotalRealParticles();
    StdVec<Real> spacings;
    spacings.reserve(std::min(n, sample_cap));
    for (size_t i = 0; i < n && spacings.size() < sample_cap; ++i)
    {
        if (!std::isfinite(static_cast<double>(vol[i])) || vol[i] <= TinyReal)
            continue;
        spacings.push_back(std::cbrt(vol[i]));
    }
    if (spacings.empty())
        return Real(-1);
    std::nth_element(spacings.begin(), spacings.begin() + static_cast<std::ptrdiff_t>(spacings.size() / 2),
                     spacings.end());
    return spacings[spacings.size() / 2];
}

inline Vecd rotateAboutAxis(const Vecd &rel, const Vecd &axis, Real c, Real s)
{
    return rel * c + axis.cross(rel) * s + axis * (axis.dot(rel) * (Real(1) - c));
}

inline void omegaThetaRamp(Real t, Real tramp, Real omega_max, Real &omega, Real &theta, Real &alpha)
{
    if (tramp <= TinyReal)
    {
        omega = omega_max;
        theta = omega_max * t;
        alpha = Real(0);
        return;
    }
    if (t < tramp)
    {
        omega = omega_max * (t / tramp);
        theta = omega_max * (t * t) / (Real(2) * tramp);
        alpha = omega_max / tramp;
    }
    else
    {
        omega = omega_max;
        theta = omega_max * (Real(0.5) * tramp + (t - tramp));
        alpha = Real(0);
    }
}

/** Rigid spin; optional AverageAcceleration: a=α(e×r)+ω² e×(e×r). */
inline void applyRigidSpinDrive(BaseParticles &particles, const StdVec<size_t> &ids, const StdVec<Vecd> &pos0,
                                const StdVec<Vecd> &n0, const Vecd &center, const Vecd &axis, Real theta, Real omega,
                                Real alpha = Real(0), bool write_acc = false)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, "Velocity");
    syncVariableToHost<Vecd>(particles, "AverageVelocity");
    syncVariableToHost<Vecd>(particles, "NormalDirection");
    Vecd *acc_ave = nullptr;
    if (write_acc)
    {
        syncVariableToHost<Vecd>(particles, "AverageAcceleration");
        acc_ave = particles.getVariableDataByName<Vecd>("AverageAcceleration");
    }
    Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    Vecd *vel = particles.getVariableDataByName<Vecd>("Velocity");
    Vecd *vel_ave = particles.getVariableDataByName<Vecd>("AverageVelocity");
    Vecd *n_dir = particles.getVariableDataByName<Vecd>("NormalDirection");
    const Vecd e = axis.normalized();
    const Real c = std::cos(theta);
    const Real s = std::sin(theta);
    const Real w2 = omega * omega;
    for (size_t k = 0; k < ids.size(); ++k)
    {
        const size_t i = ids[k];
        const Vecd rotated = rotateAboutAxis(pos0[i] - center, e, c, s);
        pos[i] = center + rotated;
        const Vecd e_x_r = e.cross(rotated);
        vel[i] = e_x_r * omega;
        vel_ave[i] = vel[i];
        n_dir[i] = rotateAboutAxis(n0[i], e, c, s);
        if (acc_ave)
            acc_ave[i] = e_x_r * alpha + e.cross(e_x_r) * w2;
    }
    syncVariableToDevice<Vecd>(particles, "Position");
    syncVariableToDevice<Vecd>(particles, "Velocity");
    syncVariableToDevice<Vecd>(particles, "AverageVelocity");
    syncVariableToDevice<Vecd>(particles, "NormalDirection");
    if (write_acc)
        syncVariableToDevice<Vecd>(particles, "AverageAcceleration");
}

/** Wendland-ish compact kernel weight for probe (q=r/h). */
inline Real kernelW(Real r, Real h)
{
    const Real q = r / std::max(h, TinyReal);
    if (q >= Real(2))
        return Real(0);
    const Real a = Real(1) - Real(0.5) * q;
    return a * a * a * a * (Real(1) + Real(2) * q);
}

struct VelSample
{
    Vecd vel = Vecd::Zero();
    int n_neighbors = 0;
    Real weight_sum = 0;
    bool valid = false;
    bool inside_solid = false;
};

inline VelSample sampleFluidVelocity(BaseParticles &glass, const Vecd &probe, Real h, Real solid_half_th,
                                     Real plate_half_span, Real plate_z0, Real plate_z1, Real theta)
{
    VelSample s;
    // Rest plate along X; rotate probe into plate frame (inverse rotation about +Z).
    const Real c = std::cos(-theta);
    const Real sn = std::sin(-theta);
    const Real xr = c * probe[0] - sn * probe[1];
    const Real yr = sn * probe[0] + c * probe[1];
    if (std::abs(xr) <= plate_half_span && std::abs(yr) <= solid_half_th && probe[2] >= plate_z0 &&
        probe[2] <= plate_z1)
    {
        s.inside_solid = true;
        return s;
    }

    syncVariableToHost<Vecd>(glass, "Position");
    syncVariableToHost<Vecd>(glass, "Velocity");
    const Vecd *pos = glass.getVariableDataByName<Vecd>("Position");
    const Vecd *vel = glass.getVariableDataByName<Vecd>("Velocity");
    const size_t n = glass.TotalRealParticles();
    Real wx = 0, wy = 0, wz = 0, wsum = 0;
    const Real rmax = Real(2) * h;
    for (size_t i = 0; i < n; ++i)
    {
        const Real r = (pos[i] - probe).norm();
        if (r > rmax)
            continue;
        const Real w = kernelW(r, h);
        if (w <= TinyReal)
            continue;
        wx += w * vel[i][0];
        wy += w * vel[i][1];
        wz += w * vel[i][2];
        wsum += w;
        ++s.n_neighbors;
    }
    s.weight_sum = wsum;
    if (wsum > TinyReal && s.n_neighbors >= 2)
    {
        s.vel = Vecd(wx, wy, wz) / wsum;
        s.valid = std::isfinite(static_cast<double>(s.vel[0]));
    }
    return s;
}

inline void writeRayProfileRich(const std::string &path, Real phi, Real theta, Real time_s, int hit_k, Real rw,
                                Real y_m, Real z_m, const StdVec<Real> &x_over_rw,
                                const StdVec<Real> &vtheta_over_vw, const StdVec<Real> &vtheta_mps,
                                const StdVec<int> &n_nb, const StdVec<Real> &wsum, const StdVec<int> &flags)
{
    std::ofstream os(path);
    os << "time_s,theta_rad,phase_phi,phase_hit,x_over_rw,x_m,y_m,z_m,vtheta_mps,v_theta_over_vw,"
          "n_neighbors,weight_sum,flag\n";
    os << std::setprecision(10);
    for (size_t i = 0; i < x_over_rw.size(); ++i)
        os << time_s << "," << theta << "," << phi << "," << hit_k << "," << x_over_rw[i] << ","
           << (x_over_rw[i] * rw) << "," << y_m << "," << z_m << "," << vtheta_mps[i] << ","
           << vtheta_over_vw[i] << "," << n_nb[i] << "," << wsum[i] << "," << flags[i] << "\n";
}

/** Legacy columns kept for compare_fig3_profiles.py compatibility. */
inline void writeRayProfile(const std::string &path, Real phi, Real theta, Real Vw,
                            const StdVec<Real> &x_over_rw, const StdVec<Real> &vtheta_over_vw,
                            const StdVec<int> &n_nb, const StdVec<int> &flags)
{
    std::ofstream os(path);
    os << "phase_phi,theta_rad,x_over_rw,v_theta_over_vw,n_neighbors,flag\n";
    os << std::setprecision(10);
    for (size_t i = 0; i < x_over_rw.size(); ++i)
        os << phi << "," << theta << "," << x_over_rw[i] << "," << vtheta_over_vw[i] << "," << n_nb[i] << ","
           << flags[i] << "\n";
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
        else if (std::strncmp(arg, "--fluid-stl=", 12) == 0)
            cli.fluid_stl = arg + 12;
        else if (std::strncmp(arg, "--vessel-stl=", 13) == 0)
            cli.vessel_stl = arg + 13;
        else if (std::strncmp(arg, "--end-time=", 11) == 0)
            cli.end_time = static_cast<Real>(std::atof(arg + 11));
        else if (std::strncmp(arg, "--c0=", 5) == 0)
            cli.c0 = static_cast<Real>(std::atof(arg + 5));
        else if (std::strncmp(arg, "--omega-ramp=", 13) == 0)
            cli.omega_ramp_s = static_cast<Real>(std::atof(arg + 13));
        else if (std::strncmp(arg, "--dp=", 5) == 0)
            cli.dp = static_cast<Real>(std::atof(arg + 5));
        else if (std::strncmp(arg, "--dp-rotor=", 11) == 0)
            cli.dp_rotor = static_cast<Real>(std::atof(arg + 11));
        else if (std::strncmp(arg, "--omega-sign=", 13) == 0)
            cli.omega_sign = static_cast<Real>(std::atof(arg + 13));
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
        else if (std::strncmp(arg, "--sample-phases=", 16) == 0)
            cli.sample_phases = std::atoi(arg + 16);
        else if (std::strncmp(arg, "--ray-y-offset=", 15) == 0)
            cli.ray_y_offset = static_cast<Real>(std::atof(arg + 15));
        else if (std::strcmp(arg, "--no-state-recording") == 0)
            cli.state_recording = false;
        else if (std::strncmp(arg, "--r5-diag=", 10) == 0)
            cli.r5_diag = std::atoi(arg + 10);
        else if (std::strncmp(arg, "--r5-fix-rotor-acc=", 19) == 0)
            cli.r5_fix_rotor_acc = std::atoi(arg + 19);
        else if (std::strncmp(arg, "--r5-fix-hydro-after-reg=", 25) == 0)
            cli.r5_fix_hydro_after_reg = std::atoi(arg + 25);
        else if (std::strncmp(arg, "--r5-diag-dir=", 14) == 0)
            cli.r5_diag_dir = arg + 14;
        else if (std::strcmp(arg, "--help") == 0)
        {
            std::cout << "Bohl flat-plate rigid (open cup):\n"
                         "  --reload-dir= --rotor-stl= --fluid-stl= --vessel-stl=\n"
                         "  --dp= --dp-rotor= --end-time= --c0=15 --omega-ramp=0.05 --omega-sign=+1\n"
                         "  --sample-phases=N  (N half-turn samples/φ; plate repeats every 180°)\n"
                         "  --ray-y-offset=m  (lab +Y offset of Fig.3 ray; default half_th+2*dp)\n"
                         "  --no-state-recording\n"
                         "  R5: --r5-diag=1 --r5-diag-dir=  (A0 observation CSVs)\n"
                         "      --r5-fix-rotor-acc=1  (write AverageAcceleration on rotor)\n"
                         "      --r5-fix-hydro-after-reg=1  (restore EOS hydro after first density reg)\n"
                         "  Startup check: --end-time=1.7 --sample-phases=1\n"
                         "  Period check:  --end-time=3.9 --sample-phases=2  (~two half-turns)\n"
                         "  Prefer absolute STL paths, or run with cwd = rigid bin/ (has ./data).\n";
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
    std::cerr << "test_3d_bohl_flat_plate_re8_rigid requires SYCL build.\n";
    return 1;
#else
    RigidCli cli;
    StdVec<char *> sph_av;
    applyCli(ac, av, cli, sph_av);
    fs::create_directories("./output");

    BohlFlatPlateCaseParams g_case = makeBohlRe8Params();
    g_case.rotor_stl = cli.rotor_stl;
    if (!cli.fluid_stl.empty())
        g_case.fluid_stl = cli.fluid_stl;
    if (!cli.vessel_stl.empty())
        g_case.vessel_stl = cli.vessel_stl;
    if (cli.dp > 0)
        g_case.particle_spacing_m = cli.dp;
    if (cli.dp_rotor > 0)
        g_case.rotor_spacing_m = cli.dp_rotor;

    if (!reloadXmlExists(cli.reload_dir))
    {
        std::cerr << "[bohl][rigid] FATAL: missing " << cli.reload_dir << "/Reload.xml\n";
        return 2;
    }
    for (const std::string &p : {g_case.rotor_stl, g_case.fluid_stl, g_case.vessel_stl})
    {
        if (!fs::exists(p))
        {
            std::cerr << "[bohl][rigid] FATAL: missing STL \"" << p
                      << "\" (pass absolute --rotor/fluid/vessel-stl= or cwd=rigid bin/)\n";
            return 2;
        }
    }

    const Real rho0 = g_case.rho_kg_m3;
    const Real mu = g_case.mu_Pa_s();
    const Real omega_sign = (cli.omega_sign >= 0) ? Real(1) : Real(-1);
    const Real omega_max = omega_sign * g_case.omega_rad_s();
    const Vecd axis = g_case.rotation_axis();
    const Vecd center = g_case.rotation_center();
    const Real dp = g_case.particle_spacing_m;
    const Real Vtip = g_case.tip_speed_mps();
    const Real Vw = g_case.Vw_mps();

    const BoundingBoxd flow_bounds = bohlRelaxDomainBounds(g_case);
    SPHSystem sph_system(flow_bounds, dp);
    sph_system.setReloadParticles(true);
    sph_system.handleCommandlineOptions(static_cast<int>(sph_av.size()), sph_av.data());
    IO::getEnvironment().resetReloadFolder(cli.reload_dir, true);

    const Real rotor_refine = g_case.resolved_rotor_adaptation_ratio();
    SolidBody rotor(sph_system, makeShared<BohlFlatPlateRotorShape>("Rotor", g_case));
    rotor.defineAdaptationRatios(1.3, rotor_refine);
    rotor.defineMatterMaterial<Solid>(Real(7800));
    rotor.generateParticles<BaseParticles, Reload>(rotor.Name());
    rotor.getBaseParticles().registerStateVariable<Vecd>("Velocity");
    rotor.getBaseParticles().registerStateVariable<Vecd>("AverageVelocity");
    rotor.getBaseParticles().registerStateVariable<Vecd>("AverageAcceleration");
    rotor.getBaseParticles().addEvolvingVariable<Vecd>("Velocity");
    rotor.getBaseParticles().addEvolvingVariable<Vecd>("AverageVelocity");
    if (cli.r5_fix_rotor_acc)
        rotor.getBaseParticles().addEvolvingVariable<Vecd>("AverageAcceleration");

    SolidBody wall(sph_system, makeShared<BohlFlatPlateWallShape>("WallBoundary", g_case));
    wall.defineAdaptationRatios(1.3, 1.0);
    wall.defineMatterMaterial<Solid>();
    (void)wall.defineBodyLevelSetShape(par_ck).correctLevelSetSign().cleanLevelSet();
    wall.generateParticles<BaseParticles, Reload>(wall.Name());

    FluidBody glass(sph_system, makeShared<BohlFlatPlateFluidShape>("GlassBody", g_case));
    glass.defineAdaptation<SPHAdaptation>(1.15, 1.0);
    glass.defineMatterMaterial<WeaklyCompressibleFluid>(rho0, cli.c0);
    glass.addMaterialProperty<Viscosity>(mu);
    glass.generateParticles<BaseParticles, Reload>(glass.Name());

    const size_t n_rotor = rotor.getBaseParticles().TotalRealParticles();
    const size_t n_wall = wall.getBaseParticles().TotalRealParticles();
    const size_t n_glass = glass.getBaseParticles().TotalRealParticles();
    const Real dp_reload = inferDpFromVolume(glass.getBaseParticles());
    const Real dp_rotor_reload = inferDpFromVolume(rotor.getBaseParticles());
    std::cout << "[bohl][rigid] n_glass=" << n_glass << " n_rotor=" << n_rotor << " n_wall=" << n_wall
              << " dp=" << dp << " dp_reload_glass=" << dp_reload << " dp_reload_rotor=" << dp_rotor_reload
              << " rotor_refine=" << rotor_refine << " Re~" << g_case.Re_nominal() << " Vw=" << Vw
              << " U_tip=" << Vtip << "\n";
    bohlPrintGeometryAudit(g_case, std::cout);
    if (n_rotor == 0 || n_wall == 0 || n_glass == 0)
    {
        std::cerr << "[bohl][rigid] empty body in Reload\n";
        return 1;
    }
    if (!(dp_reload > TinyReal) || std::abs(dp_reload - dp) / dp > Real(0.05))
    {
        std::cerr << "[bohl][rigid] FATAL: Reload glass spacing " << dp_reload << " vs --dp=" << dp << "\n";
        return 2;
    }

    StdVec<size_t> clamp_ids(n_rotor);
    for (size_t i = 0; i < n_rotor; ++i)
        clamp_ids[i] = i;

    Inner<> glass_inner(glass);
    Contact<> glass_solid_contact(glass, {&wall, &rotor});
    Contact<> glass_viscous_contact(glass, {&wall, &rotor});
    Contact<> rotor_fluid_contact(rotor, {&glass});

    SPHSolver sph_solver(sph_system);
    auto &main_methods = sph_solver.addParticleMethodContainer(par_ck);
    auto &host_methods = sph_solver.addParticleMethodContainer(par_host);

    host_methods.addStateDynamics<NormalFromBodyShapeCK>(wall).exec();
    host_methods.addStateDynamics<NormalFromBodyShapeCK>(rotor).exec();

    auto &update_glass_cell_linked_list = main_methods.addCellLinkedListDynamics(glass);
    auto &update_wall_cell_linked_list = main_methods.addCellLinkedListDynamics(wall);
    auto &update_rotor_cell_linked_list = main_methods.addCellLinkedListDynamics(rotor);
    auto &update_glass_relations = main_methods.addRelationDynamics(glass_inner, glass_solid_contact);
    auto &update_glass_viscous_contact = main_methods.addRelationDynamics(glass_viscous_contact);
    auto &update_rotor_fluid_contact = main_methods.addRelationDynamics(rotor_fluid_contact);
    auto &fluid_particle_sorting = main_methods.addSortDynamics(glass);

    Gravity gravity(Vecd(0.0, 0.0, -g_case.gravity_g));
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

    ParticleDynamicsGroup density_regularization;
    density_regularization.add(
        &main_methods.addInteractionDynamics<fluid_dynamics::DensitySummationCK>(glass_inner)
             .addPostContactInteraction(glass_solid_contact)
             .addPostStateDynamics<fluid_dynamics::DensityRegularization, FreeSurface>(glass));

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

    // Glycerol is highly viscous: must include viscous CFL (AdvectionViscousTimeStepCK).
    // Plain AdvectionTimeStepCK allowed ~0.007 s blow-up (u_max ~ 22 U_tip) on first short run.
    const Real u_ref = std::max(Vtip, Real(0.05));
    auto &advection_time_step =
        main_methods.addReduceDynamics<fluid_dynamics::AdvectionViscousTimeStepCK>(glass, u_ref);
    auto &acoustic_time_step = main_methods.addReduceDynamics<fluid_dynamics::AcousticTimeStepCK<>>(glass, 0.55);
    auto &u_max_reduce = main_methods.addReduceDynamics<OphelieVelocityMaxReduceCK>(glass);

    auto &glass_state_recorder = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(glass);
    glass_state_recorder.addToWrite<Vecd>(glass, "Velocity");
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
    update_glass_relations.exec();
    update_glass_viscous_contact.exec();
    update_rotor_fluid_contact.exec();

    const Real z_fs = g_case.z_free_surface_m();
    const bool r5 = cli.r5_diag != 0;
    if (r5)
        fs::create_directories(cli.r5_diag_dir);
    std::ofstream r5_hydro, r5_ext, r5_mass, r5_loads, r5_probe;
    if (r5)
    {
        r5_hydro.open(cli.r5_diag_dir + "/r5_hydro_init.csv");
        r5_hydro << "stage,n,z_mean,rho_mean,p_mean,p_eos_mean,p_ref_mean,p_minus_eos,p_minus_ref\n";
        r5_ext.open(cli.r5_diag_dir + "/r5_startup_extrema.csv");
        r5_ext << "time_s,phase,u_max,u_max_over_Utip,id,x,y,z,vx,vy,vz,rho,p,dist_fs,dist_plate,n_fast_gt5Utip,"
                  "mean_abs_acc_ave\n";
        r5_mass.open(cli.r5_diag_dir + "/r5_mass_health.csv");
        r5_mass << "time_s,advection_step,mass_rho0V,mass_field,n_glass,n_above_fs,n_below_floor,acoustic_dt,"
                   "advection_dt_est\n";
        r5_loads.open(cli.r5_diag_dir + "/r5_rotor_loads.csv");
        r5_loads << "time_s,theta_rad,omega,alpha,Tz_pressure,Tz_viscous,mean_abs_acc_ave,fix_pose_lag_over_dp\n";
        r5_probe.open(cli.r5_diag_dir + "/r5_probe_history.csv");
        r5_probe << "time_s,theta_rad,x_over_rw,vtheta_over_vw,n_neighbors,flag\n";
        std::cout << "[bohl][r5] diag=1 dir=" << cli.r5_diag_dir << " fix_rotor_acc=" << cli.r5_fix_rotor_acc
                  << " fix_hydro_after_reg=" << cli.r5_fix_hydro_after_reg << "\n";
    }

    const Real hydro_margin = Real(3.0) * dp;
    auto snap_hydro = [&](const std::string &stage) {
        if (!r5)
            return;
        const auto s = bohl_r5::sampleHydroColumn(glass.getBaseParticles(), g_case, rho0, cli.c0, hydro_margin);
        bohl_r5::appendHydroRow(r5_hydro, stage, s, rho0, cli.c0, g_case.gravity_g, z_fs);
        r5_hydro.flush();
    };

    snap_hydro("before_hydro_ic");
    if (cli.hydrostatic_ic)
    {
        hostApplyBohlHydrostaticIc(glass.getBaseParticles(), rho0, cli.c0, g_case.gravity_g, z_fs);
        hostZeroFluidVelocity(glass.getBaseParticles());
        std::cout << "[bohl][rigid] hydrostatic_ic=1 z_fs=" << z_fs << " c0=" << cli.c0 << "\n";
    }
    snap_hydro("after_hydro_ic");

    density_regularization.exec();
    snap_hydro("after_first_density_reg");
    if (cli.r5_fix_hydro_after_reg && cli.hydrostatic_ic)
    {
        // Single-shot restore: Density+Pressure EOS-consistent hydrostatic after first reg wipe risk.
        hostApplyBohlHydrostaticIc(glass.getBaseParticles(), rho0, cli.c0, g_case.gravity_g, z_fs);
        snap_hydro("after_hydro_restore");
        std::cout << "[bohl][r5] restored hydrostatic Density/Pressure after first density reg\n";
    }
    snap_hydro("before_first_acoustic");

    fluid_advection_step_setup.exec();
    constant_gravity.exec();
    fluid_viscous_force.exec();
    viscous_force_from_fluid_on_rotor.exec();

    TimeStepper &time_stepper = sph_solver.getTimeStepper();
    auto &advection_step = time_stepper.addTriggerByInterval(advection_time_step.exec());
    auto &state_recording = time_stepper.addTriggerByInterval(std::max(cli.state_record_interval, Real(1.0e-6)));

    std::ofstream monitor("./output/bohl_re8_monitor.csv");
    monitor << "advection_step,physical_time_s,omega,theta_rad,revolutions,acoustic_dt_s,u_max_mps,"
               "u_max_over_Utip,wall_clock_s,mass_kg,n_above_fs,n_below_floor\n";
    monitor << std::setprecision(10);

    // Paper phases φ; flat plate geometry repeats every π (half turn ≈ 2.12 s at const ω).
    const Real pi = Real(3.14159265358979323846);
    const Real half_turn = pi;
    const StdVec<Real> phase_phi = {Real(0.008), Real(0.258), Real(0.508), Real(0.758)};
    const StdVec<Real> theta_targets = {Real(0.008) * pi, Real(0.258) * pi, Real(0.508) * pi, Real(0.758) * pi};
    StdVec<int> phase_hit(phase_phi.size(), 0);

    // Fixed lab +X ray with small +Y offset so φ≈0 is not buried inside the plate midplane.
    const int n_ray = 40;
    StdVec<Real> x_over_rw(n_ray);
    for (int i = 0; i < n_ray; ++i)
        x_over_rw[i] = (Real(i) + Real(0.5)) / Real(n_ray); // (0,1]
    const Real kernel_h = Real(2.0) * dp_reload;
    const Real ray_y =
        (cli.ray_y_offset >= Real(0))
            ? cli.ray_y_offset
            : (g_case.plate_half_thickness_m() + Real(2.0) * dp_reload);
    std::cout << "[bohl][rigid] fig3 ray: x in (0,rw], y=" << ray_y << " m, z=piv, sample_phases="
              << cli.sample_phases << " (half-turn period)\n";

    Real last_omega = 0;
    Real last_theta = 0;
    Real last_alpha = 0;
    auto apply_rigid_pose = [&](Real physical_time) {
        Real omega = 0;
        Real theta = 0;
        Real alpha = 0;
        const Real t_spin = std::max(Real(0), physical_time - std::max(cli.hydro_settle, Real(0)));
        omegaThetaRamp(t_spin, cli.omega_ramp_s, omega_max, omega, theta, alpha);
        applyRigidSpinDrive(rotor.getBaseParticles(), clamp_ids, pos0, n0, center, axis, theta, omega, alpha,
                            cli.r5_fix_rotor_acc != 0);
        rotor.setNewlyUpdated();
        last_omega = omega;
        last_theta = theta;
        last_alpha = alpha;
    };

    if (std::abs(omega_max) > TinyReal)
    {
        apply_rigid_pose(std::max(cli.omega_ramp_s, Real(1.0e-3)));
        syncVariableToHost<Vecd>(rotor.getBaseParticles(), "Velocity");
        const Vecd *rvel = rotor.getBaseParticles().getVariableDataByName<Vecd>("Velocity");
        Real vmax = 0;
        for (size_t i = 0; i < n_rotor; ++i)
            vmax = std::max(vmax, rvel[i].norm());
        std::cout << "[bohl][rigid] rotor |v|_max/U_tip=" << (vmax / std::max(Vtip, TinyReal)) << " (expect ~1)\n";
        apply_rigid_pose(Real(0));
    }

    std::cout << "[bohl][rigid] start f=" << g_case.freq_hz << " Hz omega=" << omega_max
              << " end=" << cli.end_time << " s dens=FreeSurface open_cup\n";

    const auto wall_clock_start = std::chrono::steady_clock::now();
    const double wall_clock_budget_s = static_cast<double>(cli.max_wall_hours) * 3600.0;
    auto elapsed_s = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_clock_start).count();
    };

    size_t advection_steps = 0;
    bool budget_exhausted = false;
    bool diverged = false;
    Real abs_theta_prev = 0;

    // Ray A: legacy y=+3.1 mm (or --ray-y-offset). Ray B: lab y=0 (paper diameter; may hit plate at φ≈0).
    auto sample_one_ray = [&](Real y_lab, Real th, StdVec<Real> &vt, StdVec<Real> &vt_mps, StdVec<int> &nn,
                              StdVec<Real> &wsums, StdVec<int> &flags, int &n_ok, int &n_near) {
        vt.assign(n_ray, 0);
        vt_mps.assign(n_ray, 0);
        nn.assign(n_ray, 0);
        wsums.assign(n_ray, 0);
        flags.assign(n_ray, 0);
        n_ok = 0;
        n_near = 0;
        for (int i = 0; i < n_ray; ++i)
        {
            const Real x = x_over_rw[i] * g_case.R_inner_m;
            const Vecd probe(x, y_lab, g_case.piv_z_m);
            const VelSample s =
                sampleFluidVelocity(glass.getBaseParticles(), probe, kernel_h, g_case.plate_half_thickness_m(),
                                    g_case.plate_half_span_m, g_case.plate_bottom_z_m, g_case.plate_top_z_m, th);
            nn[i] = s.n_neighbors;
            wsums[i] = s.weight_sum;
            if (s.inside_solid)
            {
                flags[i] = 2;
            }
            else if (!s.valid)
            {
                flags[i] = 1;
            }
            else
            {
                const Real phil = std::atan2(probe[1], probe[0]);
                const Real v_th = -s.vel[0] * std::sin(phil) + s.vel[1] * std::cos(phil);
                vt_mps[i] = v_th;
                vt[i] = v_th / std::max(Vw, TinyReal);
                flags[i] = 0;
                ++n_ok;
                if (x_over_rw[i] < Real(0.45))
                    ++n_near;
            }
        }
    };

    auto dump_phase_ray = [&](size_t ip, Real th, int hit_k, Real time_s) {
        StdVec<Real> vt, vt_mps, wsums;
        StdVec<int> nn, flags;
        int n_ok = 0, n_near = 0;
        // A: offset ray (default compare path)
        sample_one_ray(ray_y, th, vt, vt_mps, nn, wsums, flags, n_ok, n_near);
        const std::string latest = "./output/sph_fig3_phase_" + std::to_string(ip) + ".csv";
        const std::string tagged =
            "./output/sph_fig3_phase_" + std::to_string(ip) + "_k" + std::to_string(hit_k) + ".csv";
        const std::string tagged_a =
            "./output/sph_fig3_phase_" + std::to_string(ip) + "_k" + std::to_string(hit_k) + "_rayA.csv";
        writeRayProfile(latest, phase_phi[ip], th, Vw, x_over_rw, vt, nn, flags);
        writeRayProfile(tagged, phase_phi[ip], th, Vw, x_over_rw, vt, nn, flags);
        writeRayProfileRich(tagged_a, phase_phi[ip], th, time_s, hit_k, g_case.R_inner_m, ray_y, g_case.piv_z_m,
                            x_over_rw, vt, vt_mps, nn, wsums, flags);
        std::cout << "[bohl][rigid] wrote " << tagged_a << " (+legacy) phi=" << phase_phi[ip] << " theta=" << th
                  << " t=" << time_s << " y=" << ray_y << " valid=" << n_ok << "/40 near_x<0.45=" << n_near << "\n";
        // B: y=0 lab diameter (paper nominal); do not overwrite legacy compare files
        sample_one_ray(Real(0), th, vt, vt_mps, nn, wsums, flags, n_ok, n_near);
        const std::string tagged_b =
            "./output/sph_fig3_phase_" + std::to_string(ip) + "_k" + std::to_string(hit_k) + "_rayB.csv";
        writeRayProfileRich(tagged_b, phase_phi[ip], th, time_s, hit_k, g_case.R_inner_m, Real(0), g_case.piv_z_m,
                            x_over_rw, vt, vt_mps, nn, wsums, flags);
        std::cout << "[bohl][rigid] wrote " << tagged_b << " y=0 valid=" << n_ok << "/40 near_x<0.45=" << n_near
                  << "\n";
    };

    auto maybe_sample_phases = [&]() {
        if (cli.sample_phases <= 0)
            return;
        const Real ath = std::abs(last_theta);
        const Real time_s = time_stepper.getPhysicalTime();
        for (size_t ip = 0; ip < theta_targets.size(); ++ip)
        {
            if (phase_hit[ip] >= cli.sample_phases)
                continue;
            // hit k=1 at φ·π, k=2 at φ·π+π, ... (180° geometric period)
            const Real tgt = theta_targets[ip] + Real(phase_hit[ip]) * half_turn;
            if (abs_theta_prev < tgt && ath >= tgt)
            {
                ++phase_hit[ip];
                dump_phase_ray(ip, last_theta, phase_hit[ip], time_s);
            }
        }
        abs_theta_prev = ath;
    };

    while (!time_stepper.isEndTime(cli.end_time))
    {
        if (elapsed_s() > wall_clock_budget_s)
        {
            budget_exhausted = true;
            break;
        }
        const Real dt = time_stepper.incrementPhysicalTime(acoustic_time_step);
        if (!std::isfinite(dt) || dt < Real(1.0e-12))
        {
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
            if (r5 && advection_steps <= 3)
                snap_hydro("after_advect_reg_step" + std::to_string(advection_steps));
            fluid_advection_step_setup.exec();
            constant_gravity.exec();
            fluid_viscous_force.exec();
            viscous_force_from_fluid_on_rotor.exec();

            const Real t = time_stepper.getPhysicalTime();
            const Real revs = std::abs(last_theta) / (Real(2) * pi);
            const Real u_max = u_max_reduce.exec();

            syncVariableToHost<Vecd>(glass.getBaseParticles(), "Position");
            syncVariableToHost<Real>(glass.getBaseParticles(), "VolumetricMeasure");
            const Vecd *gp = glass.getBaseParticles().getVariableDataByName<Vecd>("Position");
            const Real *gvol = glass.getBaseParticles().getVariableDataByName<Real>("VolumetricMeasure");
            Real mass = 0;
            Real mass_field = 0;
            size_t n_above = 0, n_below = 0;
            for (size_t i = 0; i < n_glass; ++i)
            {
                mass += rho0 * gvol[i];
                if (gp[i][2] > z_fs + Real(2) * dp_reload)
                    ++n_above;
                if (gp[i][2] < g_case.z_floor_face_m() - Real(2) * dp_reload)
                    ++n_below;
            }
            if (r5)
            {
                syncVariableToHost<Real>(glass.getBaseParticles(), "Mass");
                syncVariableToHost<Real>(glass.getBaseParticles(), "Density");
                const Real *gm = glass.getBaseParticles().getVariableDataByName<Real>("Mass");
                for (size_t i = 0; i < n_glass; ++i)
                    mass_field += gm[i];
            }
            monitor << advection_steps << "," << t << "," << last_omega << "," << last_theta << "," << revs << ","
                    << dt << "," << u_max << "," << (u_max / std::max(Vtip, TinyReal)) << "," << elapsed_s() << ","
                    << mass << "," << n_above << "," << n_below << "\n";

            if (r5)
            {
                const Real pose_lag = std::abs(last_omega) * dt; // arc length scale at r~Rtip proxy below
                const Real tip_lag_over_dp =
                    (std::abs(last_omega) * g_case.plate_half_span_m * dt) / std::max(dp_reload, TinyReal);
                const Real mean_acc = bohl_r5::meanAbsAccAve(rotor.getBaseParticles());
                if (t <= Real(0.10) || advection_steps % 5 == 0)
                {
                    const auto ex =
                        bohl_r5::findVelocityExtrema(glass.getBaseParticles(), g_case, Vtip, last_theta);
                    r5_ext << t << ",advection," << ex.u_max << "," << (ex.u_max / std::max(Vtip, TinyReal)) << ","
                           << ex.id << "," << ex.pos[0] << "," << ex.pos[1] << "," << ex.pos[2] << "," << ex.vel[0]
                           << "," << ex.vel[1] << "," << ex.vel[2] << "," << ex.rho << "," << ex.p << ","
                           << ex.dist_fs << "," << ex.dist_plate << "," << ex.n_fast << "," << mean_acc << "\n";
                    r5_ext.flush();
                }
                const Real Tz_p =
                    bohl_r5::rotorTorqueZ(rotor.getBaseParticles(), "PressureForceFromFluid", center);
                const Real Tz_v =
                    bohl_r5::rotorTorqueZ(rotor.getBaseParticles(), "ViscousForceFromFluid", center);
                r5_loads << t << "," << last_theta << "," << last_omega << "," << last_alpha << "," << Tz_p << ","
                         << Tz_v << "," << mean_acc << "," << tip_lag_over_dp << "\n";
                r5_loads.flush();
                r5_mass << t << "," << advection_steps << "," << mass << "," << mass_field << "," << n_glass << ","
                        << n_above << "," << n_below << "," << dt << "," << pose_lag << "\n";
                r5_mass.flush();
                // probes at x/rw = 0.55 and 0.35
                for (Real xrw : {Real(0.35), Real(0.55), Real(0.75)})
                {
                    const Real y_lab =
                        (cli.ray_y_offset >= Real(0))
                            ? cli.ray_y_offset
                            : (g_case.plate_half_thickness_m() + Real(2.0) * dp_reload);
                    const Vecd probe(xrw * g_case.R_inner_m, y_lab, g_case.piv_z_m);
                    const auto s = sampleFluidVelocity(glass.getBaseParticles(), probe, Real(2) * dp_reload,
                                                       g_case.plate_half_thickness_m(), g_case.plate_half_span_m,
                                                       g_case.plate_bottom_z_m, g_case.plate_top_z_m, last_theta);
                    Real vt_ov = 0;
                    int flag = s.inside_solid ? 2 : (s.valid ? 0 : 1);
                    if (s.valid)
                    {
                        const Real phil = std::atan2(probe[1], probe[0]);
                        const Real v_th = -s.vel[0] * std::sin(phil) + s.vel[1] * std::cos(phil);
                        vt_ov = v_th / std::max(Vw, TinyReal);
                    }
                    r5_probe << t << "," << last_theta << "," << xrw << "," << vt_ov << "," << s.n_neighbors << ","
                             << flag << "\n";
                }
                r5_probe.flush();
            }

            maybe_sample_phases();

            if (advection_steps % static_cast<size_t>(cli.screen_every) == 0)
                std::cout << "[bohl][rigid] step=" << advection_steps << " t=" << t << " revs=" << revs
                          << " omega=" << last_omega << " u_max/Utip=" << (u_max / std::max(Vtip, TinyReal))
                          << "\n";
        }
    }

    std::ofstream js(cli.summary_json);
    js << std::setprecision(10);
    js << "{\n"
       << "  \"case\": \"bohl_flat_plate_re8_rigid\",\n"
       << "  \"reload_dir\": \"" << cli.reload_dir << "\",\n"
       << "  \"end_time_s\": " << cli.end_time << ",\n"
       << "  \"t_final_s\": " << time_stepper.getPhysicalTime() << ",\n"
       << "  \"revolutions\": " << (std::abs(last_theta) / (Real(2) * pi)) << ",\n"
       << "  \"Re_nominal\": " << g_case.Re_nominal() << ",\n"
       << "  \"Vw_mps\": " << Vw << ",\n"
       << "  \"U_tip_mps\": " << Vtip << ",\n"
       << "  \"dp_m\": " << dp << ",\n"
       << "  \"dp_rotor_m\": " << g_case.rotor_spacing_m << ",\n"
       << "  \"n_glass\": " << n_glass << ",\n"
       << "  \"n_rotor\": " << n_rotor << ",\n"
       << "  \"n_wall\": " << n_wall << ",\n"
       << "  \"diverged\": " << (diverged ? "true" : "false") << ",\n"
       << "  \"budget_exhausted\": " << (budget_exhausted ? "true" : "false") << ",\n"
       << "  \"fig3_digitized\": true,\n"
       << "  \"note\": \"Fig3 V2 reference available; phase rays written when theta crosses targets\"\n"
       << "}\n";
    std::cout << "[bohl][rigid] done t=" << time_stepper.getPhysicalTime() << " summary=" << cli.summary_json
              << "\n";
    return diverged ? 3 : 0;
#endif
}
