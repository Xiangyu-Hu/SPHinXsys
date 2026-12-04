/**
 * @file test_3d_fzg_typec_piv_ck.cpp
 * @brief FZG Type C PIV — single-phase WCSPH CK, prescribed dual gear spin, dual PIV lines.
 *
 * Reuses CK fluid / wall / FSI chain from gearbox_2gears_ck; kinematics are prescribed
 * (externally driven, matching Hartono no solid-tooth contact). Phase model: single-phase
 * free-surface baseline until two-phase short smoke passes.
 */
#include "fzg_typec_geometry.h"
#include "fzg_typec_rigid_drive.h"
#include "io_environment.h"

#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

namespace fs = std::filesystem;
using namespace SPH;
using namespace SPH::fzg_typec;
using electromagnetics::ophelie::syncVariableToHost;

namespace
{
FzgTypeCParams g;
std::string reload_dir = "./reload";
bool hydrostatic_ic = true;
bool state_recording = true;
Real state_record_interval = Real(0.05);
Real nu_factor = Real(1);
int spin_sign = 1; // +1 spec sense; -1 flips both gears
Real probe_h_dp = Real(2);     // sample radius h = probe_h_dp * dp; kernel support is 2h
Real wall_vel_scale = Real(1); // 1 no-slip; <1 partial slip on both gears (pose still full ω)
Real sample_dt_cfg = Real(0.0005);
bool extra_y_probes = false;
bool apply_gears_before_ac1 = false; // default: after ac2; 1 = before ac1 (timing A/B)

struct Cli
{
    // placeholder for future two-phase / piv-csv flags
};
Cli cli;

/** If relative ./data/... missing, retarget beside the executable (bin/data). */
void resolveDefaultStlPaths(const char *argv0)
{
    auto beside_bin = [&](const std::string &rel) -> std::string {
        try
        {
            const fs::path exe = fs::canonical(fs::path(argv0)).parent_path();
            return (exe / rel).string();
        }
        catch (...)
        {
            return rel;
        }
    };
    auto fix = [&](std::string &p) {
        if (!fs::exists(p))
        {
            const std::string alt = beside_bin(p);
            if (fs::exists(alt))
                p = alt;
        }
    };
    fix(g.gear_stl);
    fix(g.pinion_stl);
    fix(g.housing_stl);
    fix(g.oil_stl);
}

void applyCli(int ac, char *av[], StdVec<char *> &sph_av)
{
    sph_av.push_back(av[0]);
    for (int i = 1; i < ac; ++i)
    {
        const char *arg = av[i];
        if (std::strncmp(arg, "--dp=", 5) == 0)
            g.particle_spacing_m = static_cast<Real>(std::atof(arg + 5));
        else if (std::strncmp(arg, "--end-time=", 11) == 0)
            g.end_time = static_cast<Real>(std::atof(arg + 11));
        else if (std::strncmp(arg, "--vt=", 5) == 0)
            g.Vt = static_cast<Real>(std::atof(arg + 5));
        else if (std::strncmp(arg, "--omega-ramp=", 13) == 0)
            g.omega_ramp_s = static_cast<Real>(std::atof(arg + 13));
        else if (std::strncmp(arg, "--c0-factor=", 12) == 0) // was 11: truncated key, could parse as 0
            g.c0_factor = static_cast<Real>(std::atof(arg + 12));
        else if (std::strncmp(arg, "--nu-factor=", 12) == 0)
            nu_factor = static_cast<Real>(std::atof(arg + 12));
        else if (std::strncmp(arg, "--spin-sign=", 12) == 0)
            spin_sign = std::atoi(arg + 12) < 0 ? -1 : 1;
        else if (std::strncmp(arg, "--piv-y=", 8) == 0)
            g.piv_y = static_cast<Real>(std::atof(arg + 8));
        else if (std::strncmp(arg, "--probe-h-dp=", 13) == 0)
            probe_h_dp = static_cast<Real>(std::atof(arg + 13));
        else if (std::strncmp(arg, "--wall-vel-scale=", 17) == 0)
            wall_vel_scale = static_cast<Real>(std::atof(arg + 17));
        else if (std::strncmp(arg, "--apply-gears-before-ac1=", 25) == 0)
            apply_gears_before_ac1 = (std::atoi(arg + 25) != 0);
        else if (std::strcmp(arg, "--apply-gears-before-ac1") == 0)
            apply_gears_before_ac1 = true;
        else if (std::strncmp(arg, "--sample-dt=", 12) == 0)
            sample_dt_cfg = static_cast<Real>(std::atof(arg + 12));
        else if (std::strcmp(arg, "--extra-y-probes") == 0)
            extra_y_probes = true;
        else if (std::strncmp(arg, "--reload-dir=", 13) == 0)
            reload_dir = arg + 13;
        else if (std::strncmp(arg, "--gear-stl=", 11) == 0)
            g.gear_stl = arg + 11;
        else if (std::strncmp(arg, "--pinion-stl=", 13) == 0)
            g.pinion_stl = arg + 13;
        else if (std::strncmp(arg, "--housing-stl=", 14) == 0)
            g.housing_stl = arg + 14;
        else if (std::strncmp(arg, "--oil-stl=", 10) == 0)
            g.oil_stl = arg + 10;
        else if (std::strcmp(arg, "--no-hydrostatic-ic") == 0)
            hydrostatic_ic = false;
        else if (std::strcmp(arg, "--no-state-recording") == 0)
            state_recording = false;
        else if (std::strncmp(arg, "--state-interval=", 17) == 0)
            state_record_interval = static_cast<Real>(std::atof(arg + 17));
        else if (std::strcmp(arg, "--help") == 0)
        {
            std::cout
                << "FZG Type C PIV CK (single-phase baseline):\n"
                   "  --reload-dir= --dp=0.0012 --end-time=0.5 --vt=1.10 --omega-ramp=0.2\n"
                   "  --nu-factor=1 --spin-sign=+1 --piv-y=0.028 --c0-factor=\n"
                   "  --probe-h-dp=2 --wall-vel-scale=1 --sample-dt=0.0005 --extra-y-probes\n"
                   "  --apply-gears-before-ac1=0  (1: apply rigid drive before ac1 instead of after ac2)\n"
                   "  --gear-stl= --pinion-stl= --housing-stl= --oil-stl=\n"
                   "  --no-hydrostatic-ic --no-state-recording\n";
            std::exit(0);
        }
        else
            sph_av.push_back(const_cast<char *>(arg));
    }
}

inline Real kernelW(Real r, Real h)
{
    const Real q = r / std::max(h, TinyReal);
    if (q >= Real(2))
        return Real(0);
    const Real a = Real(1) - Real(0.5) * q;
    return a * a * a * a * (Real(1) + Real(2) * q);
}

struct LineSample
{
    Real ux = 0, uz = 0, speed = 0;
    int n_nb = 0;
    int flag = 0; // 0 ok, 1 few neighbors, 2 outside oil envelope
};

inline LineSample sampleXZ(BaseParticles &oil, const Vecd &x0, Real h, Real oil_z)
{
    syncVariableToHost<Vecd>(oil, "Position");
    syncVariableToHost<Vecd>(oil, "Velocity");
    const Vecd *pos = oil.getVariableDataByName<Vecd>("Position");
    const Vecd *vel = oil.getVariableDataByName<Vecd>("Velocity");
    LineSample s;
    double wx = 0, wz = 0, wsum = 0;
    for (size_t i = 0; i < oil.TotalRealParticles(); ++i)
    {
        const Vecd d = pos[i] - x0;
        const Real r = d.norm();
        const Real w = kernelW(r, h);
        if (w <= TinyReal)
            continue;
        wx += w * vel[i][0];
        wz += w * vel[i][2];
        wsum += w;
        ++s.n_nb;
    }
    if (wsum > TinyReal && s.n_nb >= 2)
    {
        s.ux = static_cast<Real>(wx / wsum);
        s.uz = static_cast<Real>(wz / wsum);
        s.speed = std::sqrt(s.ux * s.ux + s.uz * s.uz);
        s.flag = 0;
    }
    else
    {
        s.flag = 1;
    }
    if (x0[2] > oil_z + Real(2) * h)
        s.flag = 2;
    return s;
}

inline void hostHydrostaticIc(BaseParticles &oil, Real rho0, Real c_sound, Real g, Real z_fs)
{
    syncVariableToHost<Vecd>(oil, "Position");
    syncVariableToHost<Real>(oil, "Density");
    syncVariableToHost<Real>(oil, "Pressure");
    syncVariableToHost<Vecd>(oil, "Velocity");
    Vecd *pos = oil.getVariableDataByName<Vecd>("Position");
    Real *rho = oil.getVariableDataByName<Real>("Density");
    Real *p = oil.getVariableDataByName<Real>("Pressure");
    Vecd *vel = oil.getVariableDataByName<Vecd>("Velocity");
    const Real c2 = c_sound * c_sound;
    for (size_t i = 0; i < oil.TotalRealParticles(); ++i)
    {
        const Real depth = std::max(Real(0), z_fs - pos[i][2]);
        p[i] = rho0 * g * depth;
        rho[i] = rho0 + p[i] / c2;
        vel[i] = Vecd::Zero();
    }
    using electromagnetics::ophelie::syncVariableToDevice;
    syncVariableToDevice<Real>(oil, "Density");
    syncVariableToDevice<Real>(oil, "Pressure");
    syncVariableToDevice<Vecd>(oil, "Velocity");
}
} // namespace

int main(int ac, char *av[])
{
#if !SPHINXSYS_USE_SYCL
    (void)ac;
    (void)av;
    std::cerr << "test_3d_fzg_typec_piv_ck requires SYCL build.\n";
    return 1;
#else
    StdVec<char *> sph_av;
    applyCli(ac, av, sph_av);
    resolveDefaultStlPaths(av[0]);
    if (!(nu_factor > Real(0)))
    {
        std::cerr << "[fzg][ck] FATAL: nu-factor must be > 0\n";
        return 2;
    }
    g.nu_oil *= nu_factor;

    for (const std::string &p : {g.gear_stl, g.pinion_stl, g.housing_stl, g.oil_stl})
    {
        if (!fs::exists(p))
        {
            std::cerr << "[fzg][ck] FATAL: missing \"" << p << "\"\n";
            return 2;
        }
    }
    if (!fs::exists(reload_dir + "/Reload.xml"))
    {
        std::cerr << "[fzg][ck] FATAL: missing " << reload_dir << "/Reload.xml — run relax first\n";
        return 2;
    }

    const Real dp = g.particle_spacing_m;
    const Real rho0 = g.rho_oil;
    const Real mu = mu_oil(g);
    const Real sound = c0(g);
    const Real og = omega_gear(g) * static_cast<Real>(spin_sign);
    const Real op = omega_pinion(g) * static_cast<Real>(spin_sign);
    const Vecd axis(0, 1, 0);

    SPHSystem sph_system(systemDomain(g), dp);
    sph_system.setRunParticleRelaxation(false);
    sph_system.setReloadParticles(true);
    sph_system.handleCommandlineOptions(static_cast<int>(sph_av.size()), sph_av.data());
    // keep_existing=true: must NOT wipe Reload.xml (cwd often equals run OUT with ./reload).
    IO::getEnvironment().resetReloadFolder(reload_dir, true);
    fs::create_directories("./output");

    printGeometryAudit(g, std::cout);
    std::cout << "[fzg][ck] phase=single FreeSurface (baseline) reload=" << reload_dir << " end=" << g.end_time
              << "s\n";

    SolidBody gear(sph_system, makeShared<Gear24Shape>("Gear24", g));
    gear.defineAdaptationRatios(1.3, g.gear_refine);
    gear.defineMatterMaterial<Solid>(Real(7800));
    gear.generateParticles<BaseParticles, Reload>(gear.Name());
    gear.getBaseParticles().registerStateVariable<Vecd>("Velocity");
    gear.getBaseParticles().registerStateVariable<Vecd>("AverageVelocity");
    gear.getBaseParticles().registerStateVariable<Vecd>("AverageAcceleration");
    gear.getBaseParticles().addEvolvingVariable<Vecd>("Velocity");
    gear.getBaseParticles().addEvolvingVariable<Vecd>("AverageVelocity");
    gear.getBaseParticles().addEvolvingVariable<Vecd>("AverageAcceleration");

    SolidBody pinion(sph_system, makeShared<Pinion16Shape>("Pinion16", g));
    pinion.defineAdaptationRatios(1.3, g.gear_refine);
    pinion.defineMatterMaterial<Solid>(Real(7800));
    pinion.generateParticles<BaseParticles, Reload>(pinion.Name());
    pinion.getBaseParticles().registerStateVariable<Vecd>("Velocity");
    pinion.getBaseParticles().registerStateVariable<Vecd>("AverageVelocity");
    pinion.getBaseParticles().registerStateVariable<Vecd>("AverageAcceleration");
    pinion.getBaseParticles().addEvolvingVariable<Vecd>("Velocity");
    pinion.getBaseParticles().addEvolvingVariable<Vecd>("AverageVelocity");
    pinion.getBaseParticles().addEvolvingVariable<Vecd>("AverageAcceleration");

    SolidBody wall(sph_system, makeShared<HousingWallShape>("WallBoundary", g));
    wall.defineAdaptationRatios(1.3, 1.0);
    wall.defineMatterMaterial<Solid>();
    (void)wall.defineBodyLevelSetShape(par_ck).correctLevelSetSign().cleanLevelSet();
    wall.generateParticles<BaseParticles, Reload>(wall.Name());
    // Fixed wall Adami BC reads AverageVelocity; keep explicitly zero.
    wall.getBaseParticles().registerStateVariable<Vecd>("Velocity");
    wall.getBaseParticles().registerStateVariable<Vecd>("AverageVelocity");
    wall.getBaseParticles().registerStateVariable<Vecd>("AverageAcceleration");
    wall.getBaseParticles().addEvolvingVariable<Vecd>("Velocity");
    wall.getBaseParticles().addEvolvingVariable<Vecd>("AverageVelocity");
    wall.getBaseParticles().addEvolvingVariable<Vecd>("AverageAcceleration");

    FluidBody oil(sph_system, makeShared<OilShape>("Oil", g));
    oil.defineAdaptation<SPHAdaptation>(1.15, 1.0);
    oil.defineMatterMaterial<WeaklyCompressibleFluid>(rho0, sound);
    oil.addMaterialProperty<Viscosity>(mu);
    oil.generateParticles<BaseParticles, Lattice>();

    const size_t n_oil = oil.getBaseParticles().TotalRealParticles();
    const size_t n_gear = gear.getBaseParticles().TotalRealParticles();
    const size_t n_pinion = pinion.getBaseParticles().TotalRealParticles();
    const size_t n_wall = wall.getBaseParticles().TotalRealParticles();
    std::cout << "[fzg][ck] n_oil=" << n_oil << " n_gear=" << n_gear << " n_pinion=" << n_pinion
              << " n_wall=" << n_wall << "\n";
    if (n_oil == 0 || n_gear == 0 || n_pinion == 0 || n_wall == 0)
    {
        std::cerr << "[fzg][ck] FATAL: empty body\n";
        return 3;
    }

    Inner<> oil_inner(oil);
    Contact<> oil_solid(oil, {&wall, &gear, &pinion});
    Contact<> oil_viscous(oil, {&wall, &gear, &pinion});
    Contact<> gear_fluid(gear, {&oil});
    Contact<> pinion_fluid(pinion, {&oil});

    SPHSolver sph_solver(sph_system);
    auto &main_methods = sph_solver.addParticleMethodContainer(par_ck);
    auto &host_methods = sph_solver.addParticleMethodContainer(par_host);

    host_methods.addStateDynamics<NormalFromBodyShapeCK>(wall).exec();
    host_methods.addStateDynamics<NormalFromBodyShapeCK>(gear).exec();
    host_methods.addStateDynamics<NormalFromBodyShapeCK>(pinion).exec();

    auto &upd_oil_cll = main_methods.addCellLinkedListDynamics(oil);
    auto &upd_wall_cll = main_methods.addCellLinkedListDynamics(wall);
    auto &upd_gear_cll = main_methods.addCellLinkedListDynamics(gear);
    auto &upd_pinion_cll = main_methods.addCellLinkedListDynamics(pinion);
    auto &upd_oil_rel = main_methods.addRelationDynamics(oil_inner, oil_solid);
    auto &upd_oil_visc = main_methods.addRelationDynamics(oil_viscous);
    auto &upd_gear_fsi = main_methods.addRelationDynamics(gear_fluid);
    auto &upd_pinion_fsi = main_methods.addRelationDynamics(pinion_fluid);
    auto &oil_sort = main_methods.addSortDynamics(oil);

    Gravity gravity(Vecd(0, 0, -g.gravity_g));
    auto &constant_gravity = main_methods.addStateDynamics<GravityForceCK<Gravity>>(oil, gravity);
    auto &adv_setup = main_methods.addStateDynamics<fluid_dynamics::AdvectionStepSetup>(oil);
    auto &adv_close = main_methods.addStateDynamics<fluid_dynamics::UpdateParticlePosition>(oil);

    auto &ac1 =
        main_methods
            .addInteractionDynamicsOneLevel<fluid_dynamics::AcousticStep1stHalf, AcousticRiemannSolverCK,
                                            NoKernelCorrectionCK>(oil_inner)
            .addPostContactInteraction<Wall, AcousticRiemannSolverCK, NoKernelCorrectionCK>(oil_solid);
    auto &ac2 = main_methods.addInteractionDynamicsOneLevel<fluid_dynamics::AcousticStep2ndHalf,
                                                            AcousticRiemannSolverCK, NoKernelCorrectionCK>(oil_inner);
    auto &ac2w = main_methods.addInteractionDynamics<fluid_dynamics::AcousticStep2ndHalf, Wall, AcousticRiemannSolverCK,
                                                     NoKernelCorrectionCK>(oil_solid);
    ac2.addPostContactInteraction(ac2w);

    ParticleDynamicsGroup density_reg;
    density_reg.add(&main_methods.addInteractionDynamics<fluid_dynamics::DensitySummationCK>(oil_inner)
                         .addPostContactInteraction(oil_solid)
                         .addPostStateDynamics<fluid_dynamics::DensityRegularization, FreeSurface>(oil));

    auto &visc = main_methods.addInteractionDynamicsWithUpdate<fluid_dynamics::ViscousForceCK, Viscosity,
                                                               NoKernelCorrectionCK>(oil_inner);
    auto &visc_w =
        main_methods.addInteractionDynamics<fluid_dynamics::ViscousForceCK, Wall, Viscosity, NoKernelCorrectionCK>(
            oil_viscous);
    visc.addPostContactInteraction(visc_w);
    auto &visc_on_gear =
        main_methods.addInteractionDynamicsWithUpdate<FSI::ViscousForceFromFluid,
                                                      std::remove_reference_t<decltype(visc_w)>>(gear_fluid);
    auto &visc_on_pinion =
        main_methods.addInteractionDynamicsWithUpdate<FSI::ViscousForceFromFluid,
                                                      std::remove_reference_t<decltype(visc_w)>>(pinion_fluid);
    auto &pres_on_gear =
        main_methods.addInteractionDynamicsWithUpdate<FSI::PressureForceFromFluid,
                                                      std::remove_reference_t<decltype(ac2w)>>(gear_fluid);
    auto &pres_on_pinion =
        main_methods.addInteractionDynamicsWithUpdate<FSI::PressureForceFromFluid,
                                                      std::remove_reference_t<decltype(ac2w)>>(pinion_fluid);

    auto &adv_dt = main_methods.addReduceDynamics<fluid_dynamics::AdvectionViscousTimeStepCK>(oil, g.Vt);
    auto &ac_dt = main_methods.addReduceDynamics<fluid_dynamics::AcousticTimeStepCK<>>(oil, 0.55);

    StdVec<size_t> gear_ids, pinion_ids;
    StdVec<Vecd> gear_pos0, gear_n0, pinion_pos0, pinion_n0;
    cacheBodyPose(gear.getBaseParticles(), gear_ids, gear_pos0, gear_n0);
    cacheBodyPose(pinion.getBaseParticles(), pinion_ids, pinion_pos0, pinion_n0);

    upd_oil_cll.exec();
    upd_wall_cll.exec();
    upd_gear_cll.exec();
    upd_pinion_cll.exec();
    upd_oil_rel.exec();
    upd_oil_visc.exec();
    upd_gear_fsi.exec();
    upd_pinion_fsi.exec();

    if (hydrostatic_ic)
    {
        hostHydrostaticIc(oil.getBaseParticles(), rho0, sound, g.gravity_g, g.oil_z);
        std::cout << "[fzg][ck] hydrostatic_ic oil_z=" << g.oil_z << " c0=" << sound << "\n";
    }
    density_reg.exec();

    // One-shot initial particle dump for geometry intrusion / slice checks.
    {
        auto dump_body = [](BaseParticles &bp, const char *path) {
            syncVariableToHost<Vecd>(bp, "Position");
            const Vecd *pos = bp.getVariableDataByName<Vecd>("Position");
            std::ofstream ofs(path);
            ofs << "x_m,y_m,z_m\n" << std::setprecision(10);
            for (size_t i = 0; i < bp.TotalRealParticles(); ++i)
                ofs << pos[i][0] << "," << pos[i][1] << "," << pos[i][2] << "\n";
        };
        dump_body(oil.getBaseParticles(), "./output/ic_oil_xyz.csv");
        dump_body(gear.getBaseParticles(), "./output/ic_gear_xyz.csv");
        dump_body(pinion.getBaseParticles(), "./output/ic_pinion_xyz.csv");
        dump_body(wall.getBaseParticles(), "./output/ic_wall_xyz.csv");
        std::cout << "[fzg][ck] wrote IC xyz dumps under ./output/\n";
    }

    // Dense PIV-ready probe lines (0.25 mm); status 待 PIV 对照 until CSV frozen.
    const Real dz = Real(0.00025);
    StdVec<Real> z_gear, z_pinion;
    for (Real z = Real(0.5) * dp; z <= g.tip_clear_gear + Real(0.002); z += dz)
        z_gear.push_back(z);
    for (Real z = Real(0.5) * dp; z <= g.tip_clear_pinion + Real(0.002); z += dz)
        z_pinion.push_back(z);

    std::ofstream probe_csv("./output/piv_probe_samples.csv");
    probe_csv << "time_s,line_id,d_m,x_m,y_m,z_m,ux,uz,V_plane,V_over_Vt,n_neighbors,flag\n";
    probe_csv << std::setprecision(10);
    std::ofstream monitor("./output/fzg_typec_monitor.csv");
    monitor << "step,time_s,omega_gear,omega_pinion,mass_kg,n_oil,acoustic_dt,wall_s\n";
    monitor << std::setprecision(10);
    std::ofstream wall_bc("./output/wall_bc_samples.csv");
    wall_bc << "time_s,body,particle_id,x_m,y_m,z_m,vx,vy,vz,v_expected_x,v_expected_y,v_expected_z,"
               "dv_x,dv_y,dv_z,omega_used\n";
    wall_bc << std::setprecision(10);
    std::ofstream torque_csv("./output/gear_torque.csv");
    torque_csv << "time_s,body,Ty_viscous_Nm,Ty_pressure_Nm,Ty_total_Nm,n_particles\n";
    torque_csv << std::setprecision(10);

    Real last_og = 0, last_op = 0, th_g = 0, th_p = 0;
    auto apply_gears = [&](Real t) {
        Real og_t, op_t, ag, ap;
        rampKinematics(t, g.omega_ramp_s, og, og_t, th_g, ag);
        rampKinematics(t, g.omega_ramp_s, op, op_t, th_p, ap);
        applyRigidSpinDrive(gear.getBaseParticles(), gear_ids, gear_pos0, gear_n0, g.gear_center, axis, th_g, og_t, ag,
                            true, wall_vel_scale);
        applyRigidSpinDrive(pinion.getBaseParticles(), pinion_ids, pinion_pos0, pinion_n0, g.pinion_center, axis, th_p,
                            op_t, ap, true, wall_vel_scale);
        gear.setNewlyUpdated();
        pinion.setNewlyUpdated();
        last_og = og_t;
        last_op = op_t;
    };
    apply_gears(Real(0));

    adv_setup.exec();
    constant_gravity.exec();
    visc.exec();
    visc_on_gear.exec();
    visc_on_pinion.exec();

    TimeStepper &stepper = sph_solver.getTimeStepper();
    auto &advection_step = stepper.addTriggerByInterval(adv_dt.exec());
    auto &state_trig = stepper.addTriggerByInterval(std::max(state_record_interval, Real(1e-6)));

    auto &oil_vtp = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(oil);
    oil_vtp.addToWrite<Vecd>(oil, "Velocity");
    auto &gear_vtp = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(gear);
    gear_vtp.addToWrite<Vecd>(gear, "Velocity");
    auto &pinion_vtp = main_methods.addBodyStateRecorder<BodyStatesRecordingToVtpCK>(pinion);
    pinion_vtp.addToWrite<Vecd>(pinion, "Velocity");
    const Real vtp_tail_s = Real(0.12); // only keep frames in the last ~0.12 s (≈ last two 0.05 s ticks)

    const TickCount t0 = TickCount::now();
    size_t advection_steps = 0;
    const Real h_probe = probe_h_dp * dp;
    const Real sample_dt = sample_dt_cfg;
    Real next_sample = Real(0);
    Real last_dt_ac = 0;

    auto dump_probes = [&](Real t) {
        syncVariableToHost<Real>(oil.getBaseParticles(), "Density");
        const Real *rho = oil.getBaseParticles().getVariableDataByName<Real>("Density");
        double mass = 0;
        for (size_t i = 0; i < n_oil; ++i)
            mass += rho[i] * std::pow(static_cast<double>(dp), 3.0);
        const Real wall_s = static_cast<Real>((TickCount::now() - t0).seconds());
        monitor << advection_steps << "," << t << "," << last_og << "," << last_op << "," << mass << "," << n_oil
                << "," << last_dt_ac << "," << wall_s << "\n";
        monitor.flush();

        auto dump_line = [&](const char *line_id, Real x, const StdVec<Real> &zs) {
            for (Real z : zs)
            {
                const Vecd x0(x, g.piv_y, z);
                const auto s = sampleXZ(oil.getBaseParticles(), x0, h_probe, g.oil_z);
                probe_csv << t << "," << line_id << "," << z << "," << x << "," << g.piv_y << "," << z << "," << s.ux
                          << "," << s.uz << "," << s.speed << "," << (s.speed / g.Vt) << "," << s.n_nb << "," << s.flag
                          << "\n";
            }
        };
        dump_line("gear", g.gear_center[0], z_gear);
        dump_line("pinion", g.pinion_center[0], z_pinion);
        if (extra_y_probes)
        {
            const Real y_shifts[] = {Real(-0.008), Real(-0.004), Real(0.004), Real(0.008)};
            const Real y_saved = g.piv_y;
            for (Real dy : y_shifts)
            {
                g.piv_y = y_saved + dy;
                const int mm = static_cast<int>(std::lround(static_cast<double>(dy) * 1000.0));
                const std::string tag = std::string(mm >= 0 ? "p" : "m") + std::to_string(std::abs(mm));
                dump_line(("gear_dy" + tag).c_str(), g.gear_center[0], z_gear);
                dump_line(("pinion_dy" + tag).c_str(), g.pinion_center[0], z_pinion);
            }
            g.piv_y = y_saved;
        }
        probe_csv.flush();

        // Wall BC audit: AverageVelocity vs omega×(r−axis) on immersed solid samples.
        auto sample_wall_bc = [&](BaseParticles &bp, const char *body, const Vecd &center, Real omega_y, size_t max_n) {
            syncVariableToHost<Vecd>(bp, "Position");
            syncVariableToHost<Vecd>(bp, "AverageVelocity");
            const Vecd *pos = bp.getVariableDataByName<Vecd>("Position");
            const Vecd *vave = bp.getVariableDataByName<Vecd>("AverageVelocity");
            size_t written = 0;
            for (size_t i = 0; i < bp.TotalRealParticles() && written < max_n; ++i)
            {
                if (pos[i][2] > g.oil_z)
                    continue;
                const Vecd r = pos[i] - center;
                const Real rho_ax = std::sqrt(r[0] * r[0] + r[2] * r[2]);
                if (rho_ax < Real(0.02))
                    continue; // skip near-axis / hub bulk
                const Vecd v_exp = Vecd(omega_y * r[2], Real(0), -omega_y * r[0]); // ωŷ × r = (ω rz, 0, −ω rx)
                const Vecd dv = vave[i] - v_exp;
                wall_bc << t << "," << body << "," << i << "," << pos[i][0] << "," << pos[i][1] << "," << pos[i][2]
                        << "," << vave[i][0] << "," << vave[i][1] << "," << vave[i][2] << "," << v_exp[0] << ","
                        << v_exp[1] << "," << v_exp[2] << "," << dv[0] << "," << dv[1] << "," << dv[2] << "," << omega_y
                        << "\n";
                ++written;
            }
        };
        sample_wall_bc(gear.getBaseParticles(), "Gear24", g.gear_center, last_og, 24);
        sample_wall_bc(pinion.getBaseParticles(), "Pinion16", g.pinion_center, last_op, 24);
        sample_wall_bc(wall.getBaseParticles(), "Wall", Vecd(g.Lx * Real(0.5), g.Ly * Real(0.5), g.oil_z * Real(0.5)),
                       Real(0), 8);
        wall_bc.flush();

        auto torque_y = [&](BaseParticles &bp, const Vecd &center, const char *force_name) -> double {
            syncVariableToHost<Vecd>(bp, "Position");
            syncVariableToHost<Vecd>(bp, force_name);
            const Vecd *pos = bp.getVariableDataByName<Vecd>("Position");
            const Vecd *F = bp.getVariableDataByName<Vecd>(force_name);
            if (pos == nullptr || F == nullptr)
                return 0.0;
            double Ty = 0.0;
            for (size_t i = 0; i < bp.TotalRealParticles(); ++i)
            {
                const Vecd r = pos[i] - center;
                Ty += static_cast<double>(r[2] * F[i][0] - r[0] * F[i][2]); // (r × F)_y
            }
            return Ty;
        };
        auto dump_torque = [&](BaseParticles &bp, const char *body, const Vecd &center) {
            const double Ty_v = torque_y(bp, center, "ViscousForceFromFluid");
            const double Ty_p = torque_y(bp, center, "PressureForceFromFluid");
            torque_csv << t << "," << body << "," << Ty_v << "," << Ty_p << "," << (Ty_v + Ty_p) << ","
                       << bp.TotalRealParticles() << "\n";
        };
        dump_torque(gear.getBaseParticles(), "Gear24", g.gear_center);
        dump_torque(pinion.getBaseParticles(), "Pinion16", g.pinion_center);
        torque_csv.flush();
    };

    std::cout << "[fzg][ck] start Vt=" << g.Vt << " end=" << g.end_time << "s dens=FreeSurface"
              << " probe_h_dp=" << probe_h_dp << " wall_vel_scale=" << wall_vel_scale
              << " sample_dt=" << sample_dt
              << " apply_gears_before_ac1=" << (apply_gears_before_ac1 ? 1 : 0) << "\n";
    while (!stepper.isEndTime(g.end_time))
    {
        const Real dt = stepper.incrementPhysicalTime(ac_dt);
        if (!std::isfinite(dt) || dt < Real(1.0e-12))
        {
            std::cerr << "[fzg][ck] FATAL: non-finite acoustic dt\n";
            return 4;
        }
        last_dt_ac = dt;
        if (apply_gears_before_ac1)
            apply_gears(stepper.getPhysicalTime());
        ac1.exec(dt);
        pres_on_gear.exec();
        pres_on_pinion.exec();
        ac2.exec(dt);
        if (!apply_gears_before_ac1)
            apply_gears(stepper.getPhysicalTime());

        if (advection_step(adv_dt))
        {
            ++advection_steps;
            adv_close.exec();
            const Real t = stepper.getPhysicalTime();
            if (state_recording && state_trig() && t + Real(1e-12) >= g.end_time - vtp_tail_s)
            {
                oil_vtp.writeToFile(advection_steps);
                gear_vtp.writeToFile(advection_steps);
                pinion_vtp.writeToFile(advection_steps);
                std::cout << "[fzg][ck] vtp frame step=" << advection_steps << " t=" << t << "\n";
            }

            upd_oil_cll.exec();
            upd_gear_cll.exec();
            upd_pinion_cll.exec();
            if (advection_steps % 100 == 0)
                oil_sort.exec();
            upd_oil_rel.exec();
            upd_oil_visc.exec();
            upd_gear_fsi.exec();
            upd_pinion_fsi.exec();
            density_reg.exec();
            adv_setup.exec();
            constant_gravity.exec();
            visc.exec();
            visc_on_gear.exec();
            visc_on_pinion.exec();

            if (t >= next_sample - Real(1e-12))
            {
                dump_probes(t);
                next_sample += sample_dt;
            }
            if (advection_steps % 50 == 0)
            {
                std::cout << "[fzg][ck] step=" << advection_steps << " t=" << t << " og=" << last_og
                          << " op=" << last_op << " dt_ac=" << last_dt_ac << "\n";
            }
        }
    }
    if (state_recording)
    {
        const size_t final_step = advection_steps + 1;
        oil_vtp.writeToFile(final_step);
        gear_vtp.writeToFile(final_step);
        pinion_vtp.writeToFile(final_step);
        std::cout << "[fzg][ck] vtp final step=" << final_step << " t=" << stepper.getPhysicalTime() << "\n";
    }

    std::ofstream note("./output/piv_status.txt");
    note << "status=待 PIV 对照\n"
         << "reason=piv_1p10_centerline.csv not frozen in kit\n"
         << "samples=./output/piv_probe_samples.csv\n"
         << "phase=single FreeSurface baseline\n";
    std::cout << "[fzg][ck] done t=" << stepper.getPhysicalTime()
              << " wall_s=" << (TickCount::now() - t0).seconds() << " status=待 PIV 对照\n";
    return 0;
#endif
}
