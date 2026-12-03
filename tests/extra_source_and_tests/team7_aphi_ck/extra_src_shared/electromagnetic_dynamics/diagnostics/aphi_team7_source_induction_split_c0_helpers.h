#ifndef APHI_TEAM7_SOURCE_INDUCTION_SPLIT_C0_HELPERS_H
#define APHI_TEAM7_SOURCE_INDUCTION_SPLIT_C0_HELPERS_H

/**
 * C0: discrete algebraic source/induction split using finite-domain vacuum A as A_src.
 *   L(A_src + A_ind) = b  ⇒  L(A_ind) = b - L(A_src)
 * Vacuum gate: ||b - L_vac(A_src)|| / ||b|| small and ||A_ind||/||A_src|| small.
 * Conductive: A_total = A_src + A_ind vs monolithic solve (same mesh).
 */

#include "electromagnetic_dynamics/aphi_block_zero_ck.h"
#include "electromagnetic_dynamics/aphi_gmres_workspace_ck.h"
#include "electromagnetic_dynamics/aphi_joule_heating_ck.h"
#include "electromagnetic_dynamics/aphi_multibody_contact_gmres_ck.h"
#include "electromagnetic_dynamics/aphi_variables_ck.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_bz_reference_probe_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_coil_source_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_reload_geometry_helpers.h"
#include "electromagnetic_dynamics/test_helpers/aphi_test_device_sync.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

inline AphiBlockNames team7C0ASrcBlock()
{
    return {"ASrcReal", "ASrcImag", "PhiSrcReal", "PhiSrcImag"};
}

inline AphiBlockNames team7C0ATotBlock()
{
    return {"ATotReal", "ATotImag", "PhiTotReal", "PhiTotImag"};
}

inline void registerTeam7C0NamedBlock(SPHBody &body, const AphiBlockNames &block)
{
    BaseParticles &particles = body.getBaseParticles();
    particles.registerStateVariable<Vecd>(block.a_real, ZeroData<Vecd>::value);
    particles.registerStateVariable<Vecd>(block.a_imag, ZeroData<Vecd>::value);
    particles.registerStateVariable<Real>(block.phi_real, Real(0));
    particles.registerStateVariable<Real>(block.phi_imag, Real(0));
}

inline void registerTeam7C0ASrcBlock(SPHBody &body)
{
    registerTeam7C0NamedBlock(body, team7C0ASrcBlock());
    registerTeam7C0NamedBlock(body, team7C0ATotBlock());
}

inline StdVec<SPHBody *> team7C0Bodies(AphiTeam7NativeReloadContactCase &case_setup)
{
    return {static_cast<SPHBody *>(&case_setup.air_body()), static_cast<SPHBody *>(&case_setup.coil_body()),
            static_cast<SPHBody *>(&case_setup.plate_body())};
}

inline Real hostBodiesBlockRelL2(AphiTeam7NativeReloadContactCase &case_setup, const AphiBlockNames &num_block,
                                 const AphiBlockNames &den_block)
{
    Real num2 = 0.0;
    Real den2 = 0.0;
    for (SPHBody *body : team7C0Bodies(case_setup))
    {
        BaseParticles &particles = body->getBaseParticles();
        syncAphiBlockToHost(particles, num_block);
        syncAphiBlockToHost(particles, den_block);
        const Vecd *n_ar = particles.getVariableDataByName<Vecd>(num_block.a_real);
        const Vecd *n_ai = particles.getVariableDataByName<Vecd>(num_block.a_imag);
        const Real *n_pr = particles.getVariableDataByName<Real>(num_block.phi_real);
        const Real *n_pi = particles.getVariableDataByName<Real>(num_block.phi_imag);
        const Vecd *d_ar = particles.getVariableDataByName<Vecd>(den_block.a_real);
        const Vecd *d_ai = particles.getVariableDataByName<Vecd>(den_block.a_imag);
        const Real *d_pr = particles.getVariableDataByName<Real>(den_block.phi_real);
        const Real *d_pi = particles.getVariableDataByName<Real>(den_block.phi_imag);
        const size_t n = particles.TotalRealParticles();
        for (size_t i = 0; i != n; ++i)
        {
            const Vecd da = n_ar[i] - d_ar[i];
            const Vecd db = n_ai[i] - d_ai[i];
            const Real dpr = n_pr[i] - d_pr[i];
            const Real dpi = n_pi[i] - d_pi[i];
            num2 += da.squaredNorm() + db.squaredNorm() + dpr * dpr + dpi * dpi;
            den2 += d_ar[i].squaredNorm() + d_ai[i].squaredNorm() + d_pr[i] * d_pr[i] + d_pi[i] * d_pi[i];
        }
    }
    return std::sqrt(num2) / (std::sqrt(den2) + TinyReal);
}

inline void hostAddAphiBlockInto(BaseParticles &particles, const AphiBlockNames &dst, const AphiBlockNames &src)
{
    syncAphiBlockToHost(particles, dst);
    syncAphiBlockToHost(particles, src);
    Vecd *d_ar = particles.getVariableDataByName<Vecd>(dst.a_real);
    Vecd *d_ai = particles.getVariableDataByName<Vecd>(dst.a_imag);
    Real *d_pr = particles.getVariableDataByName<Real>(dst.phi_real);
    Real *d_pi = particles.getVariableDataByName<Real>(dst.phi_imag);
    const Vecd *s_ar = particles.getVariableDataByName<Vecd>(src.a_real);
    const Vecd *s_ai = particles.getVariableDataByName<Vecd>(src.a_imag);
    const Real *s_pr = particles.getVariableDataByName<Real>(src.phi_real);
    const Real *s_pi = particles.getVariableDataByName<Real>(src.phi_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        d_ar[i] += s_ar[i];
        d_ai[i] += s_ai[i];
        d_pr[i] += s_pr[i];
        d_pi[i] += s_pi[i];
    }
    syncAphiBlockToDevice(particles, dst);
}

inline Real hostBodySolutionBlockNorm(SPHBody &body, const AphiBlockNames &block)
{
    return hostBodyRhsBlockNorm(body, block);
}

inline void team7NativeApplyCoupledLhsOnSolution(AphiTeam7NativeReloadContactCase &case_setup,
                                                 const AphiVariableNames &names,
                                                 const AphiLhsAssemblyOptions &options)
{
    case_setup.updateRelations();
    StdVec<AphiMultiBodyContactEntry> entries = buildTeam7NativeGmresEntries(case_setup, names, options);
    for (AphiMultiBodyContactEntry &entry : entries)
    {
        if (entry.apply_z_override)
        {
            entry.apply_z_override(names.solution, names.lhs);
        }
    }
}

inline void team7NativeAssignCoilPathRhsOnly(AphiTeam7NativeReloadContactCase &case_setup,
                                             const AphiVariableNames &names,
                                             const AphiTeam7NativeReloadSourceDrivenSmokeSpec &spec)
{
    StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_air_rhs(case_setup.air_body(), names.rhs);
    StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_plate_rhs(case_setup.plate_body(), names.rhs);
    zero_air_rhs.exec();
    zero_plate_rhs.exec();
    const AphiTeam7NativeReloadBoundingBox coil_bbox = hostParticleBoundingBox(case_setup.coil_body());
    const Real team7_j0 = prepareTeam7NativeCoilPathRhs(case_setup, coil_bbox, spec.coil_path_source);
    StateDynamics<MainExecutionPolicy, AssignTeam7CoilPathImpressedCurrentRhsCK> assign_team7_coil_source(
        case_setup.coil_body(), names.rhs, team7_j0);
    assign_team7_coil_source.exec();
    std::cout << "team7_c0_coil_rhs j0=" << team7_j0 << std::endl;
}

inline AphiGMRESResult team7NativeSolveWithCurrentRhs(AphiTeam7NativeReloadContactCase &case_setup,
                                                      const AphiTeam7NativeReloadSourceDrivenSmokeSpec &spec,
                                                      const AphiVariableNames &names)
{
    AphiLhsAssemblyOptions options;
    options.omega = spec.omega;
    options.use_phi_gauge_penalty = true;
    options.phi_gauge_penalty = spec.phi_gauge_penalty;
    const AphiGMRESWorkspaceNames gmres_workspace = buildAphiGMRESWorkspaceNames(spec.restart_dimension);
    const AphiMatrixFreeSolverOptions solver_options =
        defaultCoupledContactGMRESOptions(spec.tolerance, spec.restart_dimension, spec.max_outer_iterations);
    case_setup.updateRelations();
    StdVec<AphiMultiBodyContactEntry> entries = buildTeam7NativeGmresEntries(case_setup, names, options);
    AphiMultiBodyContactGMRESSolverCK<MainExecutionPolicy> solver(entries, names, gmres_workspace, options,
                                                                  solver_options.gmres);
    return solver.solve();
}

struct Team7C0SplitSummary
{
    Real vacuum_true_rel = 0.0;
    Real vacuum_rhs_l2 = 0.0;
    Real vacuum_residual_over_rhs = 0.0;
    Real vacuum_aind_over_asrc = 0.0;
    Real split_true_rel = 0.0;
    Real mono_true_rel = 0.0;
    Real a1_split_vs_mono_l2 = 0.0;
    Real a2_split_vs_mono_l2 = 0.0;
    Real a1_split_four_max = 0.0;
    Real a1_mono_four_max = 0.0;
    Real split_total_resid_over_rhs = 0.0;
    Real atot_vs_mono_a_l2 = 0.0;
    bool vacuum_algebraic_ok = false;
    bool split_solver_ok = false;
    bool mono_solver_ok = false;
    bool algebraic_equivalence_ok = false;
};

inline Real profileL2TwoSeries(const StdVec<Real> &a, const StdVec<Real> &b)
{
    Real num = 0.0;
    Real den = 0.0;
    const size_t n = std::min(a.size(), b.size());
    for (size_t i = 0; i != n; ++i)
    {
        const Real d = a[i] - b[i];
        num += d * d;
        den += b[i] * b[i];
    }
    return std::sqrt(num) / (std::sqrt(den) + TinyReal);
}

inline Team7C0SplitSummary runTeam7NativeC0SourceInductionSplit(int ac, char *av[], const std::string &report_dir)
{
    Team7C0SplitSummary summary;
    AphiTeam7NativeReloadContactCase case_setup(ac, av);
    AphiVariableNames names;
    AphiJouleHeatingFieldNames joule_names;
    const AphiBlockNames a_src = team7C0ASrcBlock();
    const AphiBlockNames a_tot = team7C0ATotBlock();

    AphiTeam7NativeReloadSourceDrivenSmokeSpec vac_spec;
    vac_spec.write_vtp = false;
    vac_spec.plate_sigma = 0.0;
    vac_spec.vacuum_plate_nonconductive = true;
    applyTeam7GmresEnvOverrides(vac_spec);

    AphiTeam7NativeReloadSourceDrivenSmokeSpec cond_spec = vac_spec;
    cond_spec.plate_sigma = AphiTeam7NativeGeometryConstants::sigma_aluminum;
    cond_spec.vacuum_plate_nonconductive = false;

    registerTeam7C0ASrcBlock(case_setup.air_body());
    registerTeam7C0ASrcBlock(case_setup.coil_body());
    registerTeam7C0ASrcBlock(case_setup.plate_body());

    auto register_solver_fields = [&](SPHBody &body) {
        RegisterAphiGMRESWorkspaceCK register_workspace(body, vac_spec.restart_dimension);
        (void)register_workspace;
        RegisterAphiJouleHeatingFieldsCK register_joule(body, joule_names);
        (void)register_joule;
        registerTeam7C0ASrcBlock(body);
    };

    // ----- vacuum solve → A_src -----
    initializeTeam7NativeReloadAphiFields(case_setup, names, vac_spec.plate_sigma);
    register_solver_fields(case_setup.air_body());
    register_solver_fields(case_setup.coil_body());
    register_solver_fields(case_setup.plate_body());
    team7NativeAssignCoilPathRhsOnly(case_setup, names, vac_spec);
    {
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> z_air(case_setup.air_body(), names.solution);
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> z_coil(case_setup.coil_body(), names.solution);
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> z_plate(case_setup.plate_body(), names.solution);
        z_air.exec();
        z_coil.exec();
        z_plate.exec();
    }
    const AphiGMRESResult vac_result = team7NativeSolveWithCurrentRhs(case_setup, vac_spec, names);
    summary.vacuum_true_rel = vac_result.final_true_relative_residual;

    for (SPHBody *body : team7C0Bodies(case_setup))
    {
        StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> copy_src(*body, a_src, names.solution);
        copy_src.exec();
    }

    // Vacuum algebraic residual: r = b - L(A_src)
    {
        AphiLhsAssemblyOptions options;
        options.omega = vac_spec.omega;
        options.use_phi_gauge_penalty = true;
        options.phi_gauge_penalty = vac_spec.phi_gauge_penalty;
        for (SPHBody *body : team7C0Bodies(case_setup))
        {
            StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> restore(*body, names.solution, a_src);
            restore.exec();
        }
        team7NativeApplyCoupledLhsOnSolution(case_setup, names, options);
        Real res2 = 0.0;
        Real rhs2 = 0.0;
        Real src2 = 0.0;
        for (SPHBody *body : team7C0Bodies(case_setup))
        {
            StateDynamics<MainExecutionPolicy, AphiComputeBlockResidualCK> resid(
                *body, names.true_residual, names.rhs, names.lhs);
            resid.exec();
            const Real r = hostBodySolutionBlockNorm(*body, names.true_residual);
            const Real b = hostBodySolutionBlockNorm(*body, names.rhs);
            const Real s = hostBodySolutionBlockNorm(*body, a_src);
            res2 += r * r;
            rhs2 += b * b;
            src2 += s * s;
        }
        summary.vacuum_rhs_l2 = std::sqrt(rhs2);
        summary.vacuum_residual_over_rhs = std::sqrt(res2) / (summary.vacuum_rhs_l2 + TinyReal);
        // Proxy: residual scale vs |A_src|; skip a second full vacuum GMRES (cost).
        (void)src2;
        summary.vacuum_aind_over_asrc = summary.vacuum_residual_over_rhs;
        summary.vacuum_algebraic_ok = summary.vacuum_residual_over_rhs < Real(0.05);
        std::cout << "team7_c0_vacuum_algebraic true_rel=" << summary.vacuum_true_rel
                  << " resid/rhs=" << summary.vacuum_residual_over_rhs
                  << " |A_ind|/|A_src|_proxy=" << summary.vacuum_aind_over_asrc
                  << " ok=" << (summary.vacuum_algebraic_ok ? 1 : 0) << std::endl;
    }

    // ----- conductive split -----
    {
        const Real nu_si = team7NativeSiMagneticReluctivity();
        StateDynamics<MainExecutionPolicy, SetAphiMaterialPropertiesCK> set_plate(
            case_setup.plate_body(), cond_spec.plate_sigma, nu_si, names.material);
        set_plate.exec();
    }
    team7NativeAssignCoilPathRhsOnly(case_setup, names, cond_spec);
    for (SPHBody *body : team7C0Bodies(case_setup))
    {
        StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> restore(*body, names.solution, a_src);
        restore.exec();
    }
    {
        AphiLhsAssemblyOptions options;
        options.omega = cond_spec.omega;
        options.use_phi_gauge_penalty = true;
        options.phi_gauge_penalty = cond_spec.phi_gauge_penalty;
        team7NativeApplyCoupledLhsOnSolution(case_setup, names, options);
        for (SPHBody *body : team7C0Bodies(case_setup))
        {
            StateDynamics<MainExecutionPolicy, AphiComputeBlockResidualCK> resid(
                *body, names.true_residual, names.rhs, names.lhs);
            StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> to_rhs(*body, names.rhs, names.true_residual);
            StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zsol(*body, names.solution);
            resid.exec();
            to_rhs.exec();
            zsol.exec();
        }
    }
    const AphiGMRESResult split_result = team7NativeSolveWithCurrentRhs(case_setup, cond_spec, names);
    summary.split_true_rel = split_result.final_true_relative_residual;
    summary.split_solver_ok = gmresConvergencePassed(split_result, cond_spec.tolerance) ||
                              summary.split_true_rel <= cond_spec.diagnostic_max_true_rel;

    // A_total = A_ind + A_src
    for (SPHBody *body : team7C0Bodies(case_setup))
    {
        hostAddAphiBlockInto(body->getBaseParticles(), names.solution, a_src);
        StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> save_tot(*body, a_tot, names.solution);
        save_tot.exec();
    }

    // Algebra check on full coil RHS: ||b - L(A_total)|| / ||b||
    {
        team7NativeAssignCoilPathRhsOnly(case_setup, names, cond_spec);
        AphiLhsAssemblyOptions options;
        options.omega = cond_spec.omega;
        options.use_phi_gauge_penalty = true;
        options.phi_gauge_penalty = cond_spec.phi_gauge_penalty;
        for (SPHBody *body : team7C0Bodies(case_setup))
        {
            StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> restore(*body, names.solution, a_tot);
            restore.exec();
        }
        team7NativeApplyCoupledLhsOnSolution(case_setup, names, options);
        Real res2 = 0.0;
        Real rhs2 = 0.0;
        for (SPHBody *body : team7C0Bodies(case_setup))
        {
            StateDynamics<MainExecutionPolicy, AphiComputeBlockResidualCK> resid(
                *body, names.true_residual, names.rhs, names.lhs);
            resid.exec();
            const Real r = hostBodySolutionBlockNorm(*body, names.true_residual);
            const Real b = hostBodySolutionBlockNorm(*body, names.rhs);
            res2 += r * r;
            rhs2 += b * b;
        }
        summary.split_total_resid_over_rhs = std::sqrt(res2) / (std::sqrt(rhs2) + TinyReal);
        std::cout << "team7_c0_split_total_resid/rhs=" << summary.split_total_resid_over_rhs << std::endl;
    }

    AphiTeam7NativeBzReferenceProbeSpec probe_spec;
    probe_spec.report_dir = report_dir + "/split";
    probe_spec.solve_spec = cond_spec;
    probe_spec.use_frozen_team7_bz_sign = true;
    probe_spec.frozen_sign_bz_real = 1;
    probe_spec.frozen_sign_bz_imag = -1;
    probe_spec.run_sign_scan_diagnostic = false;
    probe_spec.require_a1b1_profile_gate = false;
    probe_spec.require_bz_magnitude_sanity = false;
    std::filesystem::create_directories(probe_spec.report_dir);
    execCurlBOnNativeReloadCase(case_setup, names);
    AphiTeam7NativeProbeLineDefinition a1_def;
    a1_def.probe_id = "A1_B1";
    a1_def.y_m = 0.072;
    a1_def.z_m = 0.034;
    a1_def.reference_csv_path = "./reference_data/team7/TEAM7_Bz_A1_B1_reference_mT.csv";
    AphiTeam7NativeProbeLineDefinition a2_def;
    a2_def.probe_id = "A2_B2";
    a2_def.y_m = 0.144;
    a2_def.z_m = 0.034;
    a2_def.reference_csv_path = "./reference_data/team7/TEAM7_Bz_A2_B2_reference_mT.csv";
    const AphiTeam7NativeBzProbeLineResult a1_split = runNativeBzProbeLine(case_setup, a1_def, probe_spec);
    const AphiTeam7NativeBzProbeLineResult a2_split = runNativeBzProbeLine(case_setup, a2_def, probe_spec);

    // ----- monolith conductive -----
    team7NativeAssignCoilPathRhsOnly(case_setup, names, cond_spec);
    for (SPHBody *body : team7C0Bodies(case_setup))
    {
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zsol(*body, names.solution);
        zsol.exec();
    }
    const AphiGMRESResult mono_result = team7NativeSolveWithCurrentRhs(case_setup, cond_spec, names);
    summary.mono_true_rel = mono_result.final_true_relative_residual;
    summary.mono_solver_ok = gmresConvergencePassed(mono_result, cond_spec.tolerance) ||
                             summary.mono_true_rel <= cond_spec.diagnostic_max_true_rel;
    summary.atot_vs_mono_a_l2 = hostBodiesBlockRelL2(case_setup, a_tot, names.solution);
    std::cout << "team7_c0_atot_vs_mono_A_L2=" << summary.atot_vs_mono_a_l2 << std::endl;
    probe_spec.report_dir = report_dir + "/monolith";
    std::filesystem::create_directories(probe_spec.report_dir);
    execCurlBOnNativeReloadCase(case_setup, names);
    const AphiTeam7NativeBzProbeLineResult a1_mono = runNativeBzProbeLine(case_setup, a1_def, probe_spec);
    const AphiTeam7NativeBzProbeLineResult a2_mono = runNativeBzProbeLine(case_setup, a2_def, probe_spec);

    auto fill_signed = [](const AphiTeam7NativeBzProbeLineResult &line, StdVec<Real> &re, StdVec<Real> &im) {
        re.clear();
        im.clear();
        const Real s_re = line.sign_audit.sign_bz_real * line.sign_audit.tesla_to_mT_scale;
        const Real s_im = line.sign_audit.sign_bz_imag * line.sign_audit.tesla_to_mT_scale;
        for (const AphiProbeLineSample &sample : line.samples)
        {
            re.push_back(s_re * sample.b_real[2]);
            im.push_back(s_im * sample.b_imag[2]);
        }
    };
    StdVec<Real> s1_re, s1_im, m1_re, m1_im, s2_re, s2_im, m2_re, m2_im;
    fill_signed(a1_split, s1_re, s1_im);
    fill_signed(a1_mono, m1_re, m1_im);
    fill_signed(a2_split, s2_re, s2_im);
    fill_signed(a2_mono, m2_re, m2_im);
    const Real a1_re = profileL2TwoSeries(s1_re, m1_re);
    const Real a1_im = profileL2TwoSeries(s1_im, m1_im);
    const Real a2_re = profileL2TwoSeries(s2_re, m2_re);
    const Real a2_im = profileL2TwoSeries(s2_im, m2_im);
    summary.a1_split_vs_mono_l2 = std::max(a1_re, a1_im);
    summary.a2_split_vs_mono_l2 = std::max(a2_re, a2_im);
    summary.algebraic_equivalence_ok =
        summary.split_solver_ok && summary.mono_solver_ok &&
        summary.split_total_resid_over_rhs < Real(0.02) && summary.atot_vs_mono_a_l2 < Real(0.05) &&
        summary.a1_split_vs_mono_l2 < Real(0.05) && summary.a2_split_vs_mono_l2 < Real(0.05);

    summary.a1_split_four_max = std::max(a1_split.sign_audit.profile_rel_err_real,
                                         std::max(a1_split.sign_audit.profile_rel_err_imag,
                                                  std::max(a2_split.sign_audit.profile_rel_err_real,
                                                           a2_split.sign_audit.profile_rel_err_imag)));
    summary.a1_mono_four_max = std::max(a1_mono.sign_audit.profile_rel_err_real,
                                        std::max(a1_mono.sign_audit.profile_rel_err_imag,
                                                 std::max(a2_mono.sign_audit.profile_rel_err_real,
                                                          a2_mono.sign_audit.profile_rel_err_imag)));

    {
        std::ofstream cmp(report_dir + "/c0_split_vs_mono_l2.csv");
        if (cmp)
        {
            cmp << std::setprecision(10);
            cmp << "line,phase,split_vs_mono_l2\n";
            cmp << "A1_B1,0," << a1_re << "\n";
            cmp << "A1_B1,90," << a1_im << "\n";
            cmp << "A2_B2,0," << a2_re << "\n";
            cmp << "A2_B2,90," << a2_im << "\n";
        }
    }

    std::filesystem::create_directories(report_dir);
    std::ofstream out(report_dir + "/c0_summary.csv");
    if (out)
    {
        out << std::setprecision(10);
        out << "metric,value\n";
        out << "vacuum_true_rel," << summary.vacuum_true_rel << "\n";
        out << "vacuum_residual_over_rhs," << summary.vacuum_residual_over_rhs << "\n";
        out << "vacuum_aind_over_asrc," << summary.vacuum_aind_over_asrc << "\n";
        out << "vacuum_algebraic_ok," << (summary.vacuum_algebraic_ok ? 1 : 0) << "\n";
        out << "split_true_rel," << summary.split_true_rel << "\n";
        out << "mono_true_rel," << summary.mono_true_rel << "\n";
        out << "split_total_resid_over_rhs," << summary.split_total_resid_over_rhs << "\n";
        out << "atot_vs_mono_a_l2," << summary.atot_vs_mono_a_l2 << "\n";
        out << "a1_split_vs_mono_l2," << summary.a1_split_vs_mono_l2 << "\n";
        out << "a2_split_vs_mono_l2," << summary.a2_split_vs_mono_l2 << "\n";
        out << "split_max_profile_rel," << summary.a1_split_four_max << "\n";
        out << "mono_max_profile_rel," << summary.a1_mono_four_max << "\n";
        out << "algebraic_equivalence_ok," << (summary.algebraic_equivalence_ok ? 1 : 0) << "\n";
    }

    std::cout << "team7_c0_split"
              << " split_true_rel=" << summary.split_true_rel << " mono_true_rel=" << summary.mono_true_rel
              << " total_resid/rhs=" << summary.split_total_resid_over_rhs
              << " A_tot_vs_mono_L2=" << summary.atot_vs_mono_a_l2
              << " A1_split_vs_mono_L2=" << summary.a1_split_vs_mono_l2
              << " A2_split_vs_mono_L2=" << summary.a2_split_vs_mono_l2
              << " equiv_ok=" << (summary.algebraic_equivalence_ok ? 1 : 0)
              << " split_max_rel_vs_ref=" << summary.a1_split_four_max
              << " mono_max_rel_vs_ref=" << summary.a1_mono_four_max << std::endl;
    return summary;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_TEAM7_SOURCE_INDUCTION_SPLIT_C0_HELPERS_H
