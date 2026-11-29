#ifndef APHI_TEAM7_SOURCE_INDUCTION_SPLIT_C1_HELPERS_H
#define APHI_TEAM7_SOURCE_INDUCTION_SPLIT_C1_HELPERS_H

/**
 * C1: open-space Biot–Savart coil A_src + conductive A_ind split.
 *   A_src from coil J (RHS after path assign); Phi_src = 0.
 *   L(A_ind) = b - L(A_src); A_tot = A_src + A_ind.
 * Near-field fill by default (coil bbox + margin) to keep host cost tractable.
 */

#include "electromagnetic_dynamics/diagnostics/aphi_team7_source_induction_split_c0_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_av2_bs_curl_replay_helpers.h"

#include <chrono>
#include <thread>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

inline void hostZeroAphiBlock(BaseParticles &particles, const AphiBlockNames &block)
{
    syncAphiBlockToHost(particles, block);
    Vecd *a_re = particles.getVariableDataByName<Vecd>(block.a_real);
    Vecd *a_im = particles.getVariableDataByName<Vecd>(block.a_imag);
    Real *p_re = particles.getVariableDataByName<Real>(block.phi_real);
    Real *p_im = particles.getVariableDataByName<Real>(block.phi_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        a_re[i] = Vecd::Zero();
        a_im[i] = Vecd::Zero();
        p_re[i] = Real(0);
        p_im[i] = Real(0);
    }
    syncAphiBlockToDevice(particles, block);
}

inline AphiTeam7NativeReloadBoundingBox expandBBox(const AphiTeam7NativeReloadBoundingBox &box, Real margin)
{
    AphiTeam7NativeReloadBoundingBox out = box;
    out.lower -= Vecd(margin, margin, margin);
    out.upper += Vecd(margin, margin, margin);
    return out;
}

inline bool pointInBBox(const Vecd &x, const AphiTeam7NativeReloadBoundingBox &box)
{
    return x[0] >= box.lower[0] && x[0] <= box.upper[0] && x[1] >= box.lower[1] && x[1] <= box.upper[1] &&
           x[2] >= box.lower[2] && x[2] <= box.upper[2];
}

/** Fill block.a_* with BS A from coil sources; Phi left 0. Returns overwritten count. */
inline size_t hostFillBiotSavartAOnBody(BaseParticles &particles, const AphiBlockNames &block,
                                        const StdVec<Team7HostCurrentSource> &coil_j, Real soft_m, bool near_only,
                                        const AphiTeam7NativeReloadBoundingBox &near_box, UnsignedInt n_threads)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncAphiBlockToHost(particles, block);
    Vecd *a_re = particles.getVariableDataByName<Vecd>(block.a_real);
    Vecd *a_im = particles.getVariableDataByName<Vecd>(block.a_imag);
    Real *p_re = particles.getVariableDataByName<Real>(block.phi_real);
    Real *p_im = particles.getVariableDataByName<Real>(block.phi_imag);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const size_t n = particles.TotalRealParticles();
    const UnsignedInt threads = std::max<UnsignedInt>(1, n_threads);
    StdVec<size_t> counts(threads, 0);
    StdVec<std::thread> workers;
    workers.reserve(threads);
    for (UnsignedInt t = 0; t != threads; ++t)
    {
        workers.emplace_back([&, t]() {
            size_t local = 0;
            Vecd b_re, b_im;
            for (size_t i = t; i < n; i += threads)
            {
                p_re[i] = Real(0);
                p_im[i] = Real(0);
                if (near_only && !pointInBBox(pos[i], near_box))
                {
                    a_re[i] = Vecd::Zero();
                    a_im[i] = Vecd::Zero();
                    continue;
                }
                hostBiotSavartAB(coil_j, pos[i], soft_m, a_re[i], a_im[i], b_re, b_im);
                ++local;
            }
            counts[t] = local;
        });
    }
    for (std::thread &th : workers)
    {
        th.join();
    }
    size_t overwritten = 0;
    for (size_t c : counts)
    {
        overwritten += c;
    }
    syncAphiBlockToDevice(particles, block);
    return overwritten;
}

struct Team7C1SplitSummary
{
    Real bs_fill_seconds = 0.0;
    size_t coil_sources = 0;
    size_t air_overwritten = 0;
    size_t coil_overwritten = 0;
    size_t plate_overwritten = 0;
    Real split_true_rel = 0.0;
    Real split_total_resid_over_rhs = 0.0;
    Real a1_four_max = 0.0;
    Real a2_four_max = 0.0;
    Real four_max = 0.0;
    bool split_solver_ok = false;
    bool near_only = true;
};

inline Team7C1SplitSummary runTeam7NativeC1BsSourceInductionSplit(int ac, char *av[], const std::string &report_dir)
{
    Team7C1SplitSummary summary;
    AphiTeam7NativeReloadContactCase case_setup(ac, av);
    AphiVariableNames names;
    AphiJouleHeatingFieldNames joule_names;
    const AphiBlockNames a_src = team7C0ASrcBlock();
    const AphiBlockNames a_tot = team7C0ATotBlock();

    AphiTeam7NativeReloadSourceDrivenSmokeSpec cond_spec;
    cond_spec.write_vtp = false;
    cond_spec.plate_sigma = AphiTeam7NativeGeometryConstants::sigma_aluminum;
    cond_spec.vacuum_plate_nonconductive = false;
    applyTeam7GmresEnvOverrides(cond_spec);

    summary.near_only = parseTeam7EnvString("TEAM7_C1_BS_NEAR_ONLY", "1") != "0";
    const Real soft = parseTeam7EnvReal("TEAM7_C1_BS_SOFT_M", Real(1.0e-4));
    const Real margin = parseTeam7EnvReal("TEAM7_C1_BS_MARGIN_M", Real(0.12));
    const UnsignedInt n_threads = static_cast<UnsignedInt>(
        std::max(1, static_cast<int>(parseTeam7EnvReal("TEAM7_C1_BS_THREADS", Real(std::thread::hardware_concurrency())))));

    registerTeam7C0ASrcBlock(case_setup.air_body());
    registerTeam7C0ASrcBlock(case_setup.coil_body());
    registerTeam7C0ASrcBlock(case_setup.plate_body());

    auto register_solver_fields = [&](SPHBody &body) {
        RegisterAphiGMRESWorkspaceCK register_workspace(body, cond_spec.restart_dimension);
        (void)register_workspace;
        RegisterAphiJouleHeatingFieldsCK register_joule(body, joule_names);
        (void)register_joule;
        registerTeam7C0ASrcBlock(body);
    };

    initializeTeam7NativeReloadAphiFields(case_setup, names, cond_spec.plate_sigma);
    register_solver_fields(case_setup.air_body());
    register_solver_fields(case_setup.coil_body());
    register_solver_fields(case_setup.plate_body());

    team7NativeAssignCoilPathRhsOnly(case_setup, names, cond_spec);
    const StdVec<Team7HostCurrentSource> coil_j =
        hostCollectBodyCurrentSources(case_setup.coil_body().getBaseParticles(), names.rhs.a_real, names.rhs.a_imag);
    summary.coil_sources = coil_j.size();

    const AphiTeam7NativeReloadBoundingBox coil_bbox = hostParticleBoundingBox(case_setup.coil_body());
    const AphiTeam7NativeReloadBoundingBox plate_bbox = hostParticleBoundingBox(case_setup.plate_body());
    AphiTeam7NativeReloadBoundingBox near_box = coil_bbox;
    near_box.lower = near_box.lower.cwiseMin(plate_bbox.lower);
    near_box.upper = near_box.upper.cwiseMax(plate_bbox.upper);
    near_box = expandBBox(near_box, margin);

    for (SPHBody *body : team7C0Bodies(case_setup))
    {
        hostZeroAphiBlock(body->getBaseParticles(), a_src);
    }

    const auto t0 = std::chrono::steady_clock::now();
    summary.air_overwritten = hostFillBiotSavartAOnBody(case_setup.air_body().getBaseParticles(), a_src, coil_j, soft,
                                                        summary.near_only, near_box, n_threads);
    summary.coil_overwritten = hostFillBiotSavartAOnBody(case_setup.coil_body().getBaseParticles(), a_src, coil_j, soft,
                                                         false, near_box, n_threads);
    summary.plate_overwritten = hostFillBiotSavartAOnBody(case_setup.plate_body().getBaseParticles(), a_src, coil_j, soft,
                                                          false, near_box, n_threads);
    const auto t1 = std::chrono::steady_clock::now();
    summary.bs_fill_seconds = std::chrono::duration<Real>(t1 - t0).count();
    std::cout << "team7_c1_bs_fill seconds=" << summary.bs_fill_seconds << " threads=" << n_threads
              << " near_only=" << (summary.near_only ? 1 : 0) << " margin_m=" << margin
              << " coil_n=" << summary.coil_sources << " air_n=" << summary.air_overwritten
              << " coil_n_filled=" << summary.coil_overwritten << " plate_n=" << summary.plate_overwritten
              << std::endl;

    // RHS' = b - L(A_src), solve A_ind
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

    for (SPHBody *body : team7C0Bodies(case_setup))
    {
        hostAddAphiBlockInto(body->getBaseParticles(), names.solution, a_src);
        StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> save_tot(*body, a_tot, names.solution);
        save_tot.exec();
    }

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
    for (SPHBody *body : team7C0Bodies(case_setup))
    {
        StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> restore(*body, names.solution, a_tot);
        restore.exec();
    }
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
    const AphiTeam7NativeBzProbeLineResult a1 = runNativeBzProbeLine(case_setup, a1_def, probe_spec);
    const AphiTeam7NativeBzProbeLineResult a2 = runNativeBzProbeLine(case_setup, a2_def, probe_spec);
    summary.a1_four_max = std::max(a1.sign_audit.profile_rel_err_real, a1.sign_audit.profile_rel_err_imag);
    summary.a2_four_max = std::max(a2.sign_audit.profile_rel_err_real, a2.sign_audit.profile_rel_err_imag);
    summary.four_max = std::max(summary.a1_four_max, summary.a2_four_max);

    std::filesystem::create_directories(report_dir);
    std::ofstream out(report_dir + "/c1_summary.csv");
    if (out)
    {
        out << std::setprecision(10);
        out << "metric,value\n";
        out << "bs_fill_seconds," << summary.bs_fill_seconds << "\n";
        out << "near_only," << (summary.near_only ? 1 : 0) << "\n";
        out << "coil_sources," << summary.coil_sources << "\n";
        out << "air_overwritten," << summary.air_overwritten << "\n";
        out << "coil_overwritten," << summary.coil_overwritten << "\n";
        out << "plate_overwritten," << summary.plate_overwritten << "\n";
        out << "split_true_rel," << summary.split_true_rel << "\n";
        out << "split_total_resid_over_rhs," << summary.split_total_resid_over_rhs << "\n";
        out << "a1_max_profile_rel," << summary.a1_four_max << "\n";
        out << "a2_max_profile_rel," << summary.a2_four_max << "\n";
        out << "four_max_profile_rel," << summary.four_max << "\n";
        out << "split_solver_ok," << (summary.split_solver_ok ? 1 : 0) << "\n";
        out << "a1_rel_real," << a1.sign_audit.profile_rel_err_real << "\n";
        out << "a1_rel_imag," << a1.sign_audit.profile_rel_err_imag << "\n";
        out << "a2_rel_real," << a2.sign_audit.profile_rel_err_real << "\n";
        out << "a2_rel_imag," << a2.sign_audit.profile_rel_err_imag << "\n";
    }

    std::cout << "team7_c1_split true_rel=" << summary.split_true_rel
              << " total_resid/rhs=" << summary.split_total_resid_over_rhs << " four_max=" << summary.four_max
              << " A1=(" << a1.sign_audit.profile_rel_err_real << "," << a1.sign_audit.profile_rel_err_imag << ")"
              << " A2=(" << a2.sign_audit.profile_rel_err_real << "," << a2.sign_audit.profile_rel_err_imag << ")"
              << " ok=" << (summary.split_solver_ok ? 1 : 0) << std::endl;
    return summary;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_TEAM7_SOURCE_INDUCTION_SPLIT_C1_HELPERS_H
