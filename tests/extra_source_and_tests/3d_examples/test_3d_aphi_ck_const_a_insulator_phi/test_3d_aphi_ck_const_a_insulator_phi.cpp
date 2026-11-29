/**
 * §3 / P2 diagnostic: constant complex A0 insulator on a conducting box (exp(+iωt)).
 *
 * Tracks:
 *  1) Inject A0 + φ_exact = -iω A0·(x-xc), reconstruct E/J (discrete diagnostic).
 *  2) MMS: RHS=K(A0,φ_exact), freeze A0 as initial guess, solve φ, remeasure J.
 *  3) Free insulation: freeze A0, optional Neumann ∂nφ=-iω A·n (S3_FREE_INSULATION=1).
 *     Uses tiny φ-gauge + MMS-fitted scale_alpha on σ(∂nφ)(V/h); report core/shell J, J·n.
 */
#include "electromagnetic_dynamics/test_helpers/aphi_gmres_test_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_scalar_phi_diagnostic_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_free_insulation_neumann_helpers.h"
#include "electromagnetic_dynamics/aphi_joule_heating_ck.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

using namespace SPH;
using namespace SPH::electromagnetics;
using namespace SPH::electromagnetics::benchmark;
using namespace SPH::electromagnetics::test;

namespace
{

Real envReal(const char *name, Real fallback)
{
    const char *v = std::getenv(name);
    return (v != nullptr && v[0] != '\0') ? std::stod(v) : fallback;
}

std::string envString(const char *name, const std::string &fallback)
{
    const char *v = std::getenv(name);
    return (v != nullptr && v[0] != '\0') ? std::string(v) : fallback;
}

bool envFlag(const char *name)
{
    const char *v = std::getenv(name);
    return v != nullptr && std::string(v) == "1";
}

class AssignConstAExactPhiCK : public LocalDynamics
{
  public:
    AssignConstAExactPhiCK(SPHBody &sph_body, const AphiBlockNames &block_names, const Vecd &a_real, const Vecd &a_imag,
                           const Vecd &center, Real omega, bool write_phi)
        : LocalDynamics(sph_body), a_real_(a_real), a_imag_(a_imag), center_(center), omega_(omega),
          write_phi_(write_phi), dv_position_(particles_->template getVariableByName<Vecd>("Position")),
          dv_a_real_(particles_->template getVariableByName<Vecd>(block_names.a_real)),
          dv_a_imag_(particles_->template getVariableByName<Vecd>(block_names.a_imag)),
          dv_phi_real_(particles_->template getVariableByName<Real>(block_names.phi_real)),
          dv_phi_imag_(particles_->template getVariableByName<Real>(block_names.phi_imag))
    {
    }

    class UpdateKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : a_real_(encloser.a_real_), a_imag_(encloser.a_imag_), center_(encloser.center_), omega_(encloser.omega_),
              write_phi_(encloser.write_phi_), position_(encloser.dv_position_->DelegatedData(ex_policy)),
              out_a_real_(encloser.dv_a_real_->DelegatedData(ex_policy)),
              out_a_imag_(encloser.dv_a_imag_->DelegatedData(ex_policy)),
              phi_real_(encloser.dv_phi_real_->DelegatedData(ex_policy)),
              phi_imag_(encloser.dv_phi_imag_->DelegatedData(ex_policy))
        {
        }

        void update(size_t index_i, Real dt = 0.0)
        {
            (void)dt;
            const Vecd r = position_[index_i] - center_;
            out_a_real_[index_i] = a_real_;
            out_a_imag_[index_i] = a_imag_;
            if (write_phi_)
            {
                // φ = -iω A·r  =>  φ_re = ω A_im·r , φ_im = -ω A_re·r
                phi_real_[index_i] = omega_ * a_imag_.dot(r);
                phi_imag_[index_i] = -omega_ * a_real_.dot(r);
            }
            else
            {
                phi_real_[index_i] = 0.0;
                phi_imag_[index_i] = 0.0;
            }
        }

      protected:
        Vecd a_real_;
        Vecd a_imag_;
        Vecd center_;
        Real omega_;
        bool write_phi_;
        Vecd *position_;
        Vecd *out_a_real_;
        Vecd *out_a_imag_;
        Real *phi_real_;
        Real *phi_imag_;
    };

  protected:
    Vecd a_real_;
    Vecd a_imag_;
    Vecd center_;
    Real omega_;
    bool write_phi_;
    DiscreteVariable<Vecd> *dv_position_;
    DiscreteVariable<Vecd> *dv_a_real_;
    DiscreteVariable<Vecd> *dv_a_imag_;
    DiscreteVariable<Real> *dv_phi_real_;
    DiscreteVariable<Real> *dv_phi_imag_;
};

struct RegionJMetrics
{
    Real rms_j_over_jref = 0.0;
    Real max_j_over_jref = 0.0;
    Real mean_joule = 0.0;
    size_t count = 0;
};

RegionJMetrics accumulateRegionJ(BaseParticles &particles, const AphiJouleHeatingFieldNames &joule, Real length,
                                 Real height, Real width, Real core_shell, bool want_core, Real j_ref)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, joule.current_density_real);
    syncVariableToHost<Vecd>(particles, joule.current_density_imag);
    syncVariableToHost<Real>(particles, joule.joule_heat_source);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Vecd *jr = particles.getVariableDataByName<Vecd>(joule.current_density_real);
    const Vecd *ji = particles.getVariableDataByName<Vecd>(joule.current_density_imag);
    const Real *q = particles.getVariableDataByName<Real>(joule.joule_heat_source);
    RegionJMetrics m;
    Real sum_sq = 0.0;
    Real sum_q = 0.0;
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        const bool core = isCoreParticle(pos[i], length, height, width, core_shell);
        if (want_core != core)
        {
            continue;
        }
        const Real jabs = std::sqrt(jr[i].squaredNorm() + ji[i].squaredNorm());
        const Real ratio = jabs / (j_ref + TinyReal);
        sum_sq += ratio * ratio;
        sum_q += q[i];
        m.max_j_over_jref = std::max(m.max_j_over_jref, ratio);
        ++m.count;
    }
    if (m.count > 0)
    {
        m.rms_j_over_jref = std::sqrt(sum_sq / static_cast<Real>(m.count));
        m.mean_joule = sum_q / static_cast<Real>(m.count);
    }
    return m;
}

Real hostPhiMinusMeanL2(BaseParticles &particles, const AphiBlockNames &block, const Vecd &a_real, const Vecd &a_imag,
                        const Vecd &center, Real omega, Real length, Real height, Real width, Real core_shell)
{
    const Real mean_re = hostScalarPhiRealVolWeightedMean(particles, block, particles.TotalRealParticles());
    const Real mean_im = hostScalarPhiImagVolWeightedMean(particles, block, particles.TotalRealParticles());
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Real>(particles, block.phi_real);
    syncVariableToHost<Real>(particles, block.phi_imag);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Real *pr = particles.getVariableDataByName<Real>(block.phi_real);
    const Real *pi = particles.getVariableDataByName<Real>(block.phi_imag);
    Real num = 0.0;
    Real den = 0.0;
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        if (!isCoreParticle(pos[i], length, height, width, core_shell))
        {
            continue;
        }
        const Vecd r = pos[i] - center;
        const Real ex_re = omega * a_imag.dot(r);
        const Real ex_im = -omega * a_real.dot(r);
        const Real d_re = (pr[i] - mean_re) - ex_re;
        const Real d_im = (pi[i] - mean_im) - ex_im;
        num += d_re * d_re + d_im * d_im;
        den += ex_re * ex_re + ex_im * ex_im;
    }
    return den > TinyReal ? std::sqrt(num / den) : std::sqrt(num);
}

void forceConstAOnSolution(BaseParticles &particles, const AphiBlockNames &block, const Vecd &a_real,
                           const Vecd &a_imag)
{
    syncVariableToHost<Vecd>(particles, block.a_real);
    syncVariableToHost<Vecd>(particles, block.a_imag);
    Vecd *ar = particles.getVariableDataByName<Vecd>(block.a_real);
    Vecd *ai = particles.getVariableDataByName<Vecd>(block.a_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        ar[i] = a_real;
        ai[i] = a_imag;
    }
    syncVariableToDevice<Vecd>(particles, block.a_real);
    syncVariableToDevice<Vecd>(particles, block.a_imag);
}

} // namespace

int main(int ac, char *av[])
{
    const Real dp_0 = envReal("S3_DP", 0.05);
    const Real body_length = envReal("S3_L", 1.0);
    const Real body_height = envReal("S3_H", 1.0);
    const Real body_width = envReal("S3_W", 1.0);
    const Real boundary_width = 3.0 * dp_0;
    const Real core_shell = 2.5 * dp_0;
    const Real surface_shell = envReal("S3_SURFACE_SHELL", 1.2 * dp_0);
    const Real h_surf = envReal("S3_H_SURF", dp_0);
    const Real sigma = envReal("S3_SIGMA", 1.0e3);
    const Real mu0 = 4.0e-7 * Pi;
    const Real nu = 1.0 / mu0;
    const Real omega = envReal("S3_OMEGA", 2.0 * Pi * 50.0);
    const Real phi_gauge_penalty = envReal("S3_PHI_PENALTY", 1.0);
    const Real max_core_j_ratio = envReal("S3_MAX_CORE_J_RATIO", 0.05);
    const Real max_mms_phi_rel = envReal("S3_MAX_MMS_PHI_REL", 0.05);
    const bool free_insulation = envFlag("S3_FREE_INSULATION");
    const bool run_track3 = envFlag("S3_RUN_TRACK3") || free_insulation || envFlag("S3_FORCE_TRACK3");
    const std::string report_dir = envString("S3_REPORT_DIR", "const_a_insulator_phi_report");

    const Vecd a_real(1.0e-3, 0.3e-3, -0.2e-3);
    const Vecd a_imag(0.2e-3, -0.5e-3, 0.4e-3);
    const Vecd center(0.5 * body_length, 0.5 * body_height, 0.5 * body_width);
    const Real a0_abs = std::sqrt(a_real.squaredNorm() + a_imag.squaredNorm());
    const Real j_ref = sigma * omega * a0_abs;

    AphiLhsTestBody test_body(dp_0, body_length, body_height, body_width, boundary_width, ac, av);
    IOEnvironment io_environment(test_body.sph_system);

    AphiVariableNames names;
    const AphiJouleHeatingFieldNames joule_fields;
    RegisterAphiJouleHeatingFieldsCK register_joule_fields(test_body.body, joule_fields);
    (void)register_joule_fields;

    StateDynamics<MainExecutionPolicy, InitializeAphiVariablesCK> initialize_aphi_variables(test_body.body, sigma, nu,
                                                                                             names);
    StateDynamics<MainExecutionPolicy, SetAphiMaterialPropertiesCK> set_material(test_body.body, sigma, nu,
                                                                                 names.material);
    StateDynamics<MainExecutionPolicy, AssignConstAExactPhiCK> assign_exact(test_body.body, names.solution, a_real,
                                                                            a_imag, center, omega, true);
    StateDynamics<MainExecutionPolicy, AssignConstAExactPhiCK> assign_a_only(test_body.body, names.solution, a_real,
                                                                             a_imag, center, omega, false);
    StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> copy_lhs_to_rhs(test_body.body, names.rhs, names.lhs);
    StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_solution(test_body.body, names.solution);
    StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_rhs(test_body.body, names.rhs);

    InteractionDynamicsCK<MainExecutionPolicy, AphiComputeScalarPhiGradientCK<Inner<>>> compute_grad_phi(
        test_body.inner(), names.solution, joule_fields);
    StateDynamics<MainExecutionPolicy, AphiComputeFrequencyElectricFieldCK> compute_electric_field(
        test_body.body, omega, names.solution, joule_fields);
    StateDynamics<MainExecutionPolicy, AphiComputeJouleHeatSourceCK> compute_joule_source(
        test_body.body, names.material, joule_fields);

    AphiLhsAssemblyOptions options = scalarPhiLaplacePenaltyOptions(phi_gauge_penalty, true);
    options.omega = omega;
    options.terms.div_sigma_a_coupling = false;

    AphiApplyDynamicsBundle<MainExecutionPolicy> apply_exact(test_body.body, test_body.inner(), names.solution,
                                                             names.lhs, names.material, options.omega, options);
    const Real gmres_tol = 1.0e-5;
    AphiMatrixFreeSolverOptions solver_options = defaultMatrixFreeGMRESOptions(gmres_tol, 30, 40);
    AphiMatrixFreeSolveCK<MainExecutionPolicy> solver(test_body.body, test_body.inner(), names, options, solver_options);

    initialize_aphi_variables.exec();
    set_material.exec();
    assign_exact.exec();
    test_body.updateRelations();

    // --- Track 1: inject exact φ ---
    compute_grad_phi.exec();
    compute_electric_field.exec();
    compute_joule_source.exec();
    const RegionJMetrics inject_core =
        accumulateRegionJ(test_body.body.getBaseParticles(), joule_fields, body_length, body_height, body_width,
                          core_shell, true, j_ref);
    const RegionJMetrics inject_shell =
        accumulateRegionJ(test_body.body.getBaseParticles(), joule_fields, body_length, body_height, body_width,
                          core_shell, false, j_ref);

    // --- Track 2: MMS solve φ ---
    apply_exact.exec();
    copy_lhs_to_rhs.exec();
    zero_solution.exec();
    assign_a_only.exec();
    test_body.updateRelations();
    const AphiMatrixFreeSolverResult solve_result = solver.solve();
    forceConstAOnSolution(test_body.body.getBaseParticles(), names.solution, a_real, a_imag);

    compute_grad_phi.exec();
    compute_electric_field.exec();
    compute_joule_source.exec();
    const RegionJMetrics mms_core =
        accumulateRegionJ(test_body.body.getBaseParticles(), joule_fields, body_length, body_height, body_width,
                          core_shell, true, j_ref);
    const RegionJMetrics mms_shell =
        accumulateRegionJ(test_body.body.getBaseParticles(), joule_fields, body_length, body_height, body_width,
                          core_shell, false, j_ref);
    const Real mms_phi_rel =
        hostPhiMinusMeanL2(test_body.body.getBaseParticles(), names.solution, a_real, a_imag, center, omega,
                           body_length, body_height, body_width, core_shell);

    // --- Track 3: free insulation (tiny gauge + optional scaled Neumann) ---
    Real free_core_rms = 0.0;
    Real free_shell_rms = 0.0;
    Real free_phi_rel = 0.0;
    Real free_true_rel = 0.0;
    Real free_surf_jn_rms = 0.0;
    Real free_face_jn_rms = 0.0;
    Real free_edge_jn_rms = 0.0;
    Real free_alpha = 1.0;
    Real free_fit_cosine = 0.0;
    Real free_fit_resid = 0.0;
    Real free_rms_mms_surf = 0.0;
    Real free_rms_neu_unit = 0.0;
    Real free_rms_mms_core = 0.0;
    size_t free_surf_n = 0;
    size_t free_face_n = 0;
    size_t free_edge_n = 0;
    int free_ok = 0;
    int free_converged = 0;

    if (run_track3)
    {
        // Strong φ-gauge without matching p·φ on RHS drives φ→0; keep only a tiny pin.
        const Real free_phi_penalty = envReal("S3_FREE_PHI_PENALTY", 1.0e-6);
        AphiLhsAssemblyOptions free_options = scalarPhiLaplacePenaltyOptions(free_phi_penalty, free_phi_penalty > 0.0);
        free_options.omega = omega;
        free_options.terms.div_sigma_a_coupling = false;
        AphiApplyDynamicsBundle<MainExecutionPolicy> apply_free(test_body.body, test_body.inner(), names.solution,
                                                                names.lhs, names.material, free_options.omega,
                                                                free_options);
        AphiMatrixFreeSolveCK<MainExecutionPolicy> free_solver(test_body.body, test_body.inner(), names, free_options,
                                                               solver_options);

        const StdVec<FreeInsulationSurfaceTag> tags = tagAxisAlignedBoxSurfaceParticles(
            test_body.body.getBaseParticles(), body_length, body_height, body_width, surface_shell, h_surf);
        const FreeInsulationSurfaceCensus census = censusSurfaceTags(tags);

        // MMS scale fit: L(φ_ex) vs σ(∂nφ)(V/h) on surface (same free_options / tiny gauge).
        assign_exact.exec();
        test_body.updateRelations();
        apply_free.exec();
        FreeInsulationScaleFit scale_fit =
            fitFreeInsulationNeumannScaleFromLhs(test_body.body.getBaseParticles(), names, tags, omega);
        free_rms_mms_surf = scale_fit.rms_mms_surf;
        free_rms_neu_unit = scale_fit.rms_neu_unit;
        free_rms_mms_core = scale_fit.rms_mms_core;
        free_fit_cosine = scale_fit.cosine;
        free_fit_resid = scale_fit.rms_fit_resid;
        if (envString("S3_NEUMANN_SCALE", "").empty())
        {
            free_alpha = scale_fit.alpha;
        }
        else
        {
            free_alpha = envReal("S3_NEUMANN_SCALE", scale_fit.alpha);
        }

        zero_rhs.exec();
        zero_solution.exec();
        assign_a_only.exec();
        if (free_insulation)
        {
            hostAddFreeInsulationNeumannPhiRhs(test_body.body.getBaseParticles(), names, tags, omega, true, free_alpha);
        }
        test_body.updateRelations();
        const AphiMatrixFreeSolverResult free_result = free_solver.solve();
        free_converged = gmresConvergencePassed(free_result, gmres_tol) ? 1 : 0;
        free_true_rel = free_result.final_true_relative_residual;
        forceConstAOnSolution(test_body.body.getBaseParticles(), names.solution, a_real, a_imag);

        compute_grad_phi.exec();
        compute_electric_field.exec();
        compute_joule_source.exec();
        const RegionJMetrics free_core =
            accumulateRegionJ(test_body.body.getBaseParticles(), joule_fields, body_length, body_height, body_width,
                              core_shell, true, j_ref);
        const RegionJMetrics free_shell =
            accumulateRegionJ(test_body.body.getBaseParticles(), joule_fields, body_length, body_height, body_width,
                              core_shell, false, j_ref);
        free_core_rms = free_core.rms_j_over_jref;
        free_shell_rms = free_shell.rms_j_over_jref;
        free_phi_rel = hostPhiMinusMeanL2(test_body.body.getBaseParticles(), names.solution, a_real, a_imag, center,
                                          omega, body_length, body_height, body_width, core_shell);
        const FreeInsulationJnMetrics jn =
            hostSurfaceJnMetrics(test_body.body.getBaseParticles(), joule_fields, tags, j_ref);
        free_surf_jn_rms = jn.rms_jn_over_jref;
        free_face_jn_rms = jn.rms_jn_face_over_jref;
        free_edge_jn_rms = jn.rms_jn_edge_over_jref;
        free_surf_n = jn.surface_count;
        free_face_n = jn.face_count;
        free_edge_n = jn.edge_count;

        std::cout << "free_insulation_scale_fit"
                  << " alpha=" << free_alpha << " fit_alpha=" << scale_fit.alpha << " cosine=" << free_fit_cosine
                  << " fit_resid=" << free_fit_resid << " rms_mms_surf=" << free_rms_mms_surf
                  << " rms_neu_unit=" << free_rms_neu_unit << " rms_mms_core=" << free_rms_mms_core
                  << " surface=" << census.surface_count << " free_phi_penalty=" << free_phi_penalty << std::endl;

        // Gate (revised): shell ~20% is also present with exact φ (inject/MMS); do not require shell≪0.12.
        // Pass if φ recovers, core healthy, shell within factor of MMS shell, and Jn beats no-Neumann floor.
        const Real max_free_phi_rel = envReal("S3_MAX_FREE_PHI_REL", free_insulation ? 0.05 : 1.0);
        const Real shell_factor = envReal("S3_FREE_SHELL_VS_MMS_FACTOR", 1.25);
        const Real max_free_shell =
            envReal("S3_MAX_FREE_SHELL_J_RATIO", shell_factor * std::max(mms_shell.rms_j_over_jref, Real(1.0e-6)));
        const Real max_free_surf_jn = envReal("S3_MAX_FREE_SURF_JN_RATIO", free_insulation ? 0.45 : 1.0);
        free_ok = (free_converged == 1 && free_core_rms <= max_core_j_ratio && free_phi_rel <= max_free_phi_rel &&
                   free_shell_rms <= max_free_shell && free_surf_jn_rms <= max_free_surf_jn)
                      ? 1
                      : 0;
        if (!free_insulation)
        {
            // Control run: do not fail the executable on high shell; report only.
            free_ok = free_converged;
        }
    }

    const bool inject_ok = inject_core.rms_j_over_jref <= max_core_j_ratio;
    const bool mms_ok = gmresConvergencePassed(solve_result, gmres_tol) &&
                        mms_phi_rel <= max_mms_phi_rel && mms_core.rms_j_over_jref <= max_core_j_ratio;
    const bool passed = inject_ok && mms_ok && (!run_track3 || free_ok == 1);

    std::filesystem::create_directories(report_dir);
    {
        std::ofstream summary(report_dir + "/summary.csv");
        summary << "dp,particles,j_ref,inject_core_rms_j_ratio,inject_shell_rms_j_ratio,"
                   "mms_core_rms_j_ratio,mms_shell_rms_j_ratio,mms_phi_rel,"
                   "true_rel_residual,free_insulation,run_track3,"
                   "free_core_rms_j_ratio,free_shell_rms_j_ratio,free_phi_rel,free_true_rel,"
                   "free_surf_jn_rms_ratio,free_face_jn_rms_ratio,free_edge_jn_rms_ratio,"
                   "free_surf_n,free_face_n,free_edge_n,"
                   "free_alpha,free_fit_cosine,free_fit_resid,free_rms_mms_surf,free_rms_neu_unit,free_rms_mms_core,"
                   "inject_ok,mms_ok,free_ok,passed\n";
        summary << dp_0 << "," << test_body.body.getBaseParticles().TotalRealParticles() << "," << j_ref << ","
                << inject_core.rms_j_over_jref << "," << inject_shell.rms_j_over_jref << "," << mms_core.rms_j_over_jref
                << "," << mms_shell.rms_j_over_jref << "," << mms_phi_rel << ","
                << solve_result.final_true_relative_residual << "," << (free_insulation ? 1 : 0) << ","
                << (run_track3 ? 1 : 0) << "," << free_core_rms << "," << free_shell_rms << "," << free_phi_rel << ","
                << free_true_rel << "," << free_surf_jn_rms << "," << free_face_jn_rms << "," << free_edge_jn_rms << ","
                << free_surf_n << "," << free_face_n << "," << free_edge_n << "," << free_alpha << ","
                << free_fit_cosine << "," << free_fit_resid << "," << free_rms_mms_surf << "," << free_rms_neu_unit
                << "," << free_rms_mms_core << "," << (inject_ok ? 1 : 0) << "," << (mms_ok ? 1 : 0) << "," << free_ok
                << "," << (passed ? 1 : 0) << "\n";
    }

    std::cout << "test_3d_aphi_ck_const_a_insulator_phi"
              << " dp=" << dp_0 << " particles=" << test_body.body.getBaseParticles().TotalRealParticles()
              << " j_ref=" << j_ref << " inject_core_rms_j/Jref=" << inject_core.rms_j_over_jref
              << " inject_shell_rms_j/Jref=" << inject_shell.rms_j_over_jref
              << " mms_core_rms_j/Jref=" << mms_core.rms_j_over_jref
              << " mms_shell_rms_j/Jref=" << mms_shell.rms_j_over_jref << " mms_phi_rel=" << mms_phi_rel
              << " true_rel=" << solve_result.final_true_relative_residual
              << " free_insulation=" << (free_insulation ? 1 : 0) << " run_track3=" << (run_track3 ? 1 : 0)
              << " free_alpha=" << free_alpha << " free_core_rms_j/Jref=" << free_core_rms
              << " free_shell_rms_j/Jref=" << free_shell_rms << " free_phi_rel=" << free_phi_rel
              << " free_surf_jn/Jref=" << free_surf_jn_rms << " free_face_jn/Jref=" << free_face_jn_rms
              << " free_edge_jn/Jref=" << free_edge_jn_rms << " inject_ok=" << (inject_ok ? 1 : 0)
              << " mms_ok=" << (mms_ok ? 1 : 0) << " free_ok=" << free_ok << " passed=" << (passed ? 1 : 0)
              << (free_insulation ? " note=free_insulation_neumann_scaled" : " note=track3_optional") << std::endl;

    return passed ? 0 : 1;
}
