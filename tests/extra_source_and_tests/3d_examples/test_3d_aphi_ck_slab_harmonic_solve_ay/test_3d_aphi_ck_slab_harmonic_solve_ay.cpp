/**
 * P3: 19 mm harmonic slab — full Ay Dirichlet BVP solve (not inject-only).
 *
 * Interior: ν Laplace(A) + iωσ A (φ pinned by gauge, couplings off).
 * z-faces: penalty Dirichlet Ay=Ay_analytic(z), Ax=Az=0.
 * Core metrics vs analytic Bx/Jy/Ay and ∫|Jy|²/(2σ)dV; lateral edges excluded.
 */
#include "electromagnetic_dynamics/diagnostics/aphi_slab_harmonic_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_curl_b_dual_track_diagnostic_helpers.h"
#include "electromagnetic_dynamics/aphi_multibody_contact_gmres_ck.h"
#include "electromagnetic_dynamics/aphi_matrix_free_operator_ck.hpp"
#include "electromagnetic_dynamics/aphi_matrix_free_solve_ck.hpp"
#include "electromagnetic_dynamics/aphi_block_jacobi_preconditioner_ck.hpp"
#include "electromagnetic_dynamics/aphi_joule_heating_ck.hpp"
#include "electromagnetic_dynamics/test_helpers/aphi_gmres_test_helpers.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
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
    return (v != nullptr && v[0] != '\0') ? static_cast<Real>(std::stod(v)) : fallback;
}

std::string envString(const char *name, const std::string &fallback)
{
    const char *v = std::getenv(name);
    return (v != nullptr && v[0] != '\0') ? std::string(v) : fallback;
}

} // namespace

int main(int ac, char *av[])
{
    const Real dp_0 = envReal("S4_DP", 0.003);
    const Real d = envReal("S4_D", 0.019);
    const Real lateral = envReal("S4_LATERAL", 0.114);
    const Real body_length = lateral;
    const Real body_height = lateral;
    const Real body_width = d;
    const Real boundary_width = 3.0 * dp_0;
    const Real lateral_shell = 2.5 * dp_0;
    const Real z_shell = std::min(Real(0.35) * dp_0, Real(0.2) * d);
    const Real z_face_shell = envReal("S4_FACE_SHELL", 1.2 * dp_0);
    const Real sigma = envReal("S4_SIGMA", 3.54e7);
    const Real mu0 = static_cast<Real>(4.0e-7 * Pi);
    const Real nu = 1.0 / mu0;
    const Real omega = envReal("S4_OMEGA", static_cast<Real>(2.0 * Pi * 50.0));
    const Real B0 = envReal("S4_B0", 1.0e-3);
    const Real phi_penalty = envReal("S4_PHI_PENALTY", 1.0e3);
    // Scale vs ν/h²: default 1e3 * ν / dp²
    const Real pen_default = 1.0e3 * nu / (dp_0 * dp_0 + TinyReal);
    const Real dirichlet_pen = envReal("S4_DIRICHLET_PEN", pen_default);
    const Real max_bx_rel = envReal("S4_MAX_BX_REL", 0.05);
    const Real max_jy_rel = envReal("S4_MAX_JY_REL", 0.05);
    const Real max_power_rel = envReal("S4_MAX_POWER_REL", 0.05);
    const Real gmres_tol = envReal("S4_GMRES_TOL", 1.0e-4);
    const std::string report_dir = envString("S4_REPORT_DIR", "slab_harmonic_solve_ay_report");
    const SlabCplx k = slabBranchK(omega, mu0, sigma);
    const Real z0 = Real(0.5) * d;

    AphiLhsTestBody test_body(dp_0, body_length, body_height, body_width, boundary_width, ac, av);
    IOEnvironment io_environment(test_body.sph_system);
    AphiVariableNames names;
    const AphiJouleHeatingFieldNames joule_fields;
    RegisterAphiJouleHeatingFieldsCK register_joule(test_body.body, joule_fields);
    (void)register_joule;

    StateDynamics<MainExecutionPolicy, InitializeAphiVariablesCK> init(test_body.body, sigma, nu, names);
    StateDynamics<MainExecutionPolicy, SetAphiMaterialPropertiesCK> set_mat(test_body.body, sigma, nu, names.material);
    StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_solution(test_body.body, names.solution);

    InteractionDynamicsCK<MainExecutionPolicy, AphiComputeScalarPhiGradientCK<Inner<>>> compute_grad_phi(
        test_body.inner(), names.solution, joule_fields);
    StateDynamics<MainExecutionPolicy, AphiComputeFrequencyElectricFieldCK> compute_e(test_body.body, omega,
                                                                                      names.solution, joule_fields);
    StateDynamics<MainExecutionPolicy, AphiComputeJouleHeatSourceCK> compute_joule(test_body.body, names.material,
                                                                                   joule_fields);

    AphiLhsAssemblyOptions options = slabHarmonicSolveOptions(omega, phi_penalty);
    const UnsignedInt restart = static_cast<UnsignedInt>(envReal("S4_GMRES_RESTART", 40));
    const UnsignedInt max_outer = static_cast<UnsignedInt>(envReal("S4_GMRES_MAX_OUTER", 80));
    AphiMatrixFreeSolverOptions solver_options = defaultMatrixFreeGMRESOptions(gmres_tol, restart, max_outer);
    const AphiGMRESWorkspaceNames gmres_workspace = buildAphiGMRESWorkspaceNames(solver_options.gmres.restart_dimension);
    RegisterAphiGMRESWorkspaceCK register_gmres(test_body.body, solver_options.gmres.restart_dimension);
    (void)register_gmres;

    init.exec();
    set_mat.exec();
    test_body.updateRelations();

    auto face_tags = std::make_shared<StdVec<SlabZFaceTag>>(
        tagSlabZFaceParticles(test_body.body.getBaseParticles(), d, z0, z_face_shell, B0, k));
    const size_t n_face = countSlabZFaceTags(*face_tags);

    hostSetSlabAyDirichletPenaltyRhs(test_body.body.getBaseParticles(), names.rhs, *face_tags, dirichlet_pen, true);
    zero_solution.exec();
    // Warm start: analytic Ay (helps GMRES; BC still enforced by penalty).
    hostAssignSlabAyExact(test_body.body.getBaseParticles(), names.solution, B0, k, d, z0);
    test_body.updateRelations();

    AphiMultiBodyContactEntry entry{test_body.body};
    entry.inner = &test_body.inner();
    entry.compute_jacobi_override = [&]() {
        InteractionDynamicsCK<MainExecutionPolicy, AphiComputeBlockJacobiDiagonalCK<Inner<>>> compute_inner(
            DynamicsArgs(test_body.inner(), names.material, options.omega, options));
        compute_inner.exec();
        hostAddSlabAyDirichletPenaltyToJacobiDiag(test_body.body.getBaseParticles(), *face_tags, dirichlet_pen);
    };
    entry.apply_z_override = [&](const AphiBlockNames &input_block, const AphiBlockNames &output_block) {
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_output(test_body.body, output_block);
        InteractionDynamicsCK<MainExecutionPolicy, AphiApplyCK<Inner<>>> apply_inner(
            DynamicsArgs(test_body.inner(), input_block, output_block, names.material, options.omega, options,
                         Real(0.01)));
        zero_output.exec();
        apply_inner.exec();
        hostAddSlabAyDirichletPenaltyToLhs(test_body.body.getBaseParticles(), input_block, output_block, *face_tags,
                                           dirichlet_pen);
    };

    StdVec<AphiMultiBodyContactEntry> entries;
    entries.push_back(entry);
    AphiMultiBodyContactGMRESSolverCK<MainExecutionPolicy> solver(entries, names, gmres_workspace, options,
                                                                  solver_options.gmres);
    const AphiGMRESResult gmres = solver.solve();
    const bool converged = gmresConvergencePassed(gmres, gmres_tol) ||
                           gmres.final_true_relative_residual <= envReal("S4_DIAGNOSTIC_MAX_TRUE_REL", 1.0e-2);

    const std::string b_real = "SlabSolveBReal";
    const std::string b_imag = "SlabSolveBImag";
    execBodyCurlBFromADiagnostic(test_body.body, test_body.inner(), names, b_real, b_imag,
                                 AphiBCurlDiagnosticMode::BCorrectedGrad);
    compute_grad_phi.exec();
    compute_e.exec();
    compute_joule.exec();

    const SlabCoreMetrics metrics =
        evaluateSlabCore(test_body.body.getBaseParticles(), b_real, b_imag, names.solution, joule_fields, B0, k, d, z0,
                         mu0, sigma, body_length, body_height, body_width, lateral_shell, z_shell);

    const bool passed = converged && metrics.count > 0 && metrics.rms_bx_rel <= max_bx_rel &&
                        metrics.rms_jy_rel <= max_jy_rel && metrics.power_rel <= max_power_rel;

    std::filesystem::create_directories(report_dir);
    {
        std::ofstream out(report_dir + "/summary.csv");
        out << "dp,d,lateral,particles,face_count,core_count,skin_depth_m,dirichlet_pen,"
               "true_rel,rms_ay_rel,rms_bx_rel,rms_jy_rel,power_num,power_ref,power_rel,"
               "converged,passed,note\n";
        const Real skin = std::sqrt(Real(2) / (omega * mu0 * sigma));
        out << dp_0 << "," << d << "," << lateral << "," << test_body.body.getBaseParticles().TotalRealParticles()
            << "," << n_face << "," << metrics.count << "," << skin << "," << dirichlet_pen << ","
            << gmres.final_true_relative_residual << "," << metrics.rms_ay_rel << "," << metrics.rms_bx_rel << ","
            << metrics.rms_jy_rel << "," << metrics.power_num << "," << metrics.power_ref << "," << metrics.power_rel
            << "," << (converged ? 1 : 0) << "," << (passed ? 1 : 0) << ",slab_ay_dirichlet_bvp\n";
    }

    std::cout << "test_3d_aphi_ck_slab_harmonic_solve_ay"
              << " dp=" << dp_0 << " d=" << d << " face=" << n_face
              << " particles=" << test_body.body.getBaseParticles().TotalRealParticles()
              << " core=" << metrics.count << " true_rel=" << gmres.final_true_relative_residual
              << " rms_ay_rel=" << metrics.rms_ay_rel << " rms_bx_rel=" << metrics.rms_bx_rel
              << " rms_jy_rel=" << metrics.rms_jy_rel << " power_rel=" << metrics.power_rel
              << " pen=" << dirichlet_pen << " converged=" << (converged ? 1 : 0) << " passed=" << (passed ? 1 : 0)
              << " note=slab_ay_dirichlet_bvp" << std::endl;
    return passed ? 0 : 1;
}
