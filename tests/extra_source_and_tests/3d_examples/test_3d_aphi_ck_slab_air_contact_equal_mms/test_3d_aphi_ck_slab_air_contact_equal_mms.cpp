/**
 * Sandwich air_lo | plate | air_hi Contact small system.
 *
 * S5_MODE=mms (default): discrete MMS (Az2D injected → RHS=L(A)).
 * S5_MODE=source_driven: impressed Jz in air_lo mid-slab; real BVP (not MMS).
 * S5_MODE=harmonic|harmonic_ay: A2S3 19 mm analytic Ay Dirichlet on plate + vacuum air Contact.
 */
#include "electromagnetic_dynamics/diagnostics/aphi_free_insulation_neumann_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_slab_air_contact_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_slab_air_harmonic_helpers.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace SPH;
using namespace SPH::electromagnetics;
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
    const std::string mode = envString("S5_MODE", "mms");
    const Real dp_fallback = envReal("S5_DP", 0.1);
    const Real dp_plate = envReal("S5_DP_PLATE", dp_fallback);
    const Real dp_air = envReal("S5_DP_AIR", dp_fallback);
    const Real dp_sys = std::min(dp_plate, dp_air);
    const Real lateral = envReal("S5_LATERAL", 1.0);
    const Real plate_thickness = envReal("S5_PLATE_THICKNESS", 0.2);
    const Real air_thickness = envReal("S5_AIR_THICKNESS", 0.2);
    const Real sigma_fallback = envReal("S5_SIGMA", 2.0);
    const Real sigma_plate = envReal("S5_SIGMA_PLATE", sigma_fallback);
    const Real sigma_air = envReal("S5_SIGMA_AIR", sigma_plate);
    const Real nu = envReal("S5_NU", 1.5);
    const Real omega = envReal("S5_OMEGA", 1.25);
    const Real phi_gauge_penalty = envReal("S5_PHI_PENALTY", 100.0);
    const Real tolerance = envReal("S5_GMRES_TOL", 1.0e-4);
    const UnsignedInt max_outer = static_cast<UnsignedInt>(envReal("S5_GMRES_MAX_OUTER", 100));
    const Real max_true_rel = envReal("S5_MAX_TRUE_REL", 10.0 * tolerance);
    const Real min_nb_mean_nz = envReal("S5_MIN_NB_MEAN_NZ", 3.0);
    const Real min_plate_joule = envReal("S5_MIN_PLATE_JOULE", 1.0e-8);
    const bool require_solver = envString("S5_REQUIRE_SOLVER", "1") != "0";
    const Real plate_h_ratio = envReal("S5_PLATE_H_SPACING_RATIO", 1.15);
    const Real air_h_ratio = envReal("S5_AIR_H_SPACING_RATIO", 1.15);
    const Real impressed = envReal("S5_IMPRESSED_J", 1.0);
    const std::string impressed_dir = envString("S5_IMPRESSED_DIR", "z"); // z (default) | x | y  (tangential for plate faces)
    const std::string report_dir = envString("S5_REPORT_DIR", "slab_air_contact_equal_mms_report");
    Vecd impressed_vec(0.0, 0.0, 1.0);
    if (impressed_dir == "x" || impressed_dir == "X")
    {
        impressed_vec = Vecd(1.0, 0.0, 0.0);
    }
    else if (impressed_dir == "y" || impressed_dir == "Y")
    {
        impressed_vec = Vecd(0.0, 1.0, 0.0);
    }

    const AphiSlabAirSandwichLayout layout = buildSlabAirSandwichLayout(lateral, plate_thickness, air_thickness);
    AphiSlabAirContactCase case_setup(layout, dp_plate, dp_air, ac, av, plate_h_ratio, air_h_ratio);
    IOEnvironment io_environment(case_setup.sph_system);

    AphiVariableNames names;
    AphiLhsAssemblyOptions options;
    options.omega = omega;
    options.use_phi_gauge_penalty = true;
    options.phi_gauge_penalty = phi_gauge_penalty;
    const AphiMatrixFreeSolverOptions solver_options =
        defaultCoupledContactGMRESOptions(tolerance, 50, max_outer);

    std::filesystem::create_directories(report_dir);

    bool solver_ok = false;
    bool census_ok = false;
    bool joule_ok = true;
    bool passed = false;
    Real true_rel = 0.0;
    Real plate_joule = 0.0;
    UnsignedInt outer = 0;
    int converged = 0;
    Real p2a = 0.0;
    Real a2p = 0.0;
    size_t n_lo = 0;
    size_t n_plate = 0;
    size_t n_hi = 0;

    if (mode == "harmonic" || mode == "harmonic_ay")
    {
        // A2S3: TEAM7-like 19 mm slab analytic Ay Dirichlet on plate faces + vacuum air Contact.
        const Real mu0 = static_cast<Real>(4.0e-7 * Pi);
        const Real nu_h = Real(1) / mu0;
        const Real sigma_p = envReal("S5_SIGMA_PLATE", 3.54e7);
        const Real omega_h = envReal("S5_OMEGA", static_cast<Real>(2.0 * Pi * 50.0));
        const Real B0 = envReal("S5_B0", 1.0e-3);
        const Real pen_default = 1.0e3 * nu_h / (dp_plate * dp_plate + TinyReal);
        const Real dirichlet_pen = envReal("S5_DIRICHLET_PEN", pen_default);
        const Real lateral_shell = envReal("S5_LATERAL_SHELL", 2.5 * dp_plate);
        const Real z_shell = envReal("S5_Z_SHELL", std::min(Real(0.35) * dp_plate, Real(0.2) * plate_thickness));
        const Real face_shell = envReal("S5_FACE_SHELL", 1.2 * dp_plate);
        const Real max_bx = envReal("S5_MAX_BX_REL", 0.20);
        const Real max_jy = envReal("S5_MAX_JY_REL", 0.20);
        const Real max_power = envReal("S5_MAX_POWER_REL", 0.20);

        options = slabHarmonicSolveOptions(omega_h, phi_gauge_penalty);
        const AphiSlabAirHarmonicMetrics metrics = runSlabAirHarmonicAyContact(
            case_setup, names, sigma_p, nu_h, omega_h, B0, dirichlet_pen, phi_gauge_penalty, solver_options,
            lateral_shell, z_shell, face_shell, report_dir);
        true_rel = metrics.global_true_rel;
        plate_joule = metrics.plate_joule;
        outer = metrics.solver_result.outer_iteration_count;
        converged = metrics.solver_result.converged ? 1 : 0;
        p2a = metrics.census.plate_to_air_lo.neighbor_mean_nonzero;
        a2p = metrics.census.air_lo_to_plate.neighbor_mean_nonzero;
        n_lo = metrics.air_lo_particles;
        n_plate = metrics.plate_particles;
        n_hi = metrics.air_hi_particles;
        solver_ok = gmresConvergencePassed(metrics.solver_result, tolerance) ||
                    metrics.global_true_rel < max_true_rel;
        census_ok = p2a >= min_nb_mean_nz && a2p >= min_nb_mean_nz;
        const bool core_ok = metrics.core.count > 0 && metrics.core.rms_bx_rel <= max_bx &&
                             metrics.core.rms_jy_rel <= max_jy && metrics.core.power_rel <= max_power;
        passed = require_solver ? (solver_ok && census_ok && core_ok) : (census_ok && core_ok);

        printTeam7ContactNeighborCensus(metrics.census.plate_to_air_lo);
        printTeam7ContactNeighborCensus(metrics.census.air_lo_to_plate);

        std::ofstream summary(report_dir + "/summary.csv");
        summary << std::setprecision(10);
        summary << "mode,dp_plate,dp_air,sigma_plate,face_count,core_count,true_rel,rms_ay_rel,rms_bx_rel,rms_jy_rel,"
                   "power_rel,plate_joule,plate_to_air_nb,air_to_plate_nb,converged,passed\n";
        summary << mode << "," << dp_plate << "," << dp_air << "," << sigma_p << "," << metrics.face_count << ","
                << metrics.core.count << "," << true_rel << "," << metrics.core.rms_ay_rel << ","
                << metrics.core.rms_bx_rel << "," << metrics.core.rms_jy_rel << "," << metrics.core.power_rel << ","
                << plate_joule << "," << p2a << "," << a2p << "," << converged << "," << (passed ? 1 : 0) << "\n";

        std::cout << "sandwich_harmonic_ay face=" << metrics.face_count << " core=" << metrics.core.count
                  << " rms_ay=" << metrics.core.rms_ay_rel << " rms_bx=" << metrics.core.rms_bx_rel
                  << " rms_jy=" << metrics.core.rms_jy_rel << " power_rel=" << metrics.core.power_rel
                  << " pen=" << dirichlet_pen << std::endl;
    }
    else if (mode == "source_driven")
    {
        setupSlabAirSigmaSplitMaterialsOnly(case_setup, names, sigma_plate, sigma_air, nu);
        case_setup.updateRelations();
        const AphiSlabAirSourceDrivenMetrics metrics =
            runSlabAirSourceDrivenContact(case_setup, names, options, solver_options, impressed, impressed_vec);
        true_rel = metrics.global_true_rel;
        plate_joule = metrics.plate_joule;
        outer = metrics.solver_result.outer_iteration_count;
        converged = metrics.solver_result.converged ? 1 : 0;
        p2a = metrics.census.plate_to_air_lo.neighbor_mean_nonzero;
        a2p = metrics.census.air_lo_to_plate.neighbor_mean_nonzero;
        n_lo = metrics.air_lo_particles;
        n_plate = metrics.plate_particles;
        n_hi = metrics.air_hi_particles;
        solver_ok = metrics.solver_result.converged && !metrics.solver_result.breakdown &&
                    metrics.global_true_rel < max_true_rel;
        census_ok = p2a >= min_nb_mean_nz && a2p >= min_nb_mean_nz;
        joule_ok = std::isfinite(plate_joule) && plate_joule > min_plate_joule;
        passed = require_solver ? (solver_ok && census_ok && joule_ok) : (census_ok && joule_ok);

        printTeam7ContactNeighborCensus(metrics.census.plate_to_air_lo);
        printTeam7ContactNeighborCensus(metrics.census.air_lo_to_plate);

        // F4: plate surface Jn baseline (diagnostic; free-insulation NOT applied).
        const AphiJouleHeatingFieldNames joule_fields;
        const Real shell = Real(1.5) * dp_plate;
        const Real h_surf = case_setup.plate_body.getSPHAdaptation().ReferenceSmoothingLength();
        const StdVec<FreeInsulationSurfaceTag> tags =
            tagShapeShellSurfaceParticles(case_setup.plate_body, shell, h_surf);
        Real j_ref = 0.0;
        {
            BaseParticles &pp = case_setup.plate_body.getBaseParticles();
            syncVariableToHost<Vecd>(pp, joule_fields.current_density_real);
            syncVariableToHost<Vecd>(pp, joule_fields.current_density_imag);
            const Vecd *jr = pp.getVariableDataByName<Vecd>(joule_fields.current_density_real);
            const Vecd *ji = pp.getVariableDataByName<Vecd>(joule_fields.current_density_imag);
            for (size_t i = 0; i != pp.TotalRealParticles(); ++i)
            {
                j_ref = std::max(j_ref, std::sqrt(jr[i].squaredNorm() + ji[i].squaredNorm()));
            }
        }
        const FreeInsulationJnMetrics jn = hostSurfaceJnMetrics(case_setup.plate_body.getBaseParticles(),
                                                                joule_fields, tags, j_ref);
        {
            std::ofstream jn_csv(report_dir + "/plate_jn_stats.csv");
            jn_csv << std::setprecision(10);
            jn_csv << "metric,value\n";
            jn_csv << "shell_count," << jn.surface_count << "\n";
            jn_csv << "face_count," << jn.face_count << "\n";
            jn_csv << "edge_count," << jn.edge_count << "\n";
            jn_csv << "j_ref," << j_ref << "\n";
            jn_csv << "rms_jn_over_jref," << jn.rms_jn_over_jref << "\n";
            jn_csv << "max_jn_over_jref," << jn.max_jn_over_jref << "\n";
            jn_csv << "rms_jn_face_over_jref," << jn.rms_jn_face_over_jref << "\n";
            jn_csv << "rms_jn_edge_over_jref," << jn.rms_jn_edge_over_jref << "\n";
            jn_csv << "plate_joule," << plate_joule << "\n";
        }
        std::cout << "sandwich_plate_jn shell=" << jn.surface_count << " face=" << jn.face_count
                  << " edge=" << jn.edge_count << " rms_jn/jref=" << jn.rms_jn_over_jref
                  << " face_rms=" << jn.rms_jn_face_over_jref << " edge_rms=" << jn.rms_jn_edge_over_jref
                  << " j_ref=" << j_ref << " impressed_dir=" << impressed_dir << std::endl;

        // A2S6: plate/air interface A jump (no Dirichlet; Contact continuity gate).
        const Real iface_shell = envReal("S5_IFACE_SHELL", Real(1.5) * dp_plate);
        const AphiSlabIfaceAJumpMetrics iface =
            measureSlabAirInterfaceAJump(case_setup, names, iface_shell);
        writeSlabIfaceAJumpCsv(report_dir + "/iface_A_jump.csv", iface);
        std::cout << "sandwich_iface_A_jump shell=" << iface.shell_m << " n_top=" << iface.n_top
                  << " n_bot=" << iface.n_bot << " rel_l2_top=" << iface.rel_l2_top
                  << " tang_rel_l2_top=" << iface.tang_rel_l2_top
                  << " amp_ratio_top=" << iface.mean_amp_ratio_top << " rel_l2_bot=" << iface.rel_l2_bot
                  << " amp_ratio_bot=" << iface.mean_amp_ratio_bot << std::endl;

        std::ofstream summary(report_dir + "/summary.csv");
        summary << "mode,dp_plate,dp_air,sigma_plate,sigma_air,impressed_dir,converged,outer,true_rel,plate_joule,"
                   "plate_to_air_nb,air_to_plate_nb,rms_jn_over_jref,rel_l2_top,amp_ratio_top,passed\n";
        summary << mode << "," << dp_plate << "," << dp_air << "," << sigma_plate << "," << sigma_air << ","
                << impressed_dir << "," << converged << "," << outer << "," << true_rel << "," << plate_joule << ","
                << p2a << "," << a2p << "," << jn.rms_jn_over_jref << "," << iface.rel_l2_top << ","
                << iface.mean_amp_ratio_top << "," << (passed ? 1 : 0) << "\n";
    }
    else
    {
        setupSlabAirSigmaSplitMmsFields(case_setup, names, sigma_plate, sigma_air, nu,
                                        AphiDivFreeValidationFieldKind::Az2D);
        case_setup.updateRelations();
        const Real core_shell = envReal("S5_CORE_SHELL", 2.0 * dp_sys);
        const AphiSlabAirEqualMmsMetrics metrics =
            runSlabAirEqualMaterialContactMms(case_setup, names, options, solver_options, core_shell);
        true_rel = metrics.global_true_rel;
        outer = metrics.solver_result.outer_iteration_count;
        converged = metrics.solver_result.converged ? 1 : 0;
        p2a = metrics.census.plate_to_air_lo.neighbor_mean_nonzero;
        a2p = metrics.census.air_lo_to_plate.neighbor_mean_nonzero;
        n_lo = metrics.air_lo_particles;
        n_plate = metrics.plate_particles;
        n_hi = metrics.air_hi_particles;
        solver_ok = metrics.solver_result.converged && !metrics.solver_result.breakdown &&
                    metrics.global_true_rel < max_true_rel;
        census_ok = metrics.census.plate_to_air_lo.neighbor_mean_nonzero >= min_nb_mean_nz &&
                    metrics.census.plate_to_air_hi.neighbor_mean_nonzero >= min_nb_mean_nz &&
                    metrics.census.air_lo_to_plate.neighbor_mean_nonzero >= min_nb_mean_nz &&
                    metrics.census.air_hi_to_plate.neighbor_mean_nonzero >= min_nb_mean_nz;
        passed = require_solver ? (solver_ok && census_ok) : census_ok;
        writeSlabAirEqualMmsSummaryCsv(report_dir + "/summary.csv", metrics, dp_sys, sigma_plate, sigma_air,
                                       passed ? 1 : 0);
        printTeam7ContactNeighborCensus(metrics.census.plate_to_air_lo);
        printTeam7ContactNeighborCensus(metrics.census.plate_to_air_hi);
        printTeam7ContactNeighborCensus(metrics.census.air_lo_to_plate);
        printTeam7ContactNeighborCensus(metrics.census.air_hi_to_plate);
    }

    {
        std::ofstream meta(report_dir + "/spacing_meta.csv");
        meta << "mode,dp_plate,dp_air,sigma_plate,sigma_air,plate_h_ratio,air_h_ratio,"
                "plate_h_ref,air_h_ref,require_solver\n";
        meta << mode << "," << dp_plate << "," << dp_air << "," << sigma_plate << "," << sigma_air << ","
             << plate_h_ratio << "," << air_h_ratio << ","
             << case_setup.plate_body.getSPHAdaptation().ReferenceSmoothingLength() << ","
             << case_setup.air_lo_body.getSPHAdaptation().ReferenceSmoothingLength() << ","
             << (require_solver ? 1 : 0) << "\n";
    }

    std::cout << "test_3d_aphi_ck_slab_air_contact_equal_mms mode=" << mode << " dp_plate=" << dp_plate
              << " dp_air=" << dp_air << " sigma_plate=" << sigma_plate << " sigma_air=" << sigma_air
              << " air_lo_n=" << n_lo << " plate_n=" << n_plate << " air_hi_n=" << n_hi
              << " plate_h_ref=" << case_setup.plate_body.getSPHAdaptation().ReferenceSmoothingLength()
              << " air_h_ref=" << case_setup.air_lo_body.getSPHAdaptation().ReferenceSmoothingLength()
              << " outer=" << outer << " converged=" << converged << " true_rel=" << true_rel
              << " plate_joule=" << plate_joule << " plate_to_air_lo_nb_mean_nz=" << p2a
              << " air_lo_to_plate_nb_mean_nz=" << a2p << " require_solver=" << (require_solver ? 1 : 0)
              << " solver_ok=" << (solver_ok ? 1 : 0) << " census_ok=" << (census_ok ? 1 : 0)
              << " joule_ok=" << (joule_ok ? 1 : 0) << " passed=" << (passed ? 1 : 0) << std::endl;

    return passed ? 0 : 1;
}
