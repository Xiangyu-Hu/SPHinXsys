#ifndef APHI_SLAB_AIR_HARMONIC_HELPERS_H
#define APHI_SLAB_AIR_HARMONIC_HELPERS_H

/**
 * A2S3: 19 mm harmonic Ay Dirichlet on plate z-faces, with vacuum air slabs via Contact.
 * Same analytic target as P3; adds air neighbors at the plate faces (TEAM7-like contact).
 */

#include "electromagnetic_dynamics/diagnostics/aphi_curl_b_dual_track_diagnostic_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_slab_air_contact_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_slab_harmonic_helpers.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

struct AphiSlabAirHarmonicMetrics
{
    AphiGMRESResult solver_result{};
    Real global_true_rel = 0.0;
    SlabCoreMetrics core{};
    size_t face_count = 0;
    size_t air_lo_particles = 0;
    size_t plate_particles = 0;
    size_t air_hi_particles = 0;
    AphiSlabAirContactCensus census{};
    Real plate_joule = 0.0;
};

/** Core metric using plate AABB (sandwich z not starting at 0). */
inline SlabCoreMetrics evaluateSlabCoreInPlateBox(BaseParticles &particles, const std::string &b_real_name,
                                                  const std::string &b_imag_name, const AphiBlockNames &solution,
                                                  const AphiJouleHeatingFieldNames &joule, Real B0, SlabCplx k, Real d,
                                                  Real z0, Real mu, Real sigma,
                                                  const benchmark::AphiBoxRegion &plate, Real lateral_shell,
                                                  Real z_shell)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    syncVariableToHost<Vecd>(particles, b_real_name);
    syncVariableToHost<Vecd>(particles, b_imag_name);
    syncVariableToHost<Vecd>(particles, solution.a_real);
    syncVariableToHost<Vecd>(particles, solution.a_imag);
    syncVariableToHost<Vecd>(particles, joule.current_density_real);
    syncVariableToHost<Vecd>(particles, joule.current_density_imag);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const Vecd *br = particles.getVariableDataByName<Vecd>(b_real_name);
    const Vecd *bi = particles.getVariableDataByName<Vecd>(b_imag_name);
    const Vecd *ar = particles.getVariableDataByName<Vecd>(solution.a_real);
    const Vecd *ai = particles.getVariableDataByName<Vecd>(solution.a_imag);
    const Vecd *jr = particles.getVariableDataByName<Vecd>(joule.current_density_real);
    const Vecd *ji = particles.getVariableDataByName<Vecd>(joule.current_density_imag);

    Real sum_bx = 0, sum_bx_ref = 0, sum_jy = 0, sum_jy_ref = 0, sum_ay = 0, sum_ay_ref = 0;
    SlabCoreMetrics m;
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        const Real dx = std::min(pos[i][0] - plate.xmin, plate.xmax - pos[i][0]);
        const Real dy = std::min(pos[i][1] - plate.ymin, plate.ymax - pos[i][1]);
        const Real dz = std::min(pos[i][2] - plate.zmin, plate.zmax - pos[i][2]);
        if (dx <= lateral_shell || dy <= lateral_shell || dz <= z_shell)
        {
            continue;
        }
        const Real z = pos[i][2] - z0;
        const SlabCplx bx_ref = slabBxExact(B0, k, d, z);
        const SlabCplx jy_ref = slabJyExact(B0, k, d, z, mu);
        const SlabCplx ay_ref = slabAyExact(B0, k, d, z);
        const SlabCplx bx_num(br[i][0], bi[i][0]);
        const SlabCplx jy_e(jr[i][1], ji[i][1]);
        const SlabCplx ay_num(ar[i][1], ai[i][1]);
        sum_bx += std::norm(bx_num - bx_ref);
        sum_bx_ref += std::norm(bx_ref);
        sum_jy += std::norm(jy_e - jy_ref);
        sum_jy_ref += std::norm(jy_ref);
        sum_ay += std::norm(ay_num - ay_ref);
        sum_ay_ref += std::norm(ay_ref);
        m.power_num += (std::norm(jy_e) / (Real(2) * sigma)) * vol[i];
        m.power_ref += (std::norm(jy_ref) / (Real(2) * sigma)) * vol[i];
        ++m.count;
    }
    if (m.count > 0)
    {
        m.rms_bx_rel = sum_bx_ref > TinyReal ? std::sqrt(sum_bx / sum_bx_ref) : std::sqrt(sum_bx);
        m.rms_jy_rel = sum_jy_ref > TinyReal ? std::sqrt(sum_jy / sum_jy_ref) : std::sqrt(sum_jy);
        m.rms_ay_rel = sum_ay_ref > TinyReal ? std::sqrt(sum_ay / sum_ay_ref) : std::sqrt(sum_ay);
        m.power_rel = m.power_ref > TinyReal ? std::fabs(m.power_num - m.power_ref) / m.power_ref
                                             : std::fabs(m.power_num);
    }
    return m;
}

inline void writeSlabThicknessJyProfileCsv(const std::string &path, BaseParticles &particles,
                                           const AphiJouleHeatingFieldNames &joule, Real B0, SlabCplx k, Real d,
                                           Real z0, Real mu, const benchmark::AphiBoxRegion &plate, Real cyl_r,
                                           Real x0, Real y0, int n_bins)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, joule.current_density_real);
    syncVariableToHost<Vecd>(particles, joule.current_density_imag);
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Vecd *jr = particles.getVariableDataByName<Vecd>(joule.current_density_real);
    const Vecd *ji = particles.getVariableDataByName<Vecd>(joule.current_density_imag);
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const size_t n = particles.TotalRealParticles();
    StdVec<size_t> ids;
    for (size_t i = 0; i != n; ++i)
    {
        if (std::hypot(pos[i][0] - x0, pos[i][1] - y0) <= cyl_r)
        {
            ids.push_back(i);
        }
    }
    std::ofstream csv(path);
    if (!csv)
    {
        return;
    }
    csv << std::setprecision(10);
    csv << "z_mid_m,n,Jy_re,Jy_im,Jy_ref_re,Jy_ref_im,|J|_num,|J|_ref\n";
    if (ids.empty())
    {
        return;
    }
    const Real zmin = plate.zmin;
    const Real zmax = plate.zmax;
    const Real dz = (zmax - zmin) / std::max(n_bins, 1);
    for (int b = 0; b < n_bins; ++b)
    {
        const Real za = zmin + b * dz;
        const Real zb = za + dz;
        Real vsum = 0, jyr = 0, jyi = 0;
        size_t c = 0;
        for (size_t i : ids)
        {
            if (pos[i][2] < za || pos[i][2] >= zb)
            {
                continue;
            }
            vsum += vol[i];
            jyr += vol[i] * jr[i][1];
            jyi += vol[i] * ji[i][1];
            ++c;
        }
        if (c == 0 || vsum <= TinyReal)
        {
            continue;
        }
        jyr /= vsum;
        jyi /= vsum;
        const Real zmid = 0.5 * (za + zb);
        const SlabCplx jref = slabJyExact(B0, k, d, zmid - z0, mu);
        csv << zmid << ',' << c << ',' << jyr << ',' << jyi << ',' << jref.real() << ',' << jref.imag() << ','
            << std::sqrt(jyr * jyr + jyi * jyi) << ',' << std::abs(jref) << '\n';
    }
}

inline AphiSlabAirHarmonicMetrics runSlabAirHarmonicAyContact(
    AphiSlabAirContactCase &case_setup, const AphiVariableNames &names, Real sigma_plate, Real nu, Real omega,
    Real B0, Real dirichlet_pen, Real phi_penalty, const AphiMatrixFreeSolverOptions &solver_options,
    Real lateral_shell, Real z_shell, Real face_shell, const std::string &report_dir)
{
    AphiSlabAirHarmonicMetrics metrics;
    metrics.air_lo_particles = case_setup.air_lo_body.getBaseParticles().TotalRealParticles();
    metrics.plate_particles = case_setup.plate_body.getBaseParticles().TotalRealParticles();
    metrics.air_hi_particles = case_setup.air_hi_body.getBaseParticles().TotalRealParticles();

    const Real mu0 = Real(1) / nu;
    const Real d = case_setup.layout.plate_thickness;
    const Real z0 = case_setup.layout.z0;
    const SlabCplx k = slabBranchK(omega, mu0, sigma_plate);

    setupSlabAirSigmaSplitMaterialsOnly(case_setup, names, sigma_plate, Real(0), nu);
    case_setup.updateRelations();

    AphiLhsAssemblyOptions options = slabHarmonicSolveOptions(omega, phi_penalty);

    const AphiJouleHeatingFieldNames joule_fields;
    RegisterAphiJouleHeatingFieldsCK reg_lo(case_setup.air_lo_body, joule_fields);
    RegisterAphiJouleHeatingFieldsCK reg_plate(case_setup.plate_body, joule_fields);
    RegisterAphiJouleHeatingFieldsCK reg_hi(case_setup.air_hi_body, joule_fields);
    (void)reg_lo;
    (void)reg_plate;
    (void)reg_hi;

    for (auto *body_ptr : {&case_setup.air_lo_body, &case_setup.plate_body, &case_setup.air_hi_body})
    {
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_rhs(*body_ptr, names.rhs);
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_sol(*body_ptr, names.solution);
        zero_rhs.exec();
        zero_sol.exec();
    }

    auto face_tags = std::make_shared<StdVec<SlabZFaceTag>>(tagSlabZFaceParticles(
        case_setup.plate_body.getBaseParticles(), d, z0, face_shell, B0, k));
    metrics.face_count = countSlabZFaceTags(*face_tags);
    hostSetSlabAyDirichletPenaltyRhs(case_setup.plate_body.getBaseParticles(), names.rhs, *face_tags, dirichlet_pen,
                                     false);
    hostAssignSlabAyExact(case_setup.plate_body.getBaseParticles(), names.solution, B0, k, d, z0);
    case_setup.updateRelations();

    const UnsignedInt restart = solver_options.gmres.restart_dimension;
    const AphiGMRESWorkspaceNames gmres_workspace = buildAphiGMRESWorkspaceNames(restart);
    RegisterAphiGMRESWorkspaceCK reg_ws_lo(case_setup.air_lo_body, restart);
    RegisterAphiGMRESWorkspaceCK reg_ws_plate(case_setup.plate_body, restart);
    RegisterAphiGMRESWorkspaceCK reg_ws_hi(case_setup.air_hi_body, restart);
    (void)reg_ws_lo;
    (void)reg_ws_plate;
    (void)reg_ws_hi;
    zeroGmresWorkspaceOnBody(case_setup.air_lo_body, gmres_workspace);
    zeroGmresWorkspaceOnBody(case_setup.plate_body, gmres_workspace);
    zeroGmresWorkspaceOnBody(case_setup.air_hi_body, gmres_workspace);

    StdVec<AphiMultiBodyContactEntry> entries;
    // air_lo
    {
        AphiMultiBodyContactEntry e{case_setup.air_lo_body, &case_setup.air_lo_contact(), &case_setup.air_lo_inner()};
        entries.push_back(e);
    }
    // plate with Dirichlet penalty
    {
        AphiMultiBodyContactEntry e{case_setup.plate_body};
        e.compute_jacobi_override = [&]() {
            InteractionDynamicsCK<MainExecutionPolicy, AphiComputeBlockJacobiDiagonalCK<Inner<>>> compute_inner(
                DynamicsArgs(case_setup.plate_inner(), names.material, options.omega, options));
            InteractionDynamicsCK<MainExecutionPolicy, AphiComputeBlockJacobiDiagonalCK<Contact<>>> compute_contact(
                DynamicsArgs(case_setup.plate_contact(), names.material, options.omega, options));
            compute_inner.exec();
            compute_contact.exec();
            hostAddSlabAyDirichletPenaltyToJacobiDiag(case_setup.plate_body.getBaseParticles(), *face_tags,
                                                      dirichlet_pen);
        };
        e.apply_z_override = [&](const AphiBlockNames &input_block, const AphiBlockNames &output_block) {
            StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_output(case_setup.plate_body, output_block);
            InteractionDynamicsCK<MainExecutionPolicy, AphiApplyCK<Inner<>>> apply_inner(
                DynamicsArgs(case_setup.plate_inner(), input_block, output_block, names.material, options.omega,
                             options, Real(0.01)));
            InteractionDynamicsCK<MainExecutionPolicy, AphiApplyCK<Contact<>>> apply_contact(
                DynamicsArgs(case_setup.plate_contact(), input_block, output_block, names.material, options.omega,
                             options, Real(0.01)));
            zero_output.exec();
            apply_inner.exec();
            apply_contact.exec();
            hostAddSlabAyDirichletPenaltyToLhs(case_setup.plate_body.getBaseParticles(), input_block, output_block,
                                               *face_tags, dirichlet_pen);
        };
        entries.push_back(e);
    }
    // air_hi
    {
        AphiMultiBodyContactEntry e{case_setup.air_hi_body, &case_setup.air_hi_contact(), &case_setup.air_hi_inner()};
        entries.push_back(e);
    }

    AphiMultiBodyContactGMRESSolverCK<MainExecutionPolicy> solver(entries, names, gmres_workspace, options,
                                                                  solver_options.gmres);
    metrics.solver_result = solver.solve();
    case_setup.updateRelations();
    // Prefer GMRES true residual (includes plate Dirichlet penalty via apply_z_override).
    // Plain contact residual helper omits the face penalty and would overstate error.
    metrics.global_true_rel = metrics.solver_result.final_true_relative_residual;

    static constexpr const char *k_b_real = "SlabAirHarmonicBReal";
    static constexpr const char *k_b_imag = "SlabAirHarmonicBImag";
    execBodyCurlBFromADiagnostic(case_setup.plate_body, case_setup.plate_inner(), names, k_b_real, k_b_imag,
                                 AphiBCurlDiagnosticMode::BCorrectedGrad);
    execSlabAirInnerJoule(case_setup.plate_body, case_setup.plate_inner(), names, options.omega, joule_fields);
    metrics.plate_joule = hostSlabAirBodyJouleIntegral(case_setup.plate_body, joule_fields);
    metrics.core = evaluateSlabCoreInPlateBox(case_setup.plate_body.getBaseParticles(), k_b_real, k_b_imag,
                                              names.solution, joule_fields, B0, k, d, z0, mu0, sigma_plate,
                                              case_setup.layout.plate, lateral_shell, z_shell);
    metrics.census = censusSlabAirContacts(case_setup);

    std::filesystem::create_directories(report_dir);
    writeSlabThicknessJyProfileCsv(report_dir + "/thickness_Jy_profile.csv",
                                   case_setup.plate_body.getBaseParticles(), joule_fields, B0, k, d, z0, mu0,
                                   case_setup.layout.plate, Real(0.08) * case_setup.layout.lateral,
                                   Real(0.5) * case_setup.layout.lateral, Real(0.5) * case_setup.layout.lateral, 10);
    return metrics;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_SLAB_AIR_HARMONIC_HELPERS_H
