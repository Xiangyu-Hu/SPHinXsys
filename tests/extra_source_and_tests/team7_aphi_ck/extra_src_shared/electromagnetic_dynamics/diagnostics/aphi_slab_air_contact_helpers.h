#ifndef APHI_SLAB_AIR_CONTACT_HELPERS_H
#define APHI_SLAB_AIR_CONTACT_HELPERS_H

/**
 * B1.1: z-stacked air_lo | plate | air_hi Contact small system.
 * Equal-dp equal-material MMS first; unequal dp / σ-split come later.
 */
#include "electromagnetic_dynamics/aphi_joule_heating_ck.h"
#include "electromagnetic_dynamics/aphi_multibody_contact_gmres_ck.h"
#include "electromagnetic_dynamics/benchmark/aphi_benchmark_case_ck.hpp"
#include "electromagnetic_dynamics/diagnostics/aphi_divergence_free_nonzero_rhs_mms_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_contact_census_helpers.h"
#include "electromagnetic_dynamics/test_helpers/aphi_contact_gmres_test_helpers.h"
#include "electromagnetic_dynamics/test_helpers/aphi_gmres_test_helpers.h"
#include "electromagnetic_dynamics/test_helpers/aphi_team7_contact_test_helpers.h"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

struct AphiSlabAirSandwichLayout
{
    Real lateral = 0.06;
    Real plate_thickness = 0.019;
    Real air_thickness = 0.012;
    Real z0 = 0.0; // plate mid-plane in global z

    benchmark::AphiBoxRegion air_lo{};
    benchmark::AphiBoxRegion plate{};
    benchmark::AphiBoxRegion air_hi{};

    Real z_lo_interface() const { return plate.zmin; }
    Real z_hi_interface() const { return plate.zmax; }
    Real domain_zmin() const { return air_lo.zmin; }
    Real domain_zmax() const { return air_hi.zmax; }
    Real domain_xmin() const { return 0.0; }
    Real domain_xmax() const { return lateral; }
    Real domain_ymin() const { return 0.0; }
    Real domain_ymax() const { return lateral; }
};

inline AphiSlabAirSandwichLayout buildSlabAirSandwichLayout(Real lateral, Real plate_thickness, Real air_thickness)
{
    AphiSlabAirSandwichLayout layout;
    layout.lateral = lateral;
    layout.plate_thickness = plate_thickness;
    layout.air_thickness = air_thickness;
    // Keep whole stack in z>=0 so isCoreParticle([0,L]×[0,H]×[0,W]) works.
    const Real z_air_lo = 0.0;
    const Real z_plate_lo = air_thickness;
    const Real z_plate_hi = air_thickness + plate_thickness;
    const Real z_air_hi = z_plate_hi + air_thickness;
    layout.z0 = 0.5 * (z_plate_lo + z_plate_hi);
    layout.air_lo = benchmark::AphiBoxRegion{0.0, lateral, 0.0, lateral, z_air_lo, z_plate_lo};
    layout.plate = benchmark::AphiBoxRegion{0.0, lateral, 0.0, lateral, z_plate_lo, z_plate_hi};
    layout.air_hi = benchmark::AphiBoxRegion{0.0, lateral, 0.0, lateral, z_plate_hi, z_air_hi};
    return layout;
}

struct AphiSlabAirContactCase
{
    AphiSlabAirSandwichLayout layout;
    Real dp_ref;   // SPHSystem global = min(dp_plate, dp_air)
    Real dp_plate;
    Real dp_air;
    Real plate_h_spacing_ratio;
    Real air_h_spacing_ratio;
    SPHSystem sph_system;
    SolidBody air_lo_body;
    SolidBody plate_body;
    SolidBody air_hi_body;
    UniquePtr<Inner<>> air_lo_inner_ck;
    UniquePtr<Inner<>> plate_inner_ck;
    UniquePtr<Inner<>> air_hi_inner_ck;
    UniquePtr<Contact<>> air_lo_contact_ck;
    UniquePtr<Contact<>> plate_contact_ck;
    UniquePtr<Contact<>> air_hi_contact_ck;

    /** Equal-dp convenience: system/plate/air all use dp_0. */
    AphiSlabAirContactCase(const AphiSlabAirSandwichLayout &layout_in, Real dp_0, int ac, char *av[])
        : AphiSlabAirContactCase(layout_in, dp_0, dp_0, ac, av)
    {
    }

    /**
     * Unequal plate/air spacing.
     * spacing_ref = global_resolution / refinement_to_global
     * → refinement_to_global = dp_sys / dp_body with dp_sys = min(dp_plate, dp_air).
     * plate_h_spacing_ratio / air_h_spacing_ratio: h = ratio * spacing_ref (default 1.15).
     * Shrink plate ratio (e.g. 0.5) to mimic R3 plate→air neighbor collapse.
     */
    AphiSlabAirContactCase(const AphiSlabAirSandwichLayout &layout_in, Real dp_plate_in, Real dp_air_in, int ac,
                           char *av[], Real plate_h_ratio_in = 1.15, Real air_h_ratio_in = 1.15)
        : layout(layout_in), dp_ref(std::min(dp_plate_in, dp_air_in)), dp_plate(dp_plate_in), dp_air(dp_air_in),
          plate_h_spacing_ratio(plate_h_ratio_in), air_h_spacing_ratio(air_h_ratio_in),
          sph_system(BoundingBoxd(Vecd(-3.0 * dp_ref, -3.0 * dp_ref, layout.domain_zmin() - 3.0 * dp_ref),
                                  Vecd(layout.domain_xmax() + 3.0 * dp_ref, layout.domain_ymax() + 3.0 * dp_ref,
                                       layout.domain_zmax() + 3.0 * dp_ref)),
                     dp_ref),
          air_lo_body(sph_system, makeShared<AphiTeam7RegionBoxShape>("AirLoBody", layout.air_lo)),
          plate_body(sph_system, makeShared<AphiTeam7RegionBoxShape>("PlateBody", layout.plate)),
          air_hi_body(sph_system, makeShared<AphiTeam7RegionBoxShape>("AirHiBody", layout.air_hi))
    {
        if (ac > 0)
        {
            sph_system.handleCommandlineOptions(ac, av);
        }
        const Real ref_plate = dp_ref / (dp_plate + TinyReal);
        const Real ref_air = dp_ref / (dp_air + TinyReal);
        auto setup_body = [](SolidBody &body, Real h_spacing_ratio, Real refinement_to_global) {
            body.defineAdaptation<SPHAdaptation>(h_spacing_ratio, refinement_to_global);
            body.defineMatterMaterial<Solid>();
            body.defineBodyLevelSetShape();
            body.generateParticles<BaseParticles, Lattice>();
        };
        setup_body(air_lo_body, air_h_spacing_ratio, ref_air);
        setup_body(plate_body, plate_h_spacing_ratio, ref_plate);
        setup_body(air_hi_body, air_h_spacing_ratio, ref_air);
        air_lo_inner_ck = makeUnique<Inner<>>(air_lo_body);
        plate_inner_ck = makeUnique<Inner<>>(plate_body);
        air_hi_inner_ck = makeUnique<Inner<>>(air_hi_body);
        air_lo_contact_ck = makeUnique<Contact<>>(air_lo_body, StdVec<RealBody *>{&plate_body});
        plate_contact_ck = makeUnique<Contact<>>(plate_body, StdVec<RealBody *>{&air_lo_body, &air_hi_body});
        air_hi_contact_ck = makeUnique<Contact<>>(air_hi_body, StdVec<RealBody *>{&plate_body});
        sph_system.initializeSystemCellLinkedLists();
        sph_system.initializeSystemConfigurations();
    }

    Inner<> &air_lo_inner() { return *air_lo_inner_ck; }
    Inner<> &plate_inner() { return *plate_inner_ck; }
    Inner<> &air_hi_inner() { return *air_hi_inner_ck; }
    Contact<> &air_lo_contact() { return *air_lo_contact_ck; }
    Contact<> &plate_contact() { return *plate_contact_ck; }
    Contact<> &air_hi_contact() { return *air_hi_contact_ck; }

    void updateRelations()
    {
        UpdateCellLinkedList<MainExecutionPolicy, RealBody> update_air_lo(air_lo_body);
        UpdateCellLinkedList<MainExecutionPolicy, RealBody> update_plate(plate_body);
        UpdateCellLinkedList<MainExecutionPolicy, RealBody> update_air_hi(air_hi_body);
        UpdateRelation<MainExecutionPolicy, Inner<>> update_air_lo_inner(air_lo_inner());
        UpdateRelation<MainExecutionPolicy, Inner<>> update_plate_inner(plate_inner());
        UpdateRelation<MainExecutionPolicy, Inner<>> update_air_hi_inner(air_hi_inner());
        UpdateRelation<MainExecutionPolicy, Contact<>> update_air_lo_contact(air_lo_contact());
        UpdateRelation<MainExecutionPolicy, Contact<>> update_plate_contact(plate_contact());
        UpdateRelation<MainExecutionPolicy, Contact<>> update_air_hi_contact(air_hi_contact());
        update_air_lo.exec();
        update_plate.exec();
        update_air_hi.exec();
        update_air_lo_inner.exec();
        update_plate_inner.exec();
        update_air_hi_inner.exec();
        update_air_lo_contact.exec();
        update_plate_contact.exec();
        update_air_hi_contact.exec();
    }
};

inline StdVec<AphiMultiBodyContactEntry> buildSlabAirMultiBodyEntries(AphiSlabAirContactCase &case_setup)
{
    return StdVec<AphiMultiBodyContactEntry>{
        AphiMultiBodyContactEntry{case_setup.air_lo_body, &case_setup.air_lo_contact(), &case_setup.air_lo_inner()},
        AphiMultiBodyContactEntry{case_setup.plate_body, &case_setup.plate_contact(), &case_setup.plate_inner()},
        AphiMultiBodyContactEntry{case_setup.air_hi_body, &case_setup.air_hi_contact(), &case_setup.air_hi_inner()}};
}

inline void setupSlabAirBodyMmsFields(SPHBody &body, const AphiVariableNames &names, Real sigma, Real nu,
                                      AphiDivFreeValidationFieldKind field_kind)
{
    StateDynamics<MainExecutionPolicy, InitializeAphiVariablesCK> initialize(body, sigma, nu, names);
    StateDynamics<MainExecutionPolicy, SetAphiMaterialPropertiesCK> set_material(body, sigma, nu, names.material);
    StateDynamics<MainExecutionPolicy, AssignConstantMaterialSigmaCK> assign_sigma(body, sigma, names.material);
    StateDynamics<MainExecutionPolicy, AssignDivFreeValidationAphiFieldCK> assign_exact(body, names.solution,
                                                                                        field_kind);
    initialize.exec();
    set_material.exec();
    assign_sigma.exec();
    assign_exact.exec();
}

inline void setupSlabAirEqualMaterialMmsFields(AphiSlabAirContactCase &case_setup, const AphiVariableNames &names,
                                               Real sigma, Real nu, AphiDivFreeValidationFieldKind field_kind)
{
    setupSlabAirBodyMmsFields(case_setup.air_lo_body, names, sigma, nu, field_kind);
    setupSlabAirBodyMmsFields(case_setup.plate_body, names, sigma, nu, field_kind);
    setupSlabAirBodyMmsFields(case_setup.air_hi_body, names, sigma, nu, field_kind);
}

/** Discrete MMS with σ jump: same injected A field, heterogeneous material on plate vs air. */
inline void setupSlabAirSigmaSplitMmsFields(AphiSlabAirContactCase &case_setup, const AphiVariableNames &names,
                                            Real sigma_plate, Real sigma_air, Real nu,
                                            AphiDivFreeValidationFieldKind field_kind)
{
    setupSlabAirBodyMmsFields(case_setup.air_lo_body, names, sigma_air, nu, field_kind);
    setupSlabAirBodyMmsFields(case_setup.plate_body, names, sigma_plate, nu, field_kind);
    setupSlabAirBodyMmsFields(case_setup.air_hi_body, names, sigma_air, nu, field_kind);
}

struct AphiSlabAirContactCensus
{
    AphiTeam7ContactNeighborCensus plate_to_air_lo;
    AphiTeam7ContactNeighborCensus plate_to_air_hi;
    AphiTeam7ContactNeighborCensus air_lo_to_plate;
    AphiTeam7ContactNeighborCensus air_hi_to_plate;
};

template <typename ContactRelationType>
inline AphiTeam7ContactNeighborCensus censusContactNeighborsFromOffsetIndex(
    ContactRelationType &contact, size_t contact_index, const std::string &label)
{
    AphiTeam7ContactNeighborCensus census;
    census.label = label;
    BaseParticles &particles = contact.getSPHBody().getBaseParticles();
    const size_t n = particles.TotalRealParticles();
    auto *dv_offset = contact.dvParticleOffset(contact_index);
    syncRelationVariableToHost(dv_offset);
    const UnsignedInt *offset = dv_offset->Data();

    UnsignedInt sum_all = 0;
    UnsignedInt sum_nonzero = 0;
    census.neighbor_min_all = std::numeric_limits<UnsignedInt>::max();
    census.neighbor_min_nonzero = std::numeric_limits<UnsignedInt>::max();
    for (size_t i = 0; i != n; ++i)
    {
        ++census.source_particles;
        const UnsignedInt count = offset[i + 1] - offset[i];
        sum_all += count;
        census.neighbor_min_all = std::min(census.neighbor_min_all, count);
        census.neighbor_max_all = std::max(census.neighbor_max_all, count);
        if (count == 0)
        {
            ++census.zero_neighbors;
        }
        else
        {
            ++census.with_neighbors;
            sum_nonzero += count;
            census.neighbor_min_nonzero = std::min(census.neighbor_min_nonzero, count);
            census.neighbor_max_nonzero = std::max(census.neighbor_max_nonzero, count);
        }
    }
    if (census.source_particles == 0)
    {
        census.neighbor_min_all = 0;
        census.neighbor_min_nonzero = 0;
        return census;
    }
    if (census.with_neighbors == 0)
    {
        census.neighbor_min_nonzero = 0;
    }
    census.neighbor_mean_all = static_cast<Real>(sum_all) / static_cast<Real>(census.source_particles);
    census.neighbor_mean_nonzero =
        census.with_neighbors > 0 ? static_cast<Real>(sum_nonzero) / static_cast<Real>(census.with_neighbors)
                                  : 0.0;
    return census;
}

inline AphiSlabAirContactCensus censusSlabAirContacts(AphiSlabAirContactCase &case_setup)
{
    AphiSlabAirContactCensus census;
    // plate Contact bodies: [0]=air_lo, [1]=air_hi
    census.plate_to_air_lo =
        censusContactNeighborsFromOffsetIndex(case_setup.plate_contact(), 0, "plate_to_air_lo");
    census.plate_to_air_hi =
        censusContactNeighborsFromOffsetIndex(case_setup.plate_contact(), 1, "plate_to_air_hi");
    census.air_lo_to_plate = censusContactNeighborsFromOffset(case_setup.air_lo_contact(), "air_lo_to_plate");
    census.air_hi_to_plate = censusContactNeighborsFromOffset(case_setup.air_hi_contact(), "air_hi_to_plate");
    return census;
}

struct AphiSlabAirEqualMmsMetrics
{
    AphiMatrixFreeSolverResult solver_result;
    Real global_true_rel = 0.0;
    Real air_lo_continuous = 0.0;
    Real plate_continuous = 0.0;
    Real air_hi_continuous = 0.0;
    Real max_continuous = 0.0;
    AphiSlabAirContactCensus census;
    size_t air_lo_particles = 0;
    size_t plate_particles = 0;
    size_t air_hi_particles = 0;
};

inline Real slabAirGlobalTrueRelativeResidual(AphiSlabAirContactCase &case_setup, const AphiVariableNames &names)
{
    Real sum_squared = 0.0;
    Real rhs_sum_squared = 0.0;
    for (auto *body_ptr : {&case_setup.air_lo_body, &case_setup.plate_body, &case_setup.air_hi_body})
    {
        BaseParticles &particles = body_ptr->getBaseParticles();
        const size_t n = particles.TotalRealParticles();
        sum_squared += std::pow(hostBlockNorm(particles, names.true_residual, n), 2);
        rhs_sum_squared += std::pow(hostBlockNorm(particles, names.rhs, n), 2);
    }
    return std::sqrt(sum_squared) / (std::sqrt(rhs_sum_squared) + TinyReal);
}

inline void computeSlabAirTrueResiduals(AphiSlabAirContactCase &case_setup, const AphiVariableNames &names,
                                        const AphiLhsAssemblyOptions &options)
{
    AphiApplyContactDynamicsBundle<MainExecutionPolicy> apply_air_lo(
        case_setup.air_lo_body, case_setup.air_lo_inner(), case_setup.air_lo_contact(), names.solution, names.lhs,
        names.material, options.omega, options);
    AphiApplyContactDynamicsBundle<MainExecutionPolicy> apply_plate(
        case_setup.plate_body, case_setup.plate_inner(), case_setup.plate_contact(), names.solution, names.lhs,
        names.material, options.omega, options);
    AphiApplyContactDynamicsBundle<MainExecutionPolicy> apply_air_hi(
        case_setup.air_hi_body, case_setup.air_hi_inner(), case_setup.air_hi_contact(), names.solution, names.lhs,
        names.material, options.omega, options);
    StateDynamics<MainExecutionPolicy, AphiComputeBlockResidualCK> resid_air_lo(
        case_setup.air_lo_body, names.true_residual, names.rhs, names.lhs);
    StateDynamics<MainExecutionPolicy, AphiComputeBlockResidualCK> resid_plate(
        case_setup.plate_body, names.true_residual, names.rhs, names.lhs);
    StateDynamics<MainExecutionPolicy, AphiComputeBlockResidualCK> resid_air_hi(
        case_setup.air_hi_body, names.true_residual, names.rhs, names.lhs);
    apply_air_lo.exec();
    apply_plate.exec();
    apply_air_hi.exec();
    resid_air_lo.exec();
    resid_plate.exec();
    resid_air_hi.exec();
}

inline AphiSlabAirEqualMmsMetrics runSlabAirEqualMaterialContactMms(
    AphiSlabAirContactCase &case_setup, const AphiVariableNames &names, const AphiLhsAssemblyOptions &options,
    const AphiMatrixFreeSolverOptions &solver_options, Real core_shell)
{
    AphiSlabAirEqualMmsMetrics metrics;
    metrics.air_lo_particles = case_setup.air_lo_body.getBaseParticles().TotalRealParticles();
    metrics.plate_particles = case_setup.plate_body.getBaseParticles().TotalRealParticles();
    metrics.air_hi_particles = case_setup.air_hi_body.getBaseParticles().TotalRealParticles();

    auto apply_and_copy = [&](SPHBody &body, Inner<> &inner, Contact<> &contact) {
        AphiApplyContactDynamicsBundle<MainExecutionPolicy> apply(body, inner, contact, names.solution, names.lhs,
                                                                  names.material, options.omega, options);
        StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> copy_ref(body, names.r_hat, names.solution);
        StateDynamics<MainExecutionPolicy, AphiCopyBlockCK> copy_rhs(body, names.rhs, names.lhs);
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_sol(body, names.solution);
        apply.exec();
        copy_ref.exec();
        copy_rhs.exec();
        zero_sol.exec();
    };
    apply_and_copy(case_setup.air_lo_body, case_setup.air_lo_inner(), case_setup.air_lo_contact());
    apply_and_copy(case_setup.plate_body, case_setup.plate_inner(), case_setup.plate_contact());
    apply_and_copy(case_setup.air_hi_body, case_setup.air_hi_inner(), case_setup.air_hi_contact());
    case_setup.updateRelations();

    const UnsignedInt restart = solver_options.gmres.restart_dimension;
    const AphiGMRESWorkspaceNames gmres_workspace = buildAphiGMRESWorkspaceNames(restart);
    RegisterAphiGMRESWorkspaceCK reg_lo(case_setup.air_lo_body, restart);
    RegisterAphiGMRESWorkspaceCK reg_plate(case_setup.plate_body, restart);
    RegisterAphiGMRESWorkspaceCK reg_hi(case_setup.air_hi_body, restart);
    (void)reg_lo;
    (void)reg_plate;
    (void)reg_hi;
    zeroGmresWorkspaceOnBody(case_setup.air_lo_body, gmres_workspace);
    zeroGmresWorkspaceOnBody(case_setup.plate_body, gmres_workspace);
    zeroGmresWorkspaceOnBody(case_setup.air_hi_body, gmres_workspace);

    const StdVec<AphiMultiBodyContactEntry> entries = buildSlabAirMultiBodyEntries(case_setup);
    AphiMultiBodyContactGMRESSolverCK<MainExecutionPolicy> solver(entries, names, gmres_workspace, options,
                                                                  solver_options.gmres);
    metrics.solver_result = toMatrixFreeSolverResult(solver.solve());
    case_setup.updateRelations();

    computeSlabAirTrueResiduals(case_setup, names, options);
    metrics.global_true_rel = slabAirGlobalTrueRelativeResidual(case_setup, names);

    const Real L = case_setup.layout.lateral;
    const Real H = case_setup.layout.lateral;
    // Use each body's own AABB extent for core mask via bodyCoreRelativeBlockError's box args.
    // Domain for continuous error: full lateral × that body's z span approximated by full stack width.
    const Real W = case_setup.layout.domain_zmax() - case_setup.layout.domain_zmin();
    metrics.air_lo_continuous =
        bodyCoreRelativeBlockError(case_setup.air_lo_body, names, L, H, W, core_shell);
    metrics.plate_continuous = bodyCoreRelativeBlockError(case_setup.plate_body, names, L, H, W, core_shell);
    metrics.air_hi_continuous =
        bodyCoreRelativeBlockError(case_setup.air_hi_body, names, L, H, W, core_shell);
    metrics.max_continuous =
        std::max({metrics.air_lo_continuous, metrics.plate_continuous, metrics.air_hi_continuous});

    metrics.census = censusSlabAirContacts(case_setup);
    return metrics;
}

inline void writeSlabAirEqualMmsSummaryCsv(const std::string &path, const AphiSlabAirEqualMmsMetrics &m, Real dp,
                                           Real sigma_plate, Real sigma_air, int passed)
{
    std::ofstream out(path);
    out << "dp,sigma_plate,sigma_air,air_lo_n,plate_n,air_hi_n,converged,outer,true_rel,max_continuous,"
           "plate_to_air_lo_nb_mean_nz,plate_to_air_hi_nb_mean_nz,air_lo_to_plate_nb_mean_nz,"
           "air_hi_to_plate_nb_mean_nz,passed\n";
    out << dp << "," << sigma_plate << "," << sigma_air << "," << m.air_lo_particles << "," << m.plate_particles << ","
        << m.air_hi_particles << "," << (m.solver_result.converged ? 1 : 0) << ","
        << m.solver_result.outer_iteration_count << "," << m.global_true_rel << "," << m.max_continuous << ","
        << m.census.plate_to_air_lo.neighbor_mean_nonzero << "," << m.census.plate_to_air_hi.neighbor_mean_nonzero
        << "," << m.census.air_lo_to_plate.neighbor_mean_nonzero << ","
        << m.census.air_hi_to_plate.neighbor_mean_nonzero << "," << passed << "\n";
}

/** Materials only (no MMS field) for source-driven BVP. */
inline void setupSlabAirSigmaSplitMaterialsOnly(AphiSlabAirContactCase &case_setup, const AphiVariableNames &names,
                                                Real sigma_plate, Real sigma_air, Real nu)
{
    auto setup_one = [&](SPHBody &body, Real sigma) {
        StateDynamics<MainExecutionPolicy, InitializeAphiVariablesCK> initialize(body, sigma, nu, names);
        StateDynamics<MainExecutionPolicy, SetAphiMaterialPropertiesCK> set_material(body, sigma, nu, names.material);
        StateDynamics<MainExecutionPolicy, AssignConstantMaterialSigmaCK> assign_sigma(body, sigma, names.material);
        initialize.exec();
        set_material.exec();
        assign_sigma.exec();
    };
    setup_one(case_setup.air_lo_body, sigma_air);
    setup_one(case_setup.plate_body, sigma_plate);
    setup_one(case_setup.air_hi_body, sigma_air);
}

struct AphiSlabAirSourceDrivenMetrics
{
    AphiMatrixFreeSolverResult solver_result;
    Real global_true_rel = 0.0;
    Real plate_joule = 0.0;
    Real air_lo_joule = 0.0;
    Real air_hi_joule = 0.0;
    AphiSlabAirContactCensus census;
    size_t air_lo_particles = 0;
    size_t plate_particles = 0;
    size_t air_hi_particles = 0;
};

inline Real hostSlabAirBodyJouleIntegral(SPHBody &body, const AphiJouleHeatingFieldNames &joule_fields)
{
    BaseParticles &particles = body.getBaseParticles();
    syncVariableToHost<Real>(particles, joule_fields.joule_heat_source);
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    const Real *q = particles.getVariableDataByName<Real>(joule_fields.joule_heat_source);
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const size_t n = particles.TotalRealParticles();
    Real sum = 0.0;
    for (size_t i = 0; i != n; ++i)
    {
        sum += vol[i] * q[i];
    }
    return sum;
}

inline void execSlabAirInnerJoule(SPHBody &body, Inner<> &inner, const AphiVariableNames &names, Real omega,
                                  const AphiJouleHeatingFieldNames &joule_fields)
{
    InteractionDynamicsCK<MainExecutionPolicy, AphiComputeScalarPhiGradientCK<Inner<>>> grad_phi(
        inner, names.solution, joule_fields);
    StateDynamics<MainExecutionPolicy, AphiComputeFrequencyElectricFieldCK> electric(body, omega, names.solution,
                                                                                     joule_fields);
    StateDynamics<MainExecutionPolicy, AphiComputeJouleHeatSourceCK> joule(body, names.material, joule_fields);
    grad_phi.exec();
    electric.exec();
    joule.exec();
}

/** Plate-face vs adjacent air A jump (geometric nearest neighbor; Contact continuity diagnostic). */
struct AphiSlabIfaceAJumpMetrics
{
    Real rel_l2_top = 0.0;
    Real rel_l2_bot = 0.0;
    Real mean_amp_ratio_top = 0.0; // |A|_plate / |A|_air
    Real mean_amp_ratio_bot = 0.0;
    Real tang_rel_l2_top = 0.0;
    size_t n_top = 0;
    size_t n_bot = 0;
    Real shell_m = 0.0;
};

inline AphiSlabIfaceAJumpMetrics measureSlabAirInterfaceAJump(AphiSlabAirContactCase &case_setup,
                                                              const AphiVariableNames &names, Real shell_m)
{
    AphiSlabIfaceAJumpMetrics m;
    m.shell_m = shell_m;
    BaseParticles &plate = case_setup.plate_body.getBaseParticles();
    BaseParticles &air_lo = case_setup.air_lo_body.getBaseParticles();
    BaseParticles &air_hi = case_setup.air_hi_body.getBaseParticles();
    syncVariableToHost<Vecd>(plate, "Position");
    syncVariableToHost<Vecd>(plate, names.solution.a_real);
    syncVariableToHost<Vecd>(plate, names.solution.a_imag);
    syncVariableToHost<Vecd>(air_lo, "Position");
    syncVariableToHost<Vecd>(air_lo, names.solution.a_real);
    syncVariableToHost<Vecd>(air_lo, names.solution.a_imag);
    syncVariableToHost<Vecd>(air_hi, "Position");
    syncVariableToHost<Vecd>(air_hi, names.solution.a_real);
    syncVariableToHost<Vecd>(air_hi, names.solution.a_imag);
    const Vecd *pp = plate.getVariableDataByName<Vecd>("Position");
    const Vecd *par = plate.getVariableDataByName<Vecd>(names.solution.a_real);
    const Vecd *pai = plate.getVariableDataByName<Vecd>(names.solution.a_imag);
    const Vecd *lop = air_lo.getVariableDataByName<Vecd>("Position");
    const Vecd *loar = air_lo.getVariableDataByName<Vecd>(names.solution.a_real);
    const Vecd *loai = air_lo.getVariableDataByName<Vecd>(names.solution.a_imag);
    const Vecd *hip = air_hi.getVariableDataByName<Vecd>("Position");
    const Vecd *hiar = air_hi.getVariableDataByName<Vecd>(names.solution.a_real);
    const Vecd *hiai = air_hi.getVariableDataByName<Vecd>(names.solution.a_imag);
    const size_t np = plate.TotalRealParticles();
    const size_t nlo = air_lo.TotalRealParticles();
    const size_t nhi = air_hi.TotalRealParticles();
    const Real zmin = case_setup.layout.plate.zmin;
    const Real zmax = case_setup.layout.plate.zmax;

    auto amp2 = [](const Vecd &ar, const Vecd &ai) {
        return ar.squaredNorm() + ai.squaredNorm();
    };
    auto tang_amp2 = [](const Vecd &ar, const Vecd &ai) {
        return ar[0] * ar[0] + ar[1] * ar[1] + ai[0] * ai[0] + ai[1] * ai[1];
    };

    auto accumulate = [&](bool top, Real &rel_acc, Real &tang_acc, Real &ratio_acc, size_t &count) {
        Real sum_d2 = 0, sum_a2 = 0, sum_td2 = 0, sum_ta2 = 0, sum_rp = 0, sum_ra = 0;
        size_t n = 0;
        for (size_t i = 0; i != np; ++i)
        {
            if (top)
            {
                if (pp[i][2] < zmax - shell_m)
                {
                    continue;
                }
            }
            else if (pp[i][2] > zmin + shell_m)
            {
                continue;
            }
            Real best_d2 = std::numeric_limits<Real>::max();
            size_t best_j = 0;
            const size_t nair = top ? nhi : nlo;
            const Vecd *ap = top ? hip : lop;
            for (size_t j = 0; j != nair; ++j)
            {
                const Real d2 = (ap[j] - pp[i]).squaredNorm();
                if (d2 < best_d2)
                {
                    best_d2 = d2;
                    best_j = j;
                }
            }
            if (best_d2 >= std::numeric_limits<Real>::max() / Real(2))
            {
                continue;
            }
            const Vecd &aar = top ? hiar[best_j] : loar[best_j];
            const Vecd &aai = top ? hiai[best_j] : loai[best_j];
            const Vecd dar = par[i] - aar;
            const Vecd dai = pai[i] - aai;
            sum_d2 += amp2(dar, dai);
            sum_a2 += amp2(aar, aai);
            sum_td2 += tang_amp2(dar, dai);
            sum_ta2 += tang_amp2(aar, aai);
            sum_rp += std::sqrt(amp2(par[i], pai[i]));
            sum_ra += std::sqrt(amp2(aar, aai));
            ++n;
        }
        if (n == 0)
        {
            return;
        }
        rel_acc = std::sqrt(sum_d2 / (sum_a2 + TinyReal));
        tang_acc = std::sqrt(sum_td2 / (sum_ta2 + TinyReal));
        ratio_acc = (sum_rp / static_cast<Real>(n)) / (sum_ra / static_cast<Real>(n) + TinyReal);
        count = n;
    };

    Real tang_bot = 0;
    accumulate(true, m.rel_l2_top, m.tang_rel_l2_top, m.mean_amp_ratio_top, m.n_top);
    accumulate(false, m.rel_l2_bot, tang_bot, m.mean_amp_ratio_bot, m.n_bot);
    (void)tang_bot;
    return m;
}

inline void writeSlabIfaceAJumpCsv(const std::string &path, const AphiSlabIfaceAJumpMetrics &m)
{
    std::ofstream out(path);
    if (!out)
    {
        return;
    }
    out << std::setprecision(10);
    out << "metric,value\n";
    out << "shell_m," << m.shell_m << "\n";
    out << "n_top," << m.n_top << "\n";
    out << "n_bot," << m.n_bot << "\n";
    out << "rel_l2_top," << m.rel_l2_top << "\n";
    out << "rel_l2_bot," << m.rel_l2_bot << "\n";
    out << "tang_rel_l2_top," << m.tang_rel_l2_top << "\n";
    out << "mean_amp_ratio_top," << m.mean_amp_ratio_top << "\n";
    out << "mean_amp_ratio_bot," << m.mean_amp_ratio_bot << "\n";
}

/**
 * Source-driven sandwich: impressed Jz in a mid-slab of air_lo (coil proxy),
 * plate σ>0 / air σ=0, coupled Contact GMRES. Not discrete MMS.
 */
inline AphiSlabAirSourceDrivenMetrics runSlabAirSourceDrivenContact(
    AphiSlabAirContactCase &case_setup, const AphiVariableNames &names, const AphiLhsAssemblyOptions &options,
    const AphiMatrixFreeSolverOptions &solver_options, Real impressed_amplitude,
    const Vecd &impressed_dir_real = Vecd(0.0, 0.0, 1.0))
{
    AphiSlabAirSourceDrivenMetrics metrics;
    metrics.air_lo_particles = case_setup.air_lo_body.getBaseParticles().TotalRealParticles();
    metrics.plate_particles = case_setup.plate_body.getBaseParticles().TotalRealParticles();
    metrics.air_hi_particles = case_setup.air_hi_body.getBaseParticles().TotalRealParticles();

    const AphiJouleHeatingFieldNames joule_fields;
    RegisterAphiJouleHeatingFieldsCK reg_lo(case_setup.air_lo_body, joule_fields);
    RegisterAphiJouleHeatingFieldsCK reg_plate(case_setup.plate_body, joule_fields);
    RegisterAphiJouleHeatingFieldsCK reg_hi(case_setup.air_hi_body, joule_fields);
    (void)reg_lo;
    (void)reg_plate;
    (void)reg_hi;

    // Impressed current over (almost) all of air_lo. Mid-half + sin-profile was too thin for
    // coarse lattices (dp~air_thickness/2 → RHS≈0, outer=0, true_rel=1).
    const benchmark::AphiBoxRegion &air_lo = case_setup.layout.air_lo;
    const Real pad = Real(0.05) * (air_lo.zmax - air_lo.zmin + TinyReal);
    const benchmark::AphiBoxRegion source_region{
        air_lo.xmin + pad, air_lo.xmax - pad, air_lo.ymin + pad, air_lo.ymax - pad,
        air_lo.zmin + pad, air_lo.zmax - pad};

    for (auto *body_ptr : {&case_setup.air_lo_body, &case_setup.plate_body, &case_setup.air_hi_body})
    {
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_rhs(*body_ptr, names.rhs);
        StateDynamics<MainExecutionPolicy, AphiZeroBlockCK> zero_sol(*body_ptr, names.solution);
        zero_rhs.exec();
        zero_sol.exec();
    }
    StateDynamics<MainExecutionPolicy, benchmark::AssignImpressedCurrentRhsCK> assign_source(
        case_setup.air_lo_body, names.rhs, source_region, impressed_dir_real, Vecd(0.0, 0.0, 0.0),
        impressed_amplitude);
    assign_source.exec();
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

    const StdVec<AphiMultiBodyContactEntry> entries = buildSlabAirMultiBodyEntries(case_setup);
    AphiMultiBodyContactGMRESSolverCK<MainExecutionPolicy> solver(entries, names, gmres_workspace, options,
                                                                  solver_options.gmres);
    metrics.solver_result = toMatrixFreeSolverResult(solver.solve());
    case_setup.updateRelations();

    computeSlabAirTrueResiduals(case_setup, names, options);
    metrics.global_true_rel = slabAirGlobalTrueRelativeResidual(case_setup, names);

    execSlabAirInnerJoule(case_setup.air_lo_body, case_setup.air_lo_inner(), names, options.omega, joule_fields);
    execSlabAirInnerJoule(case_setup.plate_body, case_setup.plate_inner(), names, options.omega, joule_fields);
    execSlabAirInnerJoule(case_setup.air_hi_body, case_setup.air_hi_inner(), names, options.omega, joule_fields);
    metrics.plate_joule = hostSlabAirBodyJouleIntegral(case_setup.plate_body, joule_fields);
    metrics.air_lo_joule = hostSlabAirBodyJouleIntegral(case_setup.air_lo_body, joule_fields);
    metrics.air_hi_joule = hostSlabAirBodyJouleIntegral(case_setup.air_hi_body, joule_fields);
    metrics.census = censusSlabAirContacts(case_setup);
    return metrics;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_SLAB_AIR_CONTACT_HELPERS_H
