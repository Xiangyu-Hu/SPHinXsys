/**
 * @file electromagnetic_ophelie_rushton_si1000_geometry.h
 * @brief Independent Si1000 Rushton validation geometry (Hall / client CAD).
 *
 * First round: single-phase isothermal Newtonian laminar + prescribed rigid rotor.
 * NOT the Doc248 cold-crucible client stirring case.
 *
 * Client CAD kit STLs are mm +Y up (axis already at origin). Convert with
 * docs/.../geometry preprocess (mm,+Y)→(m,+Z) into *_m.stl under case data/.
 */
#ifndef ELECTROMAGNETIC_OPHELIE_RUSHTON_SI1000_GEOMETRY_H
#define ELECTROMAGNETIC_OPHELIE_RUSHTON_SI1000_GEOMETRY_H

#include "electromagnetic_ophelie_device_sync.h"
#include "sphinxsys.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

enum class RushtonGeometryVersion
{
    ClientCad = 0,  // 2026-11-30 execution 3-STL kit (CAD / COMSOL peer)
    HallNominal = 1 // Hall Table 2.1 / Rice geometry for primary acceptance
};

struct RushtonSi1000CaseParams
{
    RushtonGeometryVersion geometry_version = RushtonGeometryVersion::HallNominal;

    /** Hall / Rice nominal tank (primary accept). Client CAD overrides T/H/bottom. */
    Real T_m = Real(0.0805);
    Real H_m = Real(0.0805);
    Real D_impeller_m = Real(0.0805) / Real(3); // T/3
    Real C_clearance_m = Real(0.0805) / Real(3);
    Real baffle_thickness_m = Real(0.001); // Hall Table 2.1
    Real baffle_width_m = Real(0.0805) / Real(10);
    int n_baffles = 4;

    /** Si1000 (COMSOL tutorial values). */
    Real rho_kg_m3 = Real(972.0);
    Real mu_Pa_s = Real(1.0);
    Real rpm = Real(2400.0); // 40 rps

    Real particle_spacing_m = Real(0.0008); // default; kit A uses 0.60 mm fluid / 0.25 mm rotor
    Real melt_bottom_z_m = Real(0.0);
    /**
     * Empty air layer under the lid: liquid particles stop at H_m - freeboard_m.
     * Tank / lid stay at H_m. Default 5 mm so free surface is not jammed against the cover.
     * Set 0 to fill to the lid (old closed-cup seeding).
     */
    Real freeboard_m = Real(0.005);
    /**
     * Legacy open-cup rim pad (domain fallback only).
     */
    Real wall_rim_over_H_m = Real(0.005);

    /** Solver-metre STLs (+Z up). Client CAD kit defaults; Hall may still use parametric wall. */
    std::string rotor_stl = "./data/rotor_union_m.stl";
    std::string fluid_stl = "./data/fluid_cavity_before_rotor_cut_m.stl";
    std::string vessel_stl = "./data/tank_with_baffles_m.stl";

    int relax_steps = 200;
    int relax_vtp_every = 50;
    std::string relax_bodies = "all";
    /**
     * Absolute rotor lattice spacing. SPHAdaptation::refinement_to_global = global_dp / rotor_dp
     * (larger refinement → finer local spacing). <0 → use rotor_adaptation_ratio directly.
     */
    Real rotor_spacing_m = Real(-1);
    /** Default 4 → local spacing = global/4 (e.g. 0.8 mm → 0.2 mm on blades). */
    Real rotor_adaptation_ratio = Real(4);

    Real omega_rad_s() const
    {
        return rpm * Real(2) * Real(3.14159265358979323846) / Real(60);
    }
    Real tip_speed_mps() const
    {
        // Vtip = π N D with N in rev/s (Rice / Hall convention)
        return Real(3.14159265358979323846) * (rpm / Real(60)) * D_impeller_m;
    }
    Real Re_nominal() const
    {
        // Hall / COMSOL: Re = ρ N D² / μ  (N in rev/s) → ≈28 for Si1000 @ 40 rps
        const Real N = rpm / Real(60);
        return rho_kg_m3 * N * D_impeller_m * D_impeller_m / std::max(mu_Pa_s, TinyReal);
    }
    /** Lab azimuth of probe ray: midline between baffles at 0° and 90° → 45°. */
    Real probe_azimuth_rad() const { return Real(0.25) * Real(3.14159265358979323846); }
    /**
     * Rest-pose blade-center azimuth (rad) from client impeller STL outer verts (~52.5°).
     * φ=0 when this blade family passes the probe ray after rotation by θ.
     */
    Real blade0_rest_azimuth_rad() const { return Real(52.5) * Real(3.14159265358979323846) / Real(180); }
    Real R_inner_m() const { return Real(0.5) * T_m; }
    Real tip_radius_m() const { return Real(0.5) * D_impeller_m; }
    /** Nominal tank inner height (lid plane). */
    Real tank_height_m() const { return H_m; }
    Real tank_half_height() const { return Real(0.5) * tank_height_m(); }
    Vecd tank_center() const { return Vecd(0, 0, melt_bottom_z_m + tank_half_height()); }
    /** Seeded liquid column height (tank minus freeboard). */
    Real liquid_fill_height_m() const
    {
        const Real gap = std::max(freeboard_m, Real(0));
        const Real h = tank_height_m() - gap;
        const Real h_min = Real(4) * std::max(particle_spacing_m, Real(1.0e-4));
        return std::max(h, h_min);
    }
    Real liquid_half_height() const { return Real(0.5) * liquid_fill_height_m(); }
    Vecd liquid_center() const { return Vecd(0, 0, melt_bottom_z_m + liquid_half_height()); }
    /** Fluid-shape helpers (alias liquid column). */
    Real glass_half_height() const { return liquid_half_height(); }
    Vecd glass_center() const { return liquid_center(); }
    Vecd rotation_axis() const { return Vecd(0, 0, 1); }
    Vecd rotation_center() const { return Vecd(0, 0, melt_bottom_z_m + C_clearance_m); }

    Real resolved_rotor_adaptation_ratio() const
    {
        // Must match SPHAdaptation: spacing_ref = global_resolution / refinement_to_global.
        if (rotor_spacing_m > TinyReal)
            return std::max(particle_spacing_m / rotor_spacing_m, Real(1));
        return std::max(rotor_adaptation_ratio, Real(1));
    }

    /** Probe radii r/T and heights (Hall primary + Rice note). */
    Real probe_r_over_T[3] = {Real(0.186), Real(0.224), Real(0.261)};
    Real probe_z_hall_m() const { return melt_bottom_z_m + Real(0.373) * T_m; }
    Real probe_z_rice_m() const { return melt_bottom_z_m + C_clearance_m + T_m / Real(30); }
    /** Wet-floor elevation (CAD inner bottom / Hall tank floor). */
    Real z_floor_face_m() const { return melt_bottom_z_m; }
    /** Free-surface elevation of the seeded liquid (below lid when freeboard_m > 0). */
    Real z_free_surface_m() const { return melt_bottom_z_m + liquid_fill_height_m(); }
    /** Tank inner top / lid underside (CAD inner top / Hall cover plane). */
    Real z_lid_face_m() const { return melt_bottom_z_m + tank_height_m(); }
    bool has_air_freeboard() const { return freeboard_m > TinyReal; }
};

inline const char *rushtonGeometryVersionName(RushtonGeometryVersion v)
{
    return v == RushtonGeometryVersion::ClientCad ? "client_cad" : "hall_nominal";
}

inline RushtonSi1000CaseParams makeRushtonHallNominalParams()
{
    RushtonSi1000CaseParams p;
    p.geometry_version = RushtonGeometryVersion::HallNominal;
    // Hall still uses parametric fluid/wall; rotor STL from CAD kit for better blade fill.
    p.rotor_stl = "./data/rotor_union_m.stl";
    p.fluid_stl = "./data/fluid_cavity_before_rotor_cut_m.stl";
    p.vessel_stl = "./data/tank_with_baffles_m.stl";
    return p;
}

inline RushtonSi1000CaseParams makeRushtonClientCadParams()
{
    RushtonSi1000CaseParams p;
    p.geometry_version = RushtonGeometryVersion::ClientCad;
    // Kit: inner Ø 80.3 mm, cavity y=0.1..80.4 mm, paddle centre y≈26.833 mm → +Z metres.
    p.T_m = Real(0.0803);
    p.H_m = Real(0.0803);
    p.D_impeller_m = Real(0.026833);
    p.melt_bottom_z_m = Real(0.0001);
    p.C_clearance_m = Real(0.026833) - p.melt_bottom_z_m; // centre height above inner bottom
    // Boundary-repair plan: liquid-side baffle thickness ≈1.005 mm (not 0.805 mm plate stock).
    p.baffle_thickness_m = Real(0.001005);
    p.baffle_width_m = p.T_m / Real(10);
    p.rotor_stl = "./data/rotor_union_m.stl";
    p.fluid_stl = "./data/fluid_cavity_before_rotor_cut_m.stl";
    p.vessel_stl = "./data/tank_with_baffles_m.stl";
    p.particle_spacing_m = Real(0.0006); // kit A fluid default
    p.rotor_spacing_m = Real(0.00025);   // kit A rotor default
    return p;
}

/** Fluid domain. Client CAD: cavity STL − rotor − freeboard. Hall: cylinder − rotor − baffle bricks. */
class RushtonSi1000GlassFluidShape : public ComplexShape
{
  public:
    RushtonSi1000GlassFluidShape(const std::string &shape_name, const RushtonSi1000CaseParams &c,
                                 int mesh_resolution = 24)
        : ComplexShape(shape_name)
    {
        if (c.geometry_version == RushtonGeometryVersion::ClientCad)
        {
            add<TriangleMeshShapeSTL>(c.fluid_stl, Vecd::Zero(), Real(1), "FluidCavity");
            subtract<TriangleMeshShapeSTL>(c.rotor_stl, Vecd::Zero(), Real(1), "RotorCutout");
        }
        else
        {
            add<TriangleMeshShapeCylinder>(Vec3d(0, 0, 1), c.R_inner_m(), c.liquid_half_height(), mesh_resolution,
                                           c.liquid_center(), "RushtonMelt");
            subtract<TriangleMeshShapeSTL>(c.rotor_stl, Vecd::Zero(), Real(1), "RotorCutout");
            const Real R = c.R_inner_m();
            const Real tw = Real(0.5) * c.baffle_thickness_m;
            const Real ww = Real(0.5) * c.baffle_width_m;
            const Real hh = c.liquid_half_height();
            const Real zc = c.liquid_center()[2];
            const Real rc = R - ww;
            subtract<TriangleMeshShapeBrick>(Vecd(ww, tw, hh), 4, Vecd(rc, 0, zc), "BaffleCut0");
            subtract<TriangleMeshShapeBrick>(Vecd(tw, ww, hh), 4, Vecd(0, rc, zc), "BaffleCut1");
            subtract<TriangleMeshShapeBrick>(Vecd(ww, tw, hh), 4, Vecd(-rc, 0, zc), "BaffleCut2");
            subtract<TriangleMeshShapeBrick>(Vecd(tw, ww, hh), 4, Vecd(0, -rc, zc), "BaffleCut3");
        }
        // Clip liquid below the lid so the freeboard band has no particles.
        if (c.has_air_freeboard())
        {
            const Real z_fs = c.z_free_surface_m();
            const Real z_cut_top = c.z_lid_face_m() + Real(8) * c.particle_spacing_m;
            const Real cut_half = Real(0.5) * std::max(z_cut_top - z_fs, Real(4) * c.particle_spacing_m);
            const Real R_cut = c.R_inner_m() + Real(8) * c.particle_spacing_m;
            const Vecd cut_c(0, 0, z_fs + cut_half);
            subtract<TriangleMeshShapeBrick>(Vecd(R_cut, R_cut, cut_half), 4, cut_c, "FreeboardCut");
        }
    }
};

class RushtonSi1000RotorShape : public ComplexShape
{
  public:
    RushtonSi1000RotorShape(const std::string &shape_name, const RushtonSi1000CaseParams &c)
        : ComplexShape(shape_name)
    {
        add<TriangleMeshShapeSTL>(c.rotor_stl, Vecd::Zero(), Real(1), "Rotor");
    }
};

/**
 * Fixed wall: side cup + floor + four baffles (no lid).
 * Floor is restored by extending the outer cylinder below the melt and subtracting only the
 * liquid column (French closed-crucible pattern, top left open for a separate slip lid).
 * Thin CAD tank shell is not body-seeded.
 */
class RushtonSi1000ParametricWallShape : public ComplexShape
{
  public:
    RushtonSi1000ParametricWallShape(const std::string &shape_name, const RushtonSi1000CaseParams &c,
                                     Real wall_thickness, int mesh_resolution = 24)
        : ComplexShape(shape_name)
    {
        const Real R_in = c.R_inner_m();
        const Real R_out = R_in + wall_thickness;
        // Wall / baffles span full tank height to the lid; liquid may be shorter (freeboard).
        const Real half_h = c.tank_half_height();
        const Vecd gc = c.tank_center();
        // Outer extends only below the melt → continuous floor; top stays open for LidBoundary.
        const Vecd outer_center(0, 0, gc[2] - Real(0.5) * wall_thickness);
        const Real outer_half_h = half_h + Real(0.5) * wall_thickness;
        add<TriangleMeshShapeCylinder>(Vec3d(0, 0, 1), R_out, outer_half_h, mesh_resolution, outer_center,
                                       "OuterCup");
        subtract<TriangleMeshShapeCylinder>(Vec3d(0, 0, 1), R_in, half_h, mesh_resolution, gc, "InnerMelt");

        // Baffles for Hall and client CAD (CAD fluid STL already voids baffle volume).
        const Real tw = Real(0.5) * c.baffle_thickness_m;
        const Real ww = Real(0.5) * c.baffle_width_m;
        const Real rc = R_in - ww;
        add<TriangleMeshShapeBrick>(Vecd(ww, tw, half_h), 4, Vecd(rc, 0, gc[2]), "Baffle0");
        add<TriangleMeshShapeBrick>(Vecd(tw, ww, half_h), 4, Vecd(0, rc, gc[2]), "Baffle1");
        add<TriangleMeshShapeBrick>(Vecd(ww, tw, half_h), 4, Vecd(-rc, 0, gc[2]), "Baffle2");
        add<TriangleMeshShapeBrick>(Vecd(tw, ww, half_h), 4, Vecd(0, -rc, gc[2]), "Baffle3");
    }
};

/** Flat lid disk at liquid freeboard (COMSOL symmetry / Hall cover plane). Acoustic free-slip partner. */
class RushtonSi1000FlatLidWallShape : public ComplexShape
{
  public:
    RushtonSi1000FlatLidWallShape(const std::string &shape_name, const RushtonSi1000CaseParams &c,
                                  Real wall_thickness, int mesh_resolution = 24)
        : ComplexShape(shape_name)
    {
        const Real half_th = Real(0.5) * wall_thickness;
        const Real R_out = c.R_inner_m() + wall_thickness;
        const Vecd lid_center(0, 0, c.z_lid_face_m() + half_th);
        add<TriangleMeshShapeCylinder>(Vec3d(0, 0, 1), R_out, half_th, mesh_resolution, lid_center, "FlatLid");
    }
};

/**
 * WCSPH still-water IC (same formula as client-f0 / textbook hydrostatic):
 *   ρ = ρ0 (1 + g·depth / c0²),  p = c0² (ρ − ρ0),  depth = max(0, z_fs − z).
 * Pair with FreeSurface density + air freeboard (SPHinXsys still_water scheme).
 */
inline void hostApplyRushtonHydrostaticIc(BaseParticles &glass, Real rho0, Real c0, Real gravity_g, Real z_fs)
{
    syncVariableToHost<Vecd>(glass, "Position");
    syncVariableToHost<Real>(glass, "Density");
    syncVariableToHost<Real>(glass, "Pressure");
    const Vecd *pos = glass.getVariableDataByName<Vecd>("Position");
    Real *rho = glass.getVariableDataByName<Real>("Density");
    Real *pres = glass.getVariableDataByName<Real>("Pressure");
    const size_t n = glass.TotalRealParticles();
    const Real inv_c2 = Real(1) / (c0 * c0 + TinyReal);
    const Real c2 = c0 * c0;
    for (size_t i = 0; i < n; ++i)
    {
        const Real depth = std::max(Real(0), z_fs - pos[i][2]);
        rho[i] = rho0 * (Real(1) + gravity_g * depth * inv_c2);
        pres[i] = c2 * (rho[i] - rho0);
    }
    syncVariableToDevice<Real>(glass, "Density");
    syncVariableToDevice<Real>(glass, "Pressure");
}

inline void hostZeroRushtonFluidVelocity(BaseParticles &glass)
{
    syncVariableToHost<Vecd>(glass, "Velocity");
    Vecd *vel = glass.getVariableDataByName<Vecd>("Velocity");
    const size_t n = glass.TotalRealParticles();
    for (size_t i = 0; i < n; ++i)
        vel[i] = Vecd::Zero();
    syncVariableToDevice<Vecd>(glass, "Velocity");
}

/** Tag lid wall particles for AcousticWallFreeSlip (and optional KeepDensJump). */
inline size_t hostTagRushtonLidWallField(BaseParticles &wall_particles, Real z_lid_face, Real wall_thickness,
                                         const char *var_name)
{
    syncVariableToHost<Vecd>(wall_particles, "Position");
    syncVariableToHost<Vecd>(wall_particles, "NormalDirection");
    syncVariableToHost<Real>(wall_particles, var_name);
    const Vecd *pos = wall_particles.getVariableDataByName<Vecd>("Position");
    const Vecd *n = wall_particles.getVariableDataByName<Vecd>("NormalDirection");
    Real *f = wall_particles.getVariableDataByName<Real>(var_name);
    const size_t nn = wall_particles.TotalRealParticles();
    const Real z_cut = z_lid_face - Real(0.25) * wall_thickness;
    size_t n_lid = 0;
    for (size_t i = 0; i < nn; ++i)
    {
        const bool is_lid = (pos[i][2] > z_cut) && (std::abs(n[i][2]) > Real(0.5));
        f[i] = is_lid ? Real(1) : Real(0);
        if (is_lid)
            ++n_lid;
    }
    syncVariableToDevice<Real>(wall_particles, var_name);
    return n_lid;
}

inline BoundingBoxd rushtonRelaxDomainBounds(const RushtonSi1000CaseParams &c)
{
    const Real pad = Real(8) * c.particle_spacing_m;
    // Always anchor on rotor; fluid STL is optional for rotor-only --seed-only runs.
    TriangleMeshShapeSTL rotor(c.rotor_stl, Vecd::Zero(), Real(1), "RotorBounds");
    BoundingBoxd b = rotor.getBounds();
    if (c.geometry_version == RushtonGeometryVersion::ClientCad)
    {
        if (fs::exists(c.fluid_stl))
        {
            TriangleMeshShapeSTL fluid(c.fluid_stl, Vecd::Zero(), Real(1), "FluidBounds");
            b.lower_ = b.lower_.cwiseMin(fluid.getBounds().lower_);
            b.upper_ = b.upper_.cwiseMax(fluid.getBounds().upper_);
        }
        else
        {
            const Real R = c.R_inner_m() + Real(6) * c.particle_spacing_m;
            const Vecd gc = c.tank_center();
            const Real hh = c.tank_half_height();
            b.lower_ = b.lower_.cwiseMin(gc - Vecd(R, R, hh));
            b.upper_ = b.upper_.cwiseMax(gc + Vecd(R, R, hh));
        }
    }
    else
    {
        const Vecd gc = c.tank_center();
        const Real R = c.R_inner_m() + Real(6) * c.particle_spacing_m;
        const Real hh = c.tank_half_height();
        b.lower_ = b.lower_.cwiseMin(gc - Vecd(R, R, hh));
        b.upper_ = b.upper_.cwiseMax(gc + Vecd(R, R, hh));
    }
    // Numerical wall/lid support thickness outside the wet faces.
    const Real wall_pad = Real(6) * c.particle_spacing_m;
    b.lower_[2] = std::min(b.lower_[2], c.z_floor_face_m() - wall_pad);
    b.upper_[2] = std::max(b.upper_[2], c.z_lid_face_m() + wall_pad);
    return b.expand(pad);
}

/**
 * Kit A seed check: six-blade particle coverage + tip radius.
 * Blade family indexed by atan2(y,x) in 60° sectors from blade0 rest azimuth.
 */
inline bool writeRotorSeedCoverageReport(BaseParticles &particles, const RushtonSi1000CaseParams &c,
                                         const std::string &path)
{
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const size_t n = particles.TotalRealParticles();
    const Real tip_r = c.tip_radius_m();
    const Real z_disk = c.rotation_center()[2];
    const Real blade_half_h = Real(0.5) * tip_r / Real(5); // ~D/10 nominal blade height half-span
    Real r_max = 0;
    Real z_min = MaxReal;
    Real z_max = -MaxReal;
    std::array<int, 6> blade_all{};
    std::array<int, 6> blade_outer{}; // r > 0.7 R_tip
    std::array<int, 6> blade_disk{};  // near disk height
    int n_outer = 0;
    const Real az0 = c.blade0_rest_azimuth_rad();
    const Real pi = Real(3.14159265358979323846);
    for (size_t i = 0; i < n; ++i)
    {
        if (!std::isfinite(static_cast<double>(pos[i][0])))
            continue;
        const Real r = std::hypot(pos[i][0], pos[i][1]);
        r_max = std::max(r_max, r);
        z_min = std::min(z_min, pos[i][2]);
        z_max = std::max(z_max, pos[i][2]);
        Real az = std::atan2(pos[i][1], pos[i][0]) - az0;
        while (az < 0)
            az += Real(2) * pi;
        while (az >= Real(2) * pi)
            az -= Real(2) * pi;
        const int blade = std::min(5, static_cast<int>(az / (pi / Real(3))));
        ++blade_all[blade];
        if (r > Real(0.7) * tip_r)
        {
            ++blade_outer[blade];
            ++n_outer;
        }
        if (std::abs(pos[i][2] - z_disk) <= blade_half_h && r > Real(0.3) * tip_r)
            ++blade_disk[blade];
    }

    std::ofstream os(path);
    if (!os)
        return false;
    os << std::setprecision(10);
    os << "{\n"
       << "  \"n_rotor\": " << n << ",\n"
       << "  \"r_max_m\": " << r_max << ",\n"
       << "  \"tip_radius_expected_m\": " << tip_r << ",\n"
       << "  \"r_max_over_tip\": " << (r_max / std::max(tip_r, TinyReal)) << ",\n"
       << "  \"z_min_m\": " << z_min << ",\n"
       << "  \"z_max_m\": " << z_max << ",\n"
       << "  \"n_outer_r_gt_0p7_tip\": " << n_outer << ",\n"
       << "  \"blade_counts_all\": [";
    for (int b = 0; b < 6; ++b)
        os << blade_all[b] << (b == 5 ? "" : ", ");
    os << "],\n  \"blade_counts_outer\": [";
    for (int b = 0; b < 6; ++b)
        os << blade_outer[b] << (b == 5 ? "" : ", ");
    os << "],\n  \"blade_counts_disk_band\": [";
    for (int b = 0; b < 6; ++b)
        os << blade_disk[b] << (b == 5 ? "" : ", ");
    os << "],\n"
       << "  \"pass_r_max\": " << (r_max > Real(0.85) * tip_r ? "true" : "false") << ",\n"
       << "  \"pass_no_empty_blade_outer\": ";
    bool no_empty = true;
    for (int b = 0; b < 6; ++b)
        if (blade_outer[b] <= 0)
            no_empty = false;
    os << (no_empty ? "true" : "false") << "\n}\n";
    return true;
}

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_RUSHTON_SI1000_GEOMETRY_H
