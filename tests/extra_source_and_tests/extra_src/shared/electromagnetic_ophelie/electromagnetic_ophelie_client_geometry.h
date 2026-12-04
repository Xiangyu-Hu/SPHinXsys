/**
 * @file electromagnetic_ophelie_client_geometry.h
 * @brief Client cold-crucible assembly metadata (Doc software plan + Doc228/229).
 *
 * CAD STLs live in the corresponding relax case data/ folders (mm, +Y up):
 *   test_3d_ophelie_client_nc_glass_relax/data/
 *   test_3d_ophelie_client_stirring_glass_relax/data/
 * Recommended solver frame: translate crucible outer-bottom axis to origin, then
 * (x,y,z)_cad → (x, -z, y)_solver / 1000 → metres, +Z up.
 */
#ifndef ELECTROMAGNETIC_OPHELIE_CLIENT_GEOMETRY_H
#define ELECTROMAGNETIC_OPHELIE_CLIENT_GEOMETRY_H

#include "sphinxsys.h"

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

enum class OphelieClientAssemblyKind
{
    NaturalConvection = 0,
    MechanicallyStirred = 1
};

struct OphelieClientVec3
{
    Real x = 0;
    Real y = 0;
    Real z = 0;
};

struct OphelieClientAabbMm
{
    OphelieClientVec3 min_mm{};
    OphelieClientVec3 max_mm{};
};

inline OphelieClientVec3 clientCadMmToSolverM(const OphelieClientVec3 &cad_mm_translated)
{
    // (x,y,z)_cad → (x, -z, y) then mm→m
    OphelieClientVec3 s;
    s.x = cad_mm_translated.x * Real(1.0e-3);
    s.y = -cad_mm_translated.z * Real(1.0e-3);
    s.z = cad_mm_translated.y * Real(1.0e-3);
    return s;
}

struct OphelieClientCoilRingMm
{
    int index = 0;
    Real z_lo_mm = 0; // axial interval along CAD +Y (outer-bottom origin)
    Real z_hi_mm = 0;
    Real center_height_mm = 0;
    Real r_inner_mm = Real(168.5);
    Real r_outer_mm = Real(171.5);
    Real r_center_mm = Real(170);
};

inline std::array<OphelieClientCoilRingMm, 4> clientCoilRingsRelativeToOuterBottom()
{
    // Software plan §4.1; relative to crucible outer bottom = 0 on CAD vertical.
    return {{
        {1, Real(39.078), Real(119.078), Real(79.078), Real(168.5), Real(171.5), Real(170)},
        {2, Real(129.078), Real(209.078), Real(169.078), Real(168.5), Real(171.5), Real(170)},
        {3, Real(220), Real(300), Real(260), Real(168.5), Real(171.5), Real(170)},
        {4, Real(310), Real(390), Real(350), Real(168.5), Real(171.5), Real(170)},
    }};
}

struct OphelieClientPartRole
{
    const char *role = "";
    const char *relative_stl = "";
    bool enters_solver_bodies = false;
    bool probe_or_display_only = true;
};

struct OphelieClientAssemblyCatalog
{
    OphelieClientAssemblyKind kind = OphelieClientAssemblyKind::NaturalConvection;
    const char *assembly_id = "";
    const char *stl_subdir = "";
    /** Measured glass AABB in raw CAD mm (from binary STL audit 2026-11-20). */
    OphelieClientAabbMm glass_aabb_raw_mm{};
    /** Thermocouple AABB in raw CAD mm. */
    OphelieClientAabbMm thermocouple_aabb_raw_mm{};
    /** Paddle AABB in raw CAD mm; NC unused. */
    OphelieClientAabbMm paddle_aabb_raw_mm{};
    bool has_paddle = false;
    /** Historical eccentricity of paddle axis vs crucible axis in CAD X (mm). */
    Real paddle_eccentricity_x_mm = 0;
    std::vector<OphelieClientPartRole> parts;
};

inline OphelieClientAssemblyCatalog makeClientNaturalConvectionAssemblyCatalog()
{
    OphelieClientAssemblyCatalog c;
    c.kind = OphelieClientAssemblyKind::NaturalConvection;
    c.assembly_id = "client_nc_2026-11";
    c.stl_subdir =
        "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_nc_glass_relax/data";
    c.glass_aabb_raw_mm = {{Real(30.715), Real(0), Real(30.715)}, {Real(315.715), Real(250), Real(315.715)}};
    c.thermocouple_aabb_raw_mm = {{Real(166.227), Real(130), Real(166.232)},
                                  {Real(180.212), Real(400), Real(180.214)}};
    c.has_paddle = false;
    c.parts = {
        {"crucible_shell", "glass_NC.STL", false, true},
        {"coil", "coil_NC.STL", false, true},
        {"cooling_pipes", "cooling-pipes_NC.STL", false, true},
        {"thermocouple", "thermal-couple_NC.STL", false, true},
    };
    return c;
}

inline OphelieClientAssemblyCatalog makeClientStirringAssemblyCatalog()
{
    OphelieClientAssemblyCatalog c;
    c.kind = OphelieClientAssemblyKind::MechanicallyStirred;
    c.assembly_id = "client_stir_2026-11";
    c.stl_subdir =
        "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_glass_relax/data";
    c.glass_aabb_raw_mm = {{Real(32.739), Real(3.732), Real(1029)}, {Real(317.739), Real(253.732), Real(1314)}};
    c.thermocouple_aabb_raw_mm = {{Real(238.739), Real(133.732), Real(1164.506)},
                                  {Real(252.714), Real(403.732), Real(1178.494)}};
    c.paddle_aabb_raw_mm = {{Real(43.265), Real(183.732), Real(1126.661)},
                            {Real(173.213), Real(683.732), Real(1216.339)}};
    c.has_paddle = true;
    c.paddle_eccentricity_x_mm = Real(-67); // audit / plan; verify before hard-coding drive axis
    c.parts = {
        {"crucible_shell", "glass.STL", false, true},
        {"coil", "coil.STL", false, true},
        {"cooling_pipes", "cooling-pipes-1.STL", false, true},
        {"thermocouple", "thermal-couple-1.STL", false, true},
        {"stirring_paddle", "stirring paddle.STL", true, false},
    };
    return c;
}

struct OphelieClientCrucibleMetricsM
{
    Real outer_diameter_m = Real(0.285);
    Real outer_height_m = Real(0.250);
    Real inner_diameter_m = Real(0.283); // plan estimate; confirm before production
    Real inner_bottom_above_outer_m = Real(0.001);
    Real melt_radius_m = Real(0.1415); // 0.5 * inner diameter estimate
};

inline OphelieClientCrucibleMetricsM clientCrucibleMetricsFromPlan()
{
    return {};
}

/** Doc249: client NC coil placement. melt_remap = historical compress-into-fill. */
enum class OphelieClientNcCoilMode
{
    MeltRemap = 0,
    CadAbsolute = 1
};

/** Doc249: CAD ring section model. centerline = one filament per ring; axial-quadrature = N midpoints. */
enum class OphelieClientNcCoilSectionModel
{
    Centerline = 0,
    AxialQuadrature = 1
};

/**
 * Solver-frame (+Z up) parametric melt used for particle generation.
 * Fluid is NOT filled from the shell STL; shell remains display-only.
 *
 * melt_height_m default 0.230 m (Doc248: client NC fill aligned with stirring).
 */
struct OphelieClientMeltGeometryM
{
    Real melt_radius_m = Real(0.1415);
    Real melt_height_m = Real(0.230); // client NC fill = stirring fill (Doc248)
    Real inner_bottom_z_m = Real(0.001);
    Real glass_center_z_m = Real(0.001 + 0.5 * 0.230);
    Vecd glass_center = Vecd(0, 0, 0.116);
    Real glass_half_height = Real(0.115);
    Real coil_loop_radius_m = Real(0.170);
    int coil_num_loops = 4;
    Real coil_z_min_m = Real(0.079078); // overwritten by adaptClientNcCoilStackToMeltHeight
    Real coil_z_max_m = Real(0.350);
    Real coil_z_lo_frac = Real(0.15); // fraction of melt height (after adapt)
    Real coil_z_hi_frac = Real(0.92);
    OphelieClientNcCoilMode coil_mode = OphelieClientNcCoilMode::MeltRemap;
    OphelieClientNcCoilSectionModel coil_section_model = OphelieClientNcCoilSectionModel::Centerline;
    int coil_axial_samples = 1; // per CAD ring when axial-quadrature
    /** CAD absolute ring centres (always 4 when coil_centers_set). */
    std::array<Real, 4> coil_center_z_m{{Real(0.079078), Real(0.169078), Real(0.260), Real(0.350)}};
    bool coil_centers_set = false;
    /** Actual Biot filament centres (size = coil_num_loops; may be 4*N for axial quadrature). */
    StdVec<Real> coil_excitation_z_m;
    StdVec<Real> coil_excitation_current_weight; // relative; sum == number of physical rings (4)
    StdVec<int> coil_excitation_ring_index;      // 1..4
    const char *melt_height_status = "client_nc_fill_230mm_aligned_with_stir";
    const char *coil_adapt_status = "unadapted_cad_rings";
};

/**
 * Remap 4 CAD coil ring centres into the melt column when fill height changes.
 * Keeps plan radial R=170 mm; default spans [bottom+0.15 H, bottom+0.92 H] with CAD relative spacing.
 * Optional z_lo_frac/z_hi_frac (0–1 of melt height) compress the filament band — e.g. upper-wall
 * tongue toward French NC Fig.6 Q* peak (~r/R≈0.8, z/H≈0.8). ASSUMED engineering; coil STL
 * remains display-only.
 */
inline void adaptClientNcCoilStackToMeltHeight(OphelieClientMeltGeometryM &g,
                                              Real z_lo_frac = Real(0.15), Real z_hi_frac = Real(0.92))
{
    const auto rings = clientCoilRingsRelativeToOuterBottom();
    g.coil_mode = OphelieClientNcCoilMode::MeltRemap;
    g.coil_loop_radius_m = rings[0].r_center_mm * Real(1.0e-3);
    g.coil_num_loops = 4;
    g.coil_centers_set = false;
    g.coil_excitation_z_m.clear();
    g.coil_excitation_current_weight.clear();
    g.coil_excitation_ring_index.clear();
    const Real z0 = g.inner_bottom_z_m;
    const Real H = std::max(g.melt_height_m, TinyReal);
    const Real c0 = rings[0].center_height_mm * Real(1.0e-3);
    const Real c3 = rings[3].center_height_mm * Real(1.0e-3);
    Real lo = z_lo_frac;
    Real hi = z_hi_frac;
    if (!(hi > lo) || lo < Real(0) || hi > Real(1))
    {
        lo = Real(0.15);
        hi = Real(0.92);
    }
    g.coil_z_lo_frac = lo;
    g.coil_z_hi_frac = hi;
    const Real z_lo = z0 + lo * H;
    const Real z_hi = z0 + hi * H;
    const Real span = std::max(c3 - c0, TinyReal);
    auto mapz = [&](Real c_cad) {
        const Real t = (c_cad - c0) / span;
        return z_lo + t * (z_hi - z_lo);
    };
    g.coil_z_min_m = mapz(c0);
    g.coil_z_max_m = mapz(c3);
    const bool is_default =
        std::abs(lo - Real(0.15)) < Real(1.0e-9) && std::abs(hi - Real(0.92)) < Real(1.0e-9);
    g.coil_adapt_status = is_default ? "assumed_remap_cad_spacing_into_melt_band_15to92pctH"
                                     : "assumed_remap_cad_spacing_into_custom_melt_band_frac";
}

/**
 * Doc249: keep CAD absolute ring centres (and optional axial quadrature filaments).
 * Does not remap into melt height; rings above the free surface remain.
 */
inline void applyClientNcCadAbsoluteCoilCenters(
    OphelieClientMeltGeometryM &g,
    OphelieClientNcCoilSectionModel section_model = OphelieClientNcCoilSectionModel::Centerline,
    int axial_samples = 1)
{
    const auto rings = clientCoilRingsRelativeToOuterBottom();
    g.coil_mode = OphelieClientNcCoilMode::CadAbsolute;
    g.coil_section_model = section_model;
    g.coil_axial_samples = std::max(1, axial_samples);
    g.coil_loop_radius_m = rings[0].r_center_mm * Real(1.0e-3);
    g.coil_centers_set = true;
    g.coil_excitation_z_m.clear();
    g.coil_excitation_current_weight.clear();
    g.coil_excitation_ring_index.clear();
    for (size_t i = 0; i < rings.size(); ++i)
        g.coil_center_z_m[i] = rings[i].center_height_mm * Real(1.0e-3);

    const bool use_axial =
        section_model == OphelieClientNcCoilSectionModel::AxialQuadrature && g.coil_axial_samples > 1;
    if (!use_axial)
    {
        g.coil_num_loops = 4;
        for (size_t i = 0; i < rings.size(); ++i)
        {
            g.coil_excitation_z_m.push_back(g.coil_center_z_m[i]);
            g.coil_excitation_current_weight.push_back(Real(1));
            g.coil_excitation_ring_index.push_back(static_cast<int>(i + 1));
        }
        g.coil_adapt_status = "cad_absolute_rings_centerline";
    }
    else
    {
        const int N = g.coil_axial_samples;
        g.coil_num_loops = 4 * N;
        for (size_t i = 0; i < rings.size(); ++i)
        {
            const Real z_lo = rings[i].z_lo_mm * Real(1.0e-3);
            const Real z_hi = rings[i].z_hi_mm * Real(1.0e-3);
            const Real dz = (z_hi - z_lo) / static_cast<Real>(N);
            for (int j = 0; j < N; ++j)
            {
                const Real z_j = z_lo + (static_cast<Real>(j) + Real(0.5)) * dz;
                g.coil_excitation_z_m.push_back(z_j);
                g.coil_excitation_current_weight.push_back(Real(1) / static_cast<Real>(N));
                g.coil_excitation_ring_index.push_back(static_cast<int>(i + 1));
            }
        }
        g.coil_adapt_status = "cad_absolute_rings_axial_quadrature";
    }
    g.coil_z_min_m = g.coil_excitation_z_m.front();
    g.coil_z_max_m = g.coil_excitation_z_m.back();
}

inline OphelieClientMeltGeometryM makeClientNcMeltGeometryDevelopment()
{
    OphelieClientMeltGeometryM g;
    const auto m = clientCrucibleMetricsFromPlan();
    g.melt_radius_m = m.melt_radius_m;
    g.melt_height_m = Real(0.230);
    g.inner_bottom_z_m = m.inner_bottom_above_outer_m;
    g.glass_half_height = Real(0.5) * g.melt_height_m;
    g.glass_center_z_m = g.inner_bottom_z_m + g.glass_half_height;
    g.glass_center = Vecd(0, 0, g.glass_center_z_m);
    g.melt_height_status = "client_nc_fill_230mm_aligned_with_stir";
    adaptClientNcCoilStackToMeltHeight(g);
    return g;
}

/** Doc249: same melt column as development, but CAD-absolute coil centres (no melt remap). */
inline OphelieClientMeltGeometryM makeClientNcMeltGeometryCadAbsolute(
    OphelieClientNcCoilSectionModel section_model = OphelieClientNcCoilSectionModel::Centerline,
    int axial_samples = 1)
{
    OphelieClientMeltGeometryM g;
    const auto m = clientCrucibleMetricsFromPlan();
    g.melt_radius_m = m.melt_radius_m;
    g.melt_height_m = Real(0.230);
    g.inner_bottom_z_m = m.inner_bottom_above_outer_m;
    g.glass_half_height = Real(0.5) * g.melt_height_m;
    g.glass_center_z_m = g.inner_bottom_z_m + g.glass_half_height;
    g.glass_center = Vecd(0, 0, g.glass_center_z_m);
    g.melt_height_status = "client_nc_fill_230mm_aligned_with_stir";
    applyClientNcCadAbsoluteCoilCenters(g, section_model, axial_samples);
    return g;
}

/** Parametric melt cylinder (lattice / relax), matching French natural style. */
class OphelieClientNcGlassCylinderShape : public ComplexShape
{
  public:
    OphelieClientNcGlassCylinderShape(const std::string &shape_name, const OphelieClientMeltGeometryM &melt,
                                      int mesh_resolution = 20)
        : ComplexShape(shape_name)
    {
        add<TriangleMeshShapeCylinder>(Vec3d(0, 0, 1), melt.melt_radius_m, melt.glass_half_height, mesh_resolution,
                                       melt.glass_center, "ClientNcMelt");
    }
};

/** Open-top numerical wall: annular side + bottom (display shell STL is separate). */
class OphelieClientNcCrucibleWallShape : public ComplexShape
{
  public:
    OphelieClientNcCrucibleWallShape(const std::string &shape_name, const OphelieClientMeltGeometryM &melt,
                                     Real wall_thickness, int mesh_resolution = 20, Real rim_height = 0.0)
        : ComplexShape(shape_name)
    {
        const Vecd &c = melt.glass_center;
        const Real r_in = melt.melt_radius_m;
        const Real r_out = melt.melt_radius_m + wall_thickness;
        const Real half_h = melt.glass_half_height;
        const Real rim = std::max(rim_height, Real(0));
        const Vecd outer_center(c[0], c[1], c[2] + Real(0.5) * rim - Real(0.5) * wall_thickness);
        const Real outer_half_h = half_h + Real(0.5) * rim + Real(0.5) * wall_thickness;
        const Vecd inner_center(c[0], c[1], c[2] + Real(0.5) * rim);
        const Real inner_half_h = half_h + Real(0.5) * rim;
        add<TriangleMeshShapeCylinder>(Vec3d(0, 0, 1), r_out, outer_half_h, mesh_resolution, outer_center,
                                       "OuterBoundary");
        subtract<TriangleMeshShapeCylinder>(Vec3d(0, 0, 1), r_in, inner_half_h, mesh_resolution, inner_center,
                                            "InnerBoundary");
    }
};

inline BoundingBoxd clientNcDomainBounds(const OphelieClientMeltGeometryM &melt, Real boundary_width)
{
    const Real radial = std::max(melt.melt_radius_m, melt.coil_loop_radius_m) + boundary_width;
    const Real z_lo = std::min(melt.inner_bottom_z_m, melt.coil_z_min_m) - boundary_width;
    const Real z_hi = std::max(melt.inner_bottom_z_m + melt.melt_height_m, melt.coil_z_max_m) + boundary_width;
    return BoundingBoxd(Vecd(-radial, -radial, z_lo), Vecd(radial, radial, z_hi));
}

struct OphelieClientProbeDefinition
{
    const char *probe_id = "thermocouple_nominal_tip";
    /** Status: unconfirmed_sensor_location until client confirms active junction. */
    const char *status = "unconfirmed_sensor_location";
    OphelieClientVec3 cad_tip_mm_raw{};
    OphelieClientVec3 solver_m{};
    Real target_temperature_k = 0;
    const char *target_meaning = "";
};

/**
 * Nominal tip = lower end of thermocouple AABB (CAD vertical = Y).
 * NOT confirmed as the true RTD/junction location.
 */
/**
 * Doc248: engineering mid-radius virtual probe (NOT the CAD thermocouple AABB tip).
 * r = 0.5 * R_glass, depth = 0.12 m below free surface; azimuth +X (avoids client paddle
 * axis eccentricity near −X). Mark ASSUMED until client confirms theta.
 */
inline OphelieClientProbeDefinition makeClientMidradiusDepth12cmProbe(Real melt_radius_m, Real melt_bottom_z_m,
                                                                      Real melt_height_m,
                                                                      Real target_temperature_k = Real(1273.15))
{
    OphelieClientProbeDefinition p;
    p.probe_id = "client_midradius_probe";
    p.status = "engineering_assumed_midradius_depth12cm";
    const Real z_surface = melt_bottom_z_m + melt_height_m;
    const Real z_probe = z_surface - Real(0.12);
    const Real r = Real(0.5) * melt_radius_m;
    p.solver_m = {r, Real(0), z_probe};
    p.cad_tip_mm_raw = {r * Real(1.0e3), z_probe * Real(1.0e3), Real(0)};
    p.target_temperature_k = target_temperature_k;
    p.target_meaning = "Doc248 NC ~1000C / stir trend ~1400C at midradius; not a Dirichlet BC";
    return p;
}

inline OphelieClientProbeDefinition makeClientNominalThermocoupleProbe(const OphelieClientAssemblyCatalog &cat)
{
    OphelieClientProbeDefinition p;
    const auto &bb = cat.thermocouple_aabb_raw_mm;
    p.cad_tip_mm_raw = {Real(0.5) * (bb.min_mm.x + bb.max_mm.x), bb.min_mm.y,
                        Real(0.5) * (bb.min_mm.z + bb.max_mm.z)};

    // Translate so crucible outer-bottom axis → origin (horizontal mid of glass AABB, y = glass ymin).
    const auto &g = cat.glass_aabb_raw_mm;
    const OphelieClientVec3 origin_cad = {Real(0.5) * (g.min_mm.x + g.max_mm.x), g.min_mm.y,
                                          Real(0.5) * (g.min_mm.z + g.max_mm.z)};
    OphelieClientVec3 tip_t = {p.cad_tip_mm_raw.x - origin_cad.x, p.cad_tip_mm_raw.y - origin_cad.y,
                               p.cad_tip_mm_raw.z - origin_cad.z};
    p.solver_m = clientCadMmToSolverM(tip_t);

    if (cat.kind == OphelieClientAssemblyKind::NaturalConvection)
    {
        p.target_temperature_k = Real(1273.15);
        p.target_meaning = "NC thermocouple ~1000C target (not domain max / not IC)";
    }
    else
    {
        p.target_temperature_k = Real(1673.15);
        p.target_meaning = "stirring ~1400C qualitative peak trend only; time/location TBD";
    }
    return p;
}

inline bool writeClientNcMeltGeometryJson(const OphelieClientMeltGeometryM &melt, const OphelieClientProbeDefinition &probe,
                                          const std::string &path)
{
    std::ofstream out(path);
    if (!out)
        return false;
    out << std::setprecision(10);
    out << "{\n";
    out << "  \"melt_radius_m\": " << melt.melt_radius_m << ",\n";
    out << "  \"melt_height_m\": " << melt.melt_height_m << ",\n";
    out << "  \"melt_height_status\": \"" << melt.melt_height_status << "\",\n";
    out << "  \"inner_bottom_z_m\": " << melt.inner_bottom_z_m << ",\n";
    out << "  \"glass_center_m\": [" << melt.glass_center[0] << "," << melt.glass_center[1] << ","
        << melt.glass_center[2] << "],\n";
    out << "  \"coil_loop_radius_m\": " << melt.coil_loop_radius_m << ",\n";
    out << "  \"coil_num_loops\": " << melt.coil_num_loops << ",\n";
    out << "  \"coil_z_min_m\": " << melt.coil_z_min_m << ",\n";
    out << "  \"coil_z_max_m\": " << melt.coil_z_max_m << ",\n";
    out << "  \"coil_z_lo_frac\": " << melt.coil_z_lo_frac << ",\n";
    out << "  \"coil_z_hi_frac\": " << melt.coil_z_hi_frac << ",\n";
    out << "  \"coil_adapt_status\": \"" << melt.coil_adapt_status << "\",\n";
    out << "  \"probe_id\": \"" << probe.probe_id << "\",\n";
    out << "  \"probe_status\": \"" << probe.status << "\",\n";
    out << "  \"probe_solver_m\": [" << probe.solver_m.x << "," << probe.solver_m.y << "," << probe.solver_m.z
        << "],\n";
    out << "  \"probe_target_k\": " << probe.target_temperature_k << ",\n";
    out << "  \"note\": \"parametric melt; shell STL display-only; not French R=0.25 geometry\"\n";
    out << "}\n";
    return true;
}

inline bool writeClientAssemblyMetadataJson(const OphelieClientAssemblyCatalog &cat, const std::string &path)
{
    const auto probe = makeClientNominalThermocoupleProbe(cat);
    const auto rings = clientCoilRingsRelativeToOuterBottom();
    std::ofstream out(path);
    if (!out)
        return false;
    out << std::setprecision(10);
    out << "{\n";
    out << "  \"assembly_id\": \"" << cat.assembly_id << "\",\n";
    out << "  \"stl_subdir\": \"" << cat.stl_subdir << "\",\n";
    out << "  \"cad_vertical\": \"+Y\",\n";
    out << "  \"stl_unit\": \"mm\",\n";
    out << "  \"solver_up\": \"+Z\",\n";
    out << "  \"transform\": \"translate crucible outer-bottom axis to origin; (x,y,z)_cad -> (x,-z,y)/1000\",\n";
    out << "  \"has_paddle\": " << (cat.has_paddle ? "true" : "false") << ",\n";
    out << "  \"paddle_eccentricity_x_mm_historical\": " << cat.paddle_eccentricity_x_mm << ",\n";
    out << "  \"glass_aabb_raw_mm\": {"
        << "\"min\":[" << cat.glass_aabb_raw_mm.min_mm.x << "," << cat.glass_aabb_raw_mm.min_mm.y << ","
        << cat.glass_aabb_raw_mm.min_mm.z << "],"
        << "\"max\":[" << cat.glass_aabb_raw_mm.max_mm.x << "," << cat.glass_aabb_raw_mm.max_mm.y << ","
        << cat.glass_aabb_raw_mm.max_mm.z << "]},\n";
    out << "  \"probe\": {"
        << "\"id\":\"" << probe.probe_id << "\","
        << "\"status\":\"" << probe.status << "\","
        << "\"cad_tip_mm_raw\":[" << probe.cad_tip_mm_raw.x << "," << probe.cad_tip_mm_raw.y << ","
        << probe.cad_tip_mm_raw.z << "],"
        << "\"solver_m\":[" << probe.solver_m.x << "," << probe.solver_m.y << "," << probe.solver_m.z << "],"
        << "\"target_temperature_k\":" << probe.target_temperature_k << ","
        << "\"target_meaning\":\"" << probe.target_meaning << "\"},\n";
    out << "  \"coil_rings_mm_relative_outer_bottom\": [\n";
    for (size_t i = 0; i < rings.size(); ++i)
    {
        const auto &r = rings[i];
        out << "    {\"index\":" << r.index << ",\"z_lo\":" << r.z_lo_mm << ",\"z_hi\":" << r.z_hi_mm
            << ",\"center\":" << r.center_height_mm << ",\"r_center\":" << r.r_center_mm << "}"
            << (i + 1 < rings.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"parts\": [\n";
    for (size_t i = 0; i < cat.parts.size(); ++i)
    {
        const auto &p = cat.parts[i];
        out << "    {\"role\":\"" << p.role << "\",\"file\":\"" << p.relative_stl
            << "\",\"enters_solver\":" << (p.enters_solver_bodies ? "true" : "false")
            << ",\"display_or_probe_only\":" << (p.probe_or_display_only ? "true" : "false") << "}"
            << (i + 1 < cat.parts.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"notes\": ["
        << "\"cooling pipes are display-only\","
        << "\"thermocouple tip is nominal AABB lower end until client confirms\","
        << "\"coil/cooling STL may contain zero-area triangles; keep originals\""
        << "]\n";
    out << "}\n";
    return true;
}

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_CLIENT_GEOMETRY_H
