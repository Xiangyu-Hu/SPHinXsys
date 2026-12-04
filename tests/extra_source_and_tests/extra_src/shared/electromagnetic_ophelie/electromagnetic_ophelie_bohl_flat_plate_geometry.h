/**
 * @file electromagnetic_ophelie_bohl_flat_plate_geometry.h
 * @brief Bohl Re≈8 flat-plate stirred cylinder (open cup). Independent of Rushton Si1000.
 *
 * Geometry from BOHL_RE8_CURSOR_KIT metre STLs (scale=1, zero translation, +Z up).
 * Paper: D. Bohl, J. Fluids Eng. 129(6) 737–746.
 */
#ifndef ELECTROMAGNETIC_OPHELIE_BOHL_FLAT_PLATE_GEOMETRY_H
#define ELECTROMAGNETIC_OPHELIE_BOHL_FLAT_PLATE_GEOMETRY_H

#include "electromagnetic_ophelie_device_sync.h"
#include "sphinxsys.h"

#include <algorithm>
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

struct BohlFlatPlateCaseParams
{
    /** Paper / kit geometry (m). */
    Real R_inner_m = Real(0.0693);
    Real liquid_height_m = Real(0.1775);
    Real plate_half_span_m = Real(0.0299);     // single-side radius
    Real plate_thickness_m = Real(0.0014);     // 1.4 mm
    Real plate_bottom_z_m = Real(0.006);       // 6 mm clearance
    Real plate_top_z_m = Real(0.1825);         // engineering: 5 mm above free surface
    Real wall_rim_z_m = Real(0.190);
    Real wall_outer_R_m = Real(0.0741);
    Real floor_bottom_z_m = Real(-0.0048);
    Real piv_z_m = Real(0.08875);

    /** Glycerol (kit): nu given; rho assumed 1260 kg/m3 unless overridden. */
    Real rho_kg_m3 = Real(1260.0);
    Real nu_m2_s = Real(9.13e-4);
    Real freq_hz = Real(0.236); // 14.16 rpm

    Real particle_spacing_m = Real(0.0012); // fluid / wall default
    Real rotor_spacing_m = Real(0.00035);  // plate lattice
    Real gravity_g = Real(9.81);

    std::string rotor_stl = "./data/rotor_flat_plate_draft_m.stl";
    std::string fluid_stl = "./data/fluid_cavity_before_rotor_cut_m.stl";
    std::string vessel_stl = "./data/tank_open_wall_m.stl";

    int relax_steps = 200;
    int relax_vtp_every = 50;

    Real mu_Pa_s() const { return rho_kg_m3 * nu_m2_s; }
    Real omega_rad_s() const { return Real(2) * Real(3.14159265358979323846) * freq_hz; }
    Real rpm() const { return freq_hz * Real(60); }
    /** Wall velocity scale Vw = 2 π f rw (Bohl normalization). */
    Real Vw_mps() const { return omega_rad_s() * R_inner_m; }
    /** Plate tip speed U_tip = omega * plate half-span. */
    Real tip_speed_mps() const { return omega_rad_s() * plate_half_span_m; }
    /** Re = 2 π f rw² / nu ≈ 7.80 (paper labels 8). */
    Real Re_nominal() const
    {
        return omega_rad_s() * R_inner_m * R_inner_m / std::max(nu_m2_s, TinyReal);
    }
    Real period_s() const { return Real(1) / std::max(freq_hz, TinyReal); }
    Real z_free_surface_m() const { return liquid_height_m; }
    Real z_floor_face_m() const { return Real(0); }
    Vecd rotation_axis() const { return Vecd(0, 0, 1); }
    Vecd rotation_center() const { return Vecd(0, 0, 0); }

    Real resolved_rotor_adaptation_ratio() const
    {
        if (rotor_spacing_m > TinyReal)
            return std::max(particle_spacing_m / rotor_spacing_m, Real(1));
        return Real(1);
    }

    /** Rest pose: plate along +X, thickness along Y (kit STL). */
    Real plate_half_thickness_m() const { return Real(0.5) * plate_thickness_m; }

    /**
     * Fluid cutout thickness: keep paper plate on the solid, but thicken the cavity subtract
     * so fluid LevelSet/lattice at global dp can actually exclude particles (≥ ~3 fluid spacings).
     */
    Real plate_seed_thickness_m() const
    {
        const Real dp = std::max(particle_spacing_m, Real(1.0e-4));
        return std::max(plate_thickness_m, Real(3) * dp);
    }
    Real plate_seed_half_thickness_m() const { return Real(0.5) * plate_seed_thickness_m(); }
};

inline BohlFlatPlateCaseParams makeBohlRe8Params()
{
    return BohlFlatPlateCaseParams{};
}

/**
 * Fluid = closed liquid cavity STL − analytical plate brick (numerically thickened).
 * Solid rotor still uses the paper-thickness STL; cutout must be resolvable at fluid dp.
 */
class BohlFlatPlateFluidShape : public ComplexShape
{
  public:
    BohlFlatPlateFluidShape(const std::string &shape_name, const BohlFlatPlateCaseParams &c,
                            int mesh_resolution = 24)
        : ComplexShape(shape_name)
    {
        add<TriangleMeshShapeSTL>(c.fluid_stl, Vecd::Zero(), Real(1), "FluidCavity");
        // Analytical AABB cutout (rest pose: span X, thickness Y). Slightly longer than paper plate
        // so LevelSet does not leave a fluid skin at the tips.
        const Real pad = Real(0.5) * c.particle_spacing_m;
        const Real hx = c.plate_half_span_m + pad;
        const Real hy = c.plate_seed_half_thickness_m();
        const Real hz = Real(0.5) * (c.plate_top_z_m - c.plate_bottom_z_m) + pad;
        const Vecd center(0, 0, Real(0.5) * (c.plate_bottom_z_m + c.plate_top_z_m));
        const int bres = std::max(mesh_resolution, 16);
        subtract<TriangleMeshShapeBrick>(Vecd(hx, hy, hz), bres, center, "PlateCutout");
    }
};

class BohlFlatPlateRotorShape : public ComplexShape
{
  public:
    BohlFlatPlateRotorShape(const std::string &shape_name, const BohlFlatPlateCaseParams &c)
        : ComplexShape(shape_name)
    {
        add<TriangleMeshShapeSTL>(c.rotor_stl, Vecd::Zero(), Real(1), "FlatPlate");
    }
};

class BohlFlatPlateWallShape : public ComplexShape
{
  public:
    BohlFlatPlateWallShape(const std::string &shape_name, const BohlFlatPlateCaseParams &c)
        : ComplexShape(shape_name)
    {
        add<TriangleMeshShapeSTL>(c.vessel_stl, Vecd::Zero(), Real(1), "OpenTank");
    }
};

inline BoundingBoxd bohlRelaxDomainBounds(const BohlFlatPlateCaseParams &c)
{
    const Real pad = Real(8) * c.particle_spacing_m;
    TriangleMeshShapeSTL wall(c.vessel_stl, Vecd::Zero(), Real(1), "WallBounds");
    BoundingBoxd b = wall.getBounds();
    if (fs::exists(c.fluid_stl))
    {
        TriangleMeshShapeSTL fluid(c.fluid_stl, Vecd::Zero(), Real(1), "FluidBounds");
        b.lower_ = b.lower_.cwiseMin(fluid.getBounds().lower_);
        b.upper_ = b.upper_.cwiseMax(fluid.getBounds().upper_);
    }
    if (fs::exists(c.rotor_stl))
    {
        TriangleMeshShapeSTL rotor(c.rotor_stl, Vecd::Zero(), Real(1), "RotorBounds");
        b.lower_ = b.lower_.cwiseMin(rotor.getBounds().lower_);
        b.upper_ = b.upper_.cwiseMax(rotor.getBounds().upper_);
    }
    return b.expand(pad);
}

inline void hostApplyBohlHydrostaticIc(BaseParticles &glass, Real rho0, Real c0, Real gravity_g, Real z_fs)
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

inline void hostZeroFluidVelocity(BaseParticles &glass)
{
    syncVariableToHost<Vecd>(glass, "Velocity");
    Vecd *vel = glass.getVariableDataByName<Vecd>("Velocity");
    const size_t n = glass.TotalRealParticles();
    for (size_t i = 0; i < n; ++i)
        vel[i] = Vecd::Zero();
    syncVariableToDevice<Vecd>(glass, "Velocity");
}

/** Kit point queries + plate AABB occupancy (rest pose). */
inline void bohlPrintGeometryAudit(const BohlFlatPlateCaseParams &c, std::ostream &os)
{
    os << std::setprecision(10);
    os << "[bohl][geom] R_inner=" << c.R_inner_m << " z_fs=" << c.z_free_surface_m()
       << " z_rim=" << c.wall_rim_z_m << " piv_z=" << c.piv_z_m
       << " plate_span=±" << c.plate_half_span_m << " plate_th_phys=" << c.plate_thickness_m
       << " plate_th_seed=" << c.plate_seed_thickness_m()
       << " plate_z=[" << c.plate_bottom_z_m << "," << c.plate_top_z_m << "]\n";
    os << "[bohl][geom] import=scale1_zero_translation axis=+Z\n";
    os << "[bohl][geom] Re~" << c.Re_nominal() << " f_Hz=" << c.freq_hz << " omega=" << c.omega_rad_s()
       << " Vw=" << c.Vw_mps() << " U_tip=" << c.tip_speed_mps() << " rho=" << c.rho_kg_m3
       << " nu=" << c.nu_m2_s << " mu=" << c.mu_Pa_s() << " (rho assumed if not measured)\n";

    auto in_plate_aabb = [&](Real x, Real y, Real z) {
        return std::abs(x) <= c.plate_half_span_m + TinyReal &&
               std::abs(y) <= c.plate_half_thickness_m() + TinyReal && z >= c.plate_bottom_z_m - TinyReal &&
               z <= c.plate_top_z_m + TinyReal;
    };
    struct Probe
    {
        Real x, y, z;
        const char *note;
    };
    const Probe probes[] = {
        {0, 0, -0.002, "cup_floor_solid"},
        {0.071, 0, 0.10, "side_wall_solid"},
        {0, 0, 0.185, "above_fs_outside_cavity"},
        {0.02, 0, 0.08875, "plate_solid_cut_from_fluid"},
        {0.04, 0, 0.08875, "fluid_ray_outside_plate_halfspan"},
    };
    for (const Probe &p : probes)
    {
        os << "[bohl][geom] point=(" << p.x << "," << p.y << "," << p.z << ") note=" << p.note
           << " in_plate_aabb=" << (in_plate_aabb(p.x, p.y, p.z) ? 1 : 0) << "\n";
    }

    if (fs::exists(c.vessel_stl))
    {
        TriangleMeshShapeSTL wall(c.vessel_stl, Vecd::Zero(), Real(1), "AuditWall");
        const BoundingBoxd b = wall.getBounds();
        os << "[bohl][geom] wall_stl_bounds=[" << b.lower_.transpose() << "]..[" << b.upper_.transpose() << "]\n";
    }
    if (fs::exists(c.fluid_stl))
    {
        TriangleMeshShapeSTL fluid(c.fluid_stl, Vecd::Zero(), Real(1), "AuditFluid");
        const BoundingBoxd b = fluid.getBounds();
        os << "[bohl][geom] fluid_stl_bounds=[" << b.lower_.transpose() << "]..[" << b.upper_.transpose() << "]\n";
    }
    if (fs::exists(c.rotor_stl))
    {
        TriangleMeshShapeSTL rotor(c.rotor_stl, Vecd::Zero(), Real(1), "AuditRotor");
        const BoundingBoxd b = rotor.getBounds();
        os << "[bohl][geom] rotor_stl_bounds=[" << b.lower_.transpose() << "]..[" << b.upper_.transpose() << "]\n";
    }
}

/**
 * Seed gate: plate thickness layers, fluid centers not inside rest-pose plate AABB,
 * and all bodies non-empty. Returns true if pass.
 */
inline bool bohlCheckSeedCoverage(BaseParticles &wall, BaseParticles &rotor, BaseParticles *glass_opt,
                                  const BohlFlatPlateCaseParams &c, std::ostream &os)
{
    syncVariableToHost<Vecd>(rotor, "Position");
    const Vecd *rpos = rotor.getVariableDataByName<Vecd>("Position");
    const size_t nr = rotor.TotalRealParticles();
    const Real half_th = c.plate_half_thickness_m();
    int n_plate = 0;
    Real y_min = MaxReal, y_max = -MaxReal;
    for (size_t i = 0; i < nr; ++i)
    {
        const Real x = rpos[i][0], y = rpos[i][1], z = rpos[i][2];
        if (std::abs(x) <= c.plate_half_span_m + c.particle_spacing_m && z >= c.plate_bottom_z_m - c.particle_spacing_m &&
            z <= c.plate_top_z_m + c.particle_spacing_m)
        {
            ++n_plate;
            y_min = std::min(y_min, y);
            y_max = std::max(y_max, y);
        }
    }
    const Real y_span = (n_plate > 0) ? (y_max - y_min) : Real(0);
    const Real dp_rotor = std::max(c.rotor_spacing_m, TinyReal);
    const Real layers = y_span / dp_rotor;
    os << "[bohl][geom] rotor_n=" << nr << " plate_band_n=" << n_plate << " y_span=" << y_span
       << " thickness_layers~" << layers << " (want >=2.5 across " << c.plate_thickness_m << " m)\n";

    size_t n_glass_in_phys = 0;
    size_t n_glass_in_seed = 0;
    size_t n_glass = 0;
    const Real half_th_seed = c.plate_seed_half_thickness_m();
    if (glass_opt != nullptr)
    {
        syncVariableToHost<Vecd>(*glass_opt, "Position");
        const Vecd *gpos = glass_opt->getVariableDataByName<Vecd>("Position");
        n_glass = glass_opt->TotalRealParticles();
        const Real shrink = Real(0.25) * std::max(c.rotor_spacing_m, Real(0.25) * c.particle_spacing_m);
        for (size_t i = 0; i < n_glass; ++i)
        {
            const Real x = gpos[i][0], y = gpos[i][1], z = gpos[i][2];
            if (z < c.plate_bottom_z_m + shrink || z > c.plate_top_z_m - shrink)
                continue;
            if (std::abs(x) > c.plate_half_span_m - shrink)
                continue;
            if (std::abs(y) <= half_th - shrink)
                ++n_glass_in_phys;
            if (std::abs(y) <= half_th_seed - shrink)
                ++n_glass_in_seed;
        }
    }
    const size_t n_wall = wall.TotalRealParticles();
    os << "[bohl][geom] n_wall=" << n_wall << " n_glass=" << n_glass
       << " glass_in_plate_phys=" << n_glass_in_phys << " glass_in_plate_seed=" << n_glass_in_seed
       << " plate_th_seed=" << c.plate_seed_thickness_m() << "\n";

    bool ok = true;
    if (nr == 0 || n_wall == 0 || (glass_opt && n_glass == 0))
        ok = false;
    if (layers < Real(2.5))
        ok = false;
    // Gate on the numerical cutout the fluid actually subtracts.
    if (n_glass_in_seed > 50)
        ok = false;
    os << "[bohl][geom] seed_coverage_pass=" << (ok ? 1 : 0) << "\n";
    return ok;
}

/** Signed distance to rest-pose plate AABB (negative inside). */
inline Real bohlSignedDistToRestPlate(const BohlFlatPlateCaseParams &c, Real x, Real y, Real z)
{
    const Real dx = std::abs(x) - c.plate_half_span_m;
    const Real dy = std::abs(y) - c.plate_half_thickness_m();
    const Real dz = std::max(c.plate_bottom_z_m - z, z - c.plate_top_z_m);
    const Real outside = std::max({dx, dy, dz});
    if (outside > 0)
        return outside;
    return std::max({dx, dy, dz}); // all <=0 → deepest penetration (most negative-ish via max of negatives)
}

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_BOHL_FLAT_PLATE_GEOMETRY_H
