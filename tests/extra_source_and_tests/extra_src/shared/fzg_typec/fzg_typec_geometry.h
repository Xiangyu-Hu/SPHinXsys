/**
 * @file fzg_typec_geometry.h
 * @brief FZG Type C PIV V0 geometry / oil / motion parameters (meters, import scale 1).
 *
 * Coordinate: X along box length, Y axial, Z up from inner floor. Gravity -Z.
 * Rotation axis +Y. Left gear 24T clockwise (looking from Y=0), right pinion 16T CCW.
 */
#pragma once

#include "sphinxsys.h"

#include <cmath>
#include <iostream>
#include <string>

namespace SPH
{
namespace fzg_typec
{

struct FzgTypeCParams
{
    // --- cavity / assembly (m) ---
    Real Lx = Real(0.270);
    Real Ly = Real(0.056);
    Real Lz = Real(0.180);
    Vecd gear_center = Vecd(Real(0.08925), Real(0.028), Real(0.090));   // 24T left
    Vecd pinion_center = Vecd(Real(0.18075), Real(0.028), Real(0.090)); // 16T right
    Real oil_z = Real(0.090);                                           // centerline fill
    Real piv_y = Real(0.028);                                           // V0 assumed PIV plane
    Real tip_clear_gear = Real(0.03082);                                // gear tip above floor
    Real tip_clear_pinion = Real(0.04877);

    // --- kinematics at Vt ---
    Real Vt = Real(1.10);                 // working pitch-line speed [m/s]
    Real R_pitch_gear = Real(0.0549);     // 109.8/2 mm
    Real R_pitch_pinion = Real(0.0366);   // 73.2/2 mm
    Real omega_ramp_s = Real(0.20);

    // --- oil @ 20 C ---
    Real rho_oil = Real(900.0);
    Real nu_oil = Real(6.4e-5); // m^2/s
    Real gravity_g = Real(9.81);

    // --- SPH ---
    Real particle_spacing_m = Real(0.0012);
    Real gear_refine = Real(1.0);
    Real stl_scale = Real(1.0); // meters already
    int relax_steps = 200;
    int relax_vtp_every = 50;
    Real end_time = Real(0.5);
    Real c0_factor = Real(10.0); // c0 = factor * Vt

    // --- paths (cwd typically case bin/) ---
    std::string gear_stl = "./data/gear_24T_m.stl";
    std::string pinion_stl = "./data/pinion_16T_m.stl";
    std::string housing_stl = "./data/housing_inner_cavity_m.stl";
    std::string oil_stl = "./data/oil_centerline_envelope_m.stl";
};

inline Real mu_oil(const FzgTypeCParams &p) { return p.rho_oil * p.nu_oil; }
inline Real omega_gear(const FzgTypeCParams &p) { return p.Vt / p.R_pitch_gear; }     // + about +Y
inline Real omega_pinion(const FzgTypeCParams &p) { return -p.Vt / p.R_pitch_pinion; } // -
inline Real c0(const FzgTypeCParams &p) { return p.c0_factor * p.Vt; }

inline BoundingBoxd systemDomain(const FzgTypeCParams &p)
{
    const Real bw = Real(4) * p.particle_spacing_m;
    return BoundingBoxd(Vecd(-bw, -bw, -bw), Vecd(p.Lx + bw, p.Ly + bw, p.Lz + bw));
}

inline void printGeometryAudit(const FzgTypeCParams &p, std::ostream &os)
{
    const Real og = omega_gear(p);
    const Real op = omega_pinion(p);
    os << "[fzg][geom] STL_units=m scale=" << p.stl_scale << " import=identity\n"
       << "[fzg][geom] cavity=[" << p.Lx << "," << p.Ly << "," << p.Lz << "] m "
       << "oil_z=" << p.oil_z << " gravity=-Z g=" << p.gravity_g << "\n"
       << "[fzg][geom] gear24 center=(" << p.gear_center[0] << "," << p.gear_center[1] << ","
       << p.gear_center[2] << ") pinion16=(" << p.pinion_center[0] << "," << p.pinion_center[1] << ","
       << p.pinion_center[2] << ") pitch_cd=" << (p.pinion_center[0] - p.gear_center[0]) << "\n"
       << "[fzg][geom] axis=+Y Vt=" << p.Vt << " omega_gear=" << og << " rad/s ("
       << (og * Real(60) / (Real(2) * Pi)) << " rpm) omega_pinion=" << op << " rad/s ("
       << (op * Real(60) / (Real(2) * Pi)) << " rpm) ratio=" << std::abs(op / og) << " (expect 1.5)\n"
       << "[fzg][geom] tip_wall_est gear=" << (og * Real(0.05918)) << " pinion=" << (std::abs(op) * Real(0.04123))
       << " m/s (Da/2)\n"
       << "[fzg][geom] PIV Y=" << p.piv_y << " probes X=" << p.gear_center[0] << " / " << p.pinion_center[0]
       << " Z from floor; tip_clear_gear=" << p.tip_clear_gear << " tip_clear_pinion=" << p.tip_clear_pinion
       << "\n"
       << "[fzg][oil] rho=" << p.rho_oil << " nu=" << p.nu_oil << " mu=" << mu_oil(p) << " c0=" << c0(p)
       << " dp=" << p.particle_spacing_m << "\n";
}

/** Linear ramp: ω(t), θ(t) with α=ω_target/T for t<T. */
inline void rampKinematics(Real t, Real T, Real omega_target, Real &omega, Real &theta, Real &alpha)
{
    if (T <= TinyReal)
    {
        omega = omega_target;
        theta = omega_target * t;
        alpha = Real(0);
        return;
    }
    if (t < T)
    {
        omega = omega_target * (t / T);
        theta = omega_target * t * t / (Real(2) * T);
        alpha = omega_target / T;
    }
    else
    {
        omega = omega_target;
        theta = omega_target * (t - T / Real(2));
        alpha = Real(0);
    }
}

//----------------------------------------------------------------------
// Body shapes (assembly frame; no per-part re-centering)
//----------------------------------------------------------------------
class Gear24Shape : public ComplexShape
{
  public:
    explicit Gear24Shape(const std::string &name, const FzgTypeCParams &p) : ComplexShape(name)
    {
        add<TriangleMeshShapeSTL>(p.gear_stl, Vec3d::Zero(), p.stl_scale);
    }
};

class Pinion16Shape : public ComplexShape
{
  public:
    explicit Pinion16Shape(const std::string &name, const FzgTypeCParams &p) : ComplexShape(name)
    {
        add<TriangleMeshShapeSTL>(p.pinion_stl, Vec3d::Zero(), p.stl_scale);
    }
};

/** Extrude the machined cavity then subtract it to obtain the fixed wall. */
class HousingWallShape : public ComplexShape
{
  public:
    explicit HousingWallShape(const std::string &name, const FzgTypeCParams &p) : ComplexShape(name)
    {
        const Real th = Real(4) * p.particle_spacing_m;
        add<ExtrudeShape<TriangleMeshShapeSTL>>(th, p.housing_stl, Vec3d::Zero(), p.stl_scale);
        subtract<TriangleMeshShapeSTL>(p.housing_stl, Vec3d::Zero(), p.stl_scale);
    }
};

/** Oil envelope excluding fixed supports, minus both rotors at t=0 pose. */
class OilShape : public ComplexShape
{
  public:
    explicit OilShape(const std::string &name, const FzgTypeCParams &p) : ComplexShape(name)
    {
        add<TriangleMeshShapeSTL>(p.oil_stl, Vec3d::Zero(), p.stl_scale);
        subtract<TriangleMeshShapeSTL>(p.gear_stl, Vec3d::Zero(), p.stl_scale);
        subtract<TriangleMeshShapeSTL>(p.pinion_stl, Vec3d::Zero(), p.stl_scale);
    }
};

} // namespace fzg_typec
} // namespace SPH
