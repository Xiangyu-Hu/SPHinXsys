/**
 * 2D conjugate natural-convection cavity (client CHT acceptance, plan A1/A2/A3).
 *
 * Geometry: fluid [0,Lf]×[0,H], conducting solid [Lf,Lf+δ]×[0,H].
 * Left frame: Th. Interface: no-slip + OpheliePairwiseLaplaceCK conjugate.
 * Solid outer: Tc. Top/bottom: no-slip, adiabatic (k=0).
 *
 *   --mode=a1  freeze flow, 1D series conduction (CSV kf/ks); square H=Lf
 *   --mode=a2  Ra=1e5 Pr=0.71 δ/Lf=0.2 ks/kf=5 square buoyancy smoke
 *   --mode=a3  Fig.2 geometry H/Lf=1.25 δ/Lf=0.25 ks/kf=5 (Ra/Pr provisional)
 *
 * A0 remains: test_2d_ophelie_natural_convection_validation --dvd-exact
 */
#include "electromagnetic_ophelie_boussinesq.h"
#include "electromagnetic_ophelie_laplace.h"
#include "sphinxsys.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace SPH;
using namespace SPH::electromagnetics::ophelie;
using MainExecutionPolicy = execution::MainExecutionPolicy;

namespace
{
constexpr const char *kT = "Temperature";
constexpr const char *kDT = "OphelieThermalDeltaT";
constexpr const char *kLap = "OphelieThermalLaplaceT";
constexpr const char *kCond = "OphelieThermalConductivity";

template <typename DataType>
inline void syncH(BaseParticles &p, const std::string &n)
{
#if SPHINXSYS_USE_SYCL
    p.template getVariableByName<DataType>(n)->prepareForOutput(execution::par_device);
#else
    (void)p;
    (void)n;
#endif
}
template <typename DataType>
inline void syncD(BaseParticles &p, const std::string &n)
{
#if SPHINXSYS_USE_SYCL
    p.template getVariableByName<DataType>(n)->finalizeLoadIn(execution::par_device);
#else
    (void)p;
    (void)n;
#endif
}

class ApplyThermalDtCK : public LocalDynamics
{
  public:
    ApplyThermalDtCK(SPHBody &body, Real rho, Real cp, Real t0)
        : LocalDynamics(body), factor_(-Real(1) / (rho * cp + TinyReal)), t0_(t0),
          dv_lap_(particles_->getVariableByName<Real>(kLap)),
          dv_T_(particles_->getVariableByName<Real>(kT)),
          dv_dT_(particles_->getVariableByName<Real>(kDT))
    {
    }
    class UpdateKernel
    {
      public:
        template <class EP, class Enc>
        UpdateKernel(const EP &ep, Enc &e)
            : f_(e.factor_), t0_(e.t0_), lap_(e.dv_lap_->DelegatedData(ep)), T_(e.dv_T_->DelegatedData(ep)),
              dT_(e.dv_dT_->DelegatedData(ep))
        {
        }
        void update(size_t i, Real dt)
        {
            dT_[i] += dt * f_ * lap_[i];
            T_[i] = t0_ + dT_[i];
        }
        Real f_, t0_;
        Real *lap_, *T_, *dT_;
    };
    Real factor_, t0_;
    DiscreteVariable<Real> *dv_lap_, *dv_T_, *dv_dT_;
};

void zeroVec(BaseParticles &p, const std::string &name)
{
    syncH<Vecd>(p, name);
    Vecd *v = p.getVariableDataByName<Vecd>(name);
    for (size_t i = 0; i < p.TotalRealParticles(); ++i)
        v[i] = Vecd::Zero();
    syncD<Vecd>(p, name);
}

void zeroScalar(BaseParticles &p, const std::string &name)
{
    syncH<Real>(p, name);
    Real *v = p.getVariableDataByName<Real>(name);
    for (size_t i = 0; i < p.TotalRealParticles(); ++i)
        v[i] = Real(0);
    syncD<Real>(p, name);
}

void regThermal(BaseParticles &p, Real Tinit, Real k0)
{
    p.registerStateVariable<Real>(kT, Tinit);
    p.registerStateVariable<Real>(kDT, Real(0));
    p.registerStateVariable<Real>(kLap, Real(0));
    p.registerStateVariable<Real>(kCond, k0);
    p.addEvolvingVariable<Real>(kT);
    p.addEvolvingVariable<Real>(kDT);
}

void setCondAll(BaseParticles &p, Real k0)
{
    syncH<Real>(p, kCond);
    Real *c = p.getVariableDataByName<Real>(kCond);
    for (size_t i = 0; i < p.TotalRealParticles(); ++i)
        c[i] = k0;
    syncD<Real>(p, kCond);
}

/** Frame: left Th, right (x≈Lf+δ) Tc, top/bottom adiabatic k=0. */
void setFrameThermal(BaseParticles &wall, Real Lf, Real delta, Real Th, Real Tc, Real T0, Real k_dirichlet)
{
    syncH<Vecd>(wall, "Position");
    syncH<Real>(wall, kT);
    syncH<Real>(wall, kDT);
    syncH<Real>(wall, kCond);
    Vecd *pos = wall.getVariableDataByName<Vecd>("Position");
    Real *T = wall.getVariableDataByName<Real>(kT);
    Real *dT = wall.getVariableDataByName<Real>(kDT);
    Real *cond = wall.getVariableDataByName<Real>(kCond);
    const Real eps = Real(1.0e-6) * Lf;
    const Real x_right = Lf + delta;
    for (size_t i = 0; i < wall.TotalRealParticles(); ++i)
    {
        const Real x = pos[i][0];
        Real Tbc = T0;
        Real k = Real(0);
        if (x < eps)
        {
            Tbc = Th;
            k = k_dirichlet;
        }
        else if (x > x_right - eps)
        {
            Tbc = Tc;
            k = k_dirichlet;
        }
        T[i] = Tbc;
        dT[i] = Tbc - T0;
        cond[i] = k;
    }
    syncD<Real>(wall, kT);
    syncD<Real>(wall, kDT);
    syncD<Real>(wall, kCond);
}

Real sampleScalarAt(BaseParticles &p, Real x_target, Real y_target, Real support, const std::string &var)
{
    syncH<Vecd>(p, "Position");
    syncH<Real>(p, var);
    Vecd *pos = p.getVariableDataByName<Vecd>("Position");
    Real *val = p.getVariableDataByName<Real>(var);
    Real num = 0, den = 0;
    for (size_t i = 0; i < p.TotalRealParticles(); ++i)
    {
        const Real dx = pos[i][0] - x_target;
        const Real dy = pos[i][1] - y_target;
        const Real r2 = dx * dx + dy * dy;
        if (r2 > support * support)
            continue;
        const Real w = std::exp(-r2 / (support * support + TinyReal));
        num += w * val[i];
        den += w;
    }
    return den > TinyReal ? num / den : Real(0);
}

Real sampleMidHeightT(BaseParticles &p, Real x_target, Real y_mid, Real support)
{
    return sampleScalarAt(p, x_target, y_mid, support, kT);
}

Vecd sampleVelocityAt(BaseParticles &p, Real x_target, Real y_target, Real support)
{
    syncH<Vecd>(p, "Position");
    syncH<Vecd>(p, "Velocity");
    Vecd *pos = p.getVariableDataByName<Vecd>("Position");
    Vecd *vel = p.getVariableDataByName<Vecd>("Velocity");
    Real num_u = 0, num_v = 0, den = 0;
    for (size_t i = 0; i < p.TotalRealParticles(); ++i)
    {
        const Real dx = pos[i][0] - x_target;
        const Real dy = pos[i][1] - y_target;
        const Real r2 = dx * dx + dy * dy;
        if (r2 > support * support)
            continue;
        const Real w = std::exp(-r2 / (support * support + TinyReal));
        num_u += w * vel[i][0];
        num_v += w * vel[i][1];
        den += w;
    }
    if (den <= TinyReal)
        return Vecd::Zero();
    return Vecd(num_u / den, num_v / den);
}

void writeHorizontalProfile(const std::string &path, BaseParticles &fluid, BaseParticles &solid, Real Lf,
                            Real delta, Real y_mid, Real support, int n_sample)
{
    std::ofstream os(path);
    os << "x_m,region,T_K\n" << std::setprecision(10);
    for (int i = 0; i <= n_sample; ++i)
    {
        const Real x = (Lf + delta) * Real(i) / Real(n_sample);
        if (x <= Lf)
            os << x << ",fluid," << sampleMidHeightT(fluid, x, y_mid, support) << "\n";
        else
            os << x << ",solid," << sampleMidHeightT(solid, x, y_mid, support) << "\n";
    }
}

/** Fig.2-style sections in star coords (full-domain width W=Lf+δ, height H). */
void writeFig2Sections(const std::string &u_csv, const std::string &v_csv, const std::string &theta_csv,
                       BaseParticles &fluid, BaseParticles &solid, Real Lf, Real H, Real delta, Real Th,
                       Real Tc, Real alpha_f, Real support, int n_sample)
{
    const Real W = Lf + delta;
    const Real U_H = alpha_f / (H + TinyReal);
    const Real U_Lf = alpha_f / (Lf + TinyReal);
    const Real dT = Th - Tc;
    const Real x_u = Real(0.4) * W; // inferred mid-cross-section X*=0.4
    const Real y_v = Real(0.5) * H;

    {
        std::ofstream os(u_csv);
        os << "y_star,x_star,u_mps,u_star_alpha_H,u_star_alpha_Lf\n" << std::setprecision(10);
        for (int i = 0; i <= n_sample; ++i)
        {
            const Real y_star = Real(i) / Real(n_sample);
            const Real y = y_star * H;
            const Vecd uv = sampleVelocityAt(fluid, x_u, y, support);
            os << y_star << "," << (x_u / W) << "," << uv[0] << "," << (uv[0] / (U_H + TinyReal)) << ","
               << (uv[0] / (U_Lf + TinyReal)) << "\n";
        }
    }
    {
        std::ofstream os(v_csv);
        os << "x_star,y_star,v_mps,v_star_alpha_H,v_star_alpha_Lf,region\n" << std::setprecision(10);
        for (int i = 0; i <= n_sample; ++i)
        {
            const Real x_star = Real(i) / Real(n_sample);
            const Real x = x_star * W;
            const char *region = (x <= Lf) ? "fluid" : "solid";
            Vecd uv = Vecd::Zero();
            if (x <= Lf)
                uv = sampleVelocityAt(fluid, x, y_v, support);
            os << x_star << "," << (y_v / H) << "," << uv[1] << "," << (uv[1] / (U_H + TinyReal)) << ","
               << (uv[1] / (U_Lf + TinyReal)) << "," << region << "\n";
        }
    }
    {
        std::ofstream os(theta_csv);
        os << "x_star,y_star,region,T_K,theta\n" << std::setprecision(10);
        // Fluid vertical section X*=0.4 and solid horizontal Y*=0.5 (kit sections).
        for (int i = 0; i <= n_sample; ++i)
        {
            const Real y_star = Real(i) / Real(n_sample);
            const Real y = y_star * H;
            const Real T = sampleMidHeightT(fluid, x_u, y, support);
            os << (x_u / W) << "," << y_star << ",fluid," << T << "," << ((T - Tc) / (dT + TinyReal)) << "\n";
        }
        for (int i = 0; i <= n_sample; ++i)
        {
            const Real x_star = Real(i) / Real(n_sample);
            const Real x = x_star * W;
            if (x <= Lf)
                continue;
            const Real T = sampleMidHeightT(solid, x, y_v, support);
            os << x_star << "," << (y_v / H) << ",solid," << T << "," << ((T - Tc) / (dT + TinyReal)) << "\n";
        }
    }
}

class FrameBoundary : public ComplexShape
{
  public:
    FrameBoundary(const std::string &name, Real fluid_w, Real height, Real del, Real wall_bw)
        : ComplexShape(name)
    {
        const Real W = fluid_w + del;
        add<GeometricShapeBox>(Transform(Vec2d(0.5 * W, 0.5 * height)),
                               Vec2d(0.5 * W + wall_bw, 0.5 * height + wall_bw));
        subtract<GeometricShapeBox>(Transform(Vec2d(0.5 * W, 0.5 * height)), Vec2d(0.5 * W, 0.5 * height));
    }
};
} // namespace

int main(int argc, char *argv[])
{
    // Physical fluid width (A1/A2 square side). A3 keeps same Lf, stretches H.
    Real Lf = Real(0.0386);
    Real aspect_H_over_Lf = Real(1.0); // a1/a2 square; a3 → 1.25
    Real delta_over_Lf = Real(0.20);
    const Real Th = Real(303.0);
    const Real Tc = Real(283.0);
    const Real T0 = Real(0.5) * (Th + Tc);
    const Real dT = Th - Tc;
    const Real rho0 = Real(1.204);
    const Real cp = Real(1006.0);
    const Real beta = Real(3.43e-3);
    const Real g = Real(9.81);
    Real Pr = Real(0.71);
    Real Ra = Real(1.0e5);
    Real ks_over_kf = Real(5.0);
    bool ra_pr_user_set = false;
    bool aspect_user_set = false;
    bool delta_user_set = false;
    bool ks_user_set = false;

    std::string mode = "a1";
    Real n_div = Real(80);
    Real tstar_end = Real(0.5);
    std::string out_json = "conjugate_cavity_report.json";
    std::string profile_csv = "conjugate_profile.csv";
    std::string resolved_json = "resolved_config.json";
    std::string fig2_u_csv = "fig2_u_section.csv";
    std::string fig2_v_csv = "fig2_v_section.csv";
    std::string fig2_theta_csv = "fig2_theta_section.csv";

    std::vector<char *> sph_argv;
    sph_argv.push_back(argv[0]);
    for (int i = 1; i < argc; ++i)
    {
        const std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc)
            mode = argv[++i];
        else if (a == "--n" && i + 1 < argc)
            n_div = Real(std::atof(argv[++i]));
        else if (a == "--tstar-end" && i + 1 < argc)
            tstar_end = Real(std::atof(argv[++i]));
        else if ((a == "--delta-over-L" || a == "--delta-over-Lf") && i + 1 < argc)
        {
            delta_over_Lf = Real(std::atof(argv[++i]));
            delta_user_set = true;
        }
        else if (a == "--aspect" && i + 1 < argc)
        {
            aspect_H_over_Lf = Real(std::atof(argv[++i]));
            aspect_user_set = true;
        }
        else if (a == "--ks-over-kf" && i + 1 < argc)
        {
            ks_over_kf = Real(std::atof(argv[++i]));
            ks_user_set = true;
        }
        else if (a == "--Ra" && i + 1 < argc)
        {
            Ra = Real(std::atof(argv[++i]));
            ra_pr_user_set = true;
        }
        else if (a == "--Pr" && i + 1 < argc)
        {
            Pr = Real(std::atof(argv[++i]));
            ra_pr_user_set = true;
        }
        else if (a == "--out" && i + 1 < argc)
            out_json = argv[++i];
        else if (a == "--profile-csv" && i + 1 < argc)
            profile_csv = argv[++i];
        else if (a == "--resolved-config" && i + 1 < argc)
            resolved_json = argv[++i];
        else if (a == "--fig2-u-csv" && i + 1 < argc)
            fig2_u_csv = argv[++i];
        else if (a == "--fig2-v-csv" && i + 1 < argc)
            fig2_v_csv = argv[++i];
        else if (a == "--fig2-theta-csv" && i + 1 < argc)
            fig2_theta_csv = argv[++i];
        else
            sph_argv.push_back(argv[i]);
    }
    if (mode != "a1" && mode != "a2" && mode != "a3")
    {
        std::cerr << "[cht-cavity] unknown --mode=" << mode << " (use a1|a2|a3)\n";
        return 2;
    }

    const bool freeze_flow = (mode == "a1");
    const bool fig2_geom = (mode == "a3");
    if (fig2_geom)
    {
        // Kit-inferred Fig.2 outer box; Ra/Pr stay provisional unless user overrides.
        if (!aspect_user_set)
            aspect_H_over_Lf = Real(1.25);
        if (!delta_user_set)
            delta_over_Lf = Real(0.25);
        if (!ks_user_set)
            ks_over_kf = Real(5.0);
    }

    const Real H = aspect_H_over_Lf * Lf;
    const Real delta = delta_over_Lf * Lf;
    const Real W = Lf + delta;
    // Plan §3: Ra uses L0. For a3 provisional L0 = cavity height H (=W when Fig.2 ratios).
    const Real L0 = fig2_geom ? H : Lf;

    Real kf = Real(0), ks = Real(0), nu = Real(0), alpha_f = Real(0), mu = Real(0), c0 = Real(0);
    if (freeze_flow)
    {
        // Plan §4 A1 CSV material (do not reuse for A2/A3).
        kf = Real(0.026);
        ks = Real(0.13);
        alpha_f = kf / (rho0 * cp + TinyReal);
        nu = Pr * alpha_f;
        mu = rho0 * nu;
        const Real U_char = alpha_f / L0;
        c0 = std::max({Real(10) * Real(70) * U_char, Real(20) * std::sqrt(g * L0)});
    }
    else
    {
        const Real B = g * beta * dT * L0 * L0 * L0;
        nu = std::sqrt(Pr * B / Ra);
        alpha_f = nu / Pr;
        kf = alpha_f * rho0 * cp;
        ks = ks_over_kf * kf;
        mu = rho0 * nu;
        const Real U_char = alpha_f / L0;
        const Real U_est = Real(70) * U_char;
        c0 = std::max({Real(10) * U_est, Real(20) * std::sqrt(g * L0),
                       Real(10) * std::sqrt(g * beta * dT * L0)});
    }

    const Real rho_s = rho0;
    const Real cp_s = cp;
    const Real alpha_s = ks / (rho_s * cp_s + TinyReal);
    const Real U_char = alpha_f / L0;
    const Real U_dt = Real(100) * U_char;
    const Real dp = Lf / n_div; // resolve fluid width (matches A2 n definition)
    const Real BW = Real(3) * dp;
    const Real end_time = tstar_end * L0 * L0 / alpha_f;

    const Real R_series = Lf / kf + delta / ks;
    const Real q_analytic = dT / R_series;
    const Real Ti_analytic = Th - q_analytic * Lf / kf;

    {
        std::ofstream cfg(resolved_json);
        cfg << std::setprecision(10)
            << "{\n"
            << "  \"mode\": \"" << mode << "\",\n"
            << "  \"Lf_m\": " << Lf << ",\n"
            << "  \"H_m\": " << H << ",\n"
            << "  \"W_m\": " << W << ",\n"
            << "  \"delta_m\": " << delta << ",\n"
            << "  \"delta_over_Lf\": " << delta_over_Lf << ",\n"
            << "  \"aspect_H_over_Lf\": " << aspect_H_over_Lf << ",\n"
            << "  \"L0_for_Ra_m\": " << L0 << ",\n"
            << "  \"L0_note\": \""
            << (fig2_geom ? "provisional_cavity_height_H_equals_full_width_W" : "square_side_Lf")
            << "\",\n"
            << "  \"Th_K\": " << Th << ",\n"
            << "  \"Tc_K\": " << Tc << ",\n"
            << "  \"Ra\": " << Ra << ",\n"
            << "  \"Pr\": " << Pr << ",\n"
            << "  \"Ra_Pr_status\": \""
            << (fig2_geom ? (ra_pr_user_set ? "user_override_still_unconfirmed_vs_Fig2"
                                            : "provisional_default_NOT_literature_locked")
                          : "a1_a2_internal")
            << "\",\n"
            << "  \"ks_over_kf\": " << (ks / (kf + TinyReal)) << ",\n"
            << "  \"kf\": " << kf << ",\n"
            << "  \"ks\": " << ks << ",\n"
            << "  \"nu\": " << nu << ",\n"
            << "  \"alpha_f\": " << alpha_f << ",\n"
            << "  \"alpha_s\": " << alpha_s << ",\n"
            << "  \"n\": " << n_div << ",\n"
            << "  \"dp\": " << dp << ",\n"
            << "  \"tstar_end\": " << tstar_end << ",\n"
            << "  \"end_time_s\": " << end_time << ",\n"
            << "  \"freeze_flow\": " << (freeze_flow ? 1 : 0) << ",\n"
            << "  \"fig2_geometry\": " << (fig2_geom ? 1 : 0) << ",\n"
            << "  \"same_case_acceptance_ready\": 0,\n"
            << "  \"q_analytic_Wpm2\": " << q_analytic << ",\n"
            << "  \"Ti_analytic_K\": " << Ti_analytic << "\n"
            << "}\n";
    }

    BoundingBoxd bounds(Vec2d(-BW, -BW), Vec2d(W + BW, H + BW));
    SPHSystem sph_system(bounds, dp);
    int sph_argc = static_cast<int>(sph_argv.size());
    sph_system.handleCommandlineOptions(sph_argc, sph_argv.data());

    GeometricShapeBox fluid_shape(Transform(Vec2d(0.5 * Lf, 0.5 * H)), Vec2d(0.5 * Lf, 0.5 * H), "Fluid");
    FluidBody fluid(sph_system, fluid_shape);
    fluid.defineMatterMaterial<WeaklyCompressibleFluid>(rho0, c0);
    fluid.addMaterialProperty<Viscosity>(mu);
    fluid.generateParticles<BaseParticles, Lattice>();

    GeometricShapeBox solid_shape(Transform(Vec2d(Lf + 0.5 * delta, 0.5 * H)), Vec2d(0.5 * delta, 0.5 * H),
                                  "SolidWall");
    SolidBody solid(sph_system, solid_shape);
    solid.defineMatterMaterial<Solid>();
    solid.generateParticles<BaseParticles, Lattice>();

    SolidBody wall(sph_system, makeShared<FrameBoundary>("Wall", Lf, H, delta, BW));
    wall.defineMatterMaterial<Solid>();
    wall.generateParticles<BaseParticles, Lattice>();

    Inner<> fluid_inner(fluid);
    Inner<> solid_inner(solid);
    Contact<> fluid_wall(fluid, {&wall});
    Contact<> fluid_solid(fluid, {&solid});
    Contact<> fluid_mech(fluid, {&wall, &solid});
    Contact<> solid_wall(solid, {&wall});
    Contact<> solid_fluid(solid, {&fluid});

    BaseParticles &fp = fluid.getBaseParticles();
    BaseParticles &sp = solid.getBaseParticles();
    BaseParticles &wp = wall.getBaseParticles();
    regThermal(fp, T0, kf);
    regThermal(sp, T0, ks);
    regThermal(wp, T0, Real(0));
    setCondAll(fp, kf);
    setCondAll(sp, ks);
    setFrameThermal(wp, Lf, delta, Th, Tc, T0, Real(1.0e6) * kf);
    fp.registerStateVariable<Real>("DensSumSigma0");
    fp.addEvolvingVariable<Real>("DensSumSigma0");

    std::cout << "[cht-cavity] mode=" << mode << " n=" << n_div << " dp=" << dp << " Lf=" << Lf << " H=" << H
              << " delta/Lf=" << delta_over_Lf << " n_fluid=" << fp.TotalRealParticles()
              << " n_solid=" << sp.TotalRealParticles() << " n_wall=" << wp.TotalRealParticles()
              << " solid_layers≈" << (delta / dp) << " kf=" << kf << " ks=" << ks
              << " Ti_analytic=" << Ti_analytic << " q_analytic=" << q_analytic;
    if (fig2_geom)
        std::cout << " [Fig2 geom; Ra/Pr=" << Ra << "/" << Pr << " PROVISIONAL]";
    std::cout << std::endl;

    UpdateCellLinkedList<MainExecutionPolicy, RealBody> fluid_cells(fluid);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> solid_cells(solid);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> wall_cells(wall);
    UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>> rel_mech(fluid_inner, fluid_mech);
    UpdateRelation<MainExecutionPolicy, Contact<>> rel_f_wall(fluid_wall);
    UpdateRelation<MainExecutionPolicy, Contact<>> rel_f_solid(fluid_solid);
    UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>> rel_s_wall(solid_inner, solid_wall);
    UpdateRelation<MainExecutionPolicy, Contact<>> rel_s_fluid(solid_fluid);

    StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK> wall_normal(wall);
    StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK> solid_normal(solid);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::AdvectionStepSetup> adv_setup(fluid);
    StateDynamics<MainExecutionPolicy, fluid_dynamics::UpdateParticlePosition> update_pos(fluid);

    using A1R = fluid_dynamics::AcousticStep1stHalfWithWallRiemannCK;
    using A2R = fluid_dynamics::AcousticStep2ndHalfWithWallRiemannCK;
    InteractionDynamicsCK<MainExecutionPolicy, A1R> acoustic_1st(fluid_inner, fluid_mech);
    InteractionDynamicsCK<MainExecutionPolicy, A2R> acoustic_2nd(fluid_inner, fluid_mech);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::ViscousForceWithWallCK> viscous(fluid_inner,
                                                                                               fluid_mech);
    InteractionDynamicsCK<MainExecutionPolicy, fluid_dynamics::DensitySummationCK<Inner<>, Contact<>>> density_sum(
        fluid_inner, fluid_mech);

    Gravity gravity(Vecd(0.0, -g));
    StateDynamics<MainExecutionPolicy, BoussinesqBuoyancyForceCK> boussinesq(fluid, gravity, beta, T0, kT);

    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Inner<>>> lap_f_inner(fluid_inner, kT,
                                                                                              kCond, kLap);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>> lap_f_solid(
        fluid_solid, kT, kCond, kLap, Real(0.01), /*dirichlet_ghost=*/false);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>> lap_f_wall(
        fluid_wall, kT, kCond, kLap, Real(0.01), /*dirichlet_ghost=*/true);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Inner<>>> lap_s_inner(solid_inner, kT,
                                                                                              kCond, kLap);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>> lap_s_fluid(
        solid_fluid, kT, kCond, kLap, Real(0.01), /*dirichlet_ghost=*/false);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>> lap_s_wall(
        solid_wall, kT, kCond, kLap, Real(0.01), /*dirichlet_ghost=*/true);
    StateDynamics<MainExecutionPolicy, ApplyThermalDtCK> apply_f(fluid, rho0, cp, T0);
    StateDynamics<MainExecutionPolicy, ApplyThermalDtCK> apply_s(solid, rho_s, cp_s, T0);

    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AdvectionTimeStepCK> adv_dt(fluid, U_dt);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AdvectionViscousTimeStepCK> adv_visc_dt(fluid, U_dt);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticTimeStepCK<>> ac_dt(fluid);

    wall_normal.exec();
    solid_normal.exec();
    fluid_cells.exec();
    solid_cells.exec();
    wall_cells.exec();
    rel_mech.exec();
    rel_f_wall.exec();
    rel_f_solid.exec();
    rel_s_wall.exec();
    rel_s_fluid.exec();
    setFrameThermal(wp, Lf, delta, Th, Tc, T0, Real(1.0e6) * kf);

    // Doc105 P1 hydrostatic background (needed by acoustic Riemann path).
    syncH<Real>(fp, "PerturbationMomentum");
    syncH<Real>(fp, "AcousticDensMode");
    syncH<Vecd>(fp, "ReferenceBodyAcceleration");
    syncH<Real>(fp, "BackgroundPressure");
    syncH<Vecd>(fp, "Position");
    {
        Real *pm = fp.getVariableDataByName<Real>("PerturbationMomentum");
        Real *dm = fp.getVariableDataByName<Real>("AcousticDensMode");
        Vecd *aref = fp.getVariableDataByName<Vecd>("ReferenceBodyAcceleration");
        Real *pbg = fp.getVariableDataByName<Real>("BackgroundPressure");
        Vecd *pos = fp.getVariableDataByName<Vecd>("Position");
        for (size_t i = 0; i < fp.TotalRealParticles(); ++i)
        {
            pm[i] = Real(1);
            dm[i] = Real(1);
            aref[i] = Vecd::Zero();
            pbg[i] = rho0 * g * (H - pos[i][1]);
        }
        syncD<Real>(fp, "PerturbationMomentum");
        syncD<Real>(fp, "AcousticDensMode");
        syncD<Vecd>(fp, "ReferenceBodyAcceleration");
        syncD<Real>(fp, "BackgroundPressure");
    }

    const Real dt_th_max = Real(0.1) * dp * dp / (std::max(alpha_f, alpha_s) + TinyReal);
    SingleVariable<Real> *sv_t = sph_system.getSystemVariableByName<Real>("PhysicalTime");
    const auto t_wall0 = std::chrono::steady_clock::now();
    int steps = 0;

    auto run_thermal_substeps = [&](Real physical_dt)
    {
        Real t_th = Real(0);
        size_t n_th = 0;
        while (t_th < physical_dt && n_th < 10000)
        {
            const Real dtt = std::min(dt_th_max, physical_dt - t_th);
            setFrameThermal(wp, Lf, delta, Th, Tc, T0, Real(1.0e6) * kf);
            zeroScalar(fp, kLap);
            zeroScalar(sp, kLap);
            lap_f_inner.exec();
            lap_f_solid.exec();
            lap_f_wall.exec();
            lap_s_inner.exec();
            lap_s_fluid.exec();
            lap_s_wall.exec();
            apply_f.exec(dtt);
            apply_s.exec(dtt);
            t_th += dtt;
            ++n_th;
        }
    };

    if (freeze_flow)
    {
        zeroVec(fp, "Velocity");
        zeroVec(fp, "Force");
        zeroVec(fp, "ForcePrior");
        while (sv_t->getValue() < end_time)
        {
            Real dt_th = dt_th_max;
            const Real t_left = end_time - sv_t->getValue();
            if (dt_th > t_left)
                dt_th = t_left;
            if (!(dt_th > TinyReal))
                break;
            if (steps % 20 == 0)
            {
                fluid_cells.exec();
                solid_cells.exec();
                wall_cells.exec();
                rel_f_wall.exec();
                rel_f_solid.exec();
                rel_s_wall.exec();
                rel_s_fluid.exec();
            }
            setFrameThermal(wp, Lf, delta, Th, Tc, T0, Real(1.0e6) * kf);
            zeroScalar(fp, kLap);
            zeroScalar(sp, kLap);
            lap_f_inner.exec();
            lap_f_solid.exec();
            lap_f_wall.exec();
            lap_s_inner.exec();
            lap_s_fluid.exec();
            lap_s_wall.exec();
            apply_f.exec(dt_th);
            apply_s.exec(dt_th);
            sv_t->incrementValue(dt_th);
            ++steps;
            if (steps % 500 == 0)
            {
                const Real tstar = sv_t->getValue() * alpha_f / (L0 * L0);
                const Real wall_h =
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count() / 3600.0;
                std::cout << "[cht-cavity] step=" << steps << " t*=" << tstar << " wall_h=" << wall_h << std::endl;
            }
        }
    }
    else
    {
        bool diverged = false;
        while (sv_t->getValue() < end_time && !diverged)
        {
            density_sum.exec();
            syncH<Vecd>(fp, "Position");
            syncH<Real>(fp, "BackgroundPressure");
            {
                Vecd *pos = fp.getVariableDataByName<Vecd>("Position");
                Real *pbg = fp.getVariableDataByName<Real>("BackgroundPressure");
                for (size_t i = 0; i < fp.TotalRealParticles(); ++i)
                    pbg[i] = rho0 * g * (H - pos[i][1]);
                syncD<Real>(fp, "BackgroundPressure");
            }
            adv_setup.exec();
            zeroVec(fp, "Force");
            const Real dt_adv = std::min(adv_dt.exec(), adv_visc_dt.exec());
            viscous.exec();
            boussinesq.exec();

            Real relax = Real(0);
            size_t ac_sub = 0;
            while (relax < dt_adv && ac_sub < 2000)
            {
                Real dt = ac_dt.exec();
                const Real dt_left = dt_adv - relax;
                if (dt > dt_left)
                    dt = dt_left;
                if (!(dt > TinyReal) || !std::isfinite(double(dt)))
                {
                    diverged = true;
                    break;
                }
                acoustic_1st.exec(dt);
                acoustic_2nd.exec(dt);
                boussinesq.exec();
                relax += dt;
                sv_t->incrementValue(dt);
                ++steps;
                ++ac_sub;
            }
            if (diverged)
                break;
            update_pos.exec();
            run_thermal_substeps(relax);

            fluid_cells.exec();
            solid_cells.exec();
            wall_cells.exec();
            rel_mech.exec();
            rel_f_wall.exec();
            rel_f_solid.exec();
            rel_s_wall.exec();
            rel_s_fluid.exec();

            syncH<Vecd>(fp, "Velocity");
            Vecd *vel_now = fp.getVariableDataByName<Vecd>("Velocity");
            Real um = Real(0);
            for (size_t i = 0; i < fp.TotalRealParticles(); ++i)
                um = std::max(um, vel_now[i].norm());
            const Real um_star = um / (U_char + TinyReal);
            if (!std::isfinite(double(um_star)) || um_star > Real(2000))
            {
                std::cout << "[cht-cavity] ABORT Umax*=" << um_star << std::endl;
                diverged = true;
                break;
            }
            if (steps % 200 == 0)
            {
                const Real tstar = sv_t->getValue() * alpha_f / (L0 * L0);
                std::cout << "[cht-cavity] step=" << steps << " t*=" << tstar << " Umax*=" << um_star
                          << std::endl;
            }
        }
    }

    // Fresh neighbors before contact-flux audit.
    fluid_cells.exec();
    solid_cells.exec();
    wall_cells.exec();
    rel_mech.exec();
    rel_f_wall.exec();
    rel_f_solid.exec();
    rel_s_wall.exec();
    rel_s_fluid.exec();
    setFrameThermal(wp, Lf, delta, Th, Tc, T0, Real(1.0e6) * kf);

    const Real y_mid = Real(0.5) * H;
    const Real support = Real(2) * dp;
    writeHorizontalProfile(profile_csv, fp, sp, Lf, delta, y_mid, support, 80);
    writeFig2Sections(fig2_u_csv, fig2_v_csv, fig2_theta_csv, fp, sp, Lf, H, delta, Th, Tc, alpha_f, support,
                      100);

    // Volume-weighted T RMSE vs A1 series solution (Doc209 style). Meaningful for A1;
    // for A2/A3 reported only as deviation from frozen 1D reference.
    double se = 0, sv = 0;
    auto accumErrVol = [&](BaseParticles &p, bool is_fluid)
    {
        syncH<Vecd>(p, "Position");
        syncH<Real>(p, kT);
        syncH<Real>(p, "VolumetricMeasure");
        Vecd *pos = p.getVariableDataByName<Vecd>("Position");
        Real *T = p.getVariableDataByName<Real>(kT);
        Real *Vol = p.getVariableDataByName<Real>("VolumetricMeasure");
        for (size_t i = 0; i < p.TotalRealParticles(); ++i)
        {
            const Real x = pos[i][0];
            Real Tref = T0;
            if (is_fluid)
                Tref = Th - q_analytic * x / kf;
            else
                Tref = Ti_analytic - q_analytic * (x - Lf) / ks;
            const double e = double(T[i] - Tref);
            const double w = double(Vol[i]);
            se += w * e * e;
            sv += w;
        }
    };
    accumErrVol(fp, true);
    accumErrVol(sp, false);
    const Real T_rmse_nd =
        Real(std::sqrt(se / (double(dT) * double(dT) * sv + 1e-30)));

    const Real Ti_sph = sampleMidHeightT(fp, Lf - Real(0.5) * dp, y_mid, support);
    const Real Ti_sph_s = sampleMidHeightT(sp, Lf + Real(0.5) * dp, y_mid, support);
    const Real Ti_mean = Real(0.5) * (Ti_sph + Ti_sph_s);
    const Real Ti_err = std::abs(Ti_mean - Ti_analytic) / dT;

    // ---- Contact Laplace energy flux (same convention as NC Doc77c/Doc204) ----
    auto contactPower = [&](BaseParticles &body, auto &lap_inner_dyn, auto &lap_contact_dyn) -> double
    {
        zeroScalar(body, kLap);
        lap_inner_dyn.exec();
        syncH<Real>(body, kLap);
        Real *lap = body.getVariableDataByName<Real>(kLap);
        std::vector<Real> inner_buf(body.TotalRealParticles());
        for (size_t i = 0; i < body.TotalRealParticles(); ++i)
            inner_buf[i] = lap[i];
        lap_contact_dyn.exec();
        syncH<Real>(body, kLap);
        syncH<Real>(body, "VolumetricMeasure");
        lap = body.getVariableDataByName<Real>(kLap);
        Real *Vol = body.getVariableDataByName<Real>("VolumetricMeasure");
        double Q = 0;
        for (size_t i = 0; i < body.TotalRealParticles(); ++i)
        {
            const Real lap_c = lap[i] - inner_buf[i];
            Q += -double(lap_c) * double(Vol[i]);
        }
        return Q;
    };

    const double Q_hot = contactPower(fp, lap_f_inner, lap_f_wall);
    const double Q_iface_f = contactPower(fp, lap_f_inner, lap_f_solid);
    const double Q_iface_s = contactPower(sp, lap_s_inner, lap_s_fluid);
    const double Q_cold = contactPower(sp, lap_s_inner, lap_s_wall);
    const Real A_wall = H; // 2D unit depth: vertical wall length
    const Real q_hot = Real(Q_hot / (double(A_wall) + 1e-30));
    const Real q_cold = Real((-Q_cold) / (double(A_wall) + 1e-30));
    const Real q_iface_f = Real((-Q_iface_f) / (double(A_wall) + 1e-30));
    const Real q_iface_s = Real(Q_iface_s / (double(A_wall) + 1e-30));
    const Real q_mean_ends = Real(0.5) * (q_hot + q_cold);
    const Real q_err = std::abs(q_mean_ends - q_analytic) / (q_analytic + TinyReal);
    const double q_imbalance_ends =
        (std::abs(double(q_hot)) + std::abs(double(q_cold)) > 1e-30)
            ? std::abs(double(q_hot) - double(q_cold)) /
                  (0.5 * (std::abs(double(q_hot)) + std::abs(double(q_cold))))
            : 0.0;
    const double q_imbalance_iface =
        (std::abs(double(q_iface_f)) + std::abs(double(q_iface_s)) > 1e-30)
            ? std::abs(double(q_iface_f) - double(q_iface_s)) /
                  (0.5 * (std::abs(double(q_iface_f)) + std::abs(double(q_iface_s))))
            : 0.0;

    auto fitSlope = [](double sx, double st, double sxx, double sxt, double sw) -> double
    {
        const double det = sw * sxx - sx * sx;
        if (!(std::abs(det) > 1e-30) || !(sw > 0))
            return 0.0;
        return (sw * sxt - sx * st) / det;
    };
    double sh_x = 0, sh_t = 0, sh_xx = 0, sh_xt = 0, sh_w = 0;
    double sc_x = 0, sc_t = 0, sc_xx = 0, sc_xt = 0, sc_w = 0;
    const Real fit_layer = Real(4) * dp;
    {
        syncH<Vecd>(fp, "Position");
        syncH<Real>(fp, kT);
        syncH<Real>(fp, "VolumetricMeasure");
        Vecd *pos = fp.getVariableDataByName<Vecd>("Position");
        Real *T = fp.getVariableDataByName<Real>(kT);
        Real *Vol = fp.getVariableDataByName<Real>("VolumetricMeasure");
        for (size_t i = 0; i < fp.TotalRealParticles(); ++i)
        {
            const Real x = pos[i][0];
            if (x > TinyReal && x < fit_layer)
            {
                const double w = double(Vol[i]);
                const double xw = double(x);
                const double tw = double(T[i]);
                sh_w += w;
                sh_x += w * xw;
                sh_t += w * tw;
                sh_xx += w * xw * xw;
                sh_xt += w * xw * tw;
            }
        }
        syncH<Vecd>(sp, "Position");
        syncH<Real>(sp, kT);
        syncH<Real>(sp, "VolumetricMeasure");
        pos = sp.getVariableDataByName<Vecd>("Position");
        T = sp.getVariableDataByName<Real>(kT);
        Vol = sp.getVariableDataByName<Real>("VolumetricMeasure");
        for (size_t i = 0; i < sp.TotalRealParticles(); ++i)
        {
            const Real x = pos[i][0];
            const Real dist_cold = W - x;
            if (dist_cold > TinyReal && dist_cold < fit_layer)
            {
                const double w = double(Vol[i]);
                const double xw = double(dist_cold);
                const double tw = double(T[i]);
                sc_w += w;
                sc_x += w * xw;
                sc_t += w * tw;
                sc_xx += w * xw * xw;
                sc_xt += w * xw * tw;
            }
        }
    }
    const double bh = fitSlope(sh_x, sh_t, sh_xx, sh_xt, sh_w);
    const double bc = fitSlope(sc_x, sc_t, sc_xx, sc_xt, sc_w);
    const Real q_fit_hot = Real((-bh) * double(kf));
    const Real q_fit_cold = Real((bc) * double(ks));
    const Real q_fit_err =
        std::abs(Real(0.5) * (q_fit_hot + q_fit_cold) - q_analytic) / (q_analytic + TinyReal);

    syncH<Vecd>(fp, "Velocity");
    Vecd *vel = fp.getVariableDataByName<Vecd>("Velocity");
    Real Umax = 0;
    for (size_t i = 0; i < fp.TotalRealParticles(); ++i)
        Umax = std::max(Umax, vel[i].norm());

    bool pass = false;
    if (mode == "a1")
    {
        pass = (T_rmse_nd <= Real(0.02)) && (Ti_err <= Real(0.02)) && (q_err <= Real(0.05)) &&
               (q_imbalance_ends <= 0.05) && (q_imbalance_iface <= 0.05);
    }
    else if (mode == "a2")
    {
        pass = (Umax > Real(1.0e-4)) && (Ti_mean < Th) && (Ti_mean > Tc) && (q_imbalance_ends <= 0.15);
    }
    else
    {
        // a3: internal smoke only — literature 10% is NOT gated here (Ra/Pr unconfirmed).
        pass = (Umax > Real(1.0e-4)) && (Ti_mean < Th) && (Ti_mean > Tc) && (q_imbalance_ends <= 0.20);
    }

    const Real wall_h =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count() / 3600.0;
    std::ofstream js(out_json);
    js << std::setprecision(10)
       << "{\n"
       << "  \"mode\": \"" << mode << "\",\n"
       << "  \"passed\": " << (pass ? 1 : 0) << ",\n"
       << "  \"acceptance_note\": \""
       << (fig2_geom ? "smoke_only_Fig2_10pct_requires_locked_Ra_Pr_and_compare_script" : "internal_gate")
       << "\",\n"
       << "  \"n\": " << n_div << ",\n"
       << "  \"Lf_m\": " << Lf << ",\n"
       << "  \"H_m\": " << H << ",\n"
       << "  \"delta_over_Lf\": " << delta_over_Lf << ",\n"
       << "  \"aspect_H_over_Lf\": " << aspect_H_over_Lf << ",\n"
       << "  \"tstar_end\": " << tstar_end << ",\n"
       << "  \"T_rmse_over_dT\": " << T_rmse_nd << ",\n"
       << "  \"Ti_sph_K\": " << Ti_mean << ",\n"
       << "  \"Ti_analytic_K\": " << Ti_analytic << ",\n"
       << "  \"Ti_err_over_dT\": " << Ti_err << ",\n"
       << "  \"q_hot_Wpm2\": " << q_hot << ",\n"
       << "  \"q_cold_Wpm2\": " << q_cold << ",\n"
       << "  \"q_iface_fluid_Wpm2\": " << q_iface_f << ",\n"
       << "  \"q_iface_solid_Wpm2\": " << q_iface_s << ",\n"
       << "  \"q_analytic_Wpm2\": " << q_analytic << ",\n"
       << "  \"q_err_rel\": " << q_err << ",\n"
       << "  \"q_imbalance_ends\": " << q_imbalance_ends << ",\n"
       << "  \"q_imbalance_iface\": " << q_imbalance_iface << ",\n"
       << "  \"q_fit_hot_Wpm2\": " << q_fit_hot << ",\n"
       << "  \"q_fit_cold_Wpm2\": " << q_fit_cold << ",\n"
       << "  \"q_fit_err_rel\": " << q_fit_err << ",\n"
       << "  \"U_max\": " << Umax << ",\n"
       << "  \"n_fluid\": " << fp.TotalRealParticles() << ",\n"
       << "  \"n_solid\": " << sp.TotalRealParticles() << ",\n"
       << "  \"solid_layers_approx\": " << (delta / dp) << ",\n"
       << "  \"fig2_u_csv\": \"" << fig2_u_csv << "\",\n"
       << "  \"fig2_v_csv\": \"" << fig2_v_csv << "\",\n"
       << "  \"fig2_theta_csv\": \"" << fig2_theta_csv << "\",\n"
       << "  \"wall_clock_h\": " << wall_h << "\n"
       << "}\n";

    std::cout << "[cht-cavity] done mode=" << mode << " passed=" << (pass ? 1 : 0)
              << " T_rmse/ΔT=" << T_rmse_nd << " Ti_err/ΔT=" << Ti_err << " q_err=" << q_err
              << " q_imb_ends=" << q_imbalance_ends << " q_imb_iface=" << q_imbalance_iface
              << " q_fit_err=" << q_fit_err << " Umax=" << Umax << " -> " << out_json << std::endl;
    return pass ? 0 : 1;
}
