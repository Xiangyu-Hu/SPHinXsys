/**
 * 2D reduction of Zheng et al., IJHMT 82 (2015) §3.3 / Fig. 12 conjugate channel.
 *
 * Paper (x,y,z) → code (unused, Y, X): streamwise X∈[0,Lx] periodic, wall-normal Y∈[-0.5,0.5].
 * Fluid Y∈[-0.5,0], solid Y∈[0,0.5]. Hot T=1 at Y=-0.5, cold T=0 at Y=0.5.
 * Body acceleration +X = 1. No buoyancy.
 *
 *   --layers two|three
 *   --mode coupled|thermal|flow
 *   --n  particles across fluid thickness 0.5 (dp=0.5/n)
 */
#include "electromagnetic_ophelie_laplace.h"
#include "force_prior_ck.hpp"
#include "sphinxsys.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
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
    p.registerStateVariable<Real>(kDT, Tinit);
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

void setEndWallThermal(BaseParticles &wall, Real y_hot, Real y_cold, Real Th, Real Tc, Real k_dirichlet)
{
    syncH<Vecd>(wall, "Position");
    syncH<Real>(wall, kT);
    syncH<Real>(wall, kDT);
    syncH<Real>(wall, kCond);
    Vecd *pos = wall.getVariableDataByName<Vecd>("Position");
    Real *T = wall.getVariableDataByName<Real>(kT);
    Real *dT = wall.getVariableDataByName<Real>(kDT);
    Real *cond = wall.getVariableDataByName<Real>(kCond);
    const Real ymid = Real(0.5) * (y_hot + y_cold);
    for (size_t i = 0; i < wall.TotalRealParticles(); ++i)
    {
        const bool hot = pos[i][1] < ymid;
        T[i] = hot ? Th : Tc;
        dT[i] = T[i];
        cond[i] = k_dirichlet;
    }
    syncD<Real>(wall, kT);
    syncD<Real>(wall, kDT);
    syncD<Real>(wall, kCond);
}

struct PeriodicX
{
    BaseParticles &p;
    Real Lx, cut;
    UnsignedInt n_real, ghost0, ghost_cap;
    bool copy_velocity{false};
    void wrap()
    {
        syncH<Vecd>(p, "Position");
        Vecd *pos = p.getVariableDataByName<Vecd>("Position");
        for (UnsignedInt i = 0; i < n_real; ++i)
        {
            Real x = pos[i][0];
            x -= Lx * std::floor(x / Lx);
            if (x >= Lx)
                x -= Lx;
            if (x < 0)
                x += Lx;
            pos[i][0] = x;
        }
        syncD<Vecd>(p, "Position");
    }
    UnsignedInt fillGhosts()
    {
        syncH<Vecd>(p, "Position");
        if (copy_velocity)
            syncH<Vecd>(p, "Velocity");
        syncH<Real>(p, "Mass");
        syncH<Real>(p, "VolumetricMeasure");
        syncH<Real>(p, kT);
        syncH<Real>(p, kDT);
        syncH<Real>(p, kCond);
        Vecd *pos = p.getVariableDataByName<Vecd>("Position");
        UnsignedInt g = ghost0;
        const UnsignedInt ghost_end = ghost0 + ghost_cap;
        auto push = [&](UnsignedInt src, Real ximg) {
            if (g >= ghost_end)
            {
                std::cerr << "[zheng-fig12] ghost overflow\n";
                std::exit(2);
            }
            p.updateGhostParticle(g, src);
            pos[g][0] = ximg;
            ++g;
        };
        for (UnsignedInt i = 0; i < n_real; ++i)
        {
            const Real x = pos[i][0];
            if (x < cut)
                push(i, x + Lx);
            if (x > Lx - cut)
                push(i, x - Lx);
        }
        syncD<Vecd>(p, "Position");
        if (copy_velocity)
            syncD<Vecd>(p, "Velocity");
        syncD<Real>(p, "Mass");
        syncD<Real>(p, "VolumetricMeasure");
        syncD<Real>(p, kT);
        syncD<Real>(p, kDT);
        syncD<Real>(p, kCond);
        return g;
    }
    void setActive(UnsignedInt n) { p.svTotalRealParticles()->setValue(n); }
    void setReal() { p.svTotalRealParticles()->setValue(n_real); }
};

class EndWalls : public ComplexShape
{
  public:
    EndWalls(const std::string &name, Real Lx, Real y_hot, Real y_cold, Real bw) : ComplexShape(name)
    {
        const Real x_c = Real(0.5) * Lx;
        const Real x_h = Real(0.5) * Lx + bw;
        add<GeometricShapeBox>(Transform(Vec2d(x_c, y_hot - Real(0.5) * bw)), Vec2d(x_h, Real(0.5) * bw));
        add<GeometricShapeBox>(Transform(Vec2d(x_c, y_cold + Real(0.5) * bw)), Vec2d(x_h, Real(0.5) * bw));
    }
};

void appendYProfile(std::ofstream &os, Real t, BaseParticles &body, const char *region, UnsignedInt n_real,
                    Real y_lo, Real y_hi, Real dp, bool write_uz)
{
    syncH<Vecd>(body, "Position");
    syncH<Real>(body, kT);
    Vecd *vel = nullptr;
    if (write_uz)
    {
        syncH<Vecd>(body, "Velocity");
        vel = body.getVariableDataByName<Vecd>("Velocity");
    }
    Vecd *pos = body.getVariableDataByName<Vecd>("Position");
    Real *T = body.getVariableDataByName<Real>(kT);
    const int nbin = std::max(4, int(std::ceil((y_hi - y_lo) / dp)));
    std::vector<double> sT(nbin, 0), su(nbin, 0), sw(nbin, 0);
    for (UnsignedInt i = 0; i < n_real; ++i)
    {
        const Real y = pos[i][1];
        if (y < y_lo || y > y_hi)
            continue;
        int b = int((y - y_lo) / (y_hi - y_lo + TinyReal) * nbin);
        if (b < 0)
            b = 0;
        if (b >= nbin)
            b = nbin - 1;
        sT[b] += double(T[i]);
        if (vel != nullptr)
            su[b] += double(vel[i][0]);
        sw[b] += 1.0;
    }
    os << std::setprecision(10);
    for (int b = 0; b < nbin; ++b)
    {
        if (sw[b] < 1.0)
            continue;
        const Real y = y_lo + (Real(b) + Real(0.5)) * (y_hi - y_lo) / Real(nbin);
        const Real uz = write_uz ? Real(su[b] / sw[b]) : Real(0);
        os << t << "," << y << "," << region << "," << (sT[b] / sw[b]) << "," << uz << "\n";
    }
}
} // namespace

int main(int argc, char *argv[])
{
    std::string layers = "two";
    std::string mode = "coupled"; // coupled | thermal | flow
    Real n_div = Real(32);
    Real Lx = Real(3.0);
    Real end_time = Real(80.1);
    Real dt_factor = Real(1.0);
    bool skip_density_sum = false; // Doc227 Couette: DensitySummationCK can drift WCSPH density
    std::string profile_csv = "profiles.csv";
    std::string resolved_json = "resolved_config.json";
    std::string out_json = "zheng_fig12_report.json";

    std::vector<char *> sph_argv;
    sph_argv.push_back(argv[0]);
    for (int i = 1; i < argc; ++i)
    {
        const std::string a = argv[i];
        if (a == "--layers" && i + 1 < argc)
            layers = argv[++i];
        else if (a == "--mode" && i + 1 < argc)
            mode = argv[++i];
        else if (a == "--n" && i + 1 < argc)
            n_div = Real(std::atof(argv[++i]));
        else if (a == "--Lx" && i + 1 < argc)
            Lx = Real(std::atof(argv[++i]));
        else if (a == "--end-time" && i + 1 < argc)
            end_time = Real(std::atof(argv[++i]));
        else if (a == "--dt-factor" && i + 1 < argc)
            dt_factor = Real(std::atof(argv[++i]));
        else if (a == "--skip-density-sum")
            skip_density_sum = true;
        else if (a == "--profile-csv" && i + 1 < argc)
            profile_csv = argv[++i];
        else if (a == "--resolved-config" && i + 1 < argc)
            resolved_json = argv[++i];
        else if (a == "--out" && i + 1 < argc)
            out_json = argv[++i];
        else
            sph_argv.push_back(argv[i]);
    }
    if (layers != "two" && layers != "three")
    {
        std::cerr << "[zheng-fig12] --layers two|three\n";
        return 2;
    }
    if (mode != "coupled" && mode != "thermal" && mode != "flow")
    {
        std::cerr << "[zheng-fig12] --mode coupled|thermal|flow\n";
        return 2;
    }
    const bool three = (layers == "three");
    const bool do_flow = (mode != "thermal");
    const bool do_heat = (mode != "flow");

    const Real y_hot = Real(-0.5);
    const Real y_iface = Real(0);
    const Real y_split = Real(0.25);
    const Real y_cold = Real(0.5);
    const Real Th = Real(1), Tc = Real(0);
    const Real rho = Real(1), cp = Real(1);
    const Real mu = Real(0.01);
    const Real kf = Real(0.015);
    const Real ks_lo = three ? Real(0.01) : Real(0.005);
    const Real ks_hi = Real(0.005);
    const Real acc_x = Real(1);
    const Real U_peak = Real(3.125);
    const Real c0 = Real(10) * U_peak;
    const Real dp = Real(0.5) / n_div;
    const Real BW = Real(3) * dp;
    const Real alpha_f = kf / (rho * cp);
    const Real alpha_s = std::max(ks_lo, ks_hi) / (rho * cp);

    const Real y_s_lo_hi = three ? y_split : y_cold;
    GeometricShapeBox fluid_shape(Transform(Vec2d(Real(0.5) * Lx, Real(-0.25))),
                                  Vec2d(Real(0.5) * Lx, Real(0.25)), "Fluid");
    GeometricShapeBox solid_lo_shape(Transform(Vec2d(Real(0.5) * Lx, Real(0.5) * y_s_lo_hi)),
                                     Vec2d(Real(0.5) * Lx, Real(0.5) * y_s_lo_hi), "SolidLo");
    GeometricShapeBox solid_hi_shape(Transform(Vec2d(Real(0.5) * Lx, Real(0.5) * (y_split + y_cold))),
                                     Vec2d(Real(0.5) * Lx, Real(0.25) * Real(0.5)), "SolidHi");

    BoundingBoxd bounds(Vec2d(-BW, y_hot - BW), Vec2d(Lx + BW, y_cold + BW));
    SPHSystem sph_system(bounds, dp);
    int sph_argc = static_cast<int>(sph_argv.size());
    sph_system.handleCommandlineOptions(sph_argc, sph_argv.data());

    Ghost<ReserveSizeFactor> ghost_reserve(Real(1.0));
    FluidBody fluid(sph_system, fluid_shape);
    fluid.defineMatterMaterial<WeaklyCompressibleFluid>(rho, c0);
    fluid.addMaterialProperty<Viscosity>(mu);
    fluid.generateParticlesWithReserve<BaseParticles, Lattice>(ghost_reserve);

    SolidBody solid_lo(sph_system, solid_lo_shape);
    solid_lo.defineMatterMaterial<Solid>();
    solid_lo.generateParticlesWithReserve<BaseParticles, Lattice>(ghost_reserve);

    std::unique_ptr<SolidBody> solid_hi;
    if (three)
    {
        solid_hi = std::make_unique<SolidBody>(sph_system, solid_hi_shape);
        solid_hi->defineMatterMaterial<Solid>();
        solid_hi->generateParticlesWithReserve<BaseParticles, Lattice>(ghost_reserve);
    }

    SolidBody wall(sph_system, makeShared<EndWalls>("Wall", Lx, y_hot, y_cold, BW));
    wall.defineMatterMaterial<Solid>();
    wall.generateParticles<BaseParticles, Lattice>();

    Inner<> fluid_inner(fluid);
    Inner<> solid_lo_inner(solid_lo);
    Contact<> fluid_wall(fluid, {&wall});
    Contact<> fluid_solid_lo(fluid, {&solid_lo});
    Contact<> fluid_mech(fluid, {&wall, &solid_lo});
    Contact<> solid_lo_fluid(solid_lo, {&fluid});
    std::unique_ptr<Contact<>> solid_lo_wall;
    if (!three)
        solid_lo_wall = std::make_unique<Contact<>>(solid_lo, StdVec<RealBody *>{&wall});

    std::unique_ptr<Inner<>> solid_hi_inner;
    std::unique_ptr<Contact<>> solid_lo_hi, solid_hi_lo, solid_hi_wall, solid_hi_fluid;
    if (three)
    {
        solid_hi_inner = std::make_unique<Inner<>>(*solid_hi);
        solid_lo_hi = std::make_unique<Contact<>>(solid_lo, StdVec<RealBody *>{solid_hi.get()});
        solid_hi_lo = std::make_unique<Contact<>>(*solid_hi, StdVec<RealBody *>{&solid_lo});
        solid_hi_wall = std::make_unique<Contact<>>(*solid_hi, StdVec<RealBody *>{&wall});
        solid_hi_fluid = std::make_unique<Contact<>>(*solid_hi, StdVec<RealBody *>{&fluid});
    }

    BaseParticles &fp = fluid.getBaseParticles();
    BaseParticles &sp_lo = solid_lo.getBaseParticles();
    BaseParticles *sp_hi = three ? &solid_hi->getBaseParticles() : nullptr;
    BaseParticles &wp = wall.getBaseParticles();
    const UnsignedInt n_real_f = fp.TotalRealParticles();
    const UnsignedInt n_real_lo = sp_lo.TotalRealParticles();
    const UnsignedInt n_real_hi = sp_hi ? sp_hi->TotalRealParticles() : 0;

    regThermal(fp, Real(0), kf);
    regThermal(sp_lo, Real(0), ks_lo);
    if (sp_hi)
        regThermal(*sp_hi, Real(0), ks_hi);
    regThermal(wp, Real(0), Real(0));
    setCondAll(fp, kf);
    setCondAll(sp_lo, ks_lo);
    if (sp_hi)
        setCondAll(*sp_hi, ks_hi);
    setEndWallThermal(wp, y_hot, y_cold, Th, Tc, Real(1.0e6) * kf);
    fp.registerStateVariable<Real>("DensSumSigma0");
    fp.addEvolvingVariable<Real>("DensSumSigma0");
    // Client post-process VTP: Temperature (+ conductivity); Velocity comes from fluid defaults.
    fp.addVariableToWrite<Real>(kT);
    fp.addVariableToWrite<Real>(kCond);
    sp_lo.addVariableToWrite<Real>(kT);
    sp_lo.addVariableToWrite<Real>(kCond);
    if (sp_hi)
    {
        sp_hi->addVariableToWrite<Real>(kT);
        sp_hi->addVariableToWrite<Real>(kCond);
    }
    wp.addVariableToWrite<Real>(kT);

    PeriodicX per_f{fp, Lx, Real(0), n_real_f, n_real_f, fp.ParticlesBound() - n_real_f};
    per_f.copy_velocity = true;
    PeriodicX per_lo{sp_lo, Lx, Real(0), n_real_lo, n_real_lo, sp_lo.ParticlesBound() - n_real_lo};
    PeriodicX per_hi_store{sp_hi ? *sp_hi : fp, Lx, Real(0), n_real_hi, n_real_hi,
                           sp_hi ? (sp_hi->ParticlesBound() - n_real_hi) : 0};
    PeriodicX *per_hi = sp_hi ? &per_hi_store : nullptr;

    {
        std::ofstream cfg(resolved_json);
        cfg << std::setprecision(10)
            << "{\n"
            << "  \"source\": \"Zheng et al. IJHMT 82 (2015) Fig.12\",\n"
            << "  \"layers\": \"" << layers << "\",\n"
            << "  \"mode\": \"" << mode << "\",\n"
            << "  \"n\": " << n_div << ",\n"
            << "  \"dp\": " << dp << ",\n"
            << "  \"Lx\": " << Lx << ",\n"
            << "  \"end_time\": " << end_time << ",\n"
            << "  \"dt_factor\": " << dt_factor << ",\n"
            << "  \"skip_density_sum\": " << (skip_density_sum ? 1 : 0) << ",\n"
            << "  \"rho\": " << rho << ",\n"
            << "  \"mu\": " << mu << ",\n"
            << "  \"kf\": " << kf << ",\n"
            << "  \"ks_lo\": " << ks_lo << ",\n"
            << "  \"ks_hi\": " << ks_hi << ",\n"
            << "  \"body_acceleration_x\": " << acc_x << ",\n"
            << "  \"c0\": " << c0 << ",\n"
            << "  \"U_peak_analytic\": " << U_peak << ",\n"
            << "  \"n_fluid\": " << n_real_f << ",\n"
            << "  \"n_solid_lo\": " << n_real_lo << ",\n"
            << "  \"n_solid_hi\": " << n_real_hi << ",\n"
            << "  \"n_wall\": " << wp.TotalRealParticles() << ",\n"
            << "  \"axis_map\": \"code_X=paper_z, code_Y=paper_y\"\n"
            << "}\n";
    }

    UpdateCellLinkedList<MainExecutionPolicy, RealBody> fluid_cells(fluid);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> solid_lo_cells(solid_lo);
    UpdateCellLinkedList<MainExecutionPolicy, RealBody> wall_cells(wall);
    std::unique_ptr<UpdateCellLinkedList<MainExecutionPolicy, RealBody>> solid_hi_cells;
    if (three)
        solid_hi_cells = std::make_unique<UpdateCellLinkedList<MainExecutionPolicy, RealBody>>(*solid_hi);

    UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>> rel_mech(fluid_inner, fluid_mech);
    UpdateRelation<MainExecutionPolicy, Contact<>> rel_f_wall(fluid_wall);
    UpdateRelation<MainExecutionPolicy, Contact<>> rel_f_slo(fluid_solid_lo);
    UpdateRelation<MainExecutionPolicy, Contact<>> rel_slo_f(solid_lo_fluid);
    std::unique_ptr<UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>>> rel_slo, rel_shi;
    std::unique_ptr<UpdateRelation<MainExecutionPolicy, Contact<>>> rel_shi_lo, rel_shi_f;
    if (three)
        rel_slo = std::make_unique<UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>>>(solid_lo_inner,
                                                                                            *solid_lo_hi);
    else
        rel_slo = std::make_unique<UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>>>(solid_lo_inner,
                                                                                            *solid_lo_wall);
    if (three)
    {
        rel_shi = std::make_unique<UpdateRelation<MainExecutionPolicy, Inner<>, Contact<>>>(*solid_hi_inner,
                                                                                            *solid_hi_wall);
        rel_shi_lo = std::make_unique<UpdateRelation<MainExecutionPolicy, Contact<>>>(*solid_hi_lo);
        rel_shi_f = std::make_unique<UpdateRelation<MainExecutionPolicy, Contact<>>>(*solid_hi_fluid);
    }

    StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK> wall_normal(wall);
    StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK> solid_lo_normal(solid_lo);
    std::unique_ptr<StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK>> solid_hi_normal;
    if (three)
        solid_hi_normal =
            std::make_unique<StateDynamics<execution::ParallelPolicy, NormalFromBodyShapeCK>>(*solid_hi);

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
    Gravity gravity(Vecd(acc_x, Real(0)));
    StateDynamics<MainExecutionPolicy, GravityForceCK<Gravity>> body_force(fluid, gravity);

    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Inner<>>> lap_f_inner(fluid_inner, kT,
                                                                                              kCond, kLap);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>> lap_f_wall(
        fluid_wall, kT, kCond, kLap, Real(0.01), true);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>> lap_f_slo(
        fluid_solid_lo, kT, kCond, kLap, Real(0.01), false);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Inner<>>> lap_slo_inner(
        solid_lo_inner, kT, kCond, kLap);
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>> lap_slo_f(
        solid_lo_fluid, kT, kCond, kLap, Real(0.01), false);
    std::unique_ptr<InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>>> lap_slo_w,
        lap_slo_hi, lap_shi_inner_dummy;
    InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>> *lap_slo_wall_p = nullptr;
    if (!three)
    {
        lap_slo_w = std::make_unique<
            InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>>>(
            *solid_lo_wall, kT, kCond, kLap, Real(0.01), true);
        lap_slo_wall_p = lap_slo_w.get();
    }
    std::unique_ptr<InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Inner<>>>> lap_shi_in;
    std::unique_ptr<InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>>> lap_slo_hi_p,
        lap_shi_lo_p, lap_shi_w, lap_shi_f;
    if (three)
    {
        lap_slo_hi_p = std::make_unique<
            InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>>>(
            *solid_lo_hi, kT, kCond, kLap, Real(0.01), false);
        lap_shi_in = std::make_unique<
            InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Inner<>>>>(*solid_hi_inner, kT,
                                                                                            kCond, kLap);
        lap_shi_lo_p = std::make_unique<
            InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>>>(
            *solid_hi_lo, kT, kCond, kLap, Real(0.01), false);
        lap_shi_w = std::make_unique<
            InteractionDynamicsCK<MainExecutionPolicy, OpheliePairwiseLaplaceCK<Contact<>>>>(
            *solid_hi_wall, kT, kCond, kLap, Real(0.01), true);
        (void)lap_shi_f;
        (void)lap_shi_inner_dummy;
    }
    StateDynamics<MainExecutionPolicy, ApplyThermalDtCK> apply_f(fluid, rho, cp, Real(0));
    StateDynamics<MainExecutionPolicy, ApplyThermalDtCK> apply_lo(solid_lo, rho, cp, Real(0));
    std::unique_ptr<StateDynamics<MainExecutionPolicy, ApplyThermalDtCK>> apply_hi;
    if (three)
        apply_hi = std::make_unique<StateDynamics<MainExecutionPolicy, ApplyThermalDtCK>>(*solid_hi, rho, cp,
                                                                                         Real(0));

    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AdvectionTimeStepCK> adv_dt(fluid, U_peak);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AdvectionViscousTimeStepCK> adv_visc_dt(fluid, U_peak);
    ReduceDynamicsCK<MainExecutionPolicy, fluid_dynamics::AcousticTimeStepCK<>> ac_dt(fluid);

    const Real h_sm = fluid.getSPHAdaptation().ReferenceSmoothingLength();
    per_f.cut = per_lo.cut = Real(1.5) * h_sm;
    if (per_hi)
        per_hi->cut = Real(1.5) * h_sm;

    auto refresh_periodic = [&]() {
        per_f.wrap();
        per_lo.wrap();
        if (per_hi)
            per_hi->wrap();
        const UnsignedInt nf = per_f.fillGhosts();
        const UnsignedInt nlo = per_lo.fillGhosts();
        UnsignedInt nhi = 0;
        if (per_hi)
            nhi = per_hi->fillGhosts();
        per_f.setActive(nf);
        per_lo.setActive(nlo);
        if (per_hi)
            per_hi->setActive(nhi);
        fluid_cells.exec();
        solid_lo_cells.exec();
        wall_cells.exec();
        if (solid_hi_cells)
            solid_hi_cells->exec();
        rel_mech.exec();
        rel_f_wall.exec();
        rel_f_slo.exec();
        rel_slo->exec();
        rel_slo_f.exec();
        if (rel_shi)
        {
            rel_shi->exec();
            rel_shi_lo->exec();
            rel_shi_f->exec();
        }
        per_f.setReal();
        per_lo.setReal();
        if (per_hi)
            per_hi->setReal();
    };

    wall_normal.exec();
    solid_lo_normal.exec();
    if (solid_hi_normal)
        solid_hi_normal->exec();
    refresh_periodic();
    setEndWallThermal(wp, y_hot, y_cold, Th, Tc, Real(1.0e6) * kf);

    syncH<Real>(fp, "PerturbationMomentum");
    syncH<Real>(fp, "AcousticDensMode");
    syncH<Vecd>(fp, "ReferenceBodyAcceleration");
    syncH<Real>(fp, "BackgroundPressure");
    {
        Real *pm = fp.getVariableDataByName<Real>("PerturbationMomentum");
        Real *dm = fp.getVariableDataByName<Real>("AcousticDensMode");
        Vecd *aref = fp.getVariableDataByName<Vecd>("ReferenceBodyAcceleration");
        Real *pbg = fp.getVariableDataByName<Real>("BackgroundPressure");
        for (size_t i = 0; i < n_real_f; ++i)
        {
            pm[i] = Real(1);
            dm[i] = Real(1);
            aref[i] = Vecd::Zero();
            pbg[i] = Real(0);
        }
        syncD<Real>(fp, "PerturbationMomentum");
        syncD<Real>(fp, "AcousticDensMode");
        syncD<Vecd>(fp, "ReferenceBodyAcceleration");
        syncD<Real>(fp, "BackgroundPressure");
    }
    if (!do_flow)
        zeroVec(fp, "Velocity");
    body_force.exec();

    const Real dt_th_max =
        dt_factor * Real(0.1) * dp * dp / (std::max(alpha_f, alpha_s) + TinyReal);
    SingleVariable<Real> *sv_t = sph_system.getSystemVariableByName<Real>("PhysicalTime");
    const Real snap[4] = {Real(4.1), Real(10.1), Real(20.1), Real(80.1)};
    int snap_i = 0;
    while (snap_i < 4 && snap[snap_i] > end_time + Real(1.0e-12))
        ++snap_i;

    std::ofstream prof(profile_csv);
    prof << "t,y,region,T,uz\n";
    auto dump_profiles = [&](Real t) {
        appendYProfile(prof, t, fp, "fluid", n_real_f, y_hot, y_iface, dp, true);
        appendYProfile(prof, t, sp_lo, "solid", n_real_lo, y_iface, y_s_lo_hi, dp, false);
        if (sp_hi)
            appendYProfile(prof, t, *sp_hi, "solid", n_real_hi, y_split, y_cold, dp, false);
        prof.flush();
        std::cout << "[zheng-fig12] wrote profiles t=" << t << std::endl;
    };

    auto run_thermal = [&](Real physical_dt) {
        if (!do_heat)
            return;
        Real t_th = Real(0);
        size_t n_th = 0;
        while (t_th < physical_dt && n_th < 20000)
        {
            const Real dtt = std::min(dt_th_max, physical_dt - t_th);
            setEndWallThermal(wp, y_hot, y_cold, Th, Tc, Real(1.0e6) * kf);
            per_f.fillGhosts();
            per_lo.fillGhosts();
            if (per_hi)
                per_hi->fillGhosts();
            zeroScalar(fp, kLap);
            zeroScalar(sp_lo, kLap);
            if (sp_hi)
                zeroScalar(*sp_hi, kLap);
            lap_f_inner.exec();
            lap_f_wall.exec();
            lap_f_slo.exec();
            lap_slo_inner.exec();
            lap_slo_f.exec();
            if (lap_slo_wall_p)
                lap_slo_wall_p->exec();
            if (three)
            {
                lap_slo_hi_p->exec();
                lap_shi_in->exec();
                lap_shi_lo_p->exec();
                lap_shi_w->exec();
            }
            apply_f.exec(dtt);
            apply_lo.exec(dtt);
            if (apply_hi)
                apply_hi->exec(dtt);
            t_th += dtt;
            ++n_th;
        }
    };

    int steps = 0;
    bool diverged = false;
    Real rho_max_dev = 0;
    BodyStatesRecordingToVtp write_states(sph_system);
    write_states.writeToFile(0);
    std::cout << "[zheng-fig12] layers=" << layers << " mode=" << mode << " n=" << n_div << " dp=" << dp
              << " Lx=" << Lx << " n_fluid=" << n_real_f << " n_solid_lo=" << n_real_lo
              << " n_solid_hi=" << n_real_hi << " end=" << end_time
              << " skip_dens_sum=" << (skip_density_sum ? 1 : 0) << " dt_factor=" << dt_factor << std::endl;

    if (!do_flow)
    {
        while (sv_t->getValue() < end_time && !diverged)
        {
            Real dt_th = dt_th_max;
            const Real t_left = end_time - sv_t->getValue();
            Real t_next_snap = (snap_i < 4) ? snap[snap_i] : end_time;
            dt_th = std::min({dt_th, t_left, t_next_snap - sv_t->getValue()});
            if (!(dt_th > TinyReal))
                break;
            if (steps % 20 == 0)
                refresh_periodic();
            run_thermal(dt_th);
            sv_t->incrementValue(dt_th);
            ++steps;
            while (snap_i < 4 && sv_t->getValue() + Real(1.0e-10) >= snap[snap_i] && snap[snap_i] <= end_time)
            {
                dump_profiles(snap[snap_i]);
                write_states.writeToFile(steps); // client post-process: sparse frames at profile snaps
                ++snap_i;
            }
            if (steps % 500 == 0)
                std::cout << "[zheng-fig12] step=" << steps << " t=" << sv_t->getValue() << std::endl;
        }
    }
    else
    {
        while (sv_t->getValue() < end_time && !diverged)
        {
            if (!skip_density_sum)
                density_sum.exec();
            adv_setup.exec();
            zeroVec(fp, "Force");
            Real dt_adv = dt_factor * std::min(adv_dt.exec(), adv_visc_dt.exec());
            const Real t_left = end_time - sv_t->getValue();
            Real t_next_snap = (snap_i < 4) ? snap[snap_i] : end_time;
            dt_adv = std::min({dt_adv, t_left, t_next_snap - sv_t->getValue()});
            if (!(dt_adv > TinyReal))
                break;
            viscous.exec();
            body_force.exec();
            Real relax = Real(0);
            size_t ac_sub = 0;
            while (relax < dt_adv && ac_sub < 4000)
            {
                Real dt = dt_factor * ac_dt.exec();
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
                body_force.exec();
                relax += dt;
                sv_t->incrementValue(dt);
                ++steps;
                ++ac_sub;
            }
            if (diverged)
                break;
            update_pos.exec();
            // Rebuild neighbors/ghosts after motion BEFORE thermal (stale neighbors → NaN T).
            refresh_periodic();
            run_thermal(relax);

            syncH<Vecd>(fp, "Velocity");
            syncH<Real>(fp, "Density");
            Vecd *vel = fp.getVariableDataByName<Vecd>("Velocity");
            Real *dens = fp.getVariableDataByName<Real>("Density");
            Real um = 0;
            for (UnsignedInt i = 0; i < n_real_f; ++i)
            {
                um = std::max(um, vel[i].norm());
                rho_max_dev = std::max(rho_max_dev, std::abs(dens[i] / rho - Real(1)));
            }
            if (!std::isfinite(double(um)) || um > Real(50))
            {
                std::cout << "[zheng-fig12] ABORT Umax=" << um << std::endl;
                diverged = true;
                break;
            }
            while (snap_i < 4 && sv_t->getValue() + Real(1.0e-10) >= snap[snap_i] && snap[snap_i] <= end_time)
            {
                dump_profiles(snap[snap_i]);
                write_states.writeToFile(steps); // sparse VTP at literature profile times (not every 200 steps)
                ++snap_i;
            }
            if (steps % 200 == 0)
                std::cout << "[zheng-fig12] step=" << steps << " t=" << sv_t->getValue() << " Umax=" << um
                          << std::endl;
        }
    }

    if (snap_i < 4 && std::abs(sv_t->getValue() - end_time) < Real(1.0e-8))
    {
        for (; snap_i < 4; ++snap_i)
            if (std::abs(snap[snap_i] - end_time) < Real(1.0e-6))
                dump_profiles(snap[snap_i]);
    }

    syncH<Vecd>(fp, "Velocity");
    Vecd *vel = fp.getVariableDataByName<Vecd>("Velocity");
    Real umax = 0, u_mean = 0;
    for (UnsignedInt i = 0; i < n_real_f; ++i)
    {
        umax = std::max(umax, vel[i][0]);
        u_mean += vel[i][0];
    }
    u_mean /= Real(std::max<UnsignedInt>(n_real_f, 1));

    std::ofstream js(out_json);
    js << std::setprecision(10)
       << "{\n"
       << "  \"layers\": \"" << layers << "\",\n"
       << "  \"mode\": \"" << mode << "\",\n"
       << "  \"passed_smoke\": " << (diverged ? 0 : 1) << ",\n"
       << "  \"diverged\": " << (diverged ? 1 : 0) << ",\n"
       << "  \"t\": " << sv_t->getValue() << ",\n"
       << "  \"steps\": " << steps << ",\n"
       << "  \"U_max\": " << umax << ",\n"
       << "  \"U_mean\": " << u_mean << ",\n"
       << "  \"U_peak_analytic\": " << U_peak << ",\n"
       << "  \"rho_max_rel_dev\": " << rho_max_dev << ",\n"
       << "  \"profile_csv\": \"" << profile_csv << "\"\n"
       << "}\n";
    write_states.writeToFile(std::max(steps, 1));
    std::cout << "[zheng-fig12] done diverged=" << diverged << " t=" << sv_t->getValue() << " Umax=" << umax
              << " -> " << out_json << " (particle VTP under ./output/)" << std::endl;
    return diverged ? 1 : 0;
}
