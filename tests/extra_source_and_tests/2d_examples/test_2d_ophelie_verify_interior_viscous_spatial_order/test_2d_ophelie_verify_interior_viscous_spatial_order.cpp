/**
 * @file test_2d_ophelie_verify_interior_viscous_spatial_order.cpp
 * @brief KEEP · OPHELIE dual-periodic interior viscous operator spatial order (no walls).
 *
 * Final retained second-order verification case (with verify_interior_heat_order).
 * Self-contained under extra_source_and_tests — does not modify src/.
 *
 * Case ID: verify_interior_viscous_order
 *
 * Exact field on dual-periodic [0,Lx]×[0,H]:
 *   u_x = U0 sin(k y), u_y = 0, k = 2π/H
 *   a_x,exact = −ν k² U0 sin(k y)
 *
 * Operator at t=0: VelocityGradient (LGC) → div[μ(G+Gᵀ)]
 *
 * CLI:
 *   --levels=20,40,80
 *   --out-dir=<path>
 *   --write-particles
 */
#include "sphinxsys.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace SPH;
namespace fs = std::filesystem;

namespace
{
constexpr Real kLx = 6.0;
constexpr Real kH = 1.0;
constexpr Real kRho0 = 1.0;
constexpr Real kMu = 0.1;
constexpr Real kU0 = 1.0;
constexpr Real kUmax = 1.5 * kU0;
constexpr Real kCs = 10.0 * kUmax;

struct Cli
{
    std::vector<int> levels = {20, 40, 80};
    std::string out_dir = ".";
    bool write_particles = false;
};

std::vector<int> parseLevels(const std::string &s)
{
    std::vector<int> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ','))
        if (!item.empty())
            out.push_back(std::atoi(item.c_str()));
    return out;
}

void applyCli(int ac, char *av[], Cli &cli)
{
    for (int i = 1; i < ac; ++i)
    {
        const std::string a = av[i];
        if (a.rfind("--levels=", 0) == 0)
            cli.levels = parseLevels(a.substr(9));
        else if (a.rfind("--out-dir=", 0) == 0)
            cli.out_dir = a.substr(10);
        else if (a == "--write-particles")
            cli.write_particles = true;
    }
    if (cli.levels.empty())
        cli.levels = {20, 40, 80};
}

class PeriodicFluidBox : public MultiPolygonShape
{
  public:
    explicit PeriodicFluidBox(const std::string &name) : MultiPolygonShape(name)
    {
        multi_polygon_.addPolygon(
            {Vecd(0.0, 0.0), Vecd(0.0, kH), Vecd(kLx, kH), Vecd(kLx, 0.0), Vecd(0.0, 0.0)},
            GeometricOps::add);
    }
};

/** Local-only: viscous force = div[μ(G+Gᵀ)] from precomputed VelocityGradient. */
class ViscousForceFromVelocityGradient : public ForcePrior, public DataDelegateInner
{
  public:
    explicit ViscousForceFromVelocityGradient(BaseInnerRelation &inner_relation)
        : ForcePrior(inner_relation.getSPHBody(), "ViscousForce"), DataDelegateInner(inner_relation),
          mu_(particles_->getSPHBody().getMaterialProperty<Viscosity>().ReferenceViscosity()),
          Vol_(particles_->getVariableDataByName<Real>("VolumetricMeasure")),
          vel_grad_(particles_->getVariableDataByName<Matd>("VelocityGradient")),
          B_(particles_->getVariableDataByName<Matd>("LinearGradientCorrectionMatrix")),
          viscous_force_(particles_->getVariableDataByName<Vecd>("ViscousForce"))
    {
    }

    void interaction(size_t index_i, Real /*dt*/ = 0.0)
    {
        const Matd tau_i = mu_ * (vel_grad_[index_i] + vel_grad_[index_i].transpose());
        Vecd force = Vecd::Zero();
        const Neighborhood &inner_neighborhood = inner_configuration_[index_i];
        for (size_t n = 0; n != inner_neighborhood.current_size_; ++n)
        {
            const size_t index_j = inner_neighborhood.j_[n];
            const Matd tau_j = mu_ * (vel_grad_[index_j] + vel_grad_[index_j].transpose());
            const Vecd nablaW_ijV_j =
                B_[index_i] * (inner_neighborhood.dW_ij_[n] * Vol_[index_j] * inner_neighborhood.e_ij_[n]);
            force += (tau_i + tau_j) * nablaW_ijV_j;
        }
        viscous_force_[index_i] = force * Vol_[index_i];
    }

  protected:
    Real mu_;
    Real *Vol_;
    Matd *vel_grad_;
    Matd *B_;
    Vecd *viscous_force_;
};

void zeroVecField(BaseParticles &particles, const std::string &name)
{
    Vecd *v = particles.getVariableDataByName<Vecd>(name);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i < n; ++i)
        v[i] = Vecd::Zero();
}

struct LevelResult
{
    int n_div = 0;
    Real dp = 0.0;
    size_t n_particles = 0;
    Real E = 0.0;
    Real k = 0.0;
    Real nu = 0.0;
};

LevelResult runOneLevel(int n_div, const Cli &cli)
{
    LevelResult r;
    r.n_div = n_div;
    r.dp = kH / static_cast<Real>(n_div);
    r.k = 2.0 * Pi / kH;
    r.nu = kMu / kRho0;
    const Real BW = r.dp * 4.0;
    BoundingBoxd bounds(Vec2d(-BW, -BW), Vec2d(kLx + BW, kH + BW));

    SPHSystem sph_system(bounds, r.dp);
    FluidBody fluid(sph_system, makeShared<PeriodicFluidBox>("WaterBody"));
    fluid.defineMatterMaterial<WeaklyCompressibleFluid>(kRho0, kCs);
    fluid.addMaterialProperty<Viscosity>(kMu);
    fluid.generateParticles<BaseParticles, Lattice>();
    BaseParticles &fp = fluid.getBaseParticles();
    fp.registerStateVariableData<Vecd>("Velocity");

    InnerRelation fluid_inner(fluid);
    InteractionWithUpdate<LinearGradientCorrectionMatrixInner> kernel_correction(fluid_inner);
    PeriodicAlongAxis periodic_x(fluid.getSPHBodyBounds(), xAxis);
    PeriodicAlongAxis periodic_y(fluid.getSPHBodyBounds(), yAxis);
    PeriodicConditionUsingCellLinkedList periodic_condition_x(fluid, periodic_x);
    PeriodicConditionUsingCellLinkedList periodic_condition_y(fluid, periodic_y);

    {
        Vecd *pos = fp.getVariableDataByName<Vecd>("Position");
        Vecd *vel = fp.getVariableDataByName<Vecd>("Velocity");
        Real *rho = fp.getVariableDataByName<Real>("Density");
        Real *mass = fp.getVariableDataByName<Real>("Mass");
        Real *vol = fp.getVariableDataByName<Real>("VolumetricMeasure");
        Real *p = fp.registerStateVariableData<Real>("Pressure");
        const size_t n = fp.TotalRealParticles();
        for (size_t i = 0; i < n; ++i)
        {
            rho[i] = kRho0;
            mass[i] = kRho0 * vol[i];
            p[i] = 0.0;
            vel[i][0] = kU0 * std::sin(r.k * pos[i][1]);
            vel[i][1] = 0.0;
        }
    }

    sph_system.initializeSystemCellLinkedLists();
    periodic_condition_x.update_cell_linked_list_.exec();
    periodic_condition_y.update_cell_linked_list_.exec();
    sph_system.initializeSystemConfigurations();
    kernel_correction.exec();

    InteractionWithUpdate<fluid_dynamics::VelocityGradient<Inner<LinearGradientCorrection>>> velocity_gradient(
        fluid_inner);
    InteractionWithUpdate<ViscousForceFromVelocityGradient> viscous_velgrad(fluid_inner);
    zeroVecField(fp, "ForcePrior");
    zeroVecField(fp, "ViscousForce");
    zeroVecField(fp, "PreviousViscousForce");
    velocity_gradient.exec();
    viscous_velgrad.exec();

    Vecd *pos = fp.getVariableDataByName<Vecd>("Position");
    Vecd *vel = fp.getVariableDataByName<Vecd>("Velocity");
    Vecd *fvisc = fp.getVariableDataByName<Vecd>("ViscousForce");
    Real *mass = fp.getVariableDataByName<Real>("Mass");
    Real *vol = fp.getVariableDataByName<Real>("VolumetricMeasure");
    const size_t n = fp.TotalRealParticles();
    r.n_particles = n;

    Real num = 0.0;
    Real den = 0.0;
    fs::create_directories(cli.out_dir);
    std::unique_ptr<std::ofstream> po;
    if (cli.write_particles)
    {
        const fs::path part = fs::path(cli.out_dir) / ("particles_dp" + std::to_string(n_div) + ".csv");
        po = std::make_unique<std::ofstream>(part);
        (*po) << std::setprecision(16);
        (*po) << "id,x,y,volume,ux,a_visc_x,a_visc_exact_x\n";
    }

    for (size_t i = 0; i < n; ++i)
    {
        const Real a_num = fvisc[i][0] / (mass[i] + TinyReal);
        const Real a_ex = -r.nu * r.k * r.k * kU0 * std::sin(r.k * pos[i][1]);
        const Real da = a_num - a_ex;
        num += vol[i] * da * da;
        den += vol[i] * a_ex * a_ex;
        if (po)
            (*po) << i << "," << pos[i][0] << "," << pos[i][1] << "," << vol[i] << "," << vel[i][0] << ","
                  << a_num << "," << a_ex << "\n";
    }
    r.E = (den > TinyReal) ? std::sqrt(num / den) : std::numeric_limits<Real>::quiet_NaN();
    std::cout << "[ophelie][interior-viscous] H/dp=" << n_div << " dp=" << r.dp << " n=" << n
              << " E_avisc_volume=" << r.E << std::endl;
    return r;
}

Real observedOrder(Real e0, Real e1, Real dp0, Real dp1)
{
    if (e0 <= 0.0 || e1 <= 0.0 || dp0 <= dp1)
        return std::numeric_limits<Real>::quiet_NaN();
    return std::log(e0 / e1) / std::log(dp0 / dp1);
}

Real fitSlope(const std::vector<LevelResult> &rows)
{
    Real sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    int n = 0;
    for (const auto &r : rows)
    {
        if (!(r.E > 0.0))
            continue;
        const Real x = std::log(r.dp);
        const Real y = std::log(r.E);
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
        ++n;
    }
    if (n < 2)
        return std::numeric_limits<Real>::quiet_NaN();
    const Real den = static_cast<Real>(n) * sxx - sx * sx;
    if (std::abs(den) <= TinyReal)
        return std::numeric_limits<Real>::quiet_NaN();
    return (static_cast<Real>(n) * sxy - sx * sy) / den;
}
} // namespace

int main(int ac, char *av[])
{
    Cli cli;
    applyCli(ac, av, cli);
    fs::create_directories(cli.out_dir);

    std::cout << "[ophelie][interior-viscous] case=verify_interior_viscous_order "
              << "Lx=" << kLx << " H=" << kH << " mu=" << kMu << " U0=" << kU0
              << " out=" << cli.out_dir << std::endl;

    std::vector<LevelResult> rows;
    rows.reserve(cli.levels.size());
    for (int level : cli.levels)
        rows.push_back(runOneLevel(level, cli));

    const fs::path csv = fs::path(cli.out_dir) / "metrics.csv";
    {
        std::ofstream o(csv);
        o << std::setprecision(16);
        o << "dp_div,dp_m,n_particles,E_avisc_volume,nu,k,U0,viscous_form,case\n";
        for (size_t i = 0; i < rows.size(); ++i)
        {
            const auto &r = rows[i];
            const Real p =
                (i + 1 < rows.size()) ? observedOrder(r.E, rows[i + 1].E, r.dp, rows[i + 1].dp)
                                      : std::numeric_limits<Real>::quiet_NaN();
            o << r.n_div << "," << r.dp << "," << r.n_particles << "," << r.E << "," << r.nu << "," << r.k
              << "," << kU0 << ",velgrad,periodic_viscosity_velgrad\n";
            std::cout << "[ophelie][interior-viscous] H/dp=" << r.n_div << " E=" << r.E
                      << " p_to_next=" << p << std::endl;
        }
    }

    const Real fit = fitSlope(rows);
    const fs::path summary = fs::path(cli.out_dir) / "summary.json";
    {
        std::ofstream o(summary);
        o << std::setprecision(16);
        o << "{\n"
          << "  \"case_id\": \"verify_interior_viscous_order\",\n"
          << "  \"operator\": \"VelocityGradient(LGC) + local div[mu(G+G^T)]\",\n"
          << "  \"fit_slope_logE_vs_logdp\": " << fit << ",\n"
          << "  \"scope\": \"dual-periodic sine shear, t=0 operator, no solid walls\"\n"
          << "}\n";
    }
    std::cout << "[ophelie][interior-viscous] fit_slope=" << fit << " wrote " << csv << " and "
              << summary << std::endl;
    return 0;
}
