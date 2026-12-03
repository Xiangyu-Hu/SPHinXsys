/**
 * @file test_2d_ophelie_verify_interior_heat_spatial_order.cpp
 * @brief KEEP · OPHELIE dual-periodic interior heat diffusion operator spatial order (no walls).
 *
 * Final retained second-order verification case (with verify_interior_viscous_order).
 *
 * Case ID: verify_interior_heat_2d_spatial_order
 *
 * Analogous to verify_interior_viscous_order: one operator evaluation at t=0
 * on a fully supported cosine mode. Wall heat paths are out of scope here.
 *
 * Exact field on [0,L]^2 with dual periodicity:
 *   Phi = T0 + A cos(kx) cos(ky),  k = 2π/L
 *   dPhi/dt |_exact = −2 α k² A cos(kx) cos(ky)
 *
 * CLI:
 *   --levels=20,40,80
 *   --out-dir=<path>
 *   --write-particles   (export particles_dp*.csv)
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
constexpr Real kL = 1.0;
constexpr Real kAlpha = 0.1;
constexpr Real kT0 = 300.0;
constexpr Real kA = 10.0;
const std::string kSpecies = "Phi";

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

class PeriodicPlate : public MultiPolygonShape
{
  public:
    explicit PeriodicPlate(const std::string &name) : MultiPolygonShape(name)
    {
        multi_polygon_.addPolygon(
            {Vecd(0.0, 0.0), Vecd(0.0, kL), Vecd(kL, kL), Vecd(kL, 0.0), Vecd(0.0, 0.0)},
            GeometricOps::add);
    }
};

class CosineInitialCondition : public LocalDynamics
{
  public:
    explicit CosineInitialCondition(SPHBody &body, Real k)
        : LocalDynamics(body),
          pos_(particles_->getVariableDataByName<Vecd>("Position")),
          phi_(particles_->registerStateVariableData<Real>(kSpecies)),
          k_(k) {}

    void update(size_t index_i, Real /*dt*/ = 0.0)
    {
        const Real x = pos_[index_i][0];
        const Real y = pos_[index_i][1];
        phi_[index_i] = kT0 + kA * std::cos(k_ * x) * std::cos(k_ * y);
    }

  private:
    Vecd *pos_;
    Real *phi_;
    Real k_;
};

using InteriorDiffusionOp =
    DiffusionRelaxation<Inner<CorrectedKernelGradientInner>, IsotropicDiffusion>;

struct LevelResult
{
    int n_div = 0;
    Real dp = 0.0;
    size_t n_particles = 0;
    Real E = 0.0;
    Real k = 0.0;
};

LevelResult runOneLevel(int n_div, const Cli &cli)
{
    LevelResult r;
    r.n_div = n_div;
    r.dp = kL / static_cast<Real>(n_div);
    r.k = 2.0 * Pi / kL;
    const Real BW = r.dp * 2.0;
    BoundingBoxd bounds(Vec2d(-BW, -BW), Vec2d(kL + BW, kL + BW));

    SPHSystem sph_system(bounds, r.dp);

    SolidBody plate(sph_system, makeShared<PeriodicPlate>("DiffusionBody"));
    plate.defineMatterMaterial<Solid>();
    plate.addMaterialProperty<IsotropicDiffusion>(kSpecies, kAlpha);
    plate.generateParticles<BaseParticles, Lattice>();
    BaseParticles &particles = plate.getBaseParticles();

    InnerRelation inner(plate);
    InteractionWithUpdate<LinearGradientCorrectionMatrixInner> correct_configuration(inner);
    PeriodicAlongAxis periodic_x(plate.getSPHBodyBounds(), xAxis);
    PeriodicAlongAxis periodic_y(plate.getSPHBodyBounds(), yAxis);
    PeriodicConditionUsingCellLinkedList periodic_condition_x(plate, periodic_x);
    PeriodicConditionUsingCellLinkedList periodic_condition_y(plate, periodic_y);

    SimpleDynamics<CosineInitialCondition> setup_ic(plate, r.k);
    // Dynamics1Level: zero ChangeRate → accumulate → update with dt=0 leaves Phi unchanged.
    Dynamics1Level<InteriorDiffusionOp> diffusion_op(inner);

    sph_system.initializeSystemCellLinkedLists();
    periodic_condition_x.update_cell_linked_list_.exec();
    periodic_condition_y.update_cell_linked_list_.exec();
    sph_system.initializeSystemConfigurations();
    correct_configuration.exec();
    setup_ic.exec();
    diffusion_op.exec(0.0);

    Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    Real *phi = particles.getVariableDataByName<Real>(kSpecies);
    Real *dphi = particles.getVariableDataByName<Real>(kSpecies + "ChangeRate");
    Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const size_t n = particles.TotalRealParticles();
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
        (*po) << "id,x,y,volume,Phi,dPhi_dt,dPhi_dt_exact\n";
    }

    const Real rate_amp = -2.0 * kAlpha * r.k * r.k * kA;
    for (size_t i = 0; i < n; ++i)
    {
        const Real x = pos[i][0];
        const Real y = pos[i][1];
        const Real mode = std::cos(r.k * x) * std::cos(r.k * y);
        const Real d_ex = rate_amp * mode;
        const Real d_num = dphi[i];
        const Real dd = d_num - d_ex;
        num += vol[i] * dd * dd;
        den += vol[i] * d_ex * d_ex;
        if (po)
            (*po) << i << "," << x << "," << y << "," << vol[i] << "," << phi[i] << "," << d_num << ","
                  << d_ex << "\n";
    }
    r.E = (den > TinyReal) ? std::sqrt(num / den) : std::numeric_limits<Real>::quiet_NaN();
    std::cout << "[ophelie][interior-heat] L/dp=" << n_div << " dp=" << r.dp << " n=" << n
              << " E_dPhi_volume=" << r.E << std::endl;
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

    std::cout << "[ophelie][interior-heat] case=verify_interior_heat_2d_spatial_order "
              << "L=" << kL << " alpha=" << kAlpha << " A=" << kA << " T0=" << kT0
              << " out=" << cli.out_dir << std::endl;

    std::vector<LevelResult> rows;
    rows.reserve(cli.levels.size());
    for (int level : cli.levels)
        rows.push_back(runOneLevel(level, cli));

    const fs::path csv = fs::path(cli.out_dir) / "metrics.csv";
    {
        std::ofstream o(csv);
        o << std::setprecision(16);
        o << "dp_div,dp_m,n_particles,E_dPhi_volume,alpha,k,A,T0,case\n";
        for (size_t i = 0; i < rows.size(); ++i)
        {
            const auto &r = rows[i];
            const Real p =
                (i + 1 < rows.size()) ? observedOrder(r.E, rows[i + 1].E, r.dp, rows[i + 1].dp)
                                      : std::numeric_limits<Real>::quiet_NaN();
            o << r.n_div << "," << r.dp << "," << r.n_particles << "," << r.E << "," << kAlpha << ","
              << r.k << "," << kA << "," << kT0 << ",periodic_interior_heat\n";
            std::cout << "[ophelie][interior-heat] L/dp=" << r.n_div << " E=" << r.E
                      << " p_to_next=" << p << std::endl;
        }
    }

    const Real fit = fitSlope(rows);
    const fs::path summary = fs::path(cli.out_dir) / "summary.json";
    {
        std::ofstream o(summary);
        o << std::setprecision(16);
        o << "{\n"
          << "  \"case_id\": \"verify_interior_heat_2d_spatial_order\",\n"
          << "  \"operator\": \"DiffusionRelaxation<Inner<CorrectedKernelGradientInner>, "
             "IsotropicDiffusion>\",\n"
          << "  \"fit_slope_logE_vs_logdp\": " << fit << ",\n"
          << "  \"scope\": \"dual-periodic cosine mode, t=0 operator, no solid walls\"\n"
          << "}\n";
    }
    std::cout << "[ophelie][interior-heat] fit_slope=" << fit << " wrote " << csv << " and "
              << summary << std::endl;
    return 0;
}
