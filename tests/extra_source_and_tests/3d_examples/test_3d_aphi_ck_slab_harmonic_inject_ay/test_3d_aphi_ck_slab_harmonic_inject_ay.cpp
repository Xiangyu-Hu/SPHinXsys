/**
 * §4 minimal SPH: inject 1D slab analytic Ay(z), reconstruct B=curl A and J=-iωσA (φ=0).
 * Does NOT solve the diffusion BVP (no periodic / surface Bx Dirichlet).
 *
 * Reference (exp(+iωt)): Bx=B0 cosh(kz)/cosh(kd/2), Ay=-B0 sinh(kz)/(k cosh(kd/2)),
 * Jy=(1/μ) dBx/dz, k^2=iωμσ, Re(k)>0. z measured from mid-plane.
 */
#include "electromagnetic_dynamics/diagnostics/aphi_curl_b_dual_track_diagnostic_helpers.h"
#include "electromagnetic_dynamics/test_helpers/aphi_gmres_benchmark_helpers.h"
#include "electromagnetic_dynamics/aphi_joule_heating_ck.hpp"

#include <cmath>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

using namespace SPH;
using namespace SPH::electromagnetics;
using namespace SPH::electromagnetics::benchmark;
using namespace SPH::electromagnetics::test;

namespace
{

Real envReal(const char *name, Real fallback)
{
    const char *v = std::getenv(name);
    return (v != nullptr && v[0] != '\0') ? static_cast<Real>(std::stod(v)) : fallback;
}

std::string envString(const char *name, const std::string &fallback)
{
    const char *v = std::getenv(name);
    return (v != nullptr && v[0] != '\0') ? std::string(v) : fallback;
}

using Cplx = std::complex<Real>;

inline Cplx branchK(Real omega, Real mu, Real sigma)
{
    Cplx k = std::sqrt(Cplx(0, omega * mu * sigma));
    if (k.real() < Real(0))
    {
        k = -k;
    }
    return k;
}

/** Host-side Ay injection (avoid std::complex inside SYCL kernels). */
inline void hostAssignSlabAyExact(BaseParticles &particles, const AphiBlockNames &block, Real B0, Cplx k, Real d,
                                  Real z0)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, block.a_real);
    syncVariableToHost<Vecd>(particles, block.a_imag);
    syncVariableToHost<Real>(particles, block.phi_real);
    syncVariableToHost<Real>(particles, block.phi_imag);
    Vecd *a_real = particles.getVariableDataByName<Vecd>(block.a_real);
    Vecd *a_imag = particles.getVariableDataByName<Vecd>(block.a_imag);
    Real *phi_real = particles.getVariableDataByName<Real>(block.phi_real);
    Real *phi_imag = particles.getVariableDataByName<Real>(block.phi_imag);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Cplx denom = k * std::cosh(k * (Real(0.5) * d));
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        const Real z = pos[i][2] - z0;
        const Cplx ay = -B0 * std::sinh(k * z) / denom;
        a_real[i] = Vecd(0, ay.real(), 0);
        a_imag[i] = Vecd(0, ay.imag(), 0);
        phi_real[i] = 0;
        phi_imag[i] = 0;
    }
    syncVariableToDevice<Vecd>(particles, block.a_real);
    syncVariableToDevice<Vecd>(particles, block.a_imag);
    syncVariableToDevice<Real>(particles, block.phi_real);
    syncVariableToDevice<Real>(particles, block.phi_imag);
}

struct SlabCoreMetrics
{
    Real rms_bx_rel = 0;
    Real rms_jy_rel = 0;
    Real rms_jy_from_e_rel = 0;
    size_t count = 0;
};

/** Thin-slab core: lateral shell + thinner z shell (isotropic core_shell would empty dp~d/3 cases). */
inline bool isSlabInteriorParticle(const Vecd &position, Real length, Real height, Real width, Real lateral_shell,
                                   Real z_shell)
{
    const Real dx = std::min(position[0], length - position[0]);
    const Real dy = std::min(position[1], height - position[1]);
    const Real dz = std::min(position[2], width - position[2]);
    return dx > lateral_shell && dy > lateral_shell && dz > z_shell;
}

SlabCoreMetrics evaluateCore(BaseParticles &particles, const std::string &b_real_name, const std::string &b_imag_name,
                             const AphiJouleHeatingFieldNames &joule, Real B0, Cplx k, Real d, Real z0, Real mu,
                             Real length, Real height, Real width, Real lateral_shell, Real z_shell)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, b_real_name);
    syncVariableToHost<Vecd>(particles, b_imag_name);
    syncVariableToHost<Vecd>(particles, joule.current_density_real);
    syncVariableToHost<Vecd>(particles, joule.current_density_imag);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Vecd *br = particles.getVariableDataByName<Vecd>(b_real_name);
    const Vecd *bi = particles.getVariableDataByName<Vecd>(b_imag_name);
    const Vecd *jr = particles.getVariableDataByName<Vecd>(joule.current_density_real);
    const Vecd *ji = particles.getVariableDataByName<Vecd>(joule.current_density_imag);
    const Cplx denom = std::cosh(k * (Real(0.5) * d));
    Real sum_bx = 0, sum_bx_ref = 0, sum_jy = 0, sum_jy_ref = 0, sum_je = 0;
    SlabCoreMetrics m;
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        if (!isSlabInteriorParticle(pos[i], length, height, width, lateral_shell, z_shell))
        {
            continue;
        }
        const Real z = pos[i][2] - z0;
        const Cplx bx_ref = B0 * std::cosh(k * z) / denom;
        const Cplx jy_ref = (B0 * k * std::sinh(k * z) / denom) / mu;
        const Cplx bx_num(br[i][0], bi[i][0]);
        const Cplx jy_curl = jy_ref; // compare J from E path to analytic Jy
        const Cplx jy_e(jr[i][1], ji[i][1]);
        const Real dbx = std::abs(bx_num - bx_ref);
        const Real djy = std::abs(jy_e - jy_ref);
        sum_bx += dbx * dbx;
        sum_bx_ref += std::norm(bx_ref);
        sum_jy += djy * djy;
        sum_jy_ref += std::norm(jy_ref);
        sum_je += std::norm(jy_e);
        ++m.count;
        (void)jy_curl;
    }
    if (m.count > 0)
    {
        m.rms_bx_rel = sum_bx_ref > TinyReal ? std::sqrt(sum_bx / sum_bx_ref) : std::sqrt(sum_bx);
        m.rms_jy_rel = sum_jy_ref > TinyReal ? std::sqrt(sum_jy / sum_jy_ref) : std::sqrt(sum_jy);
        m.rms_jy_from_e_rel = m.rms_jy_rel;
    }
    return m;
}

} // namespace

int main(int ac, char *av[])
{
    const Real dp_0 = envReal("S4_DP", 0.003);
    const Real d = envReal("S4_D", 0.019);
    const Real lateral = envReal("S4_LATERAL", 0.114); // ~6 d
    const Real body_length = lateral;
    const Real body_height = lateral;
    const Real body_width = d; // z = thickness
    const Real boundary_width = 3.0 * dp_0;
    const Real lateral_shell = 2.5 * dp_0;
    // Keep at least a mid-plane band even when d ≈ 3 dp.
    const Real z_shell = std::min(Real(0.35) * dp_0, Real(0.2) * d);
    const Real sigma = envReal("S4_SIGMA", 3.54e7);
    const Real mu0 = static_cast<Real>(4.0e-7 * Pi);
    const Real nu = 1.0 / mu0;
    const Real omega = envReal("S4_OMEGA", static_cast<Real>(2.0 * Pi * 50.0));
    const Real B0 = envReal("S4_B0", 1.0e-3);
    const Real max_bx_rel = envReal("S4_MAX_BX_REL", 0.15);
    const Real max_jy_rel = envReal("S4_MAX_JY_REL", 0.15);
    const std::string report_dir = envString("S4_REPORT_DIR", "slab_harmonic_inject_ay_report");
    const Cplx k = branchK(omega, mu0, sigma);
    const Real z0 = Real(0.5) * d;

    AphiLhsTestBody test_body(dp_0, body_length, body_height, body_width, boundary_width, ac, av);
    IOEnvironment io_environment(test_body.sph_system);
    AphiVariableNames names;
    const AphiJouleHeatingFieldNames joule_fields;
    RegisterAphiJouleHeatingFieldsCK register_joule(test_body.body, joule_fields);
    (void)register_joule;

    StateDynamics<MainExecutionPolicy, InitializeAphiVariablesCK> init(test_body.body, sigma, nu, names);
    StateDynamics<MainExecutionPolicy, SetAphiMaterialPropertiesCK> set_mat(test_body.body, sigma, nu, names.material);

    InteractionDynamicsCK<MainExecutionPolicy, AphiComputeScalarPhiGradientCK<Inner<>>> compute_grad_phi(
        test_body.inner(), names.solution, joule_fields);
    StateDynamics<MainExecutionPolicy, AphiComputeFrequencyElectricFieldCK> compute_e(test_body.body, omega,
                                                                                      names.solution, joule_fields);
    StateDynamics<MainExecutionPolicy, AphiComputeJouleHeatSourceCK> compute_joule(test_body.body, names.material,
                                                                                   joule_fields);

    init.exec();
    set_mat.exec();
    hostAssignSlabAyExact(test_body.body.getBaseParticles(), names.solution, B0, k, d, z0);
    test_body.updateRelations();

    const std::string b_real = "SlabInjectBReal";
    const std::string b_imag = "SlabInjectBImag";
    execBodyCurlBFromADiagnostic(test_body.body, test_body.inner(), names, b_real, b_imag,
                                 AphiBCurlDiagnosticMode::BCorrectedGrad);
    compute_grad_phi.exec();
    compute_e.exec();
    compute_joule.exec();

    const SlabCoreMetrics metrics =
        evaluateCore(test_body.body.getBaseParticles(), b_real, b_imag, joule_fields, B0, k, d, z0, mu0, body_length,
                     body_height, body_width, lateral_shell, z_shell);

    const bool passed = metrics.count > 0 && metrics.rms_bx_rel <= max_bx_rel && metrics.rms_jy_rel <= max_jy_rel;

    std::filesystem::create_directories(report_dir);
    {
        std::ofstream out(report_dir + "/summary.csv");
        out << "dp,d,lateral,particles,core_count,skin_depth_m,rms_bx_rel,rms_jy_rel,passed,"
               "note\n";
        const Real skin = std::sqrt(Real(2) / (omega * mu0 * sigma));
        out << dp_0 << "," << d << "," << lateral << "," << test_body.body.getBaseParticles().TotalRealParticles()
            << "," << metrics.count << "," << skin << "," << metrics.rms_bx_rel << "," << metrics.rms_jy_rel << ","
            << (passed ? 1 : 0) << ",inject_Ay_only_no_BVP_solve\n";
    }

    std::cout << "test_3d_aphi_ck_slab_harmonic_inject_ay"
              << " dp=" << dp_0 << " d=" << d
              << " particles=" << test_body.body.getBaseParticles().TotalRealParticles()
              << " core_count=" << metrics.count << " rms_bx_rel=" << metrics.rms_bx_rel
              << " rms_jy_rel=" << metrics.rms_jy_rel << " passed=" << (passed ? 1 : 0)
              << " note=inject_Ay_only_no_BVP_solve" << std::endl;
    return passed ? 0 : 1;
}
