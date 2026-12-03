#ifndef APHI_SLAB_HARMONIC_HELPERS_H
#define APHI_SLAB_HARMONIC_HELPERS_H

/**
 * 1D harmonic slab (exp(+iωt)), thickness d along z, mid-plane z0:
 *   k^2 = i ω μ σ, Re(k)>0
 *   Bx = B0 cosh(kz)/cosh(kd/2)
 *   Ay = -B0 sinh(kz)/(k cosh(kd/2)), Ax=Az=0, φ=0
 *   Jy = (1/μ) dBx/dz
 *
 * P3 solve: Dirichlet Ay on z-faces via penalty; measure core away from lateral edges.
 */
#include "electromagnetic_dynamics/aphi_field_names_ck.h"
#include "electromagnetic_dynamics/aphi_joule_heating_ck.h"
#include "electromagnetic_dynamics/aphi_block_jacobi_preconditioner_ck.h"
#include "electromagnetic_dynamics/test_helpers/aphi_test_device_sync.h"
#include "sphinxsys.h"

#include <cmath>
#include <complex>
#include <vector>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

using SlabCplx = std::complex<Real>;

inline SlabCplx slabBranchK(Real omega, Real mu, Real sigma)
{
    SlabCplx k = std::sqrt(SlabCplx(0, omega * mu * sigma));
    if (k.real() < Real(0))
    {
        k = -k;
    }
    return k;
}

inline SlabCplx slabAyExact(Real B0, SlabCplx k, Real d, Real z)
{
    const SlabCplx denom = k * std::cosh(k * (Real(0.5) * d));
    return -B0 * std::sinh(k * z) / denom;
}

inline SlabCplx slabBxExact(Real B0, SlabCplx k, Real d, Real z)
{
    return B0 * std::cosh(k * z) / std::cosh(k * (Real(0.5) * d));
}

inline SlabCplx slabJyExact(Real B0, SlabCplx k, Real d, Real z, Real mu)
{
    return (B0 * k * std::sinh(k * z) / std::cosh(k * (Real(0.5) * d))) / mu;
}

inline void hostAssignSlabAyExact(BaseParticles &particles, const AphiBlockNames &block, Real B0, SlabCplx k, Real d,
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
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        const Real z = pos[i][2] - z0;
        const SlabCplx ay = slabAyExact(B0, k, d, z);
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

struct SlabZFaceTag
{
    bool on_z_face = false;
    Real ay_bc_re = 0.0;
    Real ay_bc_im = 0.0;
};

inline StdVec<SlabZFaceTag> tagSlabZFaceParticles(BaseParticles &particles, Real d, Real z0, Real shell, Real B0,
                                                  SlabCplx k)
{
    syncVariableToHost<Vecd>(particles, "Position");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const size_t n = particles.TotalRealParticles();
    StdVec<SlabZFaceTag> tags(n);
    for (size_t i = 0; i != n; ++i)
    {
        const Real z = pos[i][2] - z0;
        if (std::fabs(std::fabs(z) - Real(0.5) * d) > shell)
        {
            continue;
        }
        const SlabCplx ay = slabAyExact(B0, k, d, z);
        tags[i].on_z_face = true;
        tags[i].ay_bc_re = ay.real();
        tags[i].ay_bc_im = ay.imag();
    }
    return tags;
}

inline size_t countSlabZFaceTags(const StdVec<SlabZFaceTag> &tags)
{
    size_t c = 0;
    for (const auto &t : tags)
    {
        if (t.on_z_face)
        {
            ++c;
        }
    }
    return c;
}

/** lhs_A += pen * A ; used in matvec for Dirichlet. */
inline void hostAddSlabAyDirichletPenaltyToLhs(BaseParticles &particles, const AphiBlockNames &input_block,
                                               const AphiBlockNames &output_block, const StdVec<SlabZFaceTag> &tags,
                                               Real penalty)
{
    syncVariableToHost<Vecd>(particles, input_block.a_real);
    syncVariableToHost<Vecd>(particles, input_block.a_imag);
    syncVariableToHost<Vecd>(particles, output_block.a_real);
    syncVariableToHost<Vecd>(particles, output_block.a_imag);
    const Vecd *a_re = particles.getVariableDataByName<Vecd>(input_block.a_real);
    const Vecd *a_im = particles.getVariableDataByName<Vecd>(input_block.a_imag);
    Vecd *lhs_re = particles.getVariableDataByName<Vecd>(output_block.a_real);
    Vecd *lhs_im = particles.getVariableDataByName<Vecd>(output_block.a_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        if (i >= tags.size() || !tags[i].on_z_face)
        {
            continue;
        }
        // Enforce full A≈(0,Ay,0) on faces: penalize all components.
        lhs_re[i] += penalty * a_re[i];
        lhs_im[i] += penalty * a_im[i];
    }
    syncVariableToDevice<Vecd>(particles, output_block.a_real);
    syncVariableToDevice<Vecd>(particles, output_block.a_imag);
}

/** rhs_A = pen * A_bc (Ay only; Ax=Az=0). Clears φ RHS when clear_all. */
inline void hostSetSlabAyDirichletPenaltyRhs(BaseParticles &particles, const AphiBlockNames &rhs_block,
                                             const StdVec<SlabZFaceTag> &tags, Real penalty, bool clear_all)
{
    syncVariableToHost<Vecd>(particles, rhs_block.a_real);
    syncVariableToHost<Vecd>(particles, rhs_block.a_imag);
    syncVariableToHost<Real>(particles, rhs_block.phi_real);
    syncVariableToHost<Real>(particles, rhs_block.phi_imag);
    Vecd *rhs_re = particles.getVariableDataByName<Vecd>(rhs_block.a_real);
    Vecd *rhs_im = particles.getVariableDataByName<Vecd>(rhs_block.a_imag);
    Real *rhs_phi_re = particles.getVariableDataByName<Real>(rhs_block.phi_real);
    Real *rhs_phi_im = particles.getVariableDataByName<Real>(rhs_block.phi_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        if (clear_all)
        {
            rhs_re[i] = Vecd::Zero();
            rhs_im[i] = Vecd::Zero();
            rhs_phi_re[i] = 0.0;
            rhs_phi_im[i] = 0.0;
        }
        if (i >= tags.size() || !tags[i].on_z_face)
        {
            continue;
        }
        rhs_re[i] = Vecd(0.0, penalty * tags[i].ay_bc_re, 0.0);
        rhs_im[i] = Vecd(0.0, penalty * tags[i].ay_bc_im, 0.0);
    }
    syncVariableToDevice<Vecd>(particles, rhs_block.a_real);
    syncVariableToDevice<Vecd>(particles, rhs_block.a_imag);
    syncVariableToDevice<Real>(particles, rhs_block.phi_real);
    syncVariableToDevice<Real>(particles, rhs_block.phi_imag);
}

inline void hostAddSlabAyDirichletPenaltyToJacobiDiag(BaseParticles &particles, const StdVec<SlabZFaceTag> &tags,
                                                     Real penalty,
                                                     const AphiBlockJacobiDiagonalNames &diag = AphiBlockJacobiDiagonalNames{})
{
    syncVariableToHost<Real>(particles, diag.laplace_a_diag);
    Real *diag_a = particles.getVariableDataByName<Real>(diag.laplace_a_diag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        if (i < tags.size() && tags[i].on_z_face)
        {
            diag_a[i] += penalty;
        }
    }
    syncVariableToDevice<Real>(particles, diag.laplace_a_diag);
}

inline bool isSlabInteriorParticle(const Vecd &position, Real length, Real height, Real width, Real lateral_shell,
                                   Real z_shell)
{
    const Real dx = std::min(position[0], length - position[0]);
    const Real dy = std::min(position[1], height - position[1]);
    const Real dz = std::min(position[2], width - position[2]);
    return dx > lateral_shell && dy > lateral_shell && dz > z_shell;
}

struct SlabCoreMetrics
{
    Real rms_bx_rel = 0;
    Real rms_jy_rel = 0;
    Real rms_ay_rel = 0;
    Real power_num = 0; // ∫ |Jy|^2/(2σ) dV  (peak phasor convention)
    Real power_ref = 0;
    Real power_rel = 0;
    size_t count = 0;
};

inline SlabCoreMetrics evaluateSlabCore(BaseParticles &particles, const std::string &b_real_name,
                                        const std::string &b_imag_name, const AphiBlockNames &solution,
                                        const AphiJouleHeatingFieldNames &joule, Real B0, SlabCplx k, Real d, Real z0,
                                        Real mu, Real sigma, Real length, Real height, Real width, Real lateral_shell,
                                        Real z_shell)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    syncVariableToHost<Vecd>(particles, b_real_name);
    syncVariableToHost<Vecd>(particles, b_imag_name);
    syncVariableToHost<Vecd>(particles, solution.a_real);
    syncVariableToHost<Vecd>(particles, solution.a_imag);
    syncVariableToHost<Vecd>(particles, joule.current_density_real);
    syncVariableToHost<Vecd>(particles, joule.current_density_imag);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const Vecd *br = particles.getVariableDataByName<Vecd>(b_real_name);
    const Vecd *bi = particles.getVariableDataByName<Vecd>(b_imag_name);
    const Vecd *ar = particles.getVariableDataByName<Vecd>(solution.a_real);
    const Vecd *ai = particles.getVariableDataByName<Vecd>(solution.a_imag);
    const Vecd *jr = particles.getVariableDataByName<Vecd>(joule.current_density_real);
    const Vecd *ji = particles.getVariableDataByName<Vecd>(joule.current_density_imag);

    Real sum_bx = 0, sum_bx_ref = 0, sum_jy = 0, sum_jy_ref = 0, sum_ay = 0, sum_ay_ref = 0;
    SlabCoreMetrics m;
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        if (!isSlabInteriorParticle(pos[i], length, height, width, lateral_shell, z_shell))
        {
            continue;
        }
        const Real z = pos[i][2] - z0;
        const SlabCplx bx_ref = slabBxExact(B0, k, d, z);
        const SlabCplx jy_ref = slabJyExact(B0, k, d, z, mu);
        const SlabCplx ay_ref = slabAyExact(B0, k, d, z);
        const SlabCplx bx_num(br[i][0], bi[i][0]);
        const SlabCplx jy_e(jr[i][1], ji[i][1]);
        const SlabCplx ay_num(ar[i][1], ai[i][1]);
        sum_bx += std::norm(bx_num - bx_ref);
        sum_bx_ref += std::norm(bx_ref);
        sum_jy += std::norm(jy_e - jy_ref);
        sum_jy_ref += std::norm(jy_ref);
        sum_ay += std::norm(ay_num - ay_ref);
        sum_ay_ref += std::norm(ay_ref);
        const Real j2 = std::norm(jy_e);
        const Real j2_ref = std::norm(jy_ref);
        m.power_num += (j2 / (Real(2) * sigma)) * vol[i];
        m.power_ref += (j2_ref / (Real(2) * sigma)) * vol[i];
        ++m.count;
    }
    if (m.count > 0)
    {
        m.rms_bx_rel = sum_bx_ref > TinyReal ? std::sqrt(sum_bx / sum_bx_ref) : std::sqrt(sum_bx);
        m.rms_jy_rel = sum_jy_ref > TinyReal ? std::sqrt(sum_jy / sum_jy_ref) : std::sqrt(sum_jy);
        m.rms_ay_rel = sum_ay_ref > TinyReal ? std::sqrt(sum_ay / sum_ay_ref) : std::sqrt(sum_ay);
        m.power_rel = m.power_ref > TinyReal ? std::fabs(m.power_num - m.power_ref) / m.power_ref
                                             : std::fabs(m.power_num);
    }
    return m;
}

inline AphiLhsAssemblyOptions slabHarmonicSolveOptions(Real omega, Real phi_gauge_penalty)
{
    AphiLhsAssemblyOptions options;
    options.omega = omega;
    options.terms.laplace_a = true;
    options.terms.reaction = true;
    options.terms.laplace_phi = true;
    options.terms.grad_phi_coupling = false;
    options.terms.div_sigma_a_coupling = false;
    options.use_phi_gauge_penalty = true;
    options.phi_gauge_penalty = phi_gauge_penalty;
    options.use_a_divergence_penalty = false;
    return options;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_SLAB_HARMONIC_HELPERS_H
