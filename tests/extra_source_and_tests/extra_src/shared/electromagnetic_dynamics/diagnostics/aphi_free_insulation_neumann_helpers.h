#ifndef APHI_FREE_INSULATION_NEUMANN_HELPERS_H
#define APHI_FREE_INSULATION_NEUMANN_HELPERS_H

/**
 * Free-insulation Neumann for the φ equation (exp(+iωt)):
 *   ∂n φ = -iω A·n
 *   ⇒  ∂n φ_re =  ω A_im·n
 *      ∂n φ_im = -ω A_re·n
 *
 * Particle strong-form pair Laplace has no V_i on the residual. Surface MMS fits show
 *   α_fit * (V/h) ≈ 1/h  (α_fit ≈ 1/V), so the dp-invariant weight is w_i = 1/h_surf.
 * Optional scale_alpha (MMS) stays O(1) after this choice:
 *   rhs_φ += scale_alpha * σ (∂n φ) w_i
 *
 * Box: axis-aligned outer normals. TEAM7 plate: Shape normals.
 * Track-3: use tiny/no φ-gauge (strong gauge without p·φ on RHS drives φ→0).
 */
#include "electromagnetic_dynamics/aphi_field_names_ck.h"
#include "electromagnetic_dynamics/aphi_joule_heating_ck.h"
#include "electromagnetic_dynamics/test_helpers/aphi_test_device_sync.h"
#include "sphinxsys.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

struct FreeInsulationSurfaceTag
{
    bool on_surface = false;
    bool is_edge = false; // ≥2 faces (corner/edge)
    Vecd normal = Vecd::Zero();
    Real weight = 0.0; // dp-invariant: 1 / h_surf (not V/h)
};

struct FreeInsulationSurfaceCensus
{
    size_t surface_count = 0;
    size_t face_count = 0;
    size_t edge_count = 0;
    Real total_weight = 0.0;
};

/** Axis-aligned box [0,L]×[0,H]×[0,W]; particles within shell_thickness of a face. */
inline StdVec<FreeInsulationSurfaceTag> tagAxisAlignedBoxSurfaceParticles(
    BaseParticles &particles, Real length, Real height, Real width, Real shell_thickness, Real h_surf)
{
    syncVariableToHost<Vecd>(particles, "Position");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const size_t n = particles.TotalRealParticles();
    StdVec<FreeInsulationSurfaceTag> tags(n);
    const Real h = std::max(h_surf, TinyReal);
    const Real w_surf = Real(1) / h; // matches α_fit*(V/h)≈1/h from MMS (strong-form Laplace)
    for (size_t i = 0; i != n; ++i)
    {
        const Real x = pos[i][0];
        const Real y = pos[i][1];
        const Real z = pos[i][2];
        int face_hits = 0;
        Vecd nvec = Vecd::Zero();
        if (x <= shell_thickness)
        {
            nvec += Vecd(-1.0, 0.0, 0.0);
            ++face_hits;
        }
        if (x >= length - shell_thickness)
        {
            nvec += Vecd(1.0, 0.0, 0.0);
            ++face_hits;
        }
        if (y <= shell_thickness)
        {
            nvec += Vecd(0.0, -1.0, 0.0);
            ++face_hits;
        }
        if (y >= height - shell_thickness)
        {
            nvec += Vecd(0.0, 1.0, 0.0);
            ++face_hits;
        }
        if (z <= shell_thickness)
        {
            nvec += Vecd(0.0, 0.0, -1.0);
            ++face_hits;
        }
        if (z >= width - shell_thickness)
        {
            nvec += Vecd(0.0, 0.0, 1.0);
            ++face_hits;
        }
        if (face_hits == 0)
        {
            continue;
        }
        const Real nn = nvec.norm();
        if (nn > TinyReal)
        {
            nvec /= nn;
        }
        tags[i].on_surface = true;
        tags[i].is_edge = face_hits >= 2;
        tags[i].normal = nvec;
        tags[i].weight = w_surf;
    }
    return tags;
}

inline FreeInsulationSurfaceCensus censusSurfaceTags(const StdVec<FreeInsulationSurfaceTag> &tags)
{
    FreeInsulationSurfaceCensus c;
    for (const auto &t : tags)
    {
        if (!t.on_surface)
        {
            continue;
        }
        ++c.surface_count;
        c.total_weight += t.weight;
        if (t.is_edge)
        {
            ++c.edge_count;
        }
        else
        {
            ++c.face_count;
        }
    }
    return c;
}

struct FreeInsulationScaleFit
{
    Real alpha = 1.0;           // least-squares: alpha * neu_unit ≈ mms_lhs on surface
    Real rms_mms_surf = 0.0;    // ||L(φ_ex)|| on surface
    Real rms_neu_unit = 0.0;    // ||σ(∂nφ)w|| on surface (alpha=1)
    Real rms_fit_resid = 0.0;   // ||alpha*neu - mms|| / ||mms||
    Real cosine = 0.0;          // alignment of neu_unit vs mms
    Real rms_mms_core = 0.0;    // ||L(φ_ex)|| off-surface (should be ≪ surf if Laplace of linear)
    size_t surface_count = 0;
    size_t core_count = 0;
};

/** Unit Neumann (alpha=1): (re,im) = σ w (∂nφ_re, ∂nφ_im). */
inline void freeInsulationNeumannUnitPhi(Real sigma, Real weight, Real omega, const Vecd &a_re, const Vecd &a_im,
                                         const Vecd &nvec, Real &out_re, Real &out_im)
{
    const Real dn_re = omega * a_im.dot(nvec);
    const Real dn_im = -omega * a_re.dot(nvec);
    const Real scale = sigma * weight;
    out_re = scale * dn_re;
    out_im = scale * dn_im;
}

/**
 * Fit alpha from names.lhs.phi (after apply on exact φ) vs unit Neumann on surface tags.
 * Prefer gauge-off (or tiny gauge) apply so volume p·φ does not dominate the fit.
 */
inline FreeInsulationScaleFit fitFreeInsulationNeumannScaleFromLhs(BaseParticles &particles,
                                                                   const AphiVariableNames &names,
                                                                   const StdVec<FreeInsulationSurfaceTag> &tags,
                                                                   Real omega)
{
    FreeInsulationScaleFit fit;
    syncVariableToHost<Vecd>(particles, names.solution.a_real);
    syncVariableToHost<Vecd>(particles, names.solution.a_imag);
    syncVariableToHost<Real>(particles, names.material.sigma);
    syncVariableToHost<Real>(particles, names.lhs.phi_real);
    syncVariableToHost<Real>(particles, names.lhs.phi_imag);
    const Vecd *a_re = particles.getVariableDataByName<Vecd>(names.solution.a_real);
    const Vecd *a_im = particles.getVariableDataByName<Vecd>(names.solution.a_imag);
    const Real *sigma = particles.getVariableDataByName<Real>(names.material.sigma);
    const Real *lhs_re = particles.getVariableDataByName<Real>(names.lhs.phi_real);
    const Real *lhs_im = particles.getVariableDataByName<Real>(names.lhs.phi_imag);
    const size_t n = particles.TotalRealParticles();

    Real dot_neu_mms = 0.0;
    Real neu_norm2 = 0.0;
    Real mms_norm2 = 0.0;
    Real mms_core2 = 0.0;
    for (size_t i = 0; i != n; ++i)
    {
        const Real m2 = lhs_re[i] * lhs_re[i] + lhs_im[i] * lhs_im[i];
        if (i >= tags.size() || !tags[i].on_surface)
        {
            mms_core2 += m2;
            ++fit.core_count;
            continue;
        }
        Real neu_re = 0.0;
        Real neu_im = 0.0;
        freeInsulationNeumannUnitPhi(sigma[i], tags[i].weight, omega, a_re[i], a_im[i], tags[i].normal, neu_re,
                                     neu_im);
        dot_neu_mms += neu_re * lhs_re[i] + neu_im * lhs_im[i];
        neu_norm2 += neu_re * neu_re + neu_im * neu_im;
        mms_norm2 += m2;
        ++fit.surface_count;
    }
    if (fit.surface_count > 0)
    {
        fit.rms_mms_surf = std::sqrt(mms_norm2 / static_cast<Real>(fit.surface_count));
        fit.rms_neu_unit = std::sqrt(neu_norm2 / static_cast<Real>(fit.surface_count));
    }
    if (fit.core_count > 0)
    {
        fit.rms_mms_core = std::sqrt(mms_core2 / static_cast<Real>(fit.core_count));
    }
    if (neu_norm2 > TinyReal)
    {
        fit.alpha = dot_neu_mms / neu_norm2;
    }
    if (neu_norm2 > TinyReal && mms_norm2 > TinyReal)
    {
        fit.cosine = dot_neu_mms / std::sqrt(neu_norm2 * mms_norm2);
    }
    Real resid2 = 0.0;
    for (size_t i = 0; i != n; ++i)
    {
        if (i >= tags.size() || !tags[i].on_surface)
        {
            continue;
        }
        Real neu_re = 0.0;
        Real neu_im = 0.0;
        freeInsulationNeumannUnitPhi(sigma[i], tags[i].weight, omega, a_re[i], a_im[i], tags[i].normal, neu_re,
                                     neu_im);
        const Real dr = fit.alpha * neu_re - lhs_re[i];
        const Real di = fit.alpha * neu_im - lhs_im[i];
        resid2 += dr * dr + di * di;
    }
    if (mms_norm2 > TinyReal)
    {
        fit.rms_fit_resid = std::sqrt(resid2 / mms_norm2);
    }
    return fit;
}

/**
 * Add free-insulation Neumann into rhs.phi (does not clear other RHS components).
 * Uses A from solution block; σ from material.sigma.
 * clear_phi_rhs_first: zero only φ RHS channels before adding.
 * scale_alpha: MMS-calibrated multiplier on σ(∂nφ)w (default 1 = raw V/h basis).
 */
inline void hostAddFreeInsulationNeumannPhiRhs(BaseParticles &particles, const AphiVariableNames &names,
                                               const StdVec<FreeInsulationSurfaceTag> &tags, Real omega,
                                               bool clear_phi_rhs_first, Real scale_alpha = Real(1))
{
    syncVariableToHost<Vecd>(particles, names.solution.a_real);
    syncVariableToHost<Vecd>(particles, names.solution.a_imag);
    syncVariableToHost<Real>(particles, names.material.sigma);
    syncVariableToHost<Real>(particles, names.rhs.phi_real);
    syncVariableToHost<Real>(particles, names.rhs.phi_imag);
    const Vecd *a_re = particles.getVariableDataByName<Vecd>(names.solution.a_real);
    const Vecd *a_im = particles.getVariableDataByName<Vecd>(names.solution.a_imag);
    const Real *sigma = particles.getVariableDataByName<Real>(names.material.sigma);
    Real *rhs_phi_re = particles.getVariableDataByName<Real>(names.rhs.phi_real);
    Real *rhs_phi_im = particles.getVariableDataByName<Real>(names.rhs.phi_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        if (clear_phi_rhs_first)
        {
            rhs_phi_re[i] = 0.0;
            rhs_phi_im[i] = 0.0;
        }
        if (i >= tags.size() || !tags[i].on_surface)
        {
            continue;
        }
        Real neu_re = 0.0;
        Real neu_im = 0.0;
        freeInsulationNeumannUnitPhi(sigma[i], tags[i].weight, omega, a_re[i], a_im[i], tags[i].normal, neu_re,
                                     neu_im);
        rhs_phi_re[i] += scale_alpha * neu_re;
        rhs_phi_im[i] += scale_alpha * neu_im;
    }
    syncVariableToDevice<Real>(particles, names.rhs.phi_real);
    syncVariableToDevice<Real>(particles, names.rhs.phi_imag);
}

/**
 * Coupled GMRES matvec correction: residual = rhs - lhs, physical Lφ = B(A),
 * absorb as lhs_φ ← Lφ - B(A), B = scale_alpha * σ(∂nφ)w.
 */
inline void hostSubtractFreeInsulationNeumannFromLhsPhi(BaseParticles &particles,
                                                        const AphiBlockNames &input_block,
                                                        const AphiBlockNames &output_block,
                                                        const AphiMaterialNames &material,
                                                        const StdVec<FreeInsulationSurfaceTag> &tags, Real omega,
                                                        Real scale_alpha = Real(1))
{
    syncVariableToHost<Vecd>(particles, input_block.a_real);
    syncVariableToHost<Vecd>(particles, input_block.a_imag);
    syncVariableToHost<Real>(particles, material.sigma);
    syncVariableToHost<Real>(particles, output_block.phi_real);
    syncVariableToHost<Real>(particles, output_block.phi_imag);
    const Vecd *a_re = particles.getVariableDataByName<Vecd>(input_block.a_real);
    const Vecd *a_im = particles.getVariableDataByName<Vecd>(input_block.a_imag);
    const Real *sigma = particles.getVariableDataByName<Real>(material.sigma);
    Real *lhs_phi_re = particles.getVariableDataByName<Real>(output_block.phi_real);
    Real *lhs_phi_im = particles.getVariableDataByName<Real>(output_block.phi_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        if (i >= tags.size() || !tags[i].on_surface)
        {
            continue;
        }
        Real neu_re = 0.0;
        Real neu_im = 0.0;
        freeInsulationNeumannUnitPhi(sigma[i], tags[i].weight, omega, a_re[i], a_im[i], tags[i].normal, neu_re,
                                     neu_im);
        lhs_phi_re[i] -= scale_alpha * neu_re;
        lhs_phi_im[i] -= scale_alpha * neu_im;
    }
    syncVariableToDevice<Real>(particles, output_block.phi_real);
    syncVariableToDevice<Real>(particles, output_block.phi_imag);
}

struct FreeInsulationJnMetrics
{
    Real rms_jn_over_jref = 0.0;
    Real max_jn_over_jref = 0.0;
    Real rms_jn_face_over_jref = 0.0;
    Real rms_jn_edge_over_jref = 0.0;
    size_t surface_count = 0;
    size_t face_count = 0;
    size_t edge_count = 0;
};

inline FreeInsulationJnMetrics hostSurfaceJnMetrics(BaseParticles &particles,
                                                    const AphiJouleHeatingFieldNames &joule,
                                                    const StdVec<FreeInsulationSurfaceTag> &tags, Real j_ref)
{
    FreeInsulationJnMetrics m;
    syncVariableToHost<Vecd>(particles, joule.current_density_real);
    syncVariableToHost<Vecd>(particles, joule.current_density_imag);
    const Vecd *jr = particles.getVariableDataByName<Vecd>(joule.current_density_real);
    const Vecd *ji = particles.getVariableDataByName<Vecd>(joule.current_density_imag);
    Real sum2 = 0.0;
    Real sum2_face = 0.0;
    Real sum2_edge = 0.0;
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n && i < tags.size(); ++i)
    {
        if (!tags[i].on_surface)
        {
            continue;
        }
        const Real jn_re = jr[i].dot(tags[i].normal);
        const Real jn_im = ji[i].dot(tags[i].normal);
        const Real jn_abs = std::sqrt(jn_re * jn_re + jn_im * jn_im);
        const Real ratio = jn_abs / (j_ref + TinyReal);
        sum2 += ratio * ratio;
        m.max_jn_over_jref = std::max(m.max_jn_over_jref, ratio);
        ++m.surface_count;
        if (tags[i].is_edge)
        {
            sum2_edge += ratio * ratio;
            ++m.edge_count;
        }
        else
        {
            sum2_face += ratio * ratio;
            ++m.face_count;
        }
    }
    if (m.surface_count > 0)
    {
        m.rms_jn_over_jref = std::sqrt(sum2 / static_cast<Real>(m.surface_count));
    }
    if (m.face_count > 0)
    {
        m.rms_jn_face_over_jref = std::sqrt(sum2_face / static_cast<Real>(m.face_count));
    }
    if (m.edge_count > 0)
    {
        m.rms_jn_edge_over_jref = std::sqrt(sum2_edge / static_cast<Real>(m.edge_count));
    }
    return m;
}

/** TEAM7 plate: tag by |signed_distance| ≤ shell and Shape outer normal. */
inline StdVec<FreeInsulationSurfaceTag> tagShapeShellSurfaceParticles(SPHBody &body, Real shell_thickness_m,
                                                                      Real h_surf)
{
    BaseParticles &particles = body.getBaseParticles();
    syncVariableToHost<Vecd>(particles, "Position");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    Shape &shape = body.getInitialShape();
    const size_t n = particles.TotalRealParticles();
    StdVec<FreeInsulationSurfaceTag> tags(n);
    const Real h = std::max(h_surf, TinyReal);
    const Real w_surf = Real(1) / h;
    for (size_t i = 0; i != n; ++i)
    {
        const Real phi = shape.findSignedDistance(pos[i]);
        if (std::fabs(phi) > shell_thickness_m)
        {
            continue;
        }
        Vecd nvec = shape.findNormalDirection(pos[i]);
        const Real nn = nvec.norm();
        if (nn > TinyReal)
        {
            nvec /= nn;
        }
        tags[i].on_surface = true;
        // Heuristic edge: in-plane normal dominant (same as plate Jn edge split)
        tags[i].is_edge = std::fabs(nvec[2]) <= Real(0.7);
        tags[i].normal = nvec;
        tags[i].weight = w_surf;
    }
    return tags;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_FREE_INSULATION_NEUMANN_HELPERS_H
