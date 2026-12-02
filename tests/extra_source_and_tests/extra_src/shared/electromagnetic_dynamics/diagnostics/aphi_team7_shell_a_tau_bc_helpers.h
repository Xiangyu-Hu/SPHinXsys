#ifndef APHI_TEAM7_SHELL_A_TAU_BC_HELPERS_H
#define APHI_TEAM7_SHELL_A_TAU_BC_HELPERS_H

/**
 * F9: soft tangential A BC on air AABB shell vs coil Biot–Savart A_τ.
 * Env: TEAM7_SHELL_A_TAU_BC=1, TEAM7_SHELL_A_TAU_PENALTY, TEAM7_SHELL_A_TAU_SHELL_DP,
 *      TEAM7_SHELL_A_TAU_TARGET_SCALE (default 1 = open-space BS; not C1 full cover).
 */

#include "electromagnetic_dynamics/aphi_block_jacobi_preconditioner_ck.h"
#include "electromagnetic_dynamics/aphi_field_names_ck.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_geometry_config.h"
#include "electromagnetic_dynamics/test_helpers/aphi_test_device_sync.h"

#include <cmath>
#include <iostream>
#include <thread>
#include <vector>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

struct ShellATauBcTag
{
    bool active = false;
    Vecd n = Vecd::Zero();
    Vecd a_bs_re = Vecd::Zero();
    Vecd a_bs_im = Vecd::Zero();
};

struct ShellATauBcCensus
{
    size_t active = 0;
    Real penalty = 0.0;
    Real target_scale = 1.0;
    Real shell_m = 0.0;
};

inline Vecd shellProjectTangential(const Vecd &a, const Vecd &n)
{
    return a - (a.dot(n)) * n;
}

inline Vecd shellOutwardNormalOnAabb(const Vecd &x, const Vecd &lo, const Vecd &hi)
{
    const Real dx0 = x[0] - lo[0];
    const Real dx1 = hi[0] - x[0];
    const Real dy0 = x[1] - lo[1];
    const Real dy1 = hi[1] - x[1];
    const Real dz0 = x[2] - lo[2];
    const Real dz1 = hi[2] - x[2];
    Real best = dx0;
    Vecd n(-1.0, 0.0, 0.0);
    auto consider = [&](Real d, const Vecd &cand) {
        if (d < best)
        {
            best = d;
            n = cand;
        }
    };
    consider(dx1, Vecd(1.0, 0.0, 0.0));
    consider(dy0, Vecd(0.0, -1.0, 0.0));
    consider(dy1, Vecd(0.0, 1.0, 0.0));
    consider(dz0, Vecd(0.0, 0.0, -1.0));
    consider(dz1, Vecd(0.0, 0.0, 1.0));
    return n;
}

inline Real shellDistToAabb(const Vecd &x, const Vecd &lo, const Vecd &hi)
{
    const Real dx = std::min(x[0] - lo[0], hi[0] - x[0]);
    const Real dy = std::min(x[1] - lo[1], hi[1] - x[1]);
    const Real dz = std::min(x[2] - lo[2], hi[2] - x[2]);
    return std::min(dx, std::min(dy, dz));
}

struct ShellBsCoilSource
{
    Vecd position = Vecd::Zero();
    Real volume = 0.0;
    Vecd j_real = Vecd::Zero();
    Vecd j_imag = Vecd::Zero();
};

inline StdVec<ShellBsCoilSource> hostCollectShellBcCoilSourcesFromRhs(BaseParticles &coil_particles,
                                                                      const AphiBlockNames &rhs_block)
{
    syncVariableToHost<Vecd>(coil_particles, "Position");
    syncVariableToHost<Real>(coil_particles, "VolumetricMeasure");
    syncVariableToHost<Vecd>(coil_particles, rhs_block.a_real);
    syncVariableToHost<Vecd>(coil_particles, rhs_block.a_imag);
    const Vecd *pos = coil_particles.getVariableDataByName<Vecd>("Position");
    const Real *vol = coil_particles.getVariableDataByName<Real>("VolumetricMeasure");
    const Vecd *jr = coil_particles.getVariableDataByName<Vecd>(rhs_block.a_real);
    const Vecd *ji = coil_particles.getVariableDataByName<Vecd>(rhs_block.a_imag);
    const size_t n = coil_particles.TotalRealParticles();
    StdVec<ShellBsCoilSource> out;
    out.reserve(n);
    for (size_t i = 0; i != n; ++i)
    {
        ShellBsCoilSource s;
        s.position = pos[i];
        s.volume = vol[i];
        s.j_real = jr[i];
        s.j_imag = ji[i];
        out.push_back(s);
    }
    return out;
}

inline void hostShellBiotSavartA(const StdVec<ShellBsCoilSource> &sources, const Vecd &x, Real soft_m, Vecd &a_re,
                                 Vecd &a_im)
{
    a_re = Vecd::Zero();
    a_im = Vecd::Zero();
    const Real pref = (Real(4.0e-7) * Pi) / (Real(4) * Pi);
    const Real soft2 = soft_m * soft_m;
    for (const ShellBsCoilSource &s : sources)
    {
        const Vecd rvec = x - s.position;
        const Real r2 = rvec.squaredNorm();
        if (r2 < soft2)
        {
            continue;
        }
        const Real w = pref * s.volume / std::sqrt(r2);
        a_re += w * s.j_real;
        a_im += w * s.j_imag;
    }
}

inline StdVec<ShellATauBcTag> buildTeam7ShellATauBcTags(BaseParticles &air_particles, BaseParticles &coil_particles,
                                                        const AphiBlockNames &coil_rhs_block,
                                                        const AphiTeam7NativeGeometryConfig &geom, Real shell_m,
                                                        Real target_scale, Real soft_m)
{
    const Vecd lo = geom.air_box_lower;
    const Vecd hi = geom.air_box_upper;
    syncVariableToHost<Vecd>(air_particles, "Position");
    const Vecd *pos = air_particles.getVariableDataByName<Vecd>("Position");
    const size_t n = air_particles.TotalRealParticles();
    StdVec<ShellATauBcTag> tags(n);
    StdVec<size_t> active_ids;
    active_ids.reserve(n / 20);
    for (size_t i = 0; i != n; ++i)
    {
        if (shellDistToAabb(pos[i], lo, hi) <= shell_m)
        {
            tags[i].active = true;
            tags[i].n = shellOutwardNormalOnAabb(pos[i], lo, hi);
            active_ids.push_back(i);
        }
    }

    const StdVec<ShellBsCoilSource> coil = hostCollectShellBcCoilSourcesFromRhs(coil_particles, coil_rhs_block);
    const UnsignedInt n_threads = static_cast<UnsignedInt>(
        std::max(1, static_cast<int>(parseTeam7EnvReal("TEAM7_SHELL_A_TAU_BS_THREADS",
                                                       Real(std::thread::hardware_concurrency())))));
    StdVec<std::thread> workers;
    workers.reserve(n_threads);
    for (UnsignedInt t = 0; t != n_threads; ++t)
    {
        workers.emplace_back([&, t]() {
            for (size_t k = t; k < active_ids.size(); k += n_threads)
            {
                const size_t i = active_ids[k];
                Vecd a_re, a_im;
                hostShellBiotSavartA(coil, pos[i], soft_m, a_re, a_im);
                tags[i].a_bs_re = target_scale * a_re;
                tags[i].a_bs_im = target_scale * a_im;
            }
        });
    }
    for (std::thread &th : workers)
    {
        th.join();
    }
    return tags;
}

inline void hostAddShellATauPenaltyToLhs(BaseParticles &particles, const AphiBlockNames &input_block,
                                         const AphiBlockNames &output_block, const StdVec<ShellATauBcTag> &tags,
                                         Real penalty)
{
    if (tags.empty() || penalty == Real(0))
    {
        return;
    }
    syncVariableToHost<Vecd>(particles, input_block.a_real);
    syncVariableToHost<Vecd>(particles, input_block.a_imag);
    syncVariableToHost<Vecd>(particles, output_block.a_real);
    syncVariableToHost<Vecd>(particles, output_block.a_imag);
    const Vecd *a_re = particles.getVariableDataByName<Vecd>(input_block.a_real);
    const Vecd *a_im = particles.getVariableDataByName<Vecd>(input_block.a_imag);
    Vecd *lhs_re = particles.getVariableDataByName<Vecd>(output_block.a_real);
    Vecd *lhs_im = particles.getVariableDataByName<Vecd>(output_block.a_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n && i < tags.size(); ++i)
    {
        if (!tags[i].active)
        {
            continue;
        }
        lhs_re[i] += penalty * shellProjectTangential(a_re[i], tags[i].n);
        lhs_im[i] += penalty * shellProjectTangential(a_im[i], tags[i].n);
    }
    syncVariableToDevice<Vecd>(particles, output_block.a_real);
    syncVariableToDevice<Vecd>(particles, output_block.a_imag);
}

inline void hostAddShellATauPenaltyToRhs(BaseParticles &particles, const AphiBlockNames &rhs_block,
                                         const StdVec<ShellATauBcTag> &tags, Real penalty)
{
    if (tags.empty() || penalty == Real(0))
    {
        return;
    }
    syncVariableToHost<Vecd>(particles, rhs_block.a_real);
    syncVariableToHost<Vecd>(particles, rhs_block.a_imag);
    Vecd *rhs_re = particles.getVariableDataByName<Vecd>(rhs_block.a_real);
    Vecd *rhs_im = particles.getVariableDataByName<Vecd>(rhs_block.a_imag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n && i < tags.size(); ++i)
    {
        if (!tags[i].active)
        {
            continue;
        }
        rhs_re[i] += penalty * shellProjectTangential(tags[i].a_bs_re, tags[i].n);
        rhs_im[i] += penalty * shellProjectTangential(tags[i].a_bs_im, tags[i].n);
    }
    syncVariableToDevice<Vecd>(particles, rhs_block.a_real);
    syncVariableToDevice<Vecd>(particles, rhs_block.a_imag);
}

inline void hostAddShellATauPenaltyToJacobiDiag(BaseParticles &particles, const StdVec<ShellATauBcTag> &tags,
                                                Real penalty,
                                                const AphiBlockJacobiDiagonalNames &diag = AphiBlockJacobiDiagonalNames{})
{
    if (tags.empty() || penalty == Real(0))
    {
        return;
    }
    syncVariableToHost<Real>(particles, diag.laplace_a_diag);
    Real *diag_a = particles.getVariableDataByName<Real>(diag.laplace_a_diag);
    const size_t n = particles.TotalRealParticles();
    for (size_t i = 0; i != n && i < tags.size(); ++i)
    {
        if (tags[i].active)
        {
            // Scalar Jacobi: penalize tangential projector energy (~2/3 on average).
            diag_a[i] += penalty;
        }
    }
    syncVariableToDevice<Real>(particles, diag.laplace_a_diag);
}

inline ShellATauBcCensus censusShellATauTags(const StdVec<ShellATauBcTag> &tags, Real penalty, Real target_scale,
                                             Real shell_m)
{
    ShellATauBcCensus c;
    c.penalty = penalty;
    c.target_scale = target_scale;
    c.shell_m = shell_m;
    for (const ShellATauBcTag &t : tags)
    {
        if (t.active)
        {
            ++c.active;
        }
    }
    return c;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_TEAM7_SHELL_A_TAU_BC_HELPERS_H
