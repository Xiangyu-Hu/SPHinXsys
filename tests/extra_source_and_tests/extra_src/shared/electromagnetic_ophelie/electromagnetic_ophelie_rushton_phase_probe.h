/**
 * @file electromagnetic_ophelie_rushton_phase_probe.h
 * @brief Phase-binned radial velocity probes for Si1000 Rushton vs Hall LDA.
 */
#ifndef ELECTROMAGNETIC_OPHELIE_RUSHTON_PHASE_PROBE_H
#define ELECTROMAGNETIC_OPHELIE_RUSHTON_PHASE_PROBE_H

#include "electromagnetic_ophelie_device_sync.h"
#include "electromagnetic_ophelie_rushton_si1000_geometry.h"
#include "electromagnetic_ophelie_fixed_space_probe.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

inline constexpr int kRushtonPhaseMinDeg = -29;
inline constexpr int kRushtonPhaseMaxDeg = 30;
inline constexpr int kRushtonNPhase = kRushtonPhaseMaxDeg - kRushtonPhaseMinDeg + 1; // 60
inline constexpr int kRushtonNRadii = 3;

/** Map continuous angle (deg) into Rice window (−30, 30] then snap to integer bin in [-29,30]. */
inline int rushtonPhaseBinDeg(Real phase_deg_continuous)
{
    // 60° blade period → wrap to (-30, 30]
    Real x = phase_deg_continuous;
    while (x <= Real(-30))
        x += Real(60);
    while (x > Real(30))
        x -= Real(60);
    int bin = static_cast<int>(std::round(x));
    if (bin < kRushtonPhaseMinDeg)
        bin = kRushtonPhaseMinDeg;
    if (bin > kRushtonPhaseMaxDeg)
        bin = kRushtonPhaseMaxDeg;
    return bin;
}

/**
 * Geometric Rice phase (deg): blade family passing probe azimuth → 0.
 * theta_rotor_rad from prescribed drive; positive CCW about +Z.
 */
inline Real rushtonRicePhaseDeg(Real theta_rotor_rad, Real probe_az_rad, Real blade0_rest_az_rad)
{
    const Real rad2deg = Real(180) / Real(3.14159265358979323846);
    const Real blade_az = (blade0_rest_az_rad + theta_rotor_rad) * rad2deg;
    const Real probe_az = probe_az_rad * rad2deg;
    return blade_az - probe_az;
}

struct RushtonVelSample
{
    Vecd vel = Vecd::Zero();
    int n_neighbors = 0;
    Real weight_sum = Real(0);
    Real nearest_dist = Real(-1);
    bool used_fallback = false;
    bool valid = false;
};

inline RushtonVelSample hostSampleFixedSpaceVelocity(BaseParticles &particles, const Vecd &probe, Real kernel_h,
                                                     const StdVec<size_t> &candidates)
{
    RushtonVelSample s;
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Vecd *vel = particles.getVariableDataByName<Vecd>("Velocity");
    Real vx = 0, vy = 0, vz = 0;
    Real best = MaxReal;
    size_t best_i = 0;
    bool have_best = false;
    for (size_t i : candidates)
    {
        if (!std::isfinite(static_cast<double>(pos[i][0])))
            continue;
        const Real r = (pos[i] - probe).norm();
        if (r < best)
        {
            best = r;
            best_i = i;
            have_best = true;
        }
        const Real w = ophelieWendlandProbeWeight(r, kernel_h);
        if (w <= TinyReal)
            continue;
        s.weight_sum += w;
        vx += w * vel[i][0];
        vy += w * vel[i][1];
        vz += w * vel[i][2];
        ++s.n_neighbors;
    }
    if (have_best)
        s.nearest_dist = best;
    if (s.weight_sum > TinyReal && s.n_neighbors >= 2)
    {
        s.vel = Vecd(vx, vy, vz) / s.weight_sum;
        s.valid = std::isfinite(static_cast<double>(s.vel[0]));
        return s;
    }
    // Tight fallback only: nearest particle within 3h (avoid cross-radius contamination).
    const Real rmax = Real(3) * kernel_h;
    if (have_best && best <= rmax && std::isfinite(static_cast<double>(vel[best_i][0])))
    {
        s.vel = vel[best_i];
        s.n_neighbors = 1;
        s.weight_sum = Real(1);
        s.used_fallback = true;
        s.valid = true;
    }
    return s;
}

/** Infer lattice spacing from VolumetricMeasure ≈ dp³ (median of first samples). */
inline Real inferParticleSpacingFromVolume(BaseParticles &particles, size_t sample_cap = 2000)
{
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const size_t n = particles.TotalRealParticles();
    StdVec<Real> spacings;
    spacings.reserve(std::min(n, sample_cap));
    for (size_t i = 0; i < n && spacings.size() < sample_cap; ++i)
    {
        if (!std::isfinite(static_cast<double>(vol[i])) || vol[i] <= TinyReal)
            continue;
        spacings.push_back(std::cbrt(vol[i]));
    }
    if (spacings.empty())
        return Real(-1);
    std::nth_element(spacings.begin(), spacings.begin() + static_cast<std::ptrdiff_t>(spacings.size() / 2),
                     spacings.end());
    return spacings[spacings.size() / 2];
}

/**
 * Disk-height radial profile of mean (Vr, Vt, Vz)/Vtip at z≈C.
 * Bins r/T in [r_lo_over_T, r_hi_over_T] for quick jet diagnostics (no phase average).
 */
inline bool writeDiskHeightRadialProfile(BaseParticles &particles, const RushtonSi1000CaseParams &c, Real Vtip,
                                         const std::string &path, Real z_half_band_m, int n_bins = 24)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, "Velocity");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Vecd *vel = particles.getVariableDataByName<Vecd>("Velocity");
    const size_t n = particles.TotalRealParticles();
    const Real z_c = c.rotation_center()[2];
    const Real r_lo = Real(0.05) * c.T_m;
    const Real r_hi = Real(0.45) * c.T_m;
    const Real inv_v = Real(1) / std::max(Vtip, TinyReal);
    StdVec<double> sum_vr(n_bins, 0.0), sum_vt(n_bins, 0.0), sum_vz(n_bins, 0.0), sum_u(n_bins, 0.0);
    StdVec<int> count(n_bins, 0);
    for (size_t i = 0; i < n; ++i)
    {
        if (!std::isfinite(static_cast<double>(pos[i][0])))
            continue;
        if (std::abs(pos[i][2] - z_c) > z_half_band_m)
            continue;
        const Real r = std::hypot(pos[i][0], pos[i][1]);
        if (r < r_lo || r > r_hi)
            continue;
        const int ib = static_cast<int>((r - r_lo) / (r_hi - r_lo) * n_bins);
        const int bin = std::min(std::max(ib, 0), n_bins - 1);
        const Real e_rx = pos[i][0] / std::max(r, TinyReal);
        const Real e_ry = pos[i][1] / std::max(r, TinyReal);
        const Real vr = vel[i][0] * e_rx + vel[i][1] * e_ry;
        const Real vt = -vel[i][0] * e_ry + vel[i][1] * e_rx;
        sum_vr[bin] += static_cast<double>(vr * inv_v);
        sum_vt[bin] += static_cast<double>(vt * inv_v);
        sum_vz[bin] += static_cast<double>(vel[i][2] * inv_v);
        sum_u[bin] += static_cast<double>(vel[i].norm() * inv_v);
        ++count[bin];
    }
    std::ofstream os(path);
    if (!os)
        return false;
    os << "r_over_T,n_particles,mean_Vr_over_Vtip,mean_Vt_over_Vtip,mean_Vz_over_Vtip,mean_U_over_Vtip\n";
    os.setf(std::ios::scientific);
    os.precision(8);
    for (int b = 0; b < n_bins; ++b)
    {
        const Real r_mid = r_lo + (r_hi - r_lo) * (Real(b) + Real(0.5)) / Real(n_bins);
        const int nc = count[b];
        os << (r_mid / c.T_m) << "," << nc << ","
           << (nc > 0 ? sum_vr[b] / nc : 0.0) << "," << (nc > 0 ? sum_vt[b] / nc : 0.0) << ","
           << (nc > 0 ? sum_vz[b] / nc : 0.0) << "," << (nc > 0 ? sum_u[b] / nc : 0.0) << "\n";
    }
    return true;
}

/** Collect particles near probe cylinder band to cut O(N) cost. */
inline StdVec<size_t> hostCollectProbeCandidates(BaseParticles &particles, Real T_m, Real z_lo, Real z_hi,
                                                 Real kernel_h)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Vecd>(particles, "Velocity");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const size_t n = particles.TotalRealParticles();
    const Real r_lo = Real(0.14) * T_m;
    const Real r_hi = Real(0.30) * T_m;
    const Real pad = Real(3) * kernel_h;
    const Real z0 = z_lo - pad;
    const Real z1 = z_hi + pad;
    StdVec<size_t> out;
    out.reserve(n / 10);
    for (size_t i = 0; i < n; ++i)
    {
        if (!std::isfinite(static_cast<double>(pos[i][0])))
            continue;
        const Real z = pos[i][2];
        if (z < z0 || z > z1)
            continue;
        const Real r = std::hypot(pos[i][0], pos[i][1]);
        if (r < r_lo || r > r_hi)
            continue;
        out.push_back(i);
    }
    return out;
}

struct RushtonPhaseAccumulator
{
    // [height 0=Hall, 1=Rice][radius][phase_index 0..59]
    std::array<std::array<std::array<double, kRushtonNPhase>, kRushtonNRadii>, 2> sum{};
    std::array<std::array<std::array<int, kRushtonNPhase>, kRushtonNRadii>, 2> count{};
    long long n_samples_attempted = 0;
    long long n_samples_valid = 0;
    long long n_fallback = 0;
    long long n_reject = 0;
    // Also accumulate |u|/Vtip and tangential Vt/Vtip for drive diagnosis.
    std::array<std::array<std::array<double, kRushtonNPhase>, kRushtonNRadii>, 2> sum_u{};
    std::array<std::array<std::array<double, kRushtonNPhase>, kRushtonNRadii>, 2> sum_vt{};

    void add(int height_id, int radius_id, int phase_deg, Real vr_over_vtip, Real u_over_vtip, Real vt_over_vtip,
             bool used_fallback)
    {
        if (height_id < 0 || height_id > 1 || radius_id < 0 || radius_id >= kRushtonNRadii)
            return;
        if (phase_deg < kRushtonPhaseMinDeg || phase_deg > kRushtonPhaseMaxDeg)
            return;
        const int ip = phase_deg - kRushtonPhaseMinDeg;
        sum[height_id][radius_id][ip] += static_cast<double>(vr_over_vtip);
        sum_u[height_id][radius_id][ip] += static_cast<double>(u_over_vtip);
        sum_vt[height_id][radius_id][ip] += static_cast<double>(vt_over_vtip);
        count[height_id][radius_id][ip] += 1;
        ++n_samples_valid;
        if (used_fallback)
            ++n_fallback;
    }

    /** Occupied 1° bins only — never neighbor-fill. Returns false if any radius has a missing bin. */
    bool writeCsv(const std::string &path, int height_id, const RushtonSi1000CaseParams &c,
                  bool require_full_coverage = true) const
    {
        std::ofstream os(path);
        if (!os)
            return false;
        os << "r_over_T,phase_deg_rice,Vr_over_Vtip,n_samples\n";
        os.setf(std::ios::scientific);
        os.precision(8);
        bool full = true;
        for (int ir = 0; ir < kRushtonNRadii; ++ir)
        {
            const Real r_over_T = c.probe_r_over_T[ir];
            for (int ip = 0; ip < kRushtonNPhase; ++ip)
            {
                const int n = count[height_id][ir][ip];
                const int phase = kRushtonPhaseMinDeg + ip;
                if (n <= 0)
                {
                    full = false;
                    continue; // leave gap; do not invent values
                }
                os << r_over_T << "," << phase << "," << (sum[height_id][ir][ip] / n) << "," << n << "\n";
            }
        }
        return require_full_coverage ? full : true;
    }

    bool writeCoverage(const std::string &path) const
    {
        std::ofstream os(path);
        if (!os)
            return false;
        os << "height,r_index,phase_deg,n_samples,mean_Vr_over_Vtip,mean_U_over_Vtip,mean_Vt_over_Vtip\n";
        for (int h = 0; h < 2; ++h)
            for (int ir = 0; ir < kRushtonNRadii; ++ir)
                for (int ip = 0; ip < kRushtonNPhase; ++ip)
                {
                    const int n = count[h][ir][ip];
                    const double mean = n > 0 ? sum[h][ir][ip] / n : 0.0;
                    const double mean_u = n > 0 ? sum_u[h][ir][ip] / n : 0.0;
                    const double mean_vt = n > 0 ? sum_vt[h][ir][ip] / n : 0.0;
                    os << h << "," << ir << "," << (kRushtonPhaseMinDeg + ip) << "," << n << "," << mean << ","
                       << mean_u << "," << mean_vt << "\n";
                }
        return true;
    }
};

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_RUSHTON_PHASE_PROBE_H
