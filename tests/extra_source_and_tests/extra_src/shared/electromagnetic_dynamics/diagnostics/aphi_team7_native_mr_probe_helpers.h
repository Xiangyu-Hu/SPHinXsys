#ifndef APHI_TEAM7_NATIVE_MR_PROBE_HELPERS_H
#define APHI_TEAM7_NATIVE_MR_PROBE_HELPERS_H

#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_geometry_config.h"
#include "electromagnetic_dynamics/diagnostics/aphi_probe_metric_helpers.h"

#include <algorithm>
#include <limits>
#include <utility>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

inline Real team7NativeProbeQuerySpacingM(const AphiTeam7NativeGeometryConfig &config)
{
    return config.dp_reference;
}

/** Probe h_ratio at finest resolution (framework: h_ref / h_local). */
inline Real team7NativeProbeHRatio(const AphiTeam7NativeGeometryConfig &config)
{
    return team7NativeFinestSmoothingLengthRatio(config);
}

/** Same support test as NeighborBuilderInnerAdaptive (framework neighborhood.cpp). */
inline bool team7NativeProbeWithinAdaptiveKernelSupport(const Kernel &kernel, Real distance, Real h_ratio_probe,
                                                        Real h_ratio_particle)
{
    const Real h_ratio_min = SMIN(h_ratio_probe, h_ratio_particle);
    return distance < kernel.CutOffRadius(h_ratio_min);
}

inline AphiProbeLineSample sampleNearestAirBWithTeam7KernelSupport(
    BaseParticles &air_particles, const Kernel &kernel, const AphiTeam7NativeGeometryConfig &geometry_config,
    const Vecd &sample_position, const char *b_real_name, const char *b_imag_name)
{
    AphiProbeLineSample sample;
    sample.position = sample_position;
    const Real h_ratio_probe = team7NativeProbeHRatio(geometry_config);
    syncVariableToHost<Real>(air_particles, "SmoothingLengthRatio");
    syncVariableToHost<Vecd>(air_particles, "Position");
    syncVariableToHost<Vecd>(air_particles, b_real_name);
    syncVariableToHost<Vecd>(air_particles, b_imag_name);
    const Vecd *positions = air_particles.getVariableDataByName<Vecd>("Position");
    const Vecd *b_real = air_particles.getVariableDataByName<Vecd>(b_real_name);
    const Vecd *b_imag = air_particles.getVariableDataByName<Vecd>(b_imag_name);
    const Real *h_ratio = air_particles.getVariableDataByName<Real>("SmoothingLengthRatio");
    Real best_distance_squared = std::numeric_limits<Real>::max();
    const size_t total_real_particles = air_particles.TotalRealParticles();
    for (size_t i = 0; i != total_real_particles; ++i)
    {
        const Real distance_squared = (positions[i] - sample_position).squaredNorm();
        const Real distance = std::sqrt(distance_squared);
        const Real h_ratio_particle = h_ratio[i];
        if (!team7NativeProbeWithinAdaptiveKernelSupport(kernel, distance, h_ratio_probe, h_ratio_particle))
        {
            continue;
        }
        if (distance_squared < best_distance_squared)
        {
            best_distance_squared = distance_squared;
            sample.nearest_particle_index = i;
            sample.neighbor_distance = distance;
            sample.b_real = b_real[i];
            sample.b_imag = b_imag[i];
            sample.b_abs = vec3Abs(sample.b_real);
        }
    }
    return sample;
}

/** §2.3 / D2: nearest vs Shepard kernel vs local linear (Bz) on the same air B snapshot. */
struct AphiTeam7ProbeResamplePoint
{
    Vecd position = Vecd::Zero();
    Vecd nearest_b_real = Vecd::Zero();
    Vecd nearest_b_imag = Vecd::Zero();
    Vecd kernel_b_real = Vecd::Zero();
    Vecd kernel_b_imag = Vecd::Zero();
    Vecd linear_b_real = Vecd::Zero();
    Vecd linear_b_imag = Vecd::Zero();
    Real nearest_distance = 0.0;
    size_t neighbor_count = 0;
    Real weight_sum = 0.0;
    Real local_dp_mean = 0.0;
    Real linear_cond = 0.0;
    bool kernel_ok = false;
    bool linear_ok = false;
    bool linear_fallback_kernel = false;
};

/** Weighted least-squares for scalar field: f ≈ a + g·(x-x0); return a at probe. */
inline bool team7WeightedLinearScalarAtProbe(const StdVec<Vecd> &rel, const StdVec<Real> &w, const StdVec<Real> &f,
                                             Real &a_out, Real &cond_out)
{
    a_out = 0.0;
    cond_out = 0.0;
    if (rel.size() < 4 || rel.size() != w.size() || rel.size() != f.size())
    {
        return false;
    }
    // Normal equations for [a,gx,gy,gz]: 4x4
    Real A[4][4] = {};
    Real b[4] = {};
    for (size_t k = 0; k != rel.size(); ++k)
    {
        const Real wk = w[k];
        const Real x = rel[k][0], y = rel[k][1], z = rel[k][2];
        const Real row[4] = {1.0, x, y, z};
        for (int i = 0; i < 4; ++i)
        {
            b[i] += wk * row[i] * f[k];
            for (int j = 0; j < 4; ++j)
            {
                A[i][j] += wk * row[i] * row[j];
            }
        }
    }
    // Gaussian elimination with partial pivot
    Real M[4][5];
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
        {
            M[i][j] = A[i][j];
        }
        M[i][4] = b[i];
    }
    Real max_diag = 0.0, min_diag = std::numeric_limits<Real>::max();
    for (int col = 0; col < 4; ++col)
    {
        int piv = col;
        for (int r = col + 1; r < 4; ++r)
        {
            if (std::fabs(M[r][col]) > std::fabs(M[piv][col]))
            {
                piv = r;
            }
        }
        if (std::fabs(M[piv][col]) < Real(1.0e-18))
        {
            return false;
        }
        if (piv != col)
        {
            for (int j = col; j < 5; ++j)
            {
                std::swap(M[piv][j], M[col][j]);
            }
        }
        const Real diag = std::fabs(M[col][col]);
        max_diag = std::max(max_diag, diag);
        min_diag = std::min(min_diag, diag);
        for (int r = col + 1; r < 4; ++r)
        {
            const Real fct = M[r][col] / M[col][col];
            for (int j = col; j < 5; ++j)
            {
                M[r][j] -= fct * M[col][j];
            }
        }
    }
    Real xsol[4];
    for (int i = 3; i >= 0; --i)
    {
        Real s = M[i][4];
        for (int j = i + 1; j < 4; ++j)
        {
            s -= M[i][j] * xsol[j];
        }
        xsol[i] = s / M[i][i];
    }
    a_out = xsol[0];
    cond_out = (min_diag > TinyReal) ? (max_diag / min_diag) : std::numeric_limits<Real>::infinity();
    return cond_out < Real(1.0e12);
}

inline AphiTeam7ProbeResamplePoint sampleAirBNearestAndKernelWeighted(
    BaseParticles &air_particles, const Kernel &kernel, const AphiTeam7NativeGeometryConfig &geometry_config,
    const Vecd &sample_position, const char *b_real_name, const char *b_imag_name)
{
    AphiTeam7ProbeResamplePoint out;
    out.position = sample_position;
    const Real h_ratio_probe = team7NativeProbeHRatio(geometry_config);
    syncVariableToHost<Real>(air_particles, "SmoothingLengthRatio");
    syncVariableToHost<Real>(air_particles, "VolumetricMeasure");
    syncVariableToHost<Vecd>(air_particles, "Position");
    syncVariableToHost<Vecd>(air_particles, b_real_name);
    syncVariableToHost<Vecd>(air_particles, b_imag_name);
    const Vecd *positions = air_particles.getVariableDataByName<Vecd>("Position");
    const Vecd *b_real = air_particles.getVariableDataByName<Vecd>(b_real_name);
    const Vecd *b_imag = air_particles.getVariableDataByName<Vecd>(b_imag_name);
    const Real *h_ratio = air_particles.getVariableDataByName<Real>("SmoothingLengthRatio");
    const Real *vol = air_particles.getVariableDataByName<Real>("VolumetricMeasure");
    Real best_distance_squared = std::numeric_limits<Real>::max();
    Vecd sum_b_real = Vecd::Zero();
    Vecd sum_b_imag = Vecd::Zero();
    Real weight_sum = 0.0;
    Real dp_sum = 0.0;
    StdVec<Vecd> rels;
    StdVec<Real> ws, fz_re, fz_im;
    const size_t total_real_particles = air_particles.TotalRealParticles();
    for (size_t i = 0; i != total_real_particles; ++i)
    {
        const Vecd displacement = positions[i] - sample_position;
        const Real distance_squared = displacement.squaredNorm();
        const Real distance = std::sqrt(distance_squared);
        const Real h_ratio_particle = h_ratio[i];
        if (!team7NativeProbeWithinAdaptiveKernelSupport(kernel, distance, h_ratio_probe, h_ratio_particle))
        {
            continue;
        }
        ++out.neighbor_count;
        const Real h_ratio_min = SMIN(h_ratio_probe, h_ratio_particle);
        const Real w = kernel.W(h_ratio_min, distance, distance) * vol[i];
        weight_sum += w;
        sum_b_real += w * b_real[i];
        sum_b_imag += w * b_imag[i];
        dp_sum += std::cbrt(vol[i]);
        rels.push_back(displacement);
        ws.push_back(w);
        fz_re.push_back(b_real[i][2]);
        fz_im.push_back(b_imag[i][2]);
        if (distance_squared < best_distance_squared)
        {
            best_distance_squared = distance_squared;
            out.nearest_distance = distance;
            out.nearest_b_real = b_real[i];
            out.nearest_b_imag = b_imag[i];
        }
    }
    out.weight_sum = weight_sum;
    if (out.neighbor_count > 0)
    {
        out.local_dp_mean = dp_sum / static_cast<Real>(out.neighbor_count);
    }
    if (weight_sum > TinyReal)
    {
        out.kernel_b_real = sum_b_real / weight_sum;
        out.kernel_b_imag = sum_b_imag / weight_sum;
        out.kernel_ok = true;
    }
    // Local linear on Bz only; other components keep kernel (probe uses Bz).
    Real a_re = 0.0, a_im = 0.0, cond = 0.0;
    const bool ok_re = team7WeightedLinearScalarAtProbe(rels, ws, fz_re, a_re, cond);
    Real cond_im = 0.0;
    const bool ok_im = team7WeightedLinearScalarAtProbe(rels, ws, fz_im, a_im, cond_im);
    out.linear_cond = std::max(cond, cond_im);
    if (ok_re && ok_im && out.kernel_ok)
    {
        out.linear_b_real = out.kernel_b_real;
        out.linear_b_imag = out.kernel_b_imag;
        out.linear_b_real[2] = a_re;
        out.linear_b_imag[2] = a_im;
        out.linear_ok = true;
    }
    else if (out.kernel_ok)
    {
        out.linear_b_real = out.kernel_b_real;
        out.linear_b_imag = out.kernel_b_imag;
        out.linear_fallback_kernel = true;
    }
    return out;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_TEAM7_NATIVE_MR_PROBE_HELPERS_H
