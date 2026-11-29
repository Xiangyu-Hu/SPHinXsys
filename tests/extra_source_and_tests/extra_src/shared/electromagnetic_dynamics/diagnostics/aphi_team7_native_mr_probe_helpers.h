#ifndef APHI_TEAM7_NATIVE_MR_PROBE_HELPERS_H
#define APHI_TEAM7_NATIVE_MR_PROBE_HELPERS_H

#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_geometry_config.h"
#include "electromagnetic_dynamics/diagnostics/aphi_probe_metric_helpers.h"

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

/** §2.3 diagnostics: nearest vs Shepard (volume-weighted kernel) on the same air B snapshot. */
struct AphiTeam7ProbeResamplePoint
{
    Vecd position = Vecd::Zero();
    Vecd nearest_b_real = Vecd::Zero();
    Vecd nearest_b_imag = Vecd::Zero();
    Vecd kernel_b_real = Vecd::Zero();
    Vecd kernel_b_imag = Vecd::Zero();
    Real nearest_distance = 0.0;
    size_t neighbor_count = 0;
    Real weight_sum = 0.0;
    Real local_dp_mean = 0.0;
    bool kernel_ok = false;
};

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
    return out;
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_TEAM7_NATIVE_MR_PROBE_HELPERS_H
