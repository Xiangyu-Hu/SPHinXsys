#ifndef APHI_TEAM7_AV2_BS_CURL_REPLAY_HELPERS_H
#define APHI_TEAM7_AV2_BS_CURL_REPLAY_HELPERS_H

#include "electromagnetic_dynamics/diagnostics/aphi_curl_b_dual_track_diagnostic_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_coil_source_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_geometry_config.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_reload_geometry_helpers.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

inline Real team7VacuumPermeability()
{
    return Real(4.0e-7) * Pi;
}

struct Team7HostCurrentSource
{
    Vecd position = Vecd::Zero();
    Real volume = 0.0;
    Vecd j_real = Vecd::Zero();
    Vecd j_imag = Vecd::Zero();
};

inline StdVec<Team7HostCurrentSource> hostCollectBodyCurrentSources(BaseParticles &particles,
                                                                    const std::string &j_real_name,
                                                                    const std::string &j_imag_name)
{
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    syncVariableToHost<Vecd>(particles, j_real_name);
    syncVariableToHost<Vecd>(particles, j_imag_name);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const Vecd *j_re = particles.getVariableDataByName<Vecd>(j_real_name);
    const Vecd *j_im = particles.getVariableDataByName<Vecd>(j_imag_name);
    const size_t n = particles.TotalRealParticles();
    StdVec<Team7HostCurrentSource> out;
    out.reserve(n);
    for (size_t i = 0; i != n; ++i)
    {
        Team7HostCurrentSource s;
        s.position = pos[i];
        s.volume = vol[i];
        s.j_real = j_re[i];
        s.j_imag = j_im[i];
        out.push_back(s);
    }
    return out;
}

/** Magnetostatic free-space A,B from volume currents (complex phasor). */
inline void hostBiotSavartAB(const StdVec<Team7HostCurrentSource> &sources, const Vecd &x, Real soft_m, Vecd &a_re,
                             Vecd &a_im, Vecd &b_re, Vecd &b_im)
{
    a_re = Vecd::Zero();
    a_im = Vecd::Zero();
    b_re = Vecd::Zero();
    b_im = Vecd::Zero();
    const Real pref = team7VacuumPermeability() / (Real(4) * Pi);
    const Real soft2 = soft_m * soft_m;
    auto j_cross_r = [](const Vecd &j, const Vecd &r) {
        Vecd out;
        out[0] = j[1] * r[2] - j[2] * r[1];
        out[1] = j[2] * r[0] - j[0] * r[2];
        out[2] = j[0] * r[1] - j[1] * r[0];
        return out;
    };
    for (const Team7HostCurrentSource &s : sources)
    {
        const Vecd rvec = x - s.position;
        const Real r2 = rvec.squaredNorm();
        if (r2 < soft2)
        {
            continue;
        }
        const Real r = std::sqrt(r2);
        const Real inv_r = Real(1) / r;
        const Real w_a = pref * s.volume * inv_r;
        const Real w_b = pref * s.volume / (r2 * r);
        a_re += w_a * s.j_real;
        a_im += w_a * s.j_imag;
        b_re += w_b * j_cross_r(s.j_real, rvec);
        b_im += w_b * j_cross_r(s.j_imag, rvec);
    }
}

inline bool exportTeam7CurrentSourcesCsv(const std::string &path, const StdVec<Team7HostCurrentSource> &sources,
                                         const std::string &body_name)
{
    std::error_code ec;
    const std::filesystem::path out(path);
    if (out.has_parent_path())
    {
        std::filesystem::create_directories(out.parent_path(), ec);
    }
    std::ofstream csv(path);
    if (!csv)
    {
        return false;
    }
    csv << std::setprecision(16);
    csv << "body,x_m,y_m,z_m,V_m3,Jx_re,Jy_re,Jz_re,Jx_im,Jy_im,Jz_im\n";
    for (const Team7HostCurrentSource &s : sources)
    {
        csv << body_name << ',' << s.position[0] << ',' << s.position[1] << ',' << s.position[2] << ',' << s.volume
            << ',' << s.j_real[0] << ',' << s.j_real[1] << ',' << s.j_real[2] << ',' << s.j_imag[0] << ','
            << s.j_imag[1] << ',' << s.j_imag[2] << '\n';
    }
    std::cout << "team7_current_export wrote=" << path << " body=" << body_name << " n=" << sources.size() << std::endl;
    return true;
}

/**
 * A-V2: overwrite air A with coil Biot–Savart A on a 2-hop ball around TEAM7 probe lines,
 * then replay the original air curl. Does not integrate A on the full air body.
 */
inline void replayTeam7Av2CoilBsAirCurl(AphiTeam7NativeReloadContactCase &case_setup, const AphiVariableNames &names,
                                        const std::string &report_dir, const AphiTeam7BzSignConventionAudit &a1_sign,
                                        const AphiTeam7BzSignConventionAudit &a2_sign)
{
    BaseParticles &air = case_setup.air_body().getBaseParticles();
    BaseParticles &coil = case_setup.coil_body().getBaseParticles();
    const StdVec<Team7HostCurrentSource> coil_j =
        hostCollectBodyCurrentSources(coil, names.rhs.a_real, names.rhs.a_imag);

    const Kernel &kernel = *case_setup.air_body().getSPHAdaptation().getKernel();
    const Real finest_ratio = std::max(team7NativeFinestSmoothingLengthRatio(case_setup.geometry_config), Real(1));
    const Real fine_cutoff = kernel.CutOffRadius() / finest_ratio;
    const Real radius = parseTeam7EnvReal("TEAM7_AV2_RADIUS_M", Real(2) * fine_cutoff);
    const Real radius2 = radius * radius;
    const Real soft = parseTeam7EnvReal("TEAM7_AV2_SOFT_M", Real(1.0e-4));

    AphiTeam7NativeProbeLineDefinition a1;
    a1.probe_id = "A1_B1";
    a1.y_m = 0.072;
    a1.z_m = 0.034;
    AphiTeam7NativeProbeLineDefinition a2;
    a2.probe_id = "A2_B2";
    a2.y_m = 0.144;
    a2.z_m = 0.034;
    StdVec<Vecd> foci = buildTeam7NativeProbeLinePositionsSi(a1);
    const StdVec<Vecd> a2_pos = buildTeam7NativeProbeLinePositionsSi(a2);
    foci.insert(foci.end(), a2_pos.begin(), a2_pos.end());

    syncVariableToHost<Vecd>(air, "Position");
    syncAphiBlockToHost(air, names.solution);
    Vecd *a_re = air.getVariableDataByName<Vecd>(names.solution.a_real);
    Vecd *a_im = air.getVariableDataByName<Vecd>(names.solution.a_imag);
    const Vecd *pos = air.getVariableDataByName<Vecd>("Position");
    const size_t n_air = air.TotalRealParticles();

    size_t overwritten = 0;
    Vecd dummy_b_re, dummy_b_im;
    for (size_t i = 0; i != n_air; ++i)
    {
        // Avoid identifier `near`: Windows SDK defines it as an empty macro (minwindef.h).
        bool near_focus = false;
        for (const Vecd &f : foci)
        {
            if ((pos[i] - f).squaredNorm() <= radius2)
            {
                near_focus = true;
                break;
            }
        }
        if (!near_focus)
        {
            continue;
        }
        hostBiotSavartAB(coil_j, pos[i], soft, a_re[i], a_im[i], dummy_b_re, dummy_b_im);
        ++overwritten;
    }

    syncAphiBlockToDevice(air, names.solution);
    execBodyCurlBFromAdaptiveInnerDiagnostic<Team7NativeAdaptiveAirInner, Team7NativeAdaptiveAirBody>(
        case_setup.air_body(), case_setup.air_inner(), names, "NativeProbeBReal", "NativeProbeBImag",
        AphiBCurlDiagnosticMode::BCorrectedGrad);

    const StdVec<Vecd> a1_only = buildTeam7NativeProbeLinePositionsSi(a1);
    const StdVec<Vecd> a2_only = buildTeam7NativeProbeLinePositionsSi(a2);
    const StdVec<AphiProbeLineSample> a1_samples =
        sampleBProbeFromNativeReloadCase(case_setup, a1_only, true);
    const StdVec<AphiProbeLineSample> a2_samples =
        sampleBProbeFromNativeReloadCase(case_setup, a2_only, true);

    std::filesystem::create_directories(report_dir);
    writeNativeBzProbeCsv(report_dir + "/probe_A1_B1_Bz_av2.csv", a1_samples, a1_sign);
    writeNativeBzProbeCsv(report_dir + "/probe_A2_B2_Bz_av2.csv", a2_samples, a2_sign);

    std::ofstream meta(report_dir + "/av2_curl_replay_meta.csv");
    if (meta)
    {
        meta << std::setprecision(10);
        meta << "metric,value\n";
        meta << "coil_sources," << coil_j.size() << "\n";
        meta << "air_overwritten," << overwritten << "\n";
        meta << "radius_m," << radius << "\n";
        meta << "fine_cutoff_m," << fine_cutoff << "\n";
        meta << "soft_m," << soft << "\n";
        meta << "foci," << foci.size() << "\n";
    }
    std::cout << "team7_av2_curl_replay coil_n=" << coil_j.size() << " overwritten=" << overwritten
              << " radius_m=" << radius << " csv=" << report_dir << "/probe_A1_B1_Bz_av2.csv" << std::endl;
}

inline void maybeExportTeam7PlateJouleCurrent(AphiTeam7NativeReloadContactCase &case_setup,
                                              const AphiJouleHeatingFieldNames &joule_names,
                                              const std::string &report_dir)
{
    if (parseTeam7EnvString("TEAM7_EXPORT_PLATE_J", "0") != "1")
    {
        return;
    }
    const StdVec<Team7HostCurrentSource> plate_j = hostCollectBodyCurrentSources(
        case_setup.plate_body().getBaseParticles(), joule_names.current_density_real, joule_names.current_density_imag);
    const char *path_env = std::getenv("TEAM7_EXPORT_PLATE_J_CSV");
    const std::string path = (path_env != nullptr && path_env[0] != '\0')
                                 ? std::string(path_env)
                                 : (report_dir + "/plate_current_particles.csv");
    exportTeam7CurrentSourcesCsv(path, plate_j, "plate");
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_TEAM7_AV2_BS_CURL_REPLAY_HELPERS_H
