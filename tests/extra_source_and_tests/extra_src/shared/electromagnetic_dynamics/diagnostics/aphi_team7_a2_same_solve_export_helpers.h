#ifndef APHI_TEAM7_A2_SAME_SOLVE_EXPORT_HELPERS_H
#define APHI_TEAM7_A2_SAME_SOLVE_EXPORT_HELPERS_H

/**
 * A2S0/S1 same-solve exports (opt-in):
 *   TEAM7_EXPORT_PLATE_STATE=1  → plate_state.csv (A, φ, J)
 *   TEAM7_PROBE_DENSE_A2=1      → probe_dense_A2_B2_three_sampler.csv (108–180 mm)
 *   TEAM7_PROBE_NEIGHBOR_DUMP=1 → probe_air_neighbors_A2_focus.csv (126/144/162)
 *   TEAM7_EXPORT_TOPFACE_AIR=1  → plate_top_shell_A.csv + air_above_plate_top_A.csv + topface_contact_nb.csv
 */

#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_contact_census_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_mr_probe_helpers.h"
#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_reload_geometry_helpers.h"

#include <fstream>
#include <iomanip>
#include <iostream>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

inline void maybeExportTeam7PlateStateFull(AphiTeam7NativeReloadContactCase &case_setup,
                                           const AphiVariableNames &names,
                                           const AphiJouleHeatingFieldNames &joule_names,
                                           const std::string &report_dir)
{
    if (parseTeam7EnvString("TEAM7_EXPORT_PLATE_STATE", "0") != "1")
    {
        return;
    }
    BaseParticles &plate = case_setup.plate_body().getBaseParticles();
    syncVariableToHost<Vecd>(plate, "Position");
    syncVariableToHost<Real>(plate, "VolumetricMeasure");
    syncVariableToHost<Vecd>(plate, names.solution.a_real);
    syncVariableToHost<Vecd>(plate, names.solution.a_imag);
    syncVariableToHost<Real>(plate, names.solution.phi_real);
    syncVariableToHost<Real>(plate, names.solution.phi_imag);
    syncVariableToHost<Vecd>(plate, joule_names.current_density_real);
    syncVariableToHost<Vecd>(plate, joule_names.current_density_imag);
    const Vecd *pos = plate.getVariableDataByName<Vecd>("Position");
    const Real *vol = plate.getVariableDataByName<Real>("VolumetricMeasure");
    const Vecd *ar = plate.getVariableDataByName<Vecd>(names.solution.a_real);
    const Vecd *ai = plate.getVariableDataByName<Vecd>(names.solution.a_imag);
    const Real *pr = plate.getVariableDataByName<Real>(names.solution.phi_real);
    const Real *pi = plate.getVariableDataByName<Real>(names.solution.phi_imag);
    const Vecd *jr = plate.getVariableDataByName<Vecd>(joule_names.current_density_real);
    const Vecd *ji = plate.getVariableDataByName<Vecd>(joule_names.current_density_imag);
    std::filesystem::create_directories(report_dir);
    const char *path_env = std::getenv("TEAM7_EXPORT_PLATE_STATE_CSV");
    const std::string path = (path_env != nullptr && path_env[0] != '\0') ? std::string(path_env)
                                                                         : (report_dir + "/plate_state.csv");
    std::ofstream csv(path);
    if (!csv)
    {
        return;
    }
    csv << std::setprecision(16);
    csv << "particle_id,x_m,y_m,z_m,V_m3,"
           "Ax_re,Ay_re,Az_re,Ax_im,Ay_im,Az_im,phi_re,phi_im,"
           "Jx_re,Jy_re,Jz_re,Jx_im,Jy_im,Jz_im\n";
    const size_t n = plate.TotalRealParticles();
    for (size_t i = 0; i != n; ++i)
    {
        csv << i << ',' << pos[i][0] << ',' << pos[i][1] << ',' << pos[i][2] << ',' << vol[i] << ',' << ar[i][0]
            << ',' << ar[i][1] << ',' << ar[i][2] << ',' << ai[i][0] << ',' << ai[i][1] << ',' << ai[i][2] << ','
            << pr[i] << ',' << pi[i] << ',' << jr[i][0] << ',' << jr[i][1] << ',' << jr[i][2] << ',' << ji[i][0]
            << ',' << ji[i][1] << ',' << ji[i][2] << '\n';
    }
    std::cout << "team7_plate_state_export csv=" << path << " n=" << n << std::endl;
}

inline void maybeExportTeam7DenseA2ThreeSampler(AphiTeam7NativeReloadContactCase &case_setup, Real sign_bz_real,
                                                Real sign_bz_imag, Real tesla_to_mT_scale,
                                                const std::string &report_dir)
{
    if (parseTeam7EnvString("TEAM7_PROBE_DENSE_A2", "0") != "1")
    {
        return;
    }
    BaseParticles &air = case_setup.air_body().getBaseParticles();
    const Kernel &kernel = *case_setup.air_body().getSPHAdaptation().getKernel();
    static constexpr const char *k_b_real = "NativeProbeBReal";
    static constexpr const char *k_b_imag = "NativeProbeBImag";
    const Real y_m = parseTeam7EnvReal("TEAM7_DENSE_A2_Y_M", Real(0.144));
    const Real z_m = parseTeam7EnvReal("TEAM7_DENSE_A2_Z_M", Real(0.034));
    const Real x0_mm = parseTeam7EnvReal("TEAM7_DENSE_A2_X0_MM", Real(108));
    const Real x1_mm = parseTeam7EnvReal("TEAM7_DENSE_A2_X1_MM", Real(180));
    const Real dx_mm = parseTeam7EnvReal("TEAM7_DENSE_A2_DX_MM", Real(3));
    std::filesystem::create_directories(report_dir);
    const std::string path = report_dir + "/probe_dense_A2_B2_three_sampler.csv";
    std::ofstream csv(path);
    if (!csv)
    {
        return;
    }
    csv << std::setprecision(10);
    csv << "x_mm,y_mm,z_mm,nearest_distance_mm,neighbor_count,weight_sum,local_dp_mean_mm,"
           "kernel_ok,linear_ok,linear_fallback,linear_cond,"
           "Bz_near_re_mT,Bz_near_im_mT,Bz_kern_re_mT,Bz_kern_im_mT,Bz_lin_re_mT,Bz_lin_im_mT\n";
    const Real s_re = sign_bz_real * tesla_to_mT_scale;
    const Real s_im = sign_bz_imag * tesla_to_mT_scale;
    size_t n_out = 0;
    for (Real x_mm = x0_mm; x_mm <= x1_mm + Real(0.5) * dx_mm; x_mm += dx_mm)
    {
        const Vecd q(x_mm * Real(1e-3), y_m, z_m);
        const AphiTeam7ProbeResamplePoint rs =
            sampleAirBNearestAndKernelWeighted(air, kernel, case_setup.geometry_config, q, k_b_real, k_b_imag);
        csv << x_mm << ',' << (1e3 * y_m) << ',' << (1e3 * z_m) << ',' << (1e3 * rs.nearest_distance) << ','
            << rs.neighbor_count << ',' << rs.weight_sum << ',' << (1e3 * rs.local_dp_mean) << ','
            << (rs.kernel_ok ? 1 : 0) << ',' << (rs.linear_ok ? 1 : 0) << ',' << (rs.linear_fallback_kernel ? 1 : 0)
            << ',' << rs.linear_cond << ',' << (s_re * rs.nearest_b_real[2]) << ',' << (s_im * rs.nearest_b_imag[2])
            << ',' << (s_re * rs.kernel_b_real[2]) << ',' << (s_im * rs.kernel_b_imag[2]) << ','
            << (s_re * rs.linear_b_real[2]) << ',' << (s_im * rs.linear_b_imag[2]) << '\n';
        ++n_out;
    }
    std::cout << "team7_dense_a2_three_sampler csv=" << path << " n=" << n_out << std::endl;
}

inline void maybeExportTeam7ProbeAirNeighborsFocus(AphiTeam7NativeReloadContactCase &case_setup,
                                                   const std::string &report_dir)
{
    if (parseTeam7EnvString("TEAM7_PROBE_NEIGHBOR_DUMP", "0") != "1")
    {
        return;
    }
    BaseParticles &air = case_setup.air_body().getBaseParticles();
    const Kernel &kernel = *case_setup.air_body().getSPHAdaptation().getKernel();
    syncVariableToHost<Real>(air, "SmoothingLengthRatio");
    syncVariableToHost<Real>(air, "VolumetricMeasure");
    syncVariableToHost<Vecd>(air, "Position");
    syncVariableToHost<Vecd>(air, "NativeProbeBReal");
    syncVariableToHost<Vecd>(air, "NativeProbeBImag");
    const Vecd *pos = air.getVariableDataByName<Vecd>("Position");
    const Real *vol = air.getVariableDataByName<Real>("VolumetricMeasure");
    const Real *h_ratio = air.getVariableDataByName<Real>("SmoothingLengthRatio");
    const Vecd *br = air.getVariableDataByName<Vecd>("NativeProbeBReal");
    const Vecd *bi = air.getVariableDataByName<Vecd>("NativeProbeBImag");
    const Real h_ratio_probe = team7NativeProbeHRatio(case_setup.geometry_config);
    const Real y_m = Real(0.144);
    const Real z_m = Real(0.034);
    const Real focus_x_mm[3] = {126.0, 144.0, 162.0};
    std::filesystem::create_directories(report_dir);
    const std::string path = report_dir + "/probe_air_neighbors_A2_focus.csv";
    std::ofstream csv(path);
    if (!csv)
    {
        return;
    }
    csv << std::setprecision(16);
    csv << "probe_x_mm,particle_id,x_m,y_m,z_m,V_m3,h_ratio,distance_m,kernel_w_vol,"
           "Bx_re,By_re,Bz_re,Bx_im,By_im,Bz_im\n";
    size_t n_out = 0;
    const size_t n = air.TotalRealParticles();
    for (Real x_mm : focus_x_mm)
    {
        const Vecd q(x_mm * Real(1e-3), y_m, z_m);
        for (size_t i = 0; i != n; ++i)
        {
            const Vecd displacement = pos[i] - q;
            const Real distance = displacement.norm();
            if (!team7NativeProbeWithinAdaptiveKernelSupport(kernel, distance, h_ratio_probe, h_ratio[i]))
            {
                continue;
            }
            const Real h_ratio_min = SMIN(h_ratio_probe, h_ratio[i]);
            const Real w = kernel.W(h_ratio_min, distance, distance) * vol[i];
            csv << x_mm << ',' << i << ',' << pos[i][0] << ',' << pos[i][1] << ',' << pos[i][2] << ',' << vol[i]
                << ',' << h_ratio[i] << ',' << distance << ',' << w << ',' << br[i][0] << ',' << br[i][1] << ','
                << br[i][2] << ',' << bi[i][0] << ',' << bi[i][1] << ',' << bi[i][2] << '\n';
            ++n_out;
        }
    }
    std::cout << "team7_probe_air_neighbors_focus csv=" << path << " rows=" << n_out << std::endl;
}

/**
 * A2S5: plate top-shell A/J + air slab just above plate top + plate_top→air neighbor census.
 * Geometric pairing (CPU) measures A continuity across the conductive top face.
 */
inline void maybeExportTeam7TopFaceAirContinuity(AphiTeam7NativeReloadContactCase &case_setup,
                                                 const AphiVariableNames &names,
                                                 const AphiJouleHeatingFieldNames &joule_names,
                                                 const std::string &report_dir)
{
    if (parseTeam7EnvString("TEAM7_EXPORT_TOPFACE_AIR", "0") != "1")
    {
        return;
    }
    BaseParticles &plate = case_setup.plate_body().getBaseParticles();
    BaseParticles &air = case_setup.air_body().getBaseParticles();
    syncVariableToHost<Vecd>(plate, "Position");
    syncVariableToHost<Real>(plate, "VolumetricMeasure");
    syncVariableToHost<Vecd>(plate, names.solution.a_real);
    syncVariableToHost<Vecd>(plate, names.solution.a_imag);
    syncVariableToHost<Vecd>(plate, joule_names.current_density_real);
    syncVariableToHost<Vecd>(plate, joule_names.current_density_imag);
    syncVariableToHost<Vecd>(air, "Position");
    syncVariableToHost<Real>(air, "VolumetricMeasure");
    syncVariableToHost<Real>(air, "SmoothingLengthRatio");
    syncVariableToHost<Vecd>(air, names.solution.a_real);
    syncVariableToHost<Vecd>(air, names.solution.a_imag);

    const Vecd *ppos = plate.getVariableDataByName<Vecd>("Position");
    const Real *pvol = plate.getVariableDataByName<Real>("VolumetricMeasure");
    const Vecd *par = plate.getVariableDataByName<Vecd>(names.solution.a_real);
    const Vecd *pai = plate.getVariableDataByName<Vecd>(names.solution.a_imag);
    const Vecd *pjr = plate.getVariableDataByName<Vecd>(joule_names.current_density_real);
    const Vecd *pji = plate.getVariableDataByName<Vecd>(joule_names.current_density_imag);
    const Vecd *apos = air.getVariableDataByName<Vecd>("Position");
    const Real *avol = air.getVariableDataByName<Real>("VolumetricMeasure");
    const Real *ahr = air.getVariableDataByName<Real>("SmoothingLengthRatio");
    const Vecd *aar = air.getVariableDataByName<Vecd>(names.solution.a_real);
    const Vecd *aai = air.getVariableDataByName<Vecd>(names.solution.a_imag);

    const size_t np = plate.TotalRealParticles();
    const size_t na = air.TotalRealParticles();
    Real zmin = ppos[0][2];
    Real zmax = ppos[0][2];
    Real r_hi = 0.0;
    for (size_t i = 0; i != np; ++i)
    {
        zmin = std::min(zmin, ppos[i][2]);
        zmax = std::max(zmax, ppos[i][2]);
        r_hi = std::max(r_hi, std::hypot(ppos[i][0], ppos[i][1]));
    }
    const Real dp = team7NativePlateDp(case_setup.geometry_config);
    const Real shell = parseTeam7EnvReal("TEAM7_TOPFACE_SHELL_M", std::max(Real(1.5) * dp, Real(1.5e-3)));
    const Real air_gap = parseTeam7EnvReal("TEAM7_TOPFACE_AIR_GAP_M", Real(3.0) * dp);
    const Real r_pad = parseTeam7EnvReal("TEAM7_TOPFACE_R_PAD_M", Real(2.0) * dp);

    std::filesystem::create_directories(report_dir);
    StdVec<char> top_mask(np, 0);
    {
        const std::string path = report_dir + "/plate_top_shell_A.csv";
        std::ofstream csv(path);
        if (!csv)
        {
            return;
        }
        csv << std::setprecision(16);
        csv << "particle_id,x_m,y_m,z_m,V_m3,Ax_re,Ay_re,Az_re,Ax_im,Ay_im,Az_im,"
               "Jx_re,Jy_re,Jz_re,Jx_im,Jy_im,Jz_im\n";
        size_t n_out = 0;
        for (size_t i = 0; i != np; ++i)
        {
            if (ppos[i][2] < zmax - shell)
            {
                continue;
            }
            top_mask[i] = 1;
            csv << i << ',' << ppos[i][0] << ',' << ppos[i][1] << ',' << ppos[i][2] << ',' << pvol[i] << ','
                << par[i][0] << ',' << par[i][1] << ',' << par[i][2] << ',' << pai[i][0] << ',' << pai[i][1] << ','
                << pai[i][2] << ',' << pjr[i][0] << ',' << pjr[i][1] << ',' << pjr[i][2] << ',' << pji[i][0] << ','
                << pji[i][1] << ',' << pji[i][2] << '\n';
            ++n_out;
        }
        std::cout << "team7_plate_top_shell_A csv=" << path << " n=" << n_out << " zmax=" << zmax
                  << " shell=" << shell << std::endl;
    }
    {
        const std::string path = report_dir + "/air_above_plate_top_A.csv";
        std::ofstream csv(path);
        if (!csv)
        {
            return;
        }
        csv << std::setprecision(16);
        csv << "particle_id,x_m,y_m,z_m,V_m3,h_ratio,Ax_re,Ay_re,Az_re,Ax_im,Ay_im,Az_im\n";
        size_t n_out = 0;
        for (size_t i = 0; i != na; ++i)
        {
            if (apos[i][2] < zmax || apos[i][2] > zmax + air_gap)
            {
                continue;
            }
            if (std::hypot(apos[i][0], apos[i][1]) > r_hi + r_pad)
            {
                continue;
            }
            csv << i << ',' << apos[i][0] << ',' << apos[i][1] << ',' << apos[i][2] << ',' << avol[i] << ','
                << ahr[i] << ',' << aar[i][0] << ',' << aar[i][1] << ',' << aar[i][2] << ',' << aai[i][0] << ','
                << aai[i][1] << ',' << aai[i][2] << '\n';
            ++n_out;
        }
        std::cout << "team7_air_above_plate_top_A csv=" << path << " n=" << n_out << " gap=" << air_gap
                  << std::endl;
    }
    {
        const AphiTeam7ContactNeighborCensus top_nb =
            censusContactNeighborsFromOffset(case_setup.plate_to_air(), "plate_top_to_air", &top_mask);
        printTeam7ContactNeighborCensus(top_nb);
        const std::string path = report_dir + "/topface_contact_nb.csv";
        std::ofstream out(path);
        if (out)
        {
            out << std::setprecision(10);
            out << "metric,value\n";
            out << "zmax_m," << zmax << "\n";
            out << "zmin_m," << zmin << "\n";
            out << "shell_m," << shell << "\n";
            out << "air_gap_m," << air_gap << "\n";
            out << "n," << top_nb.source_particles << "\n";
            out << "with_nb," << top_nb.with_neighbors << "\n";
            out << "zero_nb," << top_nb.zero_neighbors << "\n";
            out << "nb_mean," << top_nb.neighbor_mean_all << "\n";
            out << "nb_mean_nz," << top_nb.neighbor_mean_nonzero << "\n";
            out << "nb_min_nz," << top_nb.neighbor_min_nonzero << "\n";
            out << "nb_max_nz," << top_nb.neighbor_max_nonzero << "\n";
        }
        std::cout << "team7_topface_contact_nb csv=" << path << std::endl;
    }
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_TEAM7_A2_SAME_SOLVE_EXPORT_HELPERS_H
