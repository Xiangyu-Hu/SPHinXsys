#ifndef ELECTROMAGNETIC_OPHELIE_LORENTZ_EXPORT_H
#define ELECTROMAGNETIC_OPHELIE_LORENTZ_EXPORT_H

/**
 * EM demo fields on melt particles (not momentum coupling).
 *
 *   CurrentDensityRms  = sqrt(0.5*(|Jr|²+|Ji|²))     [A/m²]
 *   LorentzForceDensity = ½ Re{J×B*} = ½(Jr×Br+Ji×Bi) [N/m³]
 *   LorentzForceMag     = |LorentzForceDensity|       [N/m³]
 */

#include "base_particles.h"
#include "electromagnetic_ophelie_edge_flux.h"
#include "electromagnetic_ophelie_field_names.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

inline constexpr const char *kLorentzForceDensityField = "LorentzForceDensity";
inline constexpr const char *kLorentzForceMagField = "LorentzForceMag";
inline constexpr const char *kCurrentDensityRmsField = "CurrentDensityRms";

struct OphelieLorentzExportStats
{
    bool ok = false;
    size_t n = 0;
    Real j_rms_max = Real(0);
    Real f_mag_max = Real(0);
    Real f_mag_mean_vol = Real(0);
    std::string j_real_field;
    std::string j_imag_field;
    std::string b_real_field;
    std::string b_imag_field;
    std::string error;
};

inline OphelieLorentzExportStats hostComputeAndExportLorentzForceDensity(
    BaseParticles &particles, const OphelieGlassFieldNames &names, const OphelieParameters &params,
    const std::string &csv_path = "")
{
    OphelieLorentzExportStats st;
    st.j_real_field = getOphelieAIndJRealFieldName(names, params);
    st.j_imag_field = getOphelieAIndJImagFieldName(names, params);
    // BSrc holds total B after coil+induced combine (see OphelieCombineCoilAndInducedBCK).
    st.b_real_field = names.b_src_real;
    st.b_imag_field = names.b_src_imag;

    // Ensure demo fields exist even if RegisterOphelieGlassFields was skipped.
    if (particles.getVariableDataByName<Vecd>(kLorentzForceDensityField) == nullptr)
        particles.registerStateVariable<Vecd>(kLorentzForceDensityField, ZeroData<Vecd>::value);
    if (particles.getVariableDataByName<Real>(kLorentzForceMagField) == nullptr)
        particles.registerStateVariable<Real>(kLorentzForceMagField, Real(0));
    if (particles.getVariableDataByName<Real>(kCurrentDensityRmsField) == nullptr)
        particles.registerStateVariable<Real>(kCurrentDensityRmsField, Real(0));

    syncVariableToHost<Vecd>(particles, st.j_real_field);
    syncVariableToHost<Vecd>(particles, st.j_imag_field);
    syncVariableToHost<Vecd>(particles, st.b_real_field);
    syncVariableToHost<Vecd>(particles, st.b_imag_field);
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Real>(particles, "VolumetricMeasure");

    const size_t n = particles.TotalRealParticles();
    st.n = n;
    const Vecd *jr = particles.getVariableDataByName<Vecd>(st.j_real_field);
    const Vecd *ji = particles.getVariableDataByName<Vecd>(st.j_imag_field);
    const Vecd *br = particles.getVariableDataByName<Vecd>(st.b_real_field);
    const Vecd *bi = particles.getVariableDataByName<Vecd>(st.b_imag_field);
    Vecd *f = particles.getVariableDataByName<Vecd>(kLorentzForceDensityField);
    Real *jrms = particles.getVariableDataByName<Real>(kCurrentDensityRmsField);
    Real *fmag = particles.getVariableDataByName<Real>(kLorentzForceMagField);
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    if (jr == nullptr || ji == nullptr || br == nullptr || bi == nullptr || f == nullptr || jrms == nullptr ||
        fmag == nullptr)
    {
        st.error = "missing_J_or_B_or_Lorentz_fields";
        std::cerr << "[ophelie][em-export] ERROR " << st.error << " J=(" << st.j_real_field << ","
                  << st.j_imag_field << ") B=(" << st.b_real_field << "," << st.b_imag_field << ")\n";
        return st;
    }

    Real vol_sum = Real(0);
    Real f_sum = Real(0);
    Real f_mag_min = MaxReal;
    size_t n_nonzero = 0;
    for (size_t i = 0; i < n; ++i)
    {
        const Vecd f_i = Real(0.5) * (jr[i].cross(br[i]) + ji[i].cross(bi[i]));
        f[i] = f_i;
        const Real fm = f_i.norm();
        fmag[i] = fm;
        const Real j2 = Real(0.5) * (jr[i].squaredNorm() + ji[i].squaredNorm());
        jrms[i] = std::sqrt(std::max(j2, Real(0)));
        st.j_rms_max = std::max(st.j_rms_max, jrms[i]);
        st.f_mag_max = std::max(st.f_mag_max, fm);
        if (fm > TinyReal)
        {
            f_mag_min = std::min(f_mag_min, fm);
            ++n_nonzero;
        }
        const Real v = vol[i];
        vol_sum += v;
        f_sum += fm * v;
    }
    if (!(f_mag_min < MaxReal * Real(0.5)))
        f_mag_min = Real(0);
    st.f_mag_mean_vol = (vol_sum > TinyReal) ? (f_sum / vol_sum) : Real(0);
    st.ok = true;

    syncVariableToDevice<Vecd>(particles, kLorentzForceDensityField);
    syncVariableToDevice<Real>(particles, kLorentzForceMagField);
    syncVariableToDevice<Real>(particles, kCurrentDensityRmsField);

    if (!csv_path.empty())
    {
        std::ofstream out(csv_path);
        if (!out)
            st.error = "csv_open_failed";
        else
        {
            out << "i,x,y,z,vol,Jrms_A_per_m2,fx_N_per_m3,fy_N_per_m3,fz_N_per_m3,fmag_N_per_m3\n";
            out.setf(std::ios::scientific);
            out.precision(8);
            for (size_t i = 0; i < n; ++i)
            {
                out << i << ',' << pos[i][0] << ',' << pos[i][1] << ',' << pos[i][2] << ',' << vol[i] << ','
                    << jrms[i] << ',' << f[i][0] << ',' << f[i][1] << ',' << f[i][2] << ',' << fmag[i] << '\n';
            }
        }
    }

    const Real ratio =
        (f_mag_min > TinyReal) ? (st.f_mag_max / f_mag_min) : (st.f_mag_max > TinyReal ? Real(1.0e300) : Real(1));
    std::cout << "[ophelie][em-export] particle fields CurrentDensityRms + LorentzForceDensity/Mag"
              << " n=" << st.n << " n_nonzero_f=" << n_nonzero << " Jrms_max=" << st.j_rms_max
              << " |f|_min=" << f_mag_min << " |f|_max=" << st.f_mag_max << " |f|_max/min=" << ratio
              << " J=(" << st.j_real_field << ") B=(" << st.b_real_field << ")\n";
    if (n > 8 && n_nonzero > 8 && ratio < Real(1.01) && st.f_mag_max > TinyReal)
    {
        std::cerr << "[ophelie][em-export] WARN LorentzForceMag looks spatially flat on EM particles "
                     "(|f|_max/min<1.01); check J/B fields and EM→fluid copy.\n";
    }
    return st;
}

/** Copy EM demo scalars from EM body → fluid body by nearest EM neighbour (demo / visualization). */
inline void hostCopyEmDemoScalarsToFluid(BaseParticles &em_particles, BaseParticles &fluid_particles)
{
    syncVariableToHost<Vecd>(em_particles, "Position");
    syncVariableToHost<Real>(em_particles, kCurrentDensityRmsField);
    syncVariableToHost<Real>(em_particles, kLorentzForceMagField);
    syncVariableToHost<Vecd>(em_particles, kLorentzForceDensityField);
    syncVariableToHost<Vecd>(fluid_particles, "Position");

    const size_t n_em = em_particles.TotalRealParticles();
    const size_t n_f = fluid_particles.TotalRealParticles();
    if (n_em == 0 || n_f == 0)
        return;

    const Vecd *em_pos = em_particles.getVariableDataByName<Vecd>("Position");
    const Real *em_j = em_particles.getVariableDataByName<Real>(kCurrentDensityRmsField);
    const Real *em_fm = em_particles.getVariableDataByName<Real>(kLorentzForceMagField);
    const Vecd *em_f = em_particles.getVariableDataByName<Vecd>(kLorentzForceDensityField);
    const Vecd *f_pos = fluid_particles.getVariableDataByName<Vecd>("Position");
    Real *f_j = fluid_particles.getVariableDataByName<Real>(kCurrentDensityRmsField);
    Real *f_fm = fluid_particles.getVariableDataByName<Real>(kLorentzForceMagField);
    Vecd *f_f = fluid_particles.getVariableDataByName<Vecd>(kLorentzForceDensityField);

    // Coarse cell hash for NN (cell size ~ melt dp scale).
    Real cell = Real(0.01);
    if (n_em > 1)
    {
        Real xmin = em_pos[0][0], xmax = em_pos[0][0];
        for (size_t i = 1; i < std::min(n_em, size_t(256)); ++i)
        {
            xmin = std::min(xmin, em_pos[i][0]);
            xmax = std::max(xmax, em_pos[i][0]);
        }
        cell = std::max(Real(0.004), (xmax - xmin) / Real(40));
    }
    const auto key3 = [cell](long ix, long iy, long iz) {
        return (ix * 73856093L) ^ (iy * 19349663L) ^ (iz * 83492791L);
    };
    const auto key = [&](const Vecd &p) {
        return key3(static_cast<long>(std::floor(p[0] / cell)), static_cast<long>(std::floor(p[1] / cell)),
                    static_cast<long>(std::floor(p[2] / cell)));
    };
    std::unordered_map<long, StdVec<size_t>> bins;
    bins.reserve(n_em * 2);
    for (size_t i = 0; i < n_em; ++i)
        bins[key(em_pos[i])].push_back(i);

    for (size_t i = 0; i < n_f; ++i)
    {
        const Vecd &p = f_pos[i];
        Real best = MaxReal;
        size_t ibest = 0;
        const long ix = static_cast<long>(std::floor(p[0] / cell));
        const long iy = static_cast<long>(std::floor(p[1] / cell));
        const long iz = static_cast<long>(std::floor(p[2] / cell));
        for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dz = -1; dz <= 1; ++dz)
                {
                    const auto it = bins.find(key3(ix + dx, iy + dy, iz + dz));
                    if (it == bins.end())
                        continue;
                    for (size_t j : it->second)
                    {
                        const Real d2 = (em_pos[j] - p).squaredNorm();
                        if (d2 < best)
                        {
                            best = d2;
                            ibest = j;
                        }
                    }
                }
        if (!(best < MaxReal * Real(0.5)))
        {
            for (size_t j = 0; j < n_em; ++j)
            {
                const Real d2 = (em_pos[j] - p).squaredNorm();
                if (d2 < best)
                {
                    best = d2;
                    ibest = j;
                }
            }
        }
        f_j[i] = em_j[ibest];
        f_fm[i] = em_fm[ibest];
        f_f[i] = em_f[ibest];
    }
    syncVariableToDevice<Real>(fluid_particles, kCurrentDensityRmsField);
    syncVariableToDevice<Real>(fluid_particles, kLorentzForceMagField);
    syncVariableToDevice<Vecd>(fluid_particles, kLorentzForceDensityField);
    std::cout << "[ophelie][em-export] copied CurrentDensityRms/LorentzForce* EM→fluid particles n_f=" << n_f
              << std::endl;
}

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_LORENTZ_EXPORT_H
