#ifndef APHI_TEAM7_NATIVE_CONTACT_CENSUS_HELPERS_H
#define APHI_TEAM7_NATIVE_CONTACT_CENSUS_HELPERS_H

#include "electromagnetic_dynamics/diagnostics/aphi_team7_native_reload_geometry_helpers.h"
#include "electromagnetic_dynamics/test_helpers/aphi_test_device_sync.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

namespace SPH
{
namespace electromagnetics
{
namespace test
{

struct AphiTeam7ContactNeighborCensus
{
    std::string label;
    size_t source_particles = 0;
    size_t with_neighbors = 0;
    size_t zero_neighbors = 0;
    UnsignedInt neighbor_min_all = 0;
    UnsignedInt neighbor_max_all = 0;
    Real neighbor_mean_all = 0.0;
    UnsignedInt neighbor_min_nonzero = 0;
    UnsignedInt neighbor_max_nonzero = 0;
    Real neighbor_mean_nonzero = 0.0;
};

struct AphiTeam7HRatioCensus
{
    std::string label;
    size_t particles = 0;
    Real h_ratio_min = 0.0;
    Real h_ratio_max = 0.0;
    Real h_ratio_mean = 0.0;
    size_t h_ratio_lt_one = 0;
};

struct AphiTeam7NativeContactCensusReport
{
    Real sph_reference_dp_m = 0.0;
    Real dp_reference_m = 0.0;
    Real dp_plate_m = 0.0;
    Real reference_smoothing_length_air_m = 0.0;
    Real reference_smoothing_length_plate_m = 0.0;
    size_t air_particles = 0;
    size_t plate_particles = 0;
    size_t coil_particles = 0;
    AphiTeam7HRatioCensus air_h_ratio;
    AphiTeam7HRatioCensus plate_h_ratio;
    AphiTeam7ContactNeighborCensus plate_to_air;
    AphiTeam7ContactNeighborCensus air_to_plate_all;
    AphiTeam7ContactNeighborCensus air_to_plate_near;
    AphiTeam7ContactNeighborCensus air_to_coil_near_plate;
};

template <typename DiscreteVariableType>
inline void syncRelationVariableToHost(DiscreteVariableType *variable)
{
#if SPHINXSYS_USE_SYCL
    if (variable != nullptr)
    {
        variable->prepareForOutput(execution::par_device);
    }
#else
    (void)variable;
#endif
}

inline AphiTeam7HRatioCensus censusHRatio(BaseParticles &particles, const std::string &label)
{
    AphiTeam7HRatioCensus census;
    census.label = label;
    census.particles = particles.TotalRealParticles();
    if (census.particles == 0)
    {
        return census;
    }
    syncVariableToHost<Real>(particles, "SmoothingLengthRatio");
    const Real *h_ratio = particles.getVariableDataByName<Real>("SmoothingLengthRatio");
    census.h_ratio_min = h_ratio[0];
    census.h_ratio_max = h_ratio[0];
    Real sum = 0.0;
    for (size_t i = 0; i != census.particles; ++i)
    {
        const Real value = h_ratio[i];
        census.h_ratio_min = std::min(census.h_ratio_min, value);
        census.h_ratio_max = std::max(census.h_ratio_max, value);
        sum += value;
        if (value < Real(1) - Real(1.0e-12))
        {
            ++census.h_ratio_lt_one;
        }
    }
    census.h_ratio_mean = sum / static_cast<Real>(census.particles);
    return census;
}

/** Neighbor counts from contact ParticleOffset (durable; not the shared particle NeighborSize). */
template <typename ContactRelationType>
inline AphiTeam7ContactNeighborCensus censusContactNeighborsFromOffset(
    ContactRelationType &contact, const std::string &label, const StdVec<char> *mask = nullptr)
{
    AphiTeam7ContactNeighborCensus census;
    census.label = label;
    BaseParticles &particles = contact.getSPHBody().getBaseParticles();
    const size_t n = particles.TotalRealParticles();
    auto *dv_offset = contact.dvParticleOffset(0);
    syncRelationVariableToHost(dv_offset);
    const UnsignedInt *offset = dv_offset->Data();

    UnsignedInt sum_all = 0;
    UnsignedInt sum_nonzero = 0;
    census.neighbor_min_all = std::numeric_limits<UnsignedInt>::max();
    census.neighbor_min_nonzero = std::numeric_limits<UnsignedInt>::max();

    for (size_t i = 0; i != n; ++i)
    {
        if (mask != nullptr && !(*mask)[i])
        {
            continue;
        }
        ++census.source_particles;
        const UnsignedInt count = offset[i + 1] - offset[i];
        sum_all += count;
        census.neighbor_min_all = std::min(census.neighbor_min_all, count);
        census.neighbor_max_all = std::max(census.neighbor_max_all, count);
        if (count == 0)
        {
            ++census.zero_neighbors;
        }
        else
        {
            ++census.with_neighbors;
            sum_nonzero += count;
            census.neighbor_min_nonzero = std::min(census.neighbor_min_nonzero, count);
            census.neighbor_max_nonzero = std::max(census.neighbor_max_nonzero, count);
        }
    }

    if (census.source_particles == 0)
    {
        census.neighbor_min_all = 0;
        census.neighbor_min_nonzero = 0;
        return census;
    }
    if (census.neighbor_min_all == std::numeric_limits<UnsignedInt>::max())
    {
        census.neighbor_min_all = 0;
    }
    if (census.with_neighbors == 0)
    {
        census.neighbor_min_nonzero = 0;
    }
    census.neighbor_mean_all = static_cast<Real>(sum_all) / static_cast<Real>(census.source_particles);
    census.neighbor_mean_nonzero =
        census.with_neighbors > 0
            ? static_cast<Real>(sum_nonzero) / static_cast<Real>(census.with_neighbors)
            : 0.0;
    return census;
}

inline void hostPlateAabb(BaseParticles &plate_particles, Vecd &lower, Vecd &upper)
{
    syncVariableToHost<Vecd>(plate_particles, "Position");
    const Vecd *pos = plate_particles.getVariableDataByName<Vecd>("Position");
    const size_t n = plate_particles.TotalRealParticles();
    lower = pos[0];
    upper = pos[0];
    for (size_t i = 1; i != n; ++i)
    {
        lower = lower.cwiseMin(pos[i]);
        upper = upper.cwiseMax(pos[i]);
    }
}

inline StdVec<char> hostNearPlateMask(BaseParticles &air_particles, const Vecd &plate_lower,
                                      const Vecd &plate_upper, Real pad_m)
{
    syncVariableToHost<Vecd>(air_particles, "Position");
    const Vecd *pos = air_particles.getVariableDataByName<Vecd>("Position");
    const size_t n = air_particles.TotalRealParticles();
    const Vecd pad_vec = Vecd::Constant(pad_m);
    const Vecd lower = plate_lower - pad_vec;
    const Vecd upper = plate_upper + pad_vec;
    StdVec<char> mask(n, 0);
    for (size_t i = 0; i != n; ++i)
    {
        bool inside = true;
        for (int d = 0; d < Dimensions; ++d)
        {
            if (pos[i][d] < lower[d] || pos[i][d] > upper[d])
            {
                inside = false;
                break;
            }
        }
        mask[i] = inside ? 1 : 0;
    }
    return mask;
}

inline void printTeam7ContactNeighborCensus(const AphiTeam7ContactNeighborCensus &c)
{
    const Real frac =
        c.source_particles > 0 ? static_cast<Real>(c.with_neighbors) / static_cast<Real>(c.source_particles) : 0.0;
    std::cout << "team7_contact_census label=" << c.label << " n=" << c.source_particles
              << " with_nb=" << c.with_neighbors << " zero_nb=" << c.zero_neighbors << " frac_with_nb=" << frac
              << " nb_min=" << c.neighbor_min_all << " nb_max=" << c.neighbor_max_all
              << " nb_mean=" << c.neighbor_mean_all << " nb_min_nz=" << c.neighbor_min_nonzero
              << " nb_max_nz=" << c.neighbor_max_nonzero << " nb_mean_nz=" << c.neighbor_mean_nonzero << std::endl;
}

inline void printTeam7HRatioCensus(const AphiTeam7HRatioCensus &c)
{
    std::cout << "team7_h_ratio_census label=" << c.label << " n=" << c.particles << " min=" << c.h_ratio_min
              << " max=" << c.h_ratio_max << " mean=" << c.h_ratio_mean << " lt_one=" << c.h_ratio_lt_one
              << std::endl;
}

inline AphiTeam7NativeContactCensusReport censusTeam7NativeReloadContacts(
    AphiTeam7NativeReloadContactCase &case_setup)
{
    AphiTeam7NativeContactCensusReport report;
    report.sph_reference_dp_m = team7NativeSphReferenceDp(case_setup.geometry_config);
    report.dp_reference_m = case_setup.geometry_config.dp_reference;
    report.dp_plate_m = team7NativePlateDp(case_setup.geometry_config);
    report.reference_smoothing_length_air_m =
        case_setup.air_body().getSPHAdaptation().ReferenceSmoothingLength();
    report.reference_smoothing_length_plate_m =
        case_setup.plate_body().getSPHAdaptation().ReferenceSmoothingLength();
    report.air_particles = case_setup.air_body().getBaseParticles().TotalRealParticles();
    report.plate_particles = case_setup.plate_body().getBaseParticles().TotalRealParticles();
    report.coil_particles = case_setup.coil_body().getBaseParticles().TotalRealParticles();

    report.air_h_ratio = censusHRatio(case_setup.air_body().getBaseParticles(), "air");
    report.plate_h_ratio = censusHRatio(case_setup.plate_body().getBaseParticles(), "plate");

    report.plate_to_air =
        censusContactNeighborsFromOffset(case_setup.plate_to_air(), "plate_to_air");
    report.air_to_plate_all =
        censusContactNeighborsFromOffset(case_setup.air_to_plate_contact(), "air_to_plate_all");

    Vecd plate_lower, plate_upper;
    hostPlateAabb(case_setup.plate_body().getBaseParticles(), plate_lower, plate_upper);
    const Real pad =
        Real(3.0) * std::max(report.dp_reference_m, report.dp_plate_m);
    const StdVec<char> near_mask =
        hostNearPlateMask(case_setup.air_body().getBaseParticles(), plate_lower, plate_upper, pad);
    report.air_to_plate_near = censusContactNeighborsFromOffset(case_setup.air_to_plate_contact(),
                                                                "air_to_plate_near_plate", &near_mask);
    report.air_to_coil_near_plate = censusContactNeighborsFromOffset(
        case_setup.air_to_coil_contact(), "air_to_coil_near_plate", &near_mask);
    return report;
}

inline void printTeam7NativeContactCensusReport(const AphiTeam7NativeContactCensusReport &report)
{
    std::cout << "team7_contact_census_meta"
              << " sph_ref_dp_m=" << report.sph_reference_dp_m << " dp_ref_m=" << report.dp_reference_m
              << " dp_plate_m=" << report.dp_plate_m << " air_h_ref_m=" << report.reference_smoothing_length_air_m
              << " plate_h_ref_m=" << report.reference_smoothing_length_plate_m
              << " air_n=" << report.air_particles << " plate_n=" << report.plate_particles
              << " coil_n=" << report.coil_particles << std::endl;
    printTeam7HRatioCensus(report.air_h_ratio);
    printTeam7HRatioCensus(report.plate_h_ratio);
    printTeam7ContactNeighborCensus(report.plate_to_air);
    printTeam7ContactNeighborCensus(report.air_to_plate_all);
    printTeam7ContactNeighborCensus(report.air_to_plate_near);
    printTeam7ContactNeighborCensus(report.air_to_coil_near_plate);
}

inline void writeTeam7NativeContactCensusCsv(const std::string &path,
                                             const AphiTeam7NativeContactCensusReport &report)
{
    std::ofstream out(path);
    if (!out)
    {
        return;
    }
    out << std::setprecision(10);
    out << "metric,value\n";
    out << "sph_reference_dp_m," << report.sph_reference_dp_m << "\n";
    out << "dp_reference_m," << report.dp_reference_m << "\n";
    out << "dp_plate_m," << report.dp_plate_m << "\n";
    out << "air_particles," << report.air_particles << "\n";
    out << "plate_particles," << report.plate_particles << "\n";
    out << "coil_particles," << report.coil_particles << "\n";
    out << "air_h_ratio_min," << report.air_h_ratio.h_ratio_min << "\n";
    out << "air_h_ratio_max," << report.air_h_ratio.h_ratio_max << "\n";
    out << "air_h_ratio_mean," << report.air_h_ratio.h_ratio_mean << "\n";
    out << "air_h_ratio_lt_one," << report.air_h_ratio.h_ratio_lt_one << "\n";
    out << "plate_h_ratio_min," << report.plate_h_ratio.h_ratio_min << "\n";
    out << "plate_h_ratio_max," << report.plate_h_ratio.h_ratio_max << "\n";
    out << "plate_h_ratio_mean," << report.plate_h_ratio.h_ratio_mean << "\n";
    out << "plate_h_ratio_lt_one," << report.plate_h_ratio.h_ratio_lt_one << "\n";

    auto write_contact = [&](const AphiTeam7ContactNeighborCensus &c) {
        const std::string p = c.label + "_";
        out << p << "n," << c.source_particles << "\n";
        out << p << "with_nb," << c.with_neighbors << "\n";
        out << p << "zero_nb," << c.zero_neighbors << "\n";
        out << p << "nb_min," << c.neighbor_min_all << "\n";
        out << p << "nb_max," << c.neighbor_max_all << "\n";
        out << p << "nb_mean," << c.neighbor_mean_all << "\n";
        out << p << "nb_mean_nz," << c.neighbor_mean_nonzero << "\n";
    };
    write_contact(report.plate_to_air);
    write_contact(report.air_to_plate_all);
    write_contact(report.air_to_plate_near);
    write_contact(report.air_to_coil_near_plate);
}

} // namespace test
} // namespace electromagnetics
} // namespace SPH

#endif // APHI_TEAM7_NATIVE_CONTACT_CENSUS_HELPERS_H
