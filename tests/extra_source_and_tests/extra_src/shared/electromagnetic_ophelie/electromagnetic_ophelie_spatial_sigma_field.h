#ifndef ELECTROMAGNETIC_OPHELIE_SPATIAL_SIGMA_FIELD_H
#define ELECTROMAGNETIC_OPHELIE_SPATIAL_SIGMA_FIELD_H

/**
 * Doc156: load per-particle electrical conductivity for French EM.
 * Operators already read names.sigma ("Sigma"); this only populates the field.
 * spatial-field mode must hard-fail on missing/incomplete coverage (no silent mean fallback).
 */

#include "electromagnetic_ophelie_device_sync.h"
#include "electromagnetic_ophelie_field_names.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace SPH
{
namespace electromagnetics
{
namespace ophelie
{

struct OphelieSpatialSigmaLoadReport
{
    bool ok = false;
    std::string error;
    std::string path;
    std::string match_mode; /**< original_id | coordinate | constant */
    size_t n_particles = 0;
    size_t n_assigned = 0;
    size_t n_unmatched = 0;
    Real sigma_min = 0;
    Real sigma_max = 0;
    Real sigma_mean_vol = 0;
};

inline bool ophelieParseCsvHeader(const std::string &line, std::vector<std::string> &hdr)
{
    hdr.clear();
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, ','))
    {
        for (char &c : cell)
            c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        while (!cell.empty() && (cell.front() == ' ' || cell.front() == '\t'))
            cell.erase(cell.begin());
        while (!cell.empty() && (cell.back() == ' ' || cell.back() == '\t' || cell.back() == '\r'))
            cell.pop_back();
        hdr.push_back(cell);
    }
    return !hdr.empty();
}

inline int ophelieCsvCol(const std::vector<std::string> &hdr, std::initializer_list<const char *> names)
{
    for (const char *n : names)
    {
        for (int i = 0; i < static_cast<int>(hdr.size()); ++i)
        {
            if (hdr[static_cast<size_t>(i)] == n)
                return i;
        }
    }
    return -1;
}

/**
 * Load spatial sigma CSV and assign onto glass particles.
 * Preferred columns: OriginalID,sigma_S_m (plus optional x/y/z/vol/T/valid).
 * Falls back to nearest-coordinate match if OriginalID column absent.
 */
inline OphelieSpatialSigmaLoadReport loadAndAssignOphelieSpatialSigmaField(
    BaseParticles &particles, const OphelieGlassFieldNames &names, const std::string &csv_path,
    Real coord_tol_m = Real(1.0e-7))
{
    OphelieSpatialSigmaLoadReport r;
    r.path = csv_path;
    std::ifstream in(csv_path);
    if (!in)
    {
        r.error = "cannot_open_sigma_field_file";
        return r;
    }
    std::string line;
    if (!std::getline(in, line))
    {
        r.error = "empty_sigma_field_file";
        return r;
    }
    std::vector<std::string> hdr;
    if (!ophelieParseCsvHeader(line, hdr))
    {
        r.error = "bad_header";
        return r;
    }
    const int i_oid = ophelieCsvCol(hdr, {"originalid", "original_id", "id"});
    const int i_sig = ophelieCsvCol(hdr, {"sigma_s_m", "sigma", "sigma_sm", "sigma_lowband_floor_s_m", "sigma_mid_s_m"});
    const int i_x = ophelieCsvCol(hdr, {"x_m", "x"});
    const int i_y = ophelieCsvCol(hdr, {"y_m", "y"});
    const int i_z = ophelieCsvCol(hdr, {"z_m", "z"});
    const int i_r = ophelieCsvCol(hdr, {"r_m", "r"});
    const int i_valid = ophelieCsvCol(hdr, {"valid"});
    if (i_sig < 0)
    {
        r.error = "missing_sigma_S_m_column";
        return r;
    }

    struct Row
    {
        long oid = -1;
        Real x = 0, y = 0, z = 0, radial = 0, s = 0;
        bool has_xyz = false;
        bool has_rz = false;
    };
    std::vector<Row> rows;
    while (std::getline(in, line))
    {
        if (line.empty())
            continue;
        std::stringstream ss(line);
        std::vector<std::string> cells;
        std::string cell;
        while (std::getline(ss, cell, ','))
            cells.push_back(cell);
        auto at = [&](int i) -> std::string {
            if (i < 0 || i >= static_cast<int>(cells.size()))
                return {};
            return cells[static_cast<size_t>(i)];
        };
        if (i_valid >= 0)
        {
            const std::string v = at(i_valid);
            if (v == "0" || v == "false" || v == "False")
                continue;
        }
        Row row;
        row.s = static_cast<Real>(std::atof(at(i_sig).c_str()));
        // Doc252 S_floor uses 1e-6; accept any strictly positive finite sigma.
        if (!std::isfinite(static_cast<double>(row.s)) || !(row.s > Real(0)))
        {
            r.error = "nonfinite_or_nonpositive_sigma_in_file";
            return r;
        }
        if (i_oid >= 0)
            row.oid = std::atol(at(i_oid).c_str());
        if (i_x >= 0 && i_y >= 0 && i_z >= 0)
        {
            row.x = static_cast<Real>(std::atof(at(i_x).c_str()));
            row.y = static_cast<Real>(std::atof(at(i_y).c_str()));
            row.z = static_cast<Real>(std::atof(at(i_z).c_str()));
            row.has_xyz = true;
        }
        if (i_r >= 0 && i_z >= 0)
        {
            row.radial = static_cast<Real>(std::atof(at(i_r).c_str()));
            row.z = static_cast<Real>(std::atof(at(i_z).c_str()));
            row.has_rz = std::isfinite(static_cast<double>(row.radial)) &&
                         std::isfinite(static_cast<double>(row.z)) && row.radial >= Real(0);
        }
        rows.push_back(row);
    }
    if (rows.empty())
    {
        r.error = "no_valid_sigma_rows";
        return r;
    }

    syncVariableToHost<UnsignedInt>(particles, "OriginalID");
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    syncVariableToHost<Real>(particles, names.sigma);
    const UnsignedInt *oid = particles.getVariableDataByName<UnsignedInt>("OriginalID");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    Real *sigma = particles.getVariableDataByName<Real>(names.sigma);
    const size_t n = particles.TotalRealParticles();
    r.n_particles = n;

    std::vector<uint8_t> assigned(n, 0);
    if (i_oid >= 0)
    {
        r.match_mode = "original_id";
        std::unordered_map<long, Real> by_id;
        by_id.reserve(rows.size() * 2);
        for (const Row &row : rows)
            by_id[row.oid] = row.s;
        for (size_t i = 0; i < n; ++i)
        {
            const auto it = by_id.find(static_cast<long>(oid[i]));
            if (it == by_id.end())
            {
                ++r.n_unmatched;
                continue;
            }
            sigma[i] = it->second;
            assigned[i] = 1;
            ++r.n_assigned;
        }
    }
    else if (i_x >= 0)
    {
        r.match_mode = "coordinate";
        for (size_t i = 0; i < n; ++i)
        {
            Real best = std::numeric_limits<Real>::max();
            Real best_s = 0;
            for (const Row &row : rows)
            {
                if (!row.has_xyz)
                    continue;
                const Real d2 = (pos[i][0] - row.x) * (pos[i][0] - row.x) +
                                (pos[i][1] - row.y) * (pos[i][1] - row.y) +
                                (pos[i][2] - row.z) * (pos[i][2] - row.z);
                if (d2 < best)
                {
                    best = d2;
                    best_s = row.s;
                }
            }
            if (best > coord_tol_m * coord_tol_m)
            {
                ++r.n_unmatched;
                continue;
            }
            sigma[i] = best_s;
            assigned[i] = 1;
            ++r.n_assigned;
        }
    }
    else if (i_r >= 0 && i_z >= 0)
    {
        // Doc252: axisymmetric rz reconstruction (r_m,z_m,sigma) → 3D particles about z-axis.
        r.match_mode = "axisymmetric_rz";
        std::vector<Real> r_nodes;
        std::vector<Real> z_nodes;
        r_nodes.reserve(128);
        z_nodes.reserve(128);
        auto push_unique_sorted = [](std::vector<Real> &nodes, Real v) {
            for (Real u : nodes)
                if (std::abs(u - v) <= Real(1.0e-12))
                    return;
            nodes.push_back(v);
        };
        for (const Row &row : rows)
        {
            if (!row.has_rz)
                continue;
            push_unique_sorted(r_nodes, row.radial);
            push_unique_sorted(z_nodes, row.z);
        }
        std::sort(r_nodes.begin(), r_nodes.end());
        std::sort(z_nodes.begin(), z_nodes.end());
        if (r_nodes.size() < 2 || z_nodes.size() < 2)
        {
            r.error = "axisym_grid_too_small";
            return r;
        }
        const size_t nr = r_nodes.size();
        const size_t nz = z_nodes.size();
        std::vector<Real> field(nr * nz, std::numeric_limits<Real>::quiet_NaN());
        auto idx_of = [](const std::vector<Real> &nodes, Real v) -> int {
            for (size_t i = 0; i < nodes.size(); ++i)
                if (std::abs(nodes[i] - v) <= Real(1.0e-12))
                    return static_cast<int>(i);
            return -1;
        };
        for (const Row &row : rows)
        {
            if (!row.has_rz)
                continue;
            const int ir = idx_of(r_nodes, row.radial);
            const int iz = idx_of(z_nodes, row.z);
            if (ir < 0 || iz < 0)
                continue;
            field[static_cast<size_t>(iz) * nr + static_cast<size_t>(ir)] = row.s;
        }
        for (Real v : field)
        {
            if (!std::isfinite(static_cast<double>(v)))
            {
                r.error = "axisym_grid_has_missing_nodes";
                return r;
            }
        }
        const Real r_max = r_nodes.back();
        const Real z_min = z_nodes.front();
        const Real z_max = z_nodes.back();
        const Real tol_r = Real(1.0e-6) * std::max(r_max, Real(1));
        const Real tol_z = Real(1.0e-6) * std::max(z_max - z_min, Real(1));
        auto lower_index = [](const std::vector<Real> &nodes, Real v) -> size_t {
            size_t hi = nodes.size() - 1;
            if (v <= nodes.front())
                return 0;
            if (v >= nodes.back())
                return hi - 1;
            size_t lo = 0;
            while (hi - lo > 1)
            {
                const size_t mid = (lo + hi) / 2;
                if (nodes[mid] <= v)
                    lo = mid;
                else
                    hi = mid;
            }
            return lo;
        };
        for (size_t i = 0; i < n; ++i)
        {
            const Real rp = std::hypot(pos[i][0], pos[i][1]);
            const Real zp = pos[i][2];
            if (rp < -tol_r || rp > r_max + tol_r || zp < z_min - tol_z || zp > z_max + tol_z)
            {
                ++r.n_unmatched;
                continue;
            }
            const Real rc = std::min(std::max(rp, r_nodes.front()), r_nodes.back());
            const Real zc = std::min(std::max(zp, z_nodes.front()), z_nodes.back());
            const size_t ir0 = lower_index(r_nodes, rc);
            const size_t iz0 = lower_index(z_nodes, zc);
            const size_t ir1 = ir0 + 1;
            const size_t iz1 = iz0 + 1;
            const Real dr = r_nodes[ir1] - r_nodes[ir0];
            const Real dz = z_nodes[iz1] - z_nodes[iz0];
            const Real tr = (dr > TinyReal) ? (rc - r_nodes[ir0]) / dr : Real(0);
            const Real tz = (dz > TinyReal) ? (zc - z_nodes[iz0]) / dz : Real(0);
            const Real s00 = field[iz0 * nr + ir0];
            const Real s10 = field[iz0 * nr + ir1];
            const Real s01 = field[iz1 * nr + ir0];
            const Real s11 = field[iz1 * nr + ir1];
            const Real s0 = s00 * (Real(1) - tr) + s10 * tr;
            const Real s1 = s01 * (Real(1) - tr) + s11 * tr;
            sigma[i] = s0 * (Real(1) - tz) + s1 * tz;
            assigned[i] = 1;
            ++r.n_assigned;
        }
    }
    else
    {
        r.error = "need_OriginalID_or_xyz_or_rz_columns";
        return r;
    }

    if (r.n_assigned != n || r.n_unmatched > 0)
    {
        r.error = "incomplete_sigma_coverage";
        std::cerr << "[ophelie][sigma-field] FAIL incomplete coverage assigned=" << r.n_assigned << "/" << n
                  << " unmatched=" << r.n_unmatched << " path=" << csv_path << std::endl;
        return r;
    }

    Real smin = sigma[0], smax = sigma[0], acc = 0, w = 0;
    for (size_t i = 0; i < n; ++i)
    {
        smin = std::min(smin, sigma[i]);
        smax = std::max(smax, sigma[i]);
        acc += sigma[i] * vol[i];
        w += vol[i];
    }
    r.sigma_min = smin;
    r.sigma_max = smax;
    r.sigma_mean_vol = acc / (w + TinyReal);
    syncVariableToDevice<Real>(particles, names.sigma);
    r.ok = true;
    std::cout << "[ophelie][sigma-field] loaded path=" << csv_path << " mode=" << r.match_mode << " n=" << n
              << " sigma=[" << r.sigma_min << "," << r.sigma_max << "] mean_vol=" << r.sigma_mean_vol
              << std::endl;
    return r;
}

inline bool writeOphelieConstantSigmaFieldCsv(const std::string &path, BaseParticles &particles, Real sigma_value)
{
    syncVariableToHost<UnsignedInt>(particles, "OriginalID");
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    const UnsignedInt *oid = particles.getVariableDataByName<UnsignedInt>("OriginalID");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const size_t n = particles.TotalRealParticles();
    std::ofstream out(path);
    if (!out)
        return false;
    out.setf(std::ios::scientific);
    out.precision(10);
    out << "OriginalID,x_m,y_m,z_m,vol_m3,T_mapped_K,sigma_S_m,valid,support_radius_m\n";
    for (size_t i = 0; i < n; ++i)
    {
        out << oid[i] << "," << pos[i][0] << "," << pos[i][1] << "," << pos[i][2] << "," << vol[i] << ","
            << 1473.0 << "," << sigma_value << ",1,0\n";
    }
    return true;
}

inline bool writeOphelieEmParticlesLatticeCsv(const std::string &path, BaseParticles &particles)
{
    syncVariableToHost<UnsignedInt>(particles, "OriginalID");
    syncVariableToHost<Vecd>(particles, "Position");
    syncVariableToHost<Real>(particles, "VolumetricMeasure");
    const UnsignedInt *oid = particles.getVariableDataByName<UnsignedInt>("OriginalID");
    const Vecd *pos = particles.getVariableDataByName<Vecd>("Position");
    const Real *vol = particles.getVariableDataByName<Real>("VolumetricMeasure");
    const size_t n = particles.TotalRealParticles();
    std::ofstream out(path);
    if (!out)
        return false;
    out.setf(std::ios::scientific);
    out.precision(16);
    out << "OriginalID,x_m,y_m,z_m,vol_m3\n";
    for (size_t i = 0; i < n; ++i)
        out << oid[i] << "," << pos[i][0] << "," << pos[i][1] << "," << pos[i][2] << "," << vol[i] << "\n";
    return true;
}

} // namespace ophelie
} // namespace electromagnetics
} // namespace SPH

#endif // ELECTROMAGNETIC_OPHELIE_SPATIAL_SIGMA_FIELD_H
