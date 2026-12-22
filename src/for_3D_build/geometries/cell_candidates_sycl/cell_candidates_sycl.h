#pragma once

#include <array>
#include <cstddef>
#include <vector>

namespace SPH
{

struct CellCandidateDevice;

struct CellCandidateTables
{
    std::vector<char> is_seed;
    std::vector<char> is_core;
    std::vector<int> offsets;
    std::vector<int> triangle_ids;
};

CellCandidateDevice *buildCellCandidateDevice(const std::vector<std::array<double, 3>> &vertices,
                                              const std::vector<std::array<int, 3>> &faces,
                                              const double mesh_lower[3], double grid_spacing,
                                              const int cell_count[3], CellCandidateTables &tables);

void queryCellCandidateDevice(CellCandidateDevice *device, const double *xyz, std::size_t count, float *phi,
                              bool tiled);

void releaseCellCandidateDevice(CellCandidateDevice *device);

} // namespace SPH
