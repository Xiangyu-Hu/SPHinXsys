#include "adaptation.h"
#include "cell_candidates.h"
#include "level_set.hpp"
#include "triangle_mesh_shape.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

using namespace SPH;

namespace
{

int fail(const std::string &message)
{
    std::cerr << message << "\n";
    return 1;
}

struct Samples
{
    Real inside;
    Real outside;
    Real surface;
};

Samples probeShape(Shape &shape, bool candidates)
{
    if (candidates)
    {
        dynamic_cast<TriangleMeshShape &>(shape).enableCellCandidates();
    }
    BoundingBoxd bounds = shape.getBounds();
    SPHAdaptation adaptation(0.1);
    LevelSet level_set(bounds, 0.1, 2, shape, adaptation);
    level_set.finishInitialization(execution::SequencedPolicy{}, UsageType::Surface);
    const Vecd surface_point = shape.findClosestPoint(Vecd(1.0, 0.0, 0.0));
    Samples samples;
    samples.inside = level_set.probeSignedDistance(Vecd::Zero());
    samples.outside = level_set.probeSignedDistance(Vecd(1.5, 0.0, 0.0));
    samples.surface = level_set.probeSignedDistance(surface_point);
    return samples;
}

int compareLevelSet(const std::string &name, Shape &tmd_shape, Shape &candidate_shape)
{
    const Samples tmd = probeShape(tmd_shape, false);
    const Samples candidate = probeShape(candidate_shape, true);
    std::cout << name << " TMD inside " << tmd.inside << " outside " << tmd.outside << " surface " << tmd.surface
              << "\n";
    std::cout << name << " candidate inside " << candidate.inside << " outside " << candidate.outside
              << " surface " << candidate.surface << "\n";
    if (!(tmd.inside < 0.0 && candidate.inside < 0.0))
    {
        return fail(name + " 内部应为负");
    }
    if (!(tmd.outside > 0.0 && candidate.outside > 0.0))
    {
        return fail(name + " 外部应为正");
    }
    if (!(std::abs(tmd.surface) < 0.05 && std::abs(candidate.surface) < 0.05))
    {
        return fail(name + " 表面应接近 0");
    }
    if (std::abs(tmd.inside - candidate.inside) > 0.05 || std::abs(tmd.outside - candidate.outside) > 0.05 ||
        std::abs(tmd.surface - candidate.surface) > 0.05)
    {
        return fail(name + " 候选与 TMD 偏差过大");
    }
    return 0;
}

int compareHostAndDevice(TriangleMeshShape &shape)
{
#ifdef SPHINXSYS_CELL_CANDIDATES_SYCL
    BoundingBoxd bounds = shape.getBounds();
    SPHAdaptation adaptation(0.1);
    LevelSet level_set(bounds, 0.1, 1, shape, adaptation);
    const auto &mesh = level_set.getMesh(0);
    CellCandidateSet host;
    CellCandidateSet device;
    host.build(shape.getVertices(), shape.getFaces(), mesh.MeshLowerBound(), mesh.GridSpacing(), mesh.AllCells(),
               false);
    device.build(shape.getVertices(), shape.getFaces(), mesh.MeshLowerBound(), mesh.GridSpacing(), mesh.AllCells(),
                 true);
    const Arrayi all = mesh.AllCells();
    int mismatches = 0;
    Real max_gap = 0.0;
    int compared = 0;
    for (int ix = 0; ix < all[0]; ++ix)
    {
        for (int iy = 0; iy < all[1]; ++iy)
        {
            for (int iz = 0; iz < all[2]; ++iz)
            {
                const Arrayi cell(ix, iy, iz);
                if (host.isCoarseCore(cell) != device.isCoarseCore(cell))
                {
                    ++mismatches;
                }
                if (!host.isCoarseCore(cell))
                {
                    continue;
                }
                const Vecd position = mesh.CellPositionFromIndex(cell);
                const Real host_phi = host.signedDistance(position);
                Real device_phi = 0.0;
                device.queryBatch(&position, &device_phi, 1);
                max_gap = std::max(max_gap, std::abs(host_phi - device_phi));
                if (host_phi * device_phi < 0.0 || std::abs(host_phi - device_phi) > 1.0e-3)
                {
                    ++mismatches;
                }
                ++compared;
            }
        }
    }
    std::cout << "host/device cores compared " << compared << " max |dphi| " << max_gap << "\n";
    if (compared == 0 || mismatches != 0)
    {
        return fail("CPU 与 SYCL 的核心标记或 phi 不一致");
    }
#else
    (void)shape;
#endif
    return 0;
}

} // namespace

int main()
{
    TriangleMeshShapeSphere tmd_sphere(1.0, 2, Vecd::Zero(), "TmdSphere");
    TriangleMeshShapeSphere candidate_sphere(1.0, 2, Vecd::Zero(), "CandidateSphere");
    if (compareLevelSet("sphere", tmd_sphere, candidate_sphere) != 0)
    {
        return 1;
    }
    TriangleMeshShapeBrick tmd_brick(Vecd::Constant(1.0), 1, Vecd::Zero(), "TmdBrick");
    TriangleMeshShapeBrick candidate_brick(Vecd::Constant(1.0), 1, Vecd::Zero(), "CandidateBrick");
    if (compareLevelSet("brick", tmd_brick, candidate_brick) != 0)
    {
        return 1;
    }
    TriangleMeshShapeSphere pair_sphere(1.0, 2, Vecd::Zero(), "PairSphere");
    if (compareHostAndDevice(pair_sphere) != 0)
    {
        return 1;
    }
    std::cout << "cell candidate checks passed\n";
    return 0;
}
