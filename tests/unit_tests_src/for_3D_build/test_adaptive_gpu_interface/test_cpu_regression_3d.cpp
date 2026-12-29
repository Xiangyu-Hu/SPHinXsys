#include "complex_geometry.h"
#include "sphinxsys.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

using namespace SPH;

class SolidBodyFromMesh : public ComplexShape
{
  public:
    explicit SolidBodyFromMesh(const std::string &shape_name, const std::string &stl_path)
        : ComplexShape(shape_name)
    {
        add<TriangleMeshShapeSTL>(stl_path, Vec3d::Zero(), 1.0);
    }
};

void dump_level_field(LevelSet &level_set, const std::string &dump_path)
{
    std::ofstream dump;
    if (!dump_path.empty())
        dump.open(dump_path);
    auto *phi = level_set.getPackageVariable<Real>("LevelSet")->Data();
    auto *pkg_type = level_set.getPackageType().Data();
    auto *pkg_cells = level_set.getPackage1DCellIndex().Data();
    auto *cell_pkg = level_set.getCellPackageIndex().Data();
    for (UnsignedInt level = 0; level < level_set.ResolutionLevels(); ++level)
    {
        auto &mesh = level_set.getMesh(level);
        UnsignedInt begin = level_set.getNumPackageOffsets()[level];
        UnsignedInt end = level_set.getNumPackageOffsets()[level + 1];
        int n_core = 0, n_inner = 0;
        double phi_sum = 0.0, phi_abs_max = 0.0;
        unsigned long long role_hash = 1469598103934665603ull;
        unsigned long long phi_hash = 1469598103934665603ull;
        for (UnsignedInt p = begin; p < end; ++p)
        {
            int role = pkg_type[p] == 1 ? 3 : 2;
            if (role == 3)
                ++n_core;
            else
                ++n_inner;
            role_hash ^= static_cast<unsigned long long>(pkg_cells[p] + 1u * 17u + role);
            role_hash *= 1099511628211ull;
            Arrayi cell = mesh.DimensionalCellIndex(pkg_cells[p]);
            if (dump.is_open())
                dump << "pkg " << level << " " << cell[0] << " " << cell[1] << " " << cell[2] << " " << role;
            for (int ix = 0; ix < 4; ++ix)
                for (int iy = 0; iy < 4; ++iy)
                    for (int iz = 0; iz < 4; ++iz)
                    {
                        Real value = phi[p](Arrayi(ix, iy, iz));
                        phi_sum += value;
                        phi_abs_max = std::max(phi_abs_max, std::abs(static_cast<double>(value)));
                        long long q = static_cast<long long>(std::llround(value * 1.0e9));
                        phi_hash ^= static_cast<unsigned long long>(q);
                        phi_hash *= 1099511628211ull;
                        if (dump.is_open())
                            dump << " " << value;
                    }
            if (dump.is_open())
                dump << "\n";
        }
        int far_inside = 0, far_outside = 0, occupied = 0;
        Arrayi cells = mesh.AllCells();
        UnsignedInt boundary = level_set.NumBoundaryPackages() * level;
        for (int ix = 0; ix < cells[0]; ++ix)
            for (int iy = 0; iy < cells[1]; ++iy)
                for (int iz = 0; iz < cells[2]; ++iz)
                {
                    UnsignedInt pkg = cell_pkg[mesh.LinearCellIndex(Arrayi(ix, iy, iz))];
                    int far_sign = 0;
                    if (pkg == boundary)
                    {
                        ++far_inside;
                        far_sign = -1;
                    }
                    else if (pkg == boundary + 1)
                    {
                        ++far_outside;
                        far_sign = 1;
                    }
                    else
                        ++occupied;
                    if (dump.is_open())
                        dump << "cell " << level << " " << ix << " " << iy << " " << iz << " " << far_sign << "\n";
                }
        std::cout << "level=" << level
                  << " packages=" << (end - begin)
                  << " core=" << n_core
                  << " inner=" << n_inner
                  << " far_inside=" << far_inside
                  << " far_outside=" << far_outside
                  << " occupied=" << occupied
                  << " phi_sum=" << phi_sum
                  << " phi_abs_max=" << phi_abs_max
                  << " role_hash=" << role_hash
                  << " phi_hash=" << phi_hash
                  << " far_in_phi=" << phi[boundary](Arrayi::Zero())
                  << " far_out_phi=" << phi[boundary + 1](Arrayi::Zero())
                  << "\n";
    }
}

int main(int argc, char **argv)
{
    std::string stl = argc > 1 ? argv[1] : "teapot.stl";
    std::string dump_path = argc > 2 ? argv[2] : "";
    Vec3d lower(-9.0, -6.0, 0.0);
    Vec3d upper(9.0, 6.0, 9.0);
    Real dp_0 = (upper[0] - lower[0]) / 12.5;
    SPHSystem system(BoundingBoxd(lower, upper), dp_0);
    RealBody body(system, std::make_shared<SolidBodyFromMesh>("SolidBodyFromMesh", stl));
    body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 3);
    LevelSetShape &level_set_shape = body.defineBodyLevelSetShape();
    level_set_shape.correctLevelSetSign();
    auto &level_set = level_set_shape.getLevelSet();
    std::cout << "levels=" << level_set.ResolutionLevels() << "\n";
    std::cout << "packages=" << level_set.getNumPackageOffsets().back() << "\n";
    dump_level_field(level_set, dump_path);
    std::cout << "phi_origin=" << level_set.probeSignedDistance(Vec3d(0.0, 0.0, 3.0)) << "\n";
    std::cout << "phi_far=" << level_set.probeSignedDistance(Vec3d(8.0, 5.0, 8.0)) << "\n";

    body.generateParticles<BaseParticles, Lattice>();
    std::cout << "particles_generated=" << body.getBaseParticles().TotalRealParticles() << "\n";

    using namespace relax_dynamics;
    AdaptiveInnerRelation inner(body);
    SimpleDynamics<RandomizeParticlePosition> randomize(body);
    RelaxationStepLevelSetCorrectionInner relaxation(inner);
    SimpleDynamics<UpdateSmoothingLengthRatioByShape> update_ratio(body);
    randomize.exec(0.25);
    std::cout << "particles_randomized=" << body.getBaseParticles().TotalRealParticles() << "\n";
    relaxation.SurfaceBounding().exec();
    update_ratio.exec();
    body.updateCellLinkedList();
    relaxation.exec();
    std::cout << "particles_relaxed=" << body.getBaseParticles().TotalRealParticles() << "\n";
    std::cout << "particles=" << body.getBaseParticles().TotalRealParticles() << "\n";
    return body.getBaseParticles().TotalRealParticles() > 0 ? 0 : 1;
}
