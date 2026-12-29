#include "adaptation.h"
#include "complex_geometry.h"
#include "level_set_build.h"
#include "sphinxsys.h"
#include "triangle_mesh_shape.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <vector>

using namespace SPH;

namespace
{
struct SlotKey
{
    int level, ix, iy, iz, slot;
    bool operator<(const SlotKey &o) const
    {
        return std::tie(level, ix, iy, iz, slot) < std::tie(o.level, o.ix, o.iy, o.iz, o.slot);
    }
};

struct Sample
{
    int role = 0;
    double phi = 0;
    int near_id = 0;
};

std::map<SlotKey, Sample> collect_active(LevelSet &level_set)
{
    std::map<SlotKey, Sample> out;
    auto *phi = level_set.getPackageVariable<Real>("LevelSet")->Data();
    auto *near_id = level_set.getPackageVariable<int>("NearInterfaceID")->Data();
    auto *pkg_type = level_set.getPackageType().Data();
    auto *pkg_cells = level_set.getPackage1DCellIndex().Data();
    for (UnsignedInt level = 0; level < level_set.ResolutionLevels(); ++level)
    {
        auto &mesh = level_set.getMesh(level);
        UnsignedInt begin = level_set.getNumPackageOffsets()[level];
        UnsignedInt end = level_set.getNumPackageOffsets()[level + 1];
        for (UnsignedInt p = begin; p < end; ++p)
        {
            Arrayi cell = mesh.DimensionalCellIndex(pkg_cells[p]);
            int role = pkg_type[p] == 1 ? 3 : 2;
            for (int ix = 0; ix < 4; ++ix)
                for (int iy = 0; iy < 4; ++iy)
                    for (int iz = 0; iz < 4; ++iz)
                    {
                        SlotKey key{static_cast<int>(level), cell[0], cell[1], cell[2], ix * 16 + iy * 4 + iz};
                        Sample s;
                        s.role = role;
                        s.phi = phi[p](Arrayi(ix, iy, iz));
                        s.near_id = near_id[p](Arrayi(ix, iy, iz));
                        out[key] = s;
                    }
        }
    }
    return out;
}

int far_sign(LevelSet &level_set, UnsignedInt level, const Arrayi &cell)
{
    auto &mesh = level_set.getMesh(level);
    UnsignedInt pkg = level_set.getCellPackageIndex().Data()[mesh.LinearCellIndex(cell)];
    UnsignedInt boundary = level_set.NumBoundaryPackages() * level;
    if (pkg == boundary)
        return -1;
    if (pkg == boundary + 1)
        return 1;
    return 0;
}

Arrayi package_cell(LevelSet &level_set, UnsignedInt pkg)
{
    auto *pkg_cells = level_set.getPackage1DCellIndex().Data();
    for (UnsignedInt level = 0; level < level_set.ResolutionLevels(); ++level)
    {
        UnsignedInt begin = level_set.NumBoundaryPackages() * level;
        if (pkg == begin || pkg == begin + 1)
            return Arrayi(-1, static_cast<int>(level), static_cast<int>(pkg - begin));
        UnsignedInt occ_begin = level_set.getNumPackageOffsets()[level];
        UnsignedInt occ_end = level_set.getNumPackageOffsets()[level + 1];
        if (pkg >= occ_begin && pkg < occ_end)
            return level_set.getMesh(level).DimensionalCellIndex(pkg_cells[pkg]);
    }
    return Arrayi(-2, -2, -2);
}

void write_l_stl(const std::string &path)
{
    const double z0 = 0.0, z1 = 0.40;
    const double xy[6][2] = {{0, 0}, {1, 0}, {1, 0.35}, {0.35, 0.35}, {0.35, 1}, {0, 1}};
    auto emit = [](std::ostream &out, double ax, double ay, double az, double bx, double by, double bz,
                   double cx, double cy, double cz) {
        double ux = bx - ax, uy = by - ay, uz = bz - az;
        double vx = cx - ax, vy = cy - ay, vz = cz - az;
        double nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
        out << "  facet normal " << nx << " " << ny << " " << nz << "\n    outer loop\n";
        out << "      vertex " << ax << " " << ay << " " << az << "\n";
        out << "      vertex " << bx << " " << by << " " << bz << "\n";
        out << "      vertex " << cx << " " << cy << " " << cz << "\n";
        out << "    endloop\n  endfacet\n";
    };
    std::ofstream out(path);
    out << "solid lshape\n";
    const int tri[4][3] = {{0, 1, 2}, {0, 2, 3}, {0, 3, 5}, {3, 4, 5}};
    for (auto &t : tri)
    {
        emit(out, xy[t[0]][0], xy[t[0]][1], z0, xy[t[2]][0], xy[t[2]][1], z0, xy[t[1]][0], xy[t[1]][1], z0);
        emit(out, xy[t[0]][0], xy[t[0]][1], z1, xy[t[1]][0], xy[t[1]][1], z1, xy[t[2]][0], xy[t[2]][1], z1);
    }
    for (int i = 0; i < 6; ++i)
    {
        int j = (i + 1) % 6;
        emit(out, xy[i][0], xy[i][1], z0, xy[j][0], xy[j][1], z0, xy[j][0], xy[j][1], z1);
        emit(out, xy[i][0], xy[i][1], z0, xy[j][0], xy[j][1], z1, xy[i][0], xy[i][1], z1);
    }
    out << "endsolid lshape\n";
}

int compare_case(const std::string &name, LevelSetShape &tmd_shape, LevelSetShape &gpu_shape,
                 const Vec3d *probes, int probe_count, std::ostream &summary, std::ostream &sample)
{
    LevelSet &tmd = tmd_shape.getLevelSet();
    LevelSet &gpu = gpu_shape.getLevelSet();
    int fail = 0;
    if (tmd.ResolutionLevels() != gpu.ResolutionLevels())
    {
        std::cout << name << " level_count mismatch\n";
        return 1;
    }
    auto a = collect_active(tmd);
    auto b = collect_active(gpu);
    int missing = 0, extra = 0, role_diff = 0, sign_flip = 0, over = 0, nonfinite = 0, near_zero = 0, near_diff = 0;
    double max_abs = 0, sum_abs = 0;
    std::vector<double> abs_err;
    int sampled = 0;
    for (const auto &kv : a)
    {
        auto it = b.find(kv.first);
        if (it == b.end())
        {
            ++missing;
            continue;
        }
        if (kv.second.role != it->second.role)
            ++role_diff;
        if (kv.second.near_id != it->second.near_id)
            ++near_diff;
        double h = tmd.getMesh(static_cast<UnsignedInt>(kv.first.level)).GridSpacing();
        double err = std::abs(it->second.phi - kv.second.phi);
        double tol = 1e-5 * (h + std::abs(kv.second.phi));
        abs_err.push_back(err);
        sum_abs += err;
        max_abs = std::max(max_abs, err);
        if (!std::isfinite(it->second.phi) || !std::isfinite(kv.second.phi))
            ++nonfinite;
        if (std::abs(kv.second.phi) <= tol && std::abs(it->second.phi) <= tol)
            ++near_zero;
        else if ((kv.second.phi < 0) != (it->second.phi < 0))
            ++sign_flip;
        if (err > tol)
            ++over;
        if (sampled < 8)
        {
            sample << name << "," << kv.first.level << "," << kv.first.ix << "," << kv.first.iy << "," << kv.first.iz
                   << "," << kv.first.slot << "," << kv.second.role << "," << it->second.role << "," << kv.second.phi
                   << "," << it->second.phi << "," << err << "," << tol << "," << kv.second.near_id << ","
                   << it->second.near_id << "\n";
            ++sampled;
        }
    }
    for (const auto &kv : b)
        if (!a.count(kv.first))
            ++extra;

    int far_diff = 0, cell_diff = 0, nbh_diff = 0;
    int far_in[8] = {}, far_out[8] = {};
    for (UnsignedInt level = 0; level < tmd.ResolutionLevels(); ++level)
    {
        auto &mesh = tmd.getMesh(level);
        Arrayi cells = mesh.AllCells();
        if ((cells != gpu.getMesh(level).AllCells()).any() ||
            std::abs(mesh.GridSpacing() - gpu.getMesh(level).GridSpacing()) > 1e-12)
            ++cell_diff;
        for (int ix = 0; ix < cells[0]; ++ix)
            for (int iy = 0; iy < cells[1]; ++iy)
                for (int iz = 0; iz < cells[2]; ++iz)
                {
                    Arrayi cell(ix, iy, iz);
                    int sa = far_sign(tmd, level, cell);
                    int sb = far_sign(gpu, level, cell);
                    if (sa != sb)
                        ++far_diff;
                    if (sa < 0)
                        ++far_in[level];
                    if (sa > 0)
                        ++far_out[level];
                    if (sa != 0)
                        continue;
                    UnsignedInt pa = tmd.getCellPackageIndex().Data()[mesh.LinearCellIndex(cell)];
                    UnsignedInt pb = gpu.getCellPackageIndex().Data()[gpu.getMesh(level).LinearCellIndex(cell)];
                    auto *na = tmd.getCellNeighborhood().Data();
                    auto *nb = gpu.getCellNeighborhood().Data();
                    for (int dx = -1; dx <= 1; ++dx)
                        for (int dy = -1; dy <= 1; ++dy)
                            for (int dz = -1; dz <= 1; ++dz)
                            {
                                Arrayi ia = package_cell(tmd, na[pa](Arrayi(dx + 1, dy + 1, dz + 1)));
                                Arrayi ib = package_cell(gpu, nb[pb](Arrayi(dx + 1, dy + 1, dz + 1)));
                                if ((ia != ib).any())
                                    ++nbh_diff;
                            }
                }
        int core_a = 0, inner_a = 0, core_b = 0, inner_b = 0;
        auto *type_a = tmd.getPackageType().Data();
        auto *type_b = gpu.getPackageType().Data();
        for (UnsignedInt p = tmd.getNumPackageOffsets()[level]; p < tmd.getNumPackageOffsets()[level + 1]; ++p)
            type_a[p] == 1 ? ++core_a : ++inner_a;
        for (UnsignedInt p = gpu.getNumPackageOffsets()[level]; p < gpu.getNumPackageOffsets()[level + 1]; ++p)
            type_b[p] == 1 ? ++core_b : ++inner_b;
        std::cout << "level_struct case=" << name << " level=" << level << " core_tmd=" << core_a
                  << " inner_tmd=" << inner_a << " core_gpu=" << core_b << " inner_gpu=" << inner_b
                  << " far_in=" << far_in[level] << " far_out=" << far_out[level] << "\n";
    }

    std::sort(abs_err.begin(), abs_err.end());
    double p99 = abs_err.empty() ? 0 : abs_err[static_cast<size_t>(0.99 * (abs_err.size() - 1))];
    double mean = abs_err.empty() ? 0 : sum_abs / abs_err.size();
    int probe_fail = 0, contain_fail = 0, grad_fail = 0, kernel_fail = 0;
    Real h_fine = tmd.getMesh(tmd.ResolutionLevels() - 1).GridSpacing();
    for (int i = 0; i < probe_count; ++i)
    {
        const Vec3d &p = probes[i];
        Real pa = tmd.probeSignedDistance(p);
        Real pb = gpu.probeSignedDistance(p);
        Real tol = 1e-5 * (h_fine + std::abs(pa));
        if (std::abs(pb - pa) > tol)
            ++probe_fail;
        if ((pa < 0.0) != (pb < 0.0) && std::abs(pa) > tol)
            ++probe_fail;
        if (tmd_shape.checkContain(p) != gpu_shape.checkContain(p))
            ++contain_fail;
        Vec3d ga = tmd.probeLevelSetGradient(p);
        Vec3d gb = gpu.probeLevelSetGradient(p);
        Real gtol = 1e-3 * (1.0 / h_fine + ga.norm());
        if ((gb - ga).norm() > gtol && std::abs(pa) > tol)
            ++grad_fail;
        Real ka = tmd.probeKernelIntegral(p);
        Real kb = gpu.probeKernelIntegral(p);
        Real ktol = 1e-4 * (1.0 + std::abs(ka));
        if (std::abs(kb - ka) > ktol)
            ++kernel_fail;
        std::cout << "probe case=" << name << " p=" << p[0] << "," << p[1] << "," << p[2] << " phi_tmd=" << pa
                  << " phi_gpu=" << pb << " contain_tmd=" << tmd_shape.checkContain(p)
                  << " contain_gpu=" << gpu_shape.checkContain(p) << " grad_tmd=" << ga.norm()
                  << " grad_gpu=" << gb.norm() << " kernel_tmd=" << ka << " kernel_gpu=" << kb << "\n";
    }

    std::cout << "case=" << name << " active_tmd=" << a.size() / 64 << " active_gpu=" << b.size() / 64
              << " missing=" << missing << " extra=" << extra << " role_diff=" << role_diff << " far_diff=" << far_diff
              << " grid_diff=" << cell_diff << " nbh_diff=" << nbh_diff << " points=" << abs_err.size()
              << " max_abs=" << max_abs << " mean_abs=" << mean << " p99_abs=" << p99 << " over=" << over
              << " sign_flip=" << sign_flip << " near_zero=" << near_zero << " nonfinite=" << nonfinite
              << " near_id_diff=" << near_diff << " probe_fail=" << probe_fail << " contain_fail=" << contain_fail
              << " grad_fail=" << grad_fail << " kernel_fail=" << kernel_fail << "\n";
    summary << name << "," << tmd.ResolutionLevels() << "," << a.size() / 64 << "," << b.size() / 64 << "," << missing
            << "," << extra << "," << role_diff << "," << far_diff << "," << nbh_diff << "," << abs_err.size() << ","
            << max_abs << "," << mean << "," << p99 << "," << over << "," << sign_flip << "," << near_diff << ","
            << probe_fail << "," << contain_fail << "," << grad_fail << "," << kernel_fail << "\n";
    if (missing || extra || role_diff || far_diff || cell_diff || nbh_diff || over || sign_flip || nonfinite ||
        probe_fail || contain_fail || grad_fail || kernel_fail)
        fail = 1;
    return fail;
}
} // namespace

int main(int argc, char **argv)
{
    std::string out_dir = argc > 1 ? argv[1] : ".";
    std::ofstream summary(out_dir + "/compare_summary.csv");
    std::ofstream sample(out_dir + "/compare_slot_sample.csv");
    summary << "case,levels,active_tmd,active_gpu,missing,extra,role_diff,far_diff,nbh_diff,points,max_abs,mean_abs,p99_"
               "abs,over,sign_flip,near_id_diff,probe_fail,contain_fail,grad_fail,kernel_fail\n";
    sample << "case,level,ix,iy,iz,slot,role_tmd,role_gpu,phi_tmd,phi_gpu,abs_err,tol,near_tmd,near_gpu\n";
    std::cout << "contract phi<=1e-5*(h+|phi_ref|) gradient<=1e-3*(1/h+|grad_ref|) kernel<=1e-4*(1+|k_ref|)\n";
    int fails = 0;
    Vec3d cube_probes[] = {Vec3d::Zero(), Vec3d(0.5, 0, 0), Vec3d(1.0, 0, 0), Vec3d(0.25, 0.25, 0.25)};

    {
        BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
        SPHSystem system(bounds, 0.25);
        RealBody tmd_body(system, makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "BrickT"));
        RealBody gpu_body(system, makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "BrickG"));
        tmd_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 0);
        gpu_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 0);
        fails += compare_case("cube_one_level", tmd_body.defineBodyLevelSetShape(),
                              gpu_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{}), cube_probes, 4, summary, sample);
    }
    {
        BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
        SPHSystem system(bounds, 0.25);
        RealBody tmd_body(system, makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "BrickT4"));
        RealBody gpu_body(system, makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "BrickG4"));
        tmd_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 3);
        gpu_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 3);
        LevelSetShape &gpu_shape = gpu_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{});
        fails += compare_case("cube_four_level", tmd_body.defineBodyLevelSetShape(), gpu_shape, cube_probes, 4, summary,
                              sample);
        Real released = gpu_shape.getLevelSet().probeSignedDistance(Vec3d::Zero());
        std::cout << "post_release_probe cube_four_level phi=" << released << "\n";
    }
    {
        BoundingBoxd bounds(Vec3d(-1.2, -1.2, -1.2), Vec3d(1.2, 1.2, 1.2));
        SPHSystem system(bounds, 0.25);
        RealBody tmd_body(system, makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "BrickTd"));
        RealBody gpu_body(system, makeShared<TriangleMeshShapeBrick>(Vec3d(0.5, 0.5, 0.5), 1, Vec3d::Zero(), "BrickGd"));
        fails += compare_case("default_adaptation", tmd_body.defineBodyLevelSetShape(),
                              gpu_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{}), cube_probes, 4, summary, sample);
    }

    const std::string stl = "lshape.stl";
    std::filesystem::create_directories("input");
    write_l_stl("input/" + stl);
    Vec3d shift(0.13, -0.07, 0.05);
    Vec3d l_probes[] = {shift + Vec3d(0.15, 0.15, 0.20), shift + Vec3d(0.80, 0.15, 0.20),
                        shift + Vec3d(0.15, 0.80, 0.20), shift + Vec3d(0.70, 0.70, 0.20)};
    {
        BoundingBoxd bounds(Vec3d(-0.4, -0.4, -0.4), Vec3d(1.4, 1.4, 0.8));
        SPHSystem system(bounds, 0.12);
        RealBody tmd_body(system, makeShared<TriangleMeshShapeSTL>(stl, shift, 1.0, "LT"));
        RealBody gpu_body(system, makeShared<TriangleMeshShapeSTL>(stl, shift, 1.0, "LG"));
        tmd_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 1);
        gpu_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 1);
        fails += compare_case("lshape_transformed", tmd_body.defineBodyLevelSetShape(),
                              gpu_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{}), l_probes, 4, summary, sample);
    }
    {
        BoundingBoxd bounds(Vec3d(-0.4, -0.4, -0.4), Vec3d(1.4, 1.4, 0.8));
        SPHSystem system(bounds, 0.12);
        auto tmd_shape = makeShared<ComplexShape>("LAddT");
        tmd_shape->add<TriangleMeshShapeSTL>(stl, shift, 1.0, "LTAdd");
        auto gpu_shape = makeShared<ComplexShape>("LAddG");
        gpu_shape->add<TriangleMeshShapeSTL>(stl, shift, 1.0, "LGAdd");
        RealBody tmd_body(system, tmd_shape);
        RealBody gpu_body(system, gpu_shape);
        tmd_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 0);
        gpu_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 0);
        fails += compare_case("lshape_complex_add", tmd_body.defineBodyLevelSetShape(),
                              gpu_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{}), l_probes, 4, summary, sample);
    }
    {
        BoundingBoxd bounds(Vec3d(-1.0, -1.0, -1.0), Vec3d(1.0, 1.0, 1.0));
        SPHSystem system(bounds, 0.18);
        Vec3d st(0.04, -0.03, 0.02);
        auto tmd_mesh = makeShared<TriangleMeshShapeSphere>(0.42, 3, st, "SphT");
        auto gpu_mesh = makeShared<TriangleMeshShapeSphere>(0.42, 3, st, "SphG");
        RealBody tmd_body(system, tmd_mesh);
        RealBody gpu_body(system, gpu_mesh);
        tmd_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 1);
        gpu_body.defineAdaptation<AdaptiveNearSurface>(1.15, 1.0, 1);
        Vec3d probes[] = {st, st + Vec3d(0.42, 0, 0), st + Vec3d(0.70, 0, 0), st + Vec3d(0.20, 0.10, 0.05)};
        std::cout << "sphere_faces_tmd=" << tmd_mesh->getFaces().size() << "\n";
        fails += compare_case("sphere_refined", tmd_body.defineBodyLevelSetShape(),
                              gpu_body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{}), probes, 4, summary, sample);
    }
    return fails == 0 ? 0 : 1;
}
