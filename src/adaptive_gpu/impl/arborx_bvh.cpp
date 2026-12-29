#include "arborx_bvh.hpp"

#if defined(ARBORX_P0_COUNT)
#include "p0_diag.hpp"
__device__ P0AxPointRec *d_arborx_p0 = nullptr;
__device__ const int *d_arborx_perm = nullptr;
__device__ P1ConvRec *d_p1_conv = nullptr;
__device__ const float *d_p1_dstar = nullptr;
__device__ float d_p1_h = 0;
#endif

#include <ArborX.hpp>
#include <Kokkos_Core.hpp>

#include <cstdint>
#include <stdexcept>
#include <string>

namespace SPH
{
namespace adaptive_gpu
{

using Point = ArborX::Point<3, float>;
using Triangle = ArborX::Triangle<3, float>;
using Value = ArborX::PairValueIndex<Triangle, unsigned>;
using Tree = ArborX::BVH<Kokkos::CudaSpace, Value>;

struct ArborxTree {
    Tree bvh;
};

namespace {

struct FillTriangles {
    DeviceTables tables;
    Kokkos::View<Triangle *, Kokkos::CudaSpace> triangles;

    KOKKOS_FUNCTION void operator()(int index) const {
        const int a = tables.i0[index];
        const int b = tables.i1[index];
        const int c = tables.i2[index];
        Triangle triangle;
        triangle.a = Point{tables.x[a], tables.y[a], tables.z[a]};
        triangle.b = Point{tables.x[b], tables.y[b], tables.z[b]};
        triangle.c = Point{tables.x[c], tables.y[c], tables.z[c]};
        triangles(index) = triangle;
    }
};

} // namespace

void arborx_runtime_start(int argc, char **argv) {
    if (!Kokkos::is_initialized()) {
        Kokkos::initialize(argc, argv);
    }
}

void arborx_runtime_stop() {
    if (Kokkos::is_initialized()) {
        Kokkos::finalize();
    }
}

ArborxTree *build_arborx_tree(const DeviceTables &tables) {
    if (!Kokkos::is_initialized()) {
        throw std::runtime_error("Kokkos 尚未初始化");
    }
    if (tables.triangles < 1) {
        throw std::invalid_argument("网格没有三角形");
    }
    Kokkos::View<Triangle *, Kokkos::CudaSpace> triangles("arborx_triangles", tables.triangles);
    Kokkos::parallel_for("arborx_fill_triangles", Kokkos::RangePolicy<Kokkos::Cuda>(0, tables.triangles),
                         FillTriangles{tables, triangles});
    Kokkos::fence();
    auto *tree = new ArborxTree;
    tree->bvh = Tree(Kokkos::Cuda{}, ArborX::Experimental::attach_indices(triangles));
    return tree;
}

void free_arborx_tree(ArborxTree *tree) { delete tree; }

namespace {
ArborxMemHook g_on_alloc = nullptr;
ArborxMemHook g_on_free = nullptr;

bool device_space(Kokkos::Profiling::SpaceHandle handle) {
    const std::string name = handle.name;
    return name == "Cuda" || name == "CudaUVM";
}

void kokkos_alloc_cb(const Kokkos::Profiling::SpaceHandle handle, const char *, const void *ptr,
                     const std::uint64_t size) {
    if (g_on_alloc != nullptr && device_space(handle)) {
        g_on_alloc(ptr, static_cast<unsigned long long>(size));
    }
}

void kokkos_free_cb(const Kokkos::Profiling::SpaceHandle handle, const char *, const void *ptr,
                    const std::uint64_t size) {
    if (g_on_free != nullptr && device_space(handle)) {
        g_on_free(ptr, static_cast<unsigned long long>(size));
    }
}
} // namespace

void arborx_install_memory_hooks(ArborxMemHook on_alloc, ArborxMemHook on_free) {
    g_on_alloc = on_alloc;
    g_on_free = on_free;
    Kokkos::Tools::Experimental::set_allocate_data_callback(on_alloc != nullptr ? kokkos_alloc_cb : nullptr);
    Kokkos::Tools::Experimental::set_deallocate_data_callback(on_free != nullptr ? kokkos_free_cb : nullptr);
}

} // namespace adaptive_gpu
} // namespace SPH
