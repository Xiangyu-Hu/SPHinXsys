#include "adaptive_gpu_api.h"
#include "adaptive_gpu_runtime.cuh"

#include <ArborX.hpp>
#include <Kokkos_Core.hpp>
#include <cuda_runtime.h>

namespace SPH
{
namespace adaptive_gpu
{
namespace
{
__global__ void k_write_sequence(int *out, int n)
{
    int i = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i < n)
    {
        out[i] = i + 1;
    }
}

struct FillTriangles
{
    Kokkos::View<ArborX::Triangle<3, float> *, Kokkos::CudaSpace> triangles;
    KOKKOS_FUNCTION void operator()(int index) const
    {
        ArborX::Triangle<3, float> t;
        if (index == 0)
        {
            t.a = {0.f, 0.f, 0.f};
            t.b = {1.f, 0.f, 0.f};
            t.c = {0.f, 1.f, 0.f};
        }
        else
        {
            t.a = {10.f, 10.f, 10.f};
            t.b = {11.f, 10.f, 10.f};
            t.c = {10.f, 11.f, 10.f};
        }
        triangles(index) = t;
    }
};

struct FillQuery
{
    Kokkos::View<ArborX::Point<3, float> *, Kokkos::CudaSpace> points;
    KOKKOS_FUNCTION void operator()(int) const
    {
        points(0) = {0.1f, 0.1f, 0.01f};
    }
};

struct ExtractIndex
{
    template <class Query, class Value, class Output>
    KOKKOS_FUNCTION void operator()(Query const &, Value const &value, Output const &out) const
    {
        out(value.index);
    }
};
} // namespace

Status probe_cuda_kokkos_arborx()
{
    Status acquired = runtime_acquire();
    if (!acquired.ok())
    {
        return acquired;
    }

    int *device = nullptr;
    int host[4] = {0, 0, 0, 0};
    cudaError_t rc = cudaMalloc(&device, sizeof(int) * 4);
    if (rc != cudaSuccess)
    {
        runtime_release();
        return {StatusCode::BuildFailed, "cudaMalloc failed in probe."};
    }
    k_write_sequence<<<1, 4>>>(device, 4);
    rc = cudaDeviceSynchronize();
    if (rc != cudaSuccess)
    {
        cudaFree(device);
        runtime_release();
        return {StatusCode::BuildFailed, "CUDA kernel failed in probe."};
    }
    rc = cudaMemcpy(host, device, sizeof(int) * 4, cudaMemcpyDeviceToHost);
    cudaFree(device);
    if (rc != cudaSuccess || host[0] != 1 || host[3] != 4)
    {
        runtime_release();
        return {StatusCode::BuildFailed, "CUDA D2H probe returned unexpected values."};
    }

    int kokkos_value = 0;
    Kokkos::parallel_reduce(
        "adaptive_gpu_probe_reduce", Kokkos::RangePolicy<Kokkos::Cuda>(0, 8),
        KOKKOS_LAMBDA(int i, int &sum) { sum += i; }, kokkos_value);
    Kokkos::fence();
    if (kokkos_value != 28)
    {
        runtime_release();
        return {StatusCode::BuildFailed, "Kokkos CUDA reduce probe failed."};
    }

    using Point = ArborX::Point<3, float>;
    using Triangle = ArborX::Triangle<3, float>;
    using Value = ArborX::PairValueIndex<Triangle, unsigned>;
    Kokkos::View<Triangle *, Kokkos::CudaSpace> triangles("probe_triangles", 2);
    Kokkos::parallel_for("fill_probe_triangles", Kokkos::RangePolicy<Kokkos::Cuda>(0, 2), FillTriangles{triangles});
    Kokkos::fence();
    ArborX::BVH<Kokkos::CudaSpace, Value> bvh(
        Kokkos::Cuda{}, ArborX::Experimental::attach_indices(triangles));
    Kokkos::View<Point *, Kokkos::CudaSpace> queries("probe_queries", 1);
    Kokkos::parallel_for("fill_probe_query", Kokkos::RangePolicy<Kokkos::Cuda>(0, 1), FillQuery{queries});
    Kokkos::View<unsigned *, Kokkos::CudaSpace> indices("probe_indices", 1);
    Kokkos::View<int *, Kokkos::CudaSpace> offsets("probe_offsets", 2);
    bvh.query(Kokkos::Cuda{}, ArborX::Experimental::make_nearest(queries, 1), ExtractIndex{}, indices, offsets);
    Kokkos::fence();
    auto host_indices = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, indices);
    runtime_release();
    if (host_indices(0) != 0u)
    {
        return {StatusCode::BuildFailed, "ArborX nearest query did not return the expected triangle."};
    }
    return {};
}
} // namespace adaptive_gpu
} // namespace SPH
