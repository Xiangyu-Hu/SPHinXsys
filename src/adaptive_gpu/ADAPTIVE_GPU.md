# Adaptive GPU Level Set (3D)

This module fills a 3D adaptive level-set band on the GPU. It is optional,
off by default, and entered only through an explicit user tag. Geometry
queries still use the existing `Shape` single-point interface; triangle
meshes are required for the GPU path.

## Minimal usage

```cpp
RealBody body(system, mesh_shape);
body.defineBodyLevelSetShape(SPH::AdaptiveGpuLevelSet{});
```

A call without the tag still builds Triangle Mesh Distance (TMD). One user
call may run the backend more than once:

- default `SPHAdaptation` uses the usual two-stage construction: a
  temporary coarse field and then the finest field. That is **two** public
  `SPH::adaptive_gpu::build` calls;
- `AdaptiveNearSurface(..., 3)` requests four query levels and reuses two
  source trees inside **one** public backend prepare.

The backend does not merge two differently scaled trees. Query-grid level
indices are independent of source-tree L0 labels.

## Build switches and dependencies

Configure SPHinXsys with CMake. GPU support is off unless requested:

```
cmake -S <sphinxsys> -B <build> \
  -DSPHINXSYS_USE_ADAPTIVE_GPU=OFF \
  -DSPHINXSYS_BUILD_TESTS=ON
```

When the option is ON, CMake requires CUDA, a Kokkos installation with the
CUDA backend, and ArborX. Framework public headers do not include those
libraries. `sphinxsys_3d` public-links `sphinxsys_adaptive_gpu`, so an
external consumer that links only `sphinxsys_3d` receives the transitive
CUDA/Kokkos/ArborX usage requirements.

Unsupported requests fail with a status (`NotCompiled`, `NoDevice`,
`NotImplemented`, `BuildFailed`). There is no silent CPU fallback and no
half-finished field is published.

## Call chain

1. `body.defineBodyLevelSetShape(AdaptiveGpuLevelSet{})` selects the GPU
   strategy. The dispatcher builds a `LevelSetBuildRequest`.
2. `buildAdaptiveGpuLevelSetBand` maps the framework mesh and grids into
   `SPH::adaptive_gpu::MeshView` / `GridDesc`.
3. `SPH::adaptive_gpu::build` coordinates runtime (owned or borrowed Kokkos),
   error conversion, and HostBand writeback.
4. Triangle tables and a cell-center ArborX BVH are prepared once per public
   build. Pseudo-normals are computed on the CPU and uploaded with those
   tables. The GPU then reads closest-hit records and applies the uploaded
   pseudo-normals to assign the signed distance.
5. `build_adaptive_tree` builds an Adaptive-Leaf32 source tree on the full
   geometry AABB. Leaf capacity is 32 triangles. Node-pool growth is
   Compact-Pool: first request `ceil(N/8)`, at least 1024, rounded to a
   power of two, then safe doubling.
6. Per query grid, `build_host_band` classifies Core/Inner cells from leaf
   AABBs, emits 4×4×4 packages, and writes far-field from a coarse level
   when one exists.
7. Upper traversal (`k_trav_l0`) lists L0 subtree candidates. Lower query
   (`launch_q32_near<0,64,...>`) tests triangles. GPU hits are signed on
   device and scattered to HostBand slots `ix*16 + iy*4 + iz`.
8. The framework sorts packages (`PackageSort`) and copies phi /
   NearInterfaceID. HostBand storage is owned by the backend until the
   framework has consumed it.

## One package: cell center to slot

1. A Core cell uses its own center nearest triangle as certificate Tc.
   An Inner cell borrows Tc from a neighboring Core. For every slot q and
   every mesh triangle T, `d(q, mesh) ≤ d(q, Tc)`.
2. The package bound is a conservative squared upper
   `U² ≥ max_i d(q_i, Tc)²`. Center distances are not used as a bound for
   the other 63 points, and U² is never treated as a linear distance.
3. Sixty-four sample points occupy a 4×4×4 cell. Two warps of 32 threads
   own the two groups. Each point keeps a running best distance; the group
   may prune a box only when every still-active point can reject it.
   Child visit order is fixed; dynamic tightening of per-point bounds
   coexists with that order. Conservative box tests may keep extra
   candidates. Stack capacity is 64; overflow fails the build.
4. GPU kernels consume hits and the uploaded pseudo-normal tables to write
   signed phi. Morton order is only the launch permutation. Framework
   `PackageSort` restores cell identity.
   Coarse far-field is ready before the finer level runs and may be
   released after that level has consumed it.

Kokkos: if this library initialized Kokkos, it finalizes on process
exit of that owned session. If the application already initialized
Kokkos, the library borrows it and must not finalize.

## File reading order

1. `adaptive_gpu_api.h` — public types, `build`, error codes
2. `adaptive_gpu_backend.cu` — request, mesh view, HostBand, errors
3. `impl/host_band.cu` — levels, packages, query temps, writeback
4. `impl/adaptive_tree.cu` — Adaptive-Leaf32, geometry pack, Compact-Pool
5. `impl/leaf_classify.cu` — Leaf AABB Core/Inner
6. `impl/arborx_bvh.cpp` / `arborx_query.cpp` — center certificates
7. `impl/query_resident.cu` — Upper L0 lists, resident buffers
8. `impl/q32_lower.cuh` — production Lower (Order 0, stack 64)
9. `impl/pseudonormal.cpp` — signing

## Tests (GPU ON)

From the build tree, after compiling 3D tests:

```
BIN=<build>/tests/unit_tests_src/for_3D_build/test_adaptive_gpu_interface/bin
$BIN/test_adaptive_gpu_interface
$BIN/test_adaptive_gpu_fail_inject
$BIN/test_adaptive_gpu_small_cases
$BIN/test_adaptive_gpu_runtime_owned
$BIN/test_adaptive_gpu_runtime_external
$BIN/test_cpu_regression_3d
```

GPU tests must run serially. Fail-inject and ledger hooks live in
`sphinxsys_adaptive_gpu_instrumented` (compiled with
`SPHINXSYS_ADAPTIVE_GPU_TEST`). Production `sphinxsys_adaptive_gpu`
inlines empty hooks and does not link test inject symbols.

The in-tree `test_minimal_consumer` and the external consumer example use
`GeometricShapeBox` on the default TMD body and `TriangleMeshShapeBrick` on
the explicit GPU body. That checks dispatch and linking, not the six-case
numerical table. Slot-wise GPU vs TMD numbers come from
`test_adaptive_gpu_small_cases`.

## Limits

3D triangle meshes only. Stack overflow of 64 fails the build. There is
no silent CPU fallback. Large production meshes, 2D, and FSI cases are
outside this module's validated set.

`query_resident.cu` still contains historical replay / Near-First kernels
and symbols. The user path (`build` → host band → `query_traverse_bound_n`
→ `launch_q32_near<0,64,...>`) does not launch them.
