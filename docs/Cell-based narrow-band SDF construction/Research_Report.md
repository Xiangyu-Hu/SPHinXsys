# A Cell-based Candidate Approach for GPU-accelerated Narrow-band SDF Construction

*Hang Li — Research progress report | December 2026 | SPHinXsys / Lab_SDF*

## 1. Motivation

The method was designed for the GPU from the outset. Each active SPHinXsys level-set package contains 64 spatially adjacent sample points. Instead of independent BVH traversals, we precompute conservative triangle candidate lists so that the 64 queries can cooperatively load and reuse triangle geometry in shared memory (SYCL local memory). The objective is to reduce traversal and global-memory traffic while preserving exact nearest-triangle distances.

## 2. Algorithm overview

- **Initial core:** perform exact triangle–cell intersection tests within each original triangle's AABB. Store intersecting triangle IDs as each seed's *Eigen Candidates*.
- **Core:** gather seeds in Region II and evaluate the center distance. Mark cells satisfying $|\phi(c)|<Xh$ as core. C2 fuses gathering and classification.
- **Query candidates:** gather and deduplicate Eigen Candidates from Region I for initial cores and Region III for other cores.
- **Inner:** mark non-core cells adjacent to a core in the 26-neighborhood. Gather candidates using Region IV or a conservative adaptive bound.
- **Query:** store the final lists in CSR; evaluate point–triangle distances and determine the sign using closest-feature pseudonormals.

### Explored algorithm variants

The design space was divided into four independently selectable stages. The alternatives address different costs: triangle–cell intersection, classification, candidate gathering and GPU memory access.

| Stage | Variants considered | Selected path |
|---|---|---|
| Initial Core Construction | **V1:** Direct Intersection — test original triangles; **V2:** Microtriangle Voxelization — subdivide large triangles to reduce AABB enumeration. | **V1** |
| Core Classification | **C1:** Sparse Scatter–Gather — generate and deduplicate potential cells before gathering seeds; **C2:** Dense Gather + Distance Evaluation Fusion — scan cells and classify directly. | **C2** |
| Inner Candidate Construction | **A:** Fixed Gather — use Region IV; **A-adaptive:** Adaptive Gather — tighten the region using local distance bounds; **B:** Inheritance + Geometric Verification — reuse neighboring core lists and gather missing regions. | **A / A-adaptive** |
| GPU Query | **Q1:** Direct Query — read candidates from global memory; **Q2:** Tiled Query — cooperatively load triangle geometry into local memory for the 64-point package. | **Q2** |

**Selected CPU path: `V1 + C2 + A`. Selected GPU path: `V1 + C2 + A-adaptive + Q2`.** The fixed search is a simple CPU reference; the adaptive search reduces the potential candidate region, while Q2 exploits spatial data reuse on the GPU. Q1 and Q2 were benchmarked before moving candidate construction onto the device. V2 and B are alternative research designs, not claimed as validated GPU optimizations. C1 is not part of the selected implementation.

The [algorithm visualization](Algorithm_Visualization.html) follows the selected construction paths, and its cooperative-query diagram shows Q2.

## 3. Mathematical guarantees

Let $h$ be the cubic cell width, $X\geq1$ the core threshold coefficient, $L_p$ the center-to-box minimum distance and $L_b$ the box-to-box minimum distance.

| Region | Sufficient search criterion | Positions at $X=1$ |
|---|---|---:|
| I — Initial-core candidate search | $L_b\leq\sqrt3h$ | 125 |
| II — Core classification search | $L_p<Xh$ | 27 |
| III — Core candidate search | $L_b<(X+\sqrt3/2)h$ | 125 |
| IV — Inner candidate search | $L_b<(X+3\sqrt3/2)h$ | 493 |

Every nearest surface point belongs to an initial-core cell. The cell diagonal bounds distances in initial cores; the center distance plus the half-diagonal bounds distances in other cores. Inner cells add at most one diagonal of center displacement. Any seed containing a nearest surface point must therefore satisfy the corresponding geometric test. These sufficient regions are not necessarily minimal; adaptive bounds can tighten them. Sign evaluation is separate.

## 4. Multi-resolution candidate reuse

Build candidates only on the coarsest grid. Finer core centers are gated by the preceding level's core cells, and each query point uses the coarse cell actually containing it. This handles non-nested grids and packages crossing coarse-cell boundaries. With 2:1 refinement and a 26-neighbor inner ring, active fine-level points remain covered by the coarsest core/inner region.

## 5. GPU implementation

The implementation progressed from CPU-built candidates with GPU Q1/Q2 queries to fully device-side candidate construction with Q2. SYCL/AdaptiveCpp on RTX 2060 uses count–scan–fill and sorting for variable-length output. Q2 assigns 64 work-items to a package, cooperatively loading tiles of up to 32 triangles. Each point still evaluates its complete relevant candidate list.

Proposed integration: an optional 3D level-set initialization path in SPHinXsys, preserving the existing TMD default. cuBQL and ArborX remain independent benchmarks in Lab_SDF.

## 6. Experimental results

- **Memory reuse:** in warmed five-run tests with CPU-built candidates, Q2 reduced median package-query time by 22–30% on teapot, curved tube and left ventricle.
- **CPU baseline:** the full SYCL path was 3.6–11.5× faster than the optimized CPU BVH in seven refinement cases (different hardware and query workloads).
- **GPU baselines:** both cuBQL and ArborX had lower total times in all eight refinement cases. At six levels, the left ventricle took 16.3 s (candidates), 2.44 s (cuBQL), and 3.50 s (ArborX).
- **Geometry scaling:** Frankenstein (350k → 793k faces) increased candidate package-query time from 1.72 to 4.04 s; ArborX band time increased from 0.238 to 0.368 s. Candidate construction failed allocation on the 2.45M-face Trumpet on the 6 GiB device.

See [Experimental_Results.html](Experimental_Results.html) for detailed measurements and timing caveats, and [Algorithm_Visualization.html](Algorithm_Visualization.html) for interactive search regions.

## 7. Limitations

Shared memory reduces data traffic, not distance-test counts: each point still scans its entire coarse-cell list. Denser triangulation increases local candidate counts, and finer SDF grids do not shorten them. Candidate duplication and temporary buffers also increase peak memory. BVHs dynamically prune distant nodes; ideal balanced binary tree depth grows logarithmically with primitive count. The current implementation does not demonstrate a performance advantage over GPU BVHs.

## 8. Next research decision

Can spatially adjacent queries share **geometric pruning**, rather than only triangle data? A possible experiment is cell-level pruning using center distances ($d_i\leq d_{\min}+\sqrt3h_l$), assuming complete initial coverage of the fine cell. Hierarchical candidate refinement or a grid–BVH hybrid are alternatives. Their benefits remain untested. I would welcome feedback on whether to pursue these directions or reconsider the approach.
