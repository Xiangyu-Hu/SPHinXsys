# Domain decomposition

This document describes the present design and implementation of single-node
domain decomposition in SPHinXsys.

## Purpose and scope

Domain decomposition partitions particles across subdomains so that physics kernels
compute independently on each subdomain while neighboring particle data are
exchanged through halos. The same policy-generic implementation supports a host
execution path and a SYCL device path:

| Backend | Decomposed policy | Subdomain execution |
| --- | --- | --- |
| Host | `DecomposedExecution<ParallelPolicy>` (`MultiHostPolicy`) | Sequential host runner by default; a threaded runner is also available |
| SYCL | `DecomposedExecution<SYCLDevicePolicy>` (`MultiDevicePolicy`) | One device per subdomain on a shared SYCL context |

`DecomposedExecution<SequencedPolicy>` (`SequencedMultiHostPolicy`) is also defined
for sequenced host testing. The host path allows debugging decomposition, migration,
and exchange logic without SYCL hardware. The SYCL path uses a single shared
`sycl::context` for per-device queues and peer copies (`queue.memcpy`). This is a
single-process, single-node design (not MPI or multi-node).

Decomposition is selected by the execution policy rather than case-level
preprocessor branches. `SPHINXSYS_USE_SYCL` selects the backend, and
`SPHINXSYS_DECOMPOSITION` wraps it in `DecomposedExecution` to form
`MainExecutionPolicy` (`par_ck`):

| `SPHINXSYS_USE_SYCL` | `SPHINXSYS_DECOMPOSITION` | `MainExecutionPolicy` |
| --- | --- | --- |
| OFF | OFF | `ParallelPolicy` |
| OFF | ON | `DecomposedExecution<ParallelPolicy>` |
| ON | OFF | `SYCLDevicePolicy` |
| ON | ON | `DecomposedExecution<SYCLDevicePolicy>` |

## Build and run configuration

`SPHINXSYS_DECOMPOSITION` is `OFF` by default:

```sh
cmake -DSPHINXSYS_DECOMPOSITION=ON ...
cmake -DSPHINXSYS_USE_SYCL=ON -DSPHINXSYS_DECOMPOSITION=ON ...
```

The runtime subdomain count is bounded by `execution::MaxSubdomains` (currently 8)
and must be set before creating bodies or particle variables, since it fixes how
many replicas are allocated:

```sh
simulation --subdomains=2
```

Alternatively, call `SPHSystem::setNumberOfSubdomains(N)` before creating bodies.
On host builds, both select `SubdomainRunner::Mode::Sequential` by default; threaded
host execution can be selected with
`execution::subdomain_runner.initialize(N, SubdomainRunner::Mode::Threaded)`. Do not
change the subdomain count after variables have allocated replicas. If built without
`SPHINXSYS_DECOMPOSITION`, requesting more than one subdomain prints a warning and
`MainExecutionPolicy` remains non-decomposed.

## Execution model

`execution::SubdomainScope` binds a host thread to a subdomain via a thread-local
ID (`currentSubdomainID()`). Particle variables (`DiscreteVariable`), scalar
variables (`SingleVariable`), variable arrays (`VariableArray`), computing kernels
and freshness flags (`Implementation`), and SYCL device queues resolve their
per-subdomain replica through that ID. Physics kernels therefore use the same
variable-access code in decomposed and non-decomposed builds.

CK loops use `DeferredLoopRangeCK` specializations of `LoopRangeCK` for decomposed
policies. Because algorithms construct their loop range on the host thread before any
fan-out, `DeferredLoopRangeCK` stores only the identifier (`SPHBody`,
`BodyPartByParticle`, or `BodyPartByCell`). Inside `particle_for` or
`particle_reduce`, `onCurrentSubdomain()` resolves the inner range to
`LoopRangeCK<PolicyType, Identifier>(identifier_, DecomposedExecution<PolicyType>{})`.
This decouples loop execution (`PolicyType`: `ParallelPolicy`, `SequencedPolicy`, or
`SYCLDevicePolicy`) from data access (`DecomposedExecution<PolicyType>`), so particle
counts (`svTotalRealParticles`), particle-group bitmasks (`GroupManager::MaskKernel`
for `BodyPartByParticle`), and cell-part arrays (`BodyPartByCell`) are read from the
current subdomain's replica rather than the host staging copy.

`particle_for` fans out over subdomains via `fanOutOverSubdomains`; `particle_reduce`
computes per-subdomain partial results via `reduceOverSubdomains` and combines them
in subdomain order. Calls nested inside an active fan-out (`insideFanOut()`)
execute on the already-bound subdomain instead of starting another fan-out.

Auxiliary primitives — `generic_for`, `exclusive_scan`, kernel allocation/copy/free
in `Implementation`, `copyBetweenSubdomains`, and I/O helpers (`prepareForOutput`,
`finalizeLoadIn`) — forward to or select the wrapped backend policy so that generic
templates do not shadow backend-specific overloads for `DecomposedExecution<P>`.

On the host backend, `SubdomainRunner` runs subdomains sequentially on the calling
thread (default, deterministic) or across persistent worker threads in
`SubdomainWorkerPool` with barriers at fan-out boundaries. Comparing one vs.
multiple subdomains isolates decomposition/exchange bugs; comparing sequential vs.
threaded mode isolates synchronization bugs. Floating-point reductions can differ
from a non-decomposed run because the association order changes.

## Decomposition geometry

`SlabDecomposition` implements a 1-D slab partition along a single axis.
`SPHSystem::getDomainDecomposition()` lazily constructs it over `system_bounds_`
with halo width `global_resolution_ * 4` and splits along
`MaximumDimensionIndex()` (the longest extent). A trivially copyable `SubdomainMap`
stores the ascending cut planes and provides owner (`subdomainOf`), neighbor
(`neighborOf`), and halo (`inHaloBandOf`) queries. Each subdomain has at most two
neighbors; positions outside the domain bounds are clamped to the first or last
subdomain so no particle becomes unowned.

Initial slabs are equally spaced. `SlabDecomposition::rebalance()` adjusts interior
cut planes toward equal owned-particle counts using a damped cumulative-count
correction assuming locally uniform density along the split axis, while enforcing
monotonicity and `MinimumSlabThickness() = 2 * halo_width` (so halos never reach
beyond adjacent neighbors). The constructor warns if the initial slab thickness is
below this minimum.

## Particle layout, variables, and exchange

Each subdomain maintains its own particle replicas with the layout:

```text
[0, n_owned)                 particles owned by this subdomain
[n_owned, n_local)           read-only halo copies from neighbors
[n_local, particle_bound)    spare capacity
```

`TotalRealParticles()` returns `n_owned`; physics loops, reductions, and particle
sorting operate on `[0, n_owned)`. `TotalLocalParticles(ExecutionPolicy{})` returns
`n_local` under decomposed policies (and `n_owned` otherwise), covering both owned
and halo particles for cell-linked-list and neighbor-list construction.

### Body decomposition and variable sets

`BodyDecomposition<ExecutionPolicy>` is a single template class (guarded by
`DecomposedExecutionTag` checks at call sites) that owns a lazy
`SubdomainExchange<ExecutionPolicy>`. When `getExchange()` is first called, it
builds the exchange variable set from `particles.EvolvingVariables()` and
`particles.AllInteractVariables()`. Variables read from neighboring particles must
be registered as interaction variables (or explicitly refreshed via
`SyncHaloStateCK`).

- **Body-part bitmasks:** `BaseParticles::getParticleGroupManager()` registers
  `"ParticleGroups"` in `EvolvingVariables()`, so `BodyPartByParticle` membership
  bitmasks automatically scatter, migrate, sort, and halo-refresh with particles.
- **Particle spawning and removal:** `SpawnRealParticle` and `RemoveRealParticle`
  (`BaseParticlesOperation`) copy `EvolvingVariables()` through `VariableArray`,
  which delegates `MultiEntryView` per subdomain. `SpawnRealParticle` increments the
  current subdomain's `svTotalRealParticles` and resets the spawned particle's
  `ParticleGroups` mask. `SubdomainExchange::updateHaloPlan()` and
  `migrateParticles()` call `syncOwnedCountsFromParticles()` on entry so count
  changes from emitters or disposers are picked up automatically.
- **Output-only variables:** variables written only for output do not need to be in
  the exchange set, though they must be included in host-side gathers when written.

### Halo exchange and migration

The exchange protocol uses pack-then-pull with two fan-out barriers:

1. Each subdomain packs outbound particles into its own `VariableExchangeBuffer`
   send buffers (whose per-subdomain replicas are pre-allocated at construction).
2. Fan-out barrier ensures all send buffers are populated.
3. Each subdomain pulls data from neighboring send buffers into its own arrays via
   `execution::copyBetweenSubdomains`, writing only memory it owns.
4. Fan-out barrier completes the exchange.

The halo plan and variable refresh are separated:

- `updateHaloPlan()` syncs owned counts, builds per-side send index lists using
  `inHaloBandOf()`, grows exchange buffers if needed, publishes `TotalRealParticles`
  and `TotalLocalParticles`, marks `EvolvingVariables()` dirty, and calls
  `refreshHalo(evolving_variables)`.
- `refreshHalo(variables)` packs and pulls only variables that are both dirty and
  present in `variables`, then clears their dirty flags. `InteractionDynamicsCK`
  calls this on `to_be_interact_variables_` (for `Inner` relations) or
  `contact_interact_variables_` (for `Contact` relations) before `particle_for`.

`migrateParticles()` transfers ownership when particles cross cut planes:

1. Sync owned counts from `svTotalRealParticles` and return early if `"Position"` is
   not dirty.
2. Flag departing particles per side and overall (`keep_count_`), plus hole slots
   below `keep_count_` and staying donor slots at or above `keep_count_`.
3. Grow exchange buffers if needed and mark `EvolvingVariables()` dirty.
4. Pack departing particles into send buffers, then fill holes deterministically from
   the tail (`FillHolesFromTail`).
5. Pull neighbor arrivals after `keep_count_`, update `owned_count_`,
   `svTotalRealParticles`, and `svTotalLocalParticles`, and clean `EvolvingVariables()`.

Particles are assumed to move at most one adjacent subdomain per step (enforced by
timestep and slab thickness). `checkConsistency()` verifies particle bounds and, on
host decomposed policies, verifies that every owned particle lies in its owning
subdomain.

## Setup, lifecycle, and dirty-flag ordering

Lazy construction ensures all bodies and dynamics register their variables before
exchange buffers are created:

1. Build with the desired `SPHINXSYS_USE_SYCL` / `SPHINXSYS_DECOMPOSITION` flags.
2. Set the subdomain count (`--subdomains=N` or `SPHSystem::setNumberOfSubdomains(N)`)
   before creating bodies or variables.
3. Create all bodies (with reserves and body parts) and construct all dynamics and
   I/O recorders so evolving and interaction variables are registered.
4. Call `SPHSolver::getTimeStepper()`. `TimeStepper` is created lazily on first call;
   if `MainExecutionPolicy` has `DecomposedExecutionTag` and `RestartStep() == 0`,
   its constructor obtains each body's `BodyDecomposition` via
   `SPHBody::getBodyDecomposition<MainMethods::ExPolicy>()` and calls
   `scatterFromHost()`.
5. For restart runs (`RestartStep() != 0`), `TimeStepper` skips the initial scatter;
   `restart_io.readRestartFiles(...)` reads host data and
   `VariablesReadHelper::finalizeAfterRead()` calls `scatterFromHost()`.

> [!IMPORTANT]
> All bodies, body parts, and dynamics must be constructed before
> `SPHSolver::getTimeStepper()` (or `readRestartFiles()` / any decomposed dynamics
> execution), because `BodyDecomposition::getExchange()` freezes the exchange
> variable set on first use.

### Dirty-flag semantics and simulation step order

Each `DiscreteVariable` carries a single host-side `dirty_` flag shared across
subdomains:

- `StateDynamics::setupDynamics()` and `InteractionDynamicsCK::setupDynamics()`
  (when `DecomposedExecutionTag` is present) mark `to_be_interact_variables_` dirty
  before fan-out.
- `UpdateParticlePosition` registers `"Position"` via `addToBeInteractVariable()`,
  so advection position updates trigger migration.
- `updateHaloPlan()` and `migrateParticles()` mark `EvolvingVariables()` dirty
  before pack/pull and clean the transferred variables after the pull barrier.

In a typical dual-time-stepping simulation (such as `dambreak_sycl` and
`filling_tank_sycl`), the advection-step sequence is:

```text
update particle positions (marks Position dirty)
    -> (host output / restart write, if scheduled: gatherToHost -> write -> finishHostAccess)
    -> (emitter injection, if present: spawns particles into current subdomain)
    -> TimeStepper::incrementIterationStep() -> migrateParticles()
    -> (optional) ParticleSortCK (sorts owned particles [0, TotalRealParticles()))
    -> UpdateCellLinkedList -> updateHaloPlan() + cell-list build over [0, TotalLocalParticles())
    -> UpdateRelation (rebuilds inner/contact neighbor lists)
    -> advection-setup and interaction stages (refresh registered interact variables)
```

Note that `VariablesWriteHelper::prepareToWrite()` (`gatherToHost()`) and
`finishWrite()` (`finishHostAccess()`) do not clear the `"Position"` dirty flag, so
writing output before `incrementIterationStep()` preserves the migration trigger.
Rebalancing (`RebalanceSubdomainsCK` or `BodyDecomposition::rebalance()`) is
optional and triggers `migrateParticles()` whenever any cut plane moves.

## I/O and restart

Host-side I/O (`BodyStatesRecordingToVtpCK`, `RestartIOCK`) uses
`VariablesWriteHelper` to gather owned particle ranges `[0, n_owned)` across
subdomains without duplicating halo copies, publishing the global owned count on
subdomain 0 for host readers and restoring subdomain 0's local count in
`finishHostAccess()` before the next fan-out. Restart loading uses
`VariablesReadHelper::finalizeAfterRead()` to scatter loaded host arrays back to the
subdomains.

## CPU-verified benchmarks and tests

Two 2D benchmarks in `tests/tests_sycl/2d_examples/` run on CPU with domain
decomposition (`SPHINXSYS_USE_SYCL=OFF` and `SPHINXSYS_DECOMPOSITION=ON`):

| Case | Features exercised under decomposition | CTest targets when `SPHINXSYS_DECOMPOSITION=ON` |
| --- | --- | --- |
| [`dambreak_sycl.cpp`](../tests/tests_sycl/2d_examples/test_2d_dambreak_sycl/dambreak_sycl.cpp) | Free-surface fluid + solid wall contact, `ObserverBody`, dual-time stepping, `ParticleSortCK`, VTP output, restart, DTW regression tests | `test_2d_dambreak_sycl_2subdomains`, `test_2d_dambreak_sycl_2subdomains_restart` |
| [`filling_tank_sycl.cpp`](../tests/tests_sycl/2d_examples/test_2d_filling_tank_sycl/filling_tank_sycl.cpp) | Same as above plus `ParticleBuffer<ReserveSizeFactor>` (`350.0`), `OrientedBoxByParticle` (`BodyPartByParticle`), `EmitterInflowConditionCK`, `EmitterInflowInjectionCK` (`SpawnRealParticle`, per-subdomain `VariableArray`, `"ParticleGroups"` migration/halo refresh) | `test_2d_filling_tank_sycl_2subdomains`, `test_2d_filling_tank_sycl_2subdomains_restart` |

Both binaries accept `--subdomains=N` via `SPHSystem::handleCommandlineOptions()`,
and their CMake configurations run a `--subdomains=2` case followed by a
`--subdomains=2 --restart_step=4000` restart case. Unit tests for `SubdomainMap`,
`SlabDecomposition::rebalance()`, and `SubdomainRunner` fan-out semantics
(sequential and threaded modes) live in
[`test_2d_domain_decomposition.cpp`](../tests/unit_tests_src/for_2D_build/domain_decomposition/test_2d_domain_decomposition/test_2d_domain_decomposition.cpp).

## Current limitations

- **Whole-domain cell-linked-list mesh:** each subdomain allocates and builds the
  cell-linked-list mesh over the whole domain rather than only its slab plus halo
  band. On GPU, the `O(N_cells)` prefix sum does not shrink with subdomain count
  `S`, capping scaling.
- **No reverse halo communication:** only owner-to-halo forward refreshes exist;
  algorithms that write into halo particles and expect owners to receive updates
  would require a reverse-exchange path.
- **Local-only migration & simple rebalancing:** particles skipping more than one
  subdomain in a step are not migrated (reported as an inconsistency by
  `checkConsistency()`), and `rebalance()` assumes locally uniform density along the
  split axis.
- **Periodic boundaries:** ghost images for periodic boundaries are not implemented
  for decomposed/SYCL execution; out-of-bounds positions are clamped to end slabs.
- **Threaded host reallocation:** replica growth/reallocation under
  `SubdomainRunner::Mode::Threaded` needs dedicated synchronization validation.
- **Multi-GPU SYCL validation:** host CPU validation on `dambreak_sycl` and
  `filling_tank_sycl` does not by itself verify multi-GPU SYCL execution; device
  runs require validation on supported IntelLLVM/SYCL hardware.
- **Static/contact/observer bodies & numerical determinism:** contact, static-wall,
  and observer body replication behavior should be validated per case; reduction
  association order and atomic one-sided inner-relation construction can cause
  small trajectory variations across subdomain counts or runs.
- **`addSubdomainIDToWrite()`:** registers the `"SubdomainID"` variable, but
  `gatherToHost()` does not yet populate it.

## Implementation map

- Policy selection: `src/shared/particle_dynamics/execution/execution_policy.h`
- Subdomain scope, runner, fan-out, and kernel replicas:
  `src/shared/particle_dynamics/execution/{subdomain_scope.h,subdomain_runner.h,subdomain_runner.cpp,subdomain_fan_out.h,base_implementation.h,implementation.h}`
- Slab geometry and system integration:
  `src/shared/domain_decomposition/domain_decomposition.{h,cpp}`,
  `src/shared/sphinxsys_system/sph_system.{h,cpp}`, and
  `src/shared/bodies/base_body.{h,hpp}`
- Per-body decomposition and dynamics wrappers:
  `src/shared/domain_decomposition/body_decomposition.h` and
  `src/shared/domain_decomposition/domain_decomposition_dynamics.h`
- Halo exchange and migration: `src/shared/domain_decomposition/subdomain_exchange.{h,hpp}`
- Per-subdomain variables, variable arrays, bitmasks, and particle operations:
  `src/shared/common/{sphinxsys_variable.h,sphinxsys_variable_array.h,sphinxsys_bitmask.h,algorithm_primitive.h}`
  and `src/shared/particles/{base_particles.hpp,base_particles.cpp,particle_operation.h,particle_operation.hpp}`
- Loop integration and configuration/interaction algorithms:
  `src/shared/shared_ck/particle_dynamics/{loop_range.h,particle_iterators_ck.h,simple_algorithms_ck.h,interaction_algorithms_ck.h,interaction_algorithms_ck.hpp}`
  and `src/shared/shared_ck/particle_dynamics/configuration_dynamics/{update_cell_linked_list.hpp,particle_sort_ck.hpp,update_body_relation.hpp}`
- Host I/O and restart hooks: `src/shared/shared_ck/io_system/io_base_ck.hpp`
- Lazy scatter and per-step migration: `src/shared/shared_ck/particle_dynamics/sph_solver.{h,cpp}`
- SYCL multi-device environment: `src/src_sycl/shared/common/device_environment_sycl.{h,cpp}`
- CPU-capable decomposed examples and unit tests:
  `tests/tests_sycl/2d_examples/test_2d_dambreak_sycl/`,
  `tests/tests_sycl/2d_examples/test_2d_filling_tank_sycl/`, and
  `tests/unit_tests_src/for_2D_build/domain_decomposition/test_2d_domain_decomposition/`