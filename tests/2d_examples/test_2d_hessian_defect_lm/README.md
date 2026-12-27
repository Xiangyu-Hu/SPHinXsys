# test_2d_hessian_defect_lm

## Overview

This test moves particles to reduce the zero-order defect `Z^H` of the Hessian-based gradient and measures the effect on the
conservative (pairwise antisymmetric) form `g^cons_i = g_i + psi_i Z^H_i`, where `g_i` is the original Hessian-based gradient of a
field `psi`. The conservative form conserves to machine precision, but on P-relaxed particles `Z^H` is too large for it to keep
the second-order convergence of the original form. Reducing `Z^H` recovers that accuracy in the optimized region.

The case is a unit disk with `h = 1.3 dp` and the Wendland C2 kernel. It builds on `test_2d_relaxation_consistency_circle` and
`test_2d_conservative_hessian_gradient`, and uses `pairwise_gradient.h` of the latter.

## Methodology

A jittered lattice is P-relaxed (5000 steps), giving the initial positions `x0`. Levenberg-Marquardt (LM) then moves the particles
with `|x0| < 0.6`; the others are fixed, and mass, volume and smoothing length do not change. The linear, Hessian-based and
conservative gradients are compared before and after for nine fields.

**Objective.** The unknowns `u` are the displacements of all movable particles in units of `dp`. The residual `r_S = h Z^H` is
taken over the set `S` of movable particles with `|x0| <= rho`. LM minimizes `0.5 |r_S(u)|^2` with no additional regularization
term. The damped step is solved in dual form with dense LDLT, and `lambda` follows Nielsen:

```
(J J^T + lambda I) w = -r_S,    du = J^T w
```

**Jacobian.** `J` uses forward differences with step `1e-7 dp`. `Z^H_i` depends on particles up to two neighbor hops from `i`,
within twice the support radius, because its weights use quantities that the neighbors compute from their own neighborhoods.
Particles share a color only if no row of `r_S` depends on both. Each color and coordinate then takes one residual evaluation.

**Continuation.** `rho` takes the values 0.25, 0.45 and 0.6, each stage starting from the previous displacements. The unknowns
are the same in all stages; `rho` only selects the residual rows. In a research implementation, a single stage with
`rho = 0.6` stalled at `max h|Z^H| = 1e-4` from one `dp = 0.1` state, whereas the continuation reached the tolerance.

**Stopping.** A stage ends as `converged` (`max h|Z^H|` in `S` at most 1e-5), `max_iterations` (400 accepted steps) or
`stagnation_heuristic` (objective reduced by less than 1e-6, relative, over 10 steps), and the next stage runs. The statuses
`damping_limit` (`lambda` above 1e12), `restore_check_failed`, `jacobian_check_failed`, `gain_ratio_check_failed`,
`non_finite_residual` and `empty_region` stop the optimization.

**Safety constraints.** A trial step is rejected if a movable particle would move more than `0.05 dp` or come closer than
`0.75 dp` to another particle, if the LDLT solve fails or has a relative residual above 1e-8, if the step or the new residual is
not finite, or if the predicted or actual reduction is not positive. Each stage first compares the colored Jacobian with a dense
one (limit 1e-6) and requires the gain ratio of a small step to be 1 within 1e-2. A residual recomputed at restored positions
must agree within `1e-10 * max(max|r|, 1e-2)`. A start that violates the spacing constraint is reported as infeasible.

## Regression tests

Two ctests run at `dp = 0.1`: `..._dp0.1` optimizes with continuation, and `..._infeasible_start` raises the spacing limit to
`0.99 dp`. The thresholds were established from 22 runs (eight seeds, with repeats) and apply to the ctest settings only.
The core is `|x0| <= 0.25`. Reaching the tolerance is not tested.

| test | criterion (observed in 22 runs) |
|---|---|
| `Optimization.StartSatisfiesTheSpacingConstraint` | the P-relaxed start is feasible |
| `Optimization.NoStageEndsWithAFailedCheck` | no failed check or failure status; `max h\|Z^H\|` decreases |
| `Optimization.ReducesTheDefectOfTheMovableParticles` | `max h\|Z^H\|` reduced > 100 times (264 to 4207) |
| | RMS `h\|Z^H\|` reduced > 100 times (287 to 4353) |
| | RMS `h\|Z^H\|` in the core reduced > 50 times (156 to 1887) |
| `Optimization.FixedParticlesStayAndSpacingHolds` | fixed particles do not move; spacing >= `0.75 dp` (0.808 to 0.888) |
| `Finite.AllValuesAreFinite` | errors, defects and displacements are finite |
| `Conservation.ConservativeFormsConserveOnBothDistributions` | `\|sum V g\| / sum V \|g\|` and pair asymmetry < 1e-12 (<= 4.3e-16) |
| `Identity.ConservativeMinusDifferenceIsFieldTimesDefect` | `g^cons - g = psi Z^H` to < 1e-12 (<= 3.1e-15) |
| | closed-form weights match the library to < 1e-10 (<= 8.2e-13) |
| `Accuracy.ConservativeHessianGradientRecoversTheOriginalFormInTheCore` | core error, conservative / original < 1.02 (0.9987 to 1.0050) |
| | original form, optimized / P-relaxed < 1.05 (0.975 to 1.012) |
| | conservative form better than on P-relaxed particles |
| `InfeasibleStart.IsReportedAndNothingIsOptimized` | nothing is optimized from an infeasible start |

## Build and run

Use a Release build. The test needs double precision and is skipped in a float build.

```bash
cmake --build <build> --target test_2d_hessian_defect_lm
ctest --test-dir <build> -R test_2d_hessian_defect_lm --output-on-failure
```

To run the program directly, including other resolutions:

```bash
cd <build>/tests/2d_examples/test_2d_hessian_defect_lm/bin
./test_2d_hessian_defect_lm                                                      # dp 0.1, as in ctest
DEFECT_DP=0.05 DEFECT_RHO=0.6 ./test_2d_hessian_defect_lm                        # dp 0.05
DEFECT_DP=0.025 DEFECT_RHO=0.6 DEFECT_MAX_ITER=800 ./test_2d_hessian_defect_lm   # dp 0.025, long run
```

Both ctests write the same files to the working directory: `hessian_defect_lm_dp<dp>_history.csv` (one row per accepted step),
`_positions.csv` (initial and final positions) and `_accuracy.csv` (errors and `psi Z^H` by state, field, operator and region).

| dp | verified with | tolerance 1e-5 |
|---|---|---|
| 0.1 | this test, continuation | reached for 3 of 8 seeds, including the default |
| 0.05 | this test, one saved P-relaxed state | reached after 218 steps |
| 0.025 | research implementation, not in this repository | not reached: 1.8e-5 after 800 steps, 3.7 h CPU time |

The saved state is not in the repository, so a fresh `dp = 0.05` run may end differently. In the research implementation, six
other `dp = 0.05` starts ended between 1.1e-5 and 3.8e-5 after 400 steps.

## Configuration

| variable | default | meaning |
|---|---|---|
| `DEFECT_DP` | 0.1 | particle spacing, 0.005 to 0.2 |
| `DEFECT_SEED` | 1234 | seed of the initial jitter |
| `DEFECT_P_STEPS` | 5000 | P relaxation steps |
| `DEFECT_RHO` | `0.25,0.45,0.6` | increasing radii in [0.05, 0.6], one stage each |
| `DEFECT_MAX_ITER` | 400 | accepted steps per stage |
| `DEFECT_TOL` | 1e-5 | tolerance of `max h\|Z^H\|` in `S` |
| `DEFECT_STAG` | 1e-6 | stagnation limit |
| `DEFECT_NN_MIN` | 0.75 | smallest distance of a movable particle to any other, in `dp` |
| `DEFECT_STEP_MAX` | 0.05 | largest displacement per step, in `dp` |
| `DEFECT_EPS` | 1e-7 | finite-difference step, in `dp` |
| `DEFECT_STATE_SAVE` | unset | prefix for saving the P-relaxed state as `<prefix>_P_dp<dp>.state` |
| `DEFECT_STATE_LOAD` | unset | state file used instead of P relaxation; not combinable with saving |
| `DEFECT_EXPECT_INFEASIBLE` | 0 | 1 runs only the infeasible-start test |

## Limitations

- Consistency is recovered only in the optimized region. The fixed outer particles and the free-surface layer are not repaired,
  and the conservative Hessian gradient remains far less accurate than the original one there.
- Convergence depends on the initial state and is not guaranteed. A fresh P relaxation is not bitwise reproducible.
- Only `Z^H` is targeted. The conservative linear gradient can be much less accurate on the optimized particles.
- Finer resolutions are harder. At a fixed tolerance on the dimensionless defect `h|Z^H|`, `|Z^H|` scales as `1/h` and the error of the original form as
  `h^2`, so the relative contribution of `psi Z^H` is estimated to grow as `h^-3`. This is an estimate, not a guaranteed result.
- The Jacobian and the linear system are dense. Cost for large or 3D problems has not been assessed.
- The results concern gradient accuracy on a static particle set, not the accuracy of a full Eulerian SPH solver.
