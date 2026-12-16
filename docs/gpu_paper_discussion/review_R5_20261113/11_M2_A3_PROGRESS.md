# M2 / A3 Progress (2026-11-18)

## Task spec vs status

| Item | Status |
|---|---|
| Pseudo-time 0.02 (not real seconds) | Convention fixed; meta `coordinate=pseudo_time` |
| Real internal/external heat flux (E02) | Fixed in M1; `m2lead01` nonzero |
| Domain-wide temperature change / heat-flux balance residual | Probes available; residual ~0.97 |
| COMSOL L2D/Uf | Still `not_collected` (no table — do not fabricate) |
| R5 TBB / thread suffix | Filled in; L1 `m2*` PASS |
| L2 `m2r01` | **PASS** (GPU+CPU t64) |
| L3 `m2r01` | **PASS** (GPU+CPU t64) |

Legacy `*_ck01` / `*_r01` may serve as cross-checks; **official points for this revision use `m2*` suffix reruns**.

## L1 `m2gate01` / `m2lead01` (passed)

| run | EXIT / VALIDATE | wall_solver_s | heat_int / heat_ext | flux≠0 |
|---|---|---:|---|---|
| GPU smoke `m2gate01` | 0 / PASS | 0.309 | — | — |
| CPU t64 smoke `m2gate01` | 0 / PASS | 0.628 | — | — |
| GPU validate `m2lead01` | 0 / PASS | 2.76 | 535.883 / −534.915 | true |
| CPU t64 validate `m2lead01` | 0 / PASS | 5.64 | 535.883 / −534.915 | true |

GPU↔CPU heat flux and Φ range match (Φ∈[1.73,18.57]).

## L2 `m2r01` (passed)

| run | EXIT / VALIDATE | wall_solver_s | heat_int / heat_ext | residual | Φ min/max |
|---|---|---:|---|---:|---|
| GPU validate | 0 / PASS | 11.74 | 530.215 / −529.311 | 0.903 | 1.79 / 18.56 |
| CPU t64 validate | 0 / PASS | 54.42 | 530.215 / −529.311 | 0.904 | 1.79 / 18.56 |

`heat_flux_nonzero=true`; GPU↔CPU match. GPU L2 VTP archived under `runs/.../vtp/`.

## L3 `m2r01` (passed)

| run | EXIT / VALIDATE | wall_solver_s | heat_int / heat_ext | residual | tend |
|---|---|---:|---|---:|---:|
| GPU validate | 0 / PASS | 84.44 | 528.413 / −526.334 | 2.078 | 0.0220 |
| CPU t64 validate | 0 / PASS | 821.17 | 528.413 / −526.334 | 2.078 | 0.0220 |

L1–L3 matrix complete. Draft: `results/A3_windows_frame_D4/releases/A3_R5_M2_HOST_DRAFT.md`. Next case: **A4**.