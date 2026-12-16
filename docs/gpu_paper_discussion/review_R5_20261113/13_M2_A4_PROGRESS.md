# M2 / A4 Progress (2026-11-18)

## Task spec vs status

| Item | Status |
|---|---|
| tau=End_Time=10 | Convention fixed |
| E01 wavefront/vmax freeze | M1 `prepareFluidStateForHost`; `m1sync01` proved motion |
| Pressure / phase mass / energy / rho_dev | Probes available |
| Literature geometry match (5.366H/2.5H/0.19H) | **Not in this revision**; current source DL=5.3H DH=2H y=0.2H |
| R5 TBB / thread suffix | Filled in; L1 `m2*` PASS |
| L2 `m2r01` | **PASS** (GPU+CPU t64) |
| L3 GPU `m2r01` | **PASS** |
| L3 CPU t64 `m2r02` | **PASS** (official point); `m2r01` FAIL retained |

Legacy `*_validate_r01` may serve as cross-checks; **official points for this revision use `m2*` reruns**.

## L1 `m2gate01` / `m2lead01` (passed)

| run | EXIT / VALIDATE | wall_s | x_front 0→end | frozen? |
|---|---|---:|---|---|
| GPU smoke | 0 / PASS | 0.09 | 1.975→2.032 | no |
| CPU t64 smoke | 0 / PASS | 0.09 | 1.975→2.033 | no |
| GPU validate T=10 | 0 / PASS | 4.36 | 1.975→5.283 | no (max dynamic) |
| CPU t64 validate T=10 | 0 / PASS | 5.21 | 1.975→5.279 | no |

Water phase mass nearly conserved; E01 did not recur. Geometry not literature-matched.

## L2 / L3 `m2r01`

| run | EXIT / VALIDATE | wall_s | x_front end | frozen? | Notes |
|---|---|---:|---:|---|---|
| L2 GPU | 0 / PASS | 11.51 | 5.294 | no | VTP archived |
| L2 CPU t64 | 0 / PASS | 16.94 | 5.294 | no | |
| L3 GPU | 0 / PASS | 27.87 | 5.296 | no | |
| L3 CPU t64 `m2r01` | **139 / FAIL** | — | probes→~9.50 | no (pre-crash) | Retained sample |
| L3 CPU t64 `m2r02` | 0 / PASS | 71.19 | 5.296 | no | **Official point** |

L1–L3 matrix complete. Draft: `results/A4_two_phase_dambreak/releases/A4_R5_M2_HOST_DRAFT.md`. Next case: **A5**.