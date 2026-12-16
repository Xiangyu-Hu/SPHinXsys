# B4 L4 COMMON — R5 host draft release

Date: 2026-11-17  
Status: **Host official candidate** — GPU×3 + CPU t64×3 all VALIDATE:PASS; external benchmark may pre-build/short-test same configuration

## Configuration

| Item | Value |
|---|---|
| case | B4 passive NeoHookean cantilever (no classic physical damping) |
| level | L4, PH/dp=48, N=331776 |
| T_end | 1.0 s |
| precision | FP32 |
| VTP | off (official) |
| GPU | CUDA_VISIBLE_DEVICES=1, group default 64 |
| Acceptance | `post_validate_run.sh` → VALIDATE:PASS |

## Accepted runs

### GPU FP32 ×3 (official candidate)

| run_id | wall_s | tip last |
|---|---:|---:|
| `B4_L4_gpu_fp32_benchmark_r01` | 62.290 | −0.039684 |
| `B4_L4_gpu_fp32_benchmark_r02` | 62.556 | −0.039676 |
| `B4_L4_gpu_fp32_benchmark_r03` | 62.542 | −0.039665 |

Median wall ≈ **62.54 s**

### CPU FP32 ×3 @ TBB=64 (official baseline)

| run_id | wall_s | tip last | tbb |
|---|---:|---:|---:|
| `B4_L4_cpu_fp32_benchmark_t64_r01` | 454.438 | −0.039665 | 64 |
| `B4_L4_cpu_fp32_benchmark_t64_r02` | 467.059 | −0.039677 | 64 |
| `B4_L4_cpu_fp32_benchmark_t64_r03` | 466.059 | −0.039682 | 64 |

Median ≈ **466.06 s** (spread ≈2.7%) → speedup vs GPU median ≈ **7.45×**.  
`hardware_concurrency=128` logged only; worker threads pinned at 64.

### Controls (not primary baseline)

Legacy unpinned `B4_L4_cpu_fp32_benchmark_r0*` (likely default 128 threads) median ≈411.9 s, **not** used for paper primary comparison.

## Gate evidence (same revision)

- smoke L1/L4 `m1gate01` PASS  
- VTP on/off `m1vtp0`/`m1vtp1` tip match  
- validate lead `m1lead01` PASS  

## External benchmark clearance

`ready_for_external_benchmark`: **true** (host COMMON: L4 / FP32 / T=1 / VTP off; CPU threads=64; GPU group default 64).

## Thread scan (one run per setting, `scan01`, complete)

| threads | wall_s | vs t1 | tip last | VALIDATE |
|---:|---:|---:|---:|---|
| 1 | 19038.4 | 1.00× | −0.039673 | PASS |
| 8 | 2604.7 | 7.31× | −0.039674 | PASS |
| 16 | 1373.6 | 13.9× | −0.039672 | PASS |
| 32 | 707.9 | 26.9× | −0.039672 | PASS |
| 64 | 455.3 | 41.8× | −0.039683 | PASS |

`tmux gp_b4_tscan` exited; consistent order of magnitude with official `t64` ×3 median (466 s).