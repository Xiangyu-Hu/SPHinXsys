# GPU paper: per-case run duration, physics monitoring, and outputs master table V2

Date: 2026-11-03. This file merges and updates the prior duration table and V4 per-case collection rules. **If physical duration/monitoring/output conflict, the first half of this file wins; build, performance timing, 282-field dictionary, and device tasks still follow V4.** Does not modify remote code, does not claim cases passed validation, and reference curves are not fully digitized.

## 1. Case and duration master table

| ID | Case | Full run end / workload | Physics comparison window | Formal performance window | Status |
|---|---|---|---|---|---|
| A1 | 2D mixed Poiseuille | **4 s** | Final profile; steady check 3—4 s | No main performance triple-repeat | Numeric end suggested; final steady state needs check |
| A2 | 2D oscillating beam | **2 s** | 0—2 s overview; 0.8—1.9 s amp/freq candidate window | No main performance triple-repeat | Source properties cross-checked; fine sampling needs pilot acceptance |
| A3 | Window D4 preferred, D7 alternate, pick one | **0.02 pseudo-time first**; if not converged continue same trajectory to 0.04, 0.08, freeze common end after pilot | Final steady T/heat flux/coefficients; late-segment residual | No main performance triple-repeat | Not real 0.02 s; convergence threshold and common end need on-site sign-off |
| A4 | 2D two-phase dam break | **tau=10**; current H=g=1 → code time 10 | 0—10; interface tau=6 and 7.14; local densification at impact | No main performance triple-repeat | Reference geometry/probes must align first; not unconditionally released |
| A5 | Cylinder flexible tail FSI | **t\*=200**; current D=U=1 → code time 200 | 0—200 overview; 175—200 amp/freq candidate | No main performance triple-repeat | Window must show established periodic motion; GPU port verified separately |
| B1 | 3D complex geometry single-res particle gen/relaxation | **1000 iterations as starting point**, freeze I after mass and budget pilot | Fixed I mass; iterations/time to same mass | Fixed-I relaxation + separate preprocessing report, ×3 | Not physical seconds; 1000 not a verified quality guarantee |
| B2 | 3D dam break | **code time 10**; current H=g=1, i.e. tau=10 | 0—10, compare front, pressure, representative fields to CPC Fig. 10.1 | **0—10, ×3** | Main setup matches CPC appendix; external reference exists |
| B3 | 3D twisting column | **0.5 s** | 0—0.5: deformation/recovery/reversal; no stable four-cycle requirement | **0—0.5 s, ×3** | Keep current nu=0.45; declare if differs from paper nu |
| C1 | Gearbox | Mature case and full showcase end pending local config read | Representative motion window + existing long thermal window | Original paper 2.1 s candidate only; freeze after on-site confirm | Insufficient local case evidence; do not invent seconds |
| C2 | Stirring | Mature case end pending local omega/startup and existing results | 4 revolutions after startup; P=2pi/abs(omega) | [S,S+4P] candidate; validate load budget then freeze | omega, S not provided; cannot convert to seconds yet |
| C3 | Heated slosh tank | Mature slosh/thermal showcase end pending local config | Representative 4 periods; P=1/f; long thermal separate | [S,S+4P] candidate; validate load budget then freeze | f, S, thermal duration not provided; do not guess |

**Time units:** tau=t sqrt(g/H), t*=t U/D. When code parameters are 1, numbers coincide; that is not the same physical seconds for all gravity/size settings. Output config must state real SI time, nondimensional time, or pseudo-time. B2/B3 full windows include real startup physics; initialization outside solver window but listed separately — no “warm-up” by dropping initial physics segment.

## 2. Required physics outputs and sampling per case

“100 points” includes endpoints; spacing=(end-start)/99; “51 points” spacing=(end-start)/50. Local densification and spatial profiles below are not capped by the 100-point total; unimplemented fields must be reported first, never filled with 0.

| ID | Required curves/summaries | Required final or window features | Time sampling rules |
|---|---|---|---|
| A1 | Center velocity, fixed-section flow Q, pressure drop, inlet/outlet cumulative mass, N(t) | Final u(y) with analytical L2/Linf, Q error, mass balance, steady variation | 0—4 s uniform 100 pts, dt_out=4/99 s; final profile separate 101 spatial pts (state wall handling if endpoints included); recommend profiles at 3 and 4 s for steady check |
| A2 | Tail x/y displacement and velocity, kinetic and strain energy | Main frequency/period, per-cycle amplitude, decay, phase, independent reference error and CPU/GPU diff | 0—2 s overview 100 pts; 0.8—1.9 s separate 100 pts amp/freq candidate, dt_out=1.1/99 s; if pilot insufficient densify that window only, same backend same rules |
| A3 | Fixed temperature probes, indoor/outdoor total heat flux, temperature-change residual, heat-flux balance residual | Final temperature profile, L2D, Uf, reference error, diffusion steps and actual pseudo-time | 0—0.02 pseudo-time 100 pts; each continuation segment ≤100 pts, final converged state stored separately; no “physical thermal response time” without real heat capacity |
| A4 | Pressure probes p(t), water levels h1/h2, front x_front(t), phase masses, mechanical energy, max velocity/density deviation | Pressure peaks/arrival, water level/front error, interface at tau=6 and 7.14 | 0—10 base 100 pts; impact window ≥21 target pts after reference/coarse tier; peak pressure from denser legal observer data, not sparse VTP |
| A5 | Tail x/y displacement and velocity, pressure/viscous loads, substeps/dt, mass summary as applicable | Periodic-segment mean/amplitude/frequency/phase, fixed-zone constraints, substep guards, CPU/GPU diff | 0—175 overview 51 pts; 175—200 separate 100 pts, dt_out=25/99; if not stable declare window failed; densify locally if amp/freq sampling error fails |
| B1 | Relaxation residual, low-cost displacement/pseudo-velocity summary if available | Surface distance error, nearest-neighbor distribution, final mass, target reached and first-hit time | Residual 0—1000 ~100 equal integer-iteration pts; expensive mass only 0/500/1000; fixed I change regenerates full-device manifest |
| B2 | Front, CPC probe pressure, mass, max velocity/density deviation; sparse water level if needed | CPC front/pressure error, peak/arrival; cross-backend physics consistency | benchmark 0—10: 51 pts, spacing 0.2; representative showcase/validate 100 pts with pressure-event densification; external pressure accuracy cannot use 51-pt minimum diagnostics alone |
| B3 | End/cross-section motion, kinetic/strain energy, constraint reactions as applicable | Representative deformation, energy change, constraint correctness, CPU/GPU diff; stress only if reliable | benchmark 0—0.5: 51 pts, spacing 0.01 s; showcase 100 pts, spacing 0.5/99; do not apply four-cycle steady window |
| C1 | Per-axis torque/power, oil/gear/wall temperature summary, oil mass, existing thermal balance | Representative-window mean torque/power/temperature change, cross-device consistency | benchmark window 51 pts; showcase selected 4 revolutions 100 pts; long thermal 100 pts separate; required loads still computed every step, existing loads may be time-averaged |
| C2 | Blade torque, few fixed velocity probes, phase masses | Representative mean torque/velocity, cross-device consistency | benchmark window 51 pts; showcase 4 rev 100 pts after P and S frozen; no new mixing-time or tracer studies |
| C3 | Specified pressure/water level, two-phase mean temperature, phase masses, existing heat summary | Representative pressure/water level, two-phase temperature change, cross-device consistency | benchmark window 51 pts; showcase 4 periods 100 pts, long thermal 100 pts separate; densify locally if impact conclusions need it |

**B3 probe requirements:** End center (PL,0,0) in pure twist may barely move — cannot prove twist angle from that point alone. Keep original probe and add material cross-section markers: prefer end cross-section particles with same persistent ID to fit section twist about column axis (store unwrap angle); or add off-axis material point with initial coords/ID. Do not replace material motion with time-varying spatial point interpolation. Main bench only keeps pre-frozen low-cost implementations with consistent cost.

**Pressure probe requirements:** Reuse source observer kernel interpolation when possible; for reference comparison record point/area average/kernel interpolation, position, units, normalization. New GPU features cannot attribute measurement differences to physics error before matching measurement method.

**Balance definitions:** Mass closure via sum(m_i) and inlet/outlet flux; heat flux sign unified then net in minus out; total energy conservation only with all boundary work/forces/dissipation accounted. Different material strain energy must come from consistent constitutive implementation — mark missing, do not ad-hoc linear elastic formulas.

## 3. Representative VTP times and fields

A group: only 4090 GPU FP32 L2 validation trajectory writes fields; CPU/L1/L3 and optional FP64 mainly curves/final validation, no duplicate full VTP sets. B/C: one representative showcase per case on 4090; three benchmarks no VTP/restart. Other existing GPUs only COMMON-scale performance, default no VTP.

| ID | VTP target times | Required fields |
|---|---|---|
| A1 | 0.2, 0.5, 1, 2, 3, 4 s (6 sets) | Position, persistent ID, velocity, pressure, density, body/boundary tags |
| A2 | 0, 0.05, 0.10, 0.15, 0.20, 0.25, 1, 2 s (8 sets) | Position, ID, displacement, velocity, reliable stress scalars, fixed zones |
| A3 | 0.004, 0.008, 0.012, 0.016, 0.02 pseudo-time (5 sets) | Temperature, material zone, position/ID; if final convergence after 0.02 add that frame; final heat flux vectors only if reliable |
| A4 | tau=2.12, 3.22, 5.65, 5.96, 6, 6.66, 7.14, 7.67, 8.48, 9.28 (10 sets) | Per-phase position/ID, velocity, pressure, density, phase tag; seconds via sqrt(H/g) |
| A5 | 175, 178, 181, 184, 187, 190, 195, 200 code time (8 sets) | Fluid velocity/pressure; solid displacement/velocity/reliable stress; fixed zones |
| B1 | iterations 0, 1, 10, 50, 200, 500, 800, 1000 (8 sets) | Position, ID, surface tag, existing mass field |
| B2 | 0, 1, 2, 3, 4, 6, 8, 10 code time (8 sets) | Position, ID, velocity, pressure, density, body tag |
| B3 | 0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50 s (8 sets) | Position/ID, displacement, velocity, reliable stress and fixed zones |
| C1/C2/C3 | 8 phases after main host freezes representative period; C1/C3 add 1 thermal end if long thermal planned | Matching fluid velocity/pressure, phase distribution, blade/gear position; temperature for thermal cases; no contact factor/lubrication coverage |

These are target times; record actual output times; do not alter original timestep to hit targets. One step crossing multiple targets must not duplicate same state as multiple times. Eight field sets × multi-body may mean dozens of VTP files. A2/A5 extreme deformation may swap 1—2 times from pilot but must freeze before run. A4 ten times from specific paper setup; if geometry unmatched use for evolution display only, not strict same-setup reference.

## 4. Reference data and setup matching

| ID | Reference basis | Preparation / use | Known limits |
|---|---|---|---|
| A1 | Steady Poiseuille analytical under current BCs/Δp | Generate u(y), Q directly; no digitizing figures | Startup under mixed BCs not identical to constant-Δp analytical startup |
| A2 | ENOG 2023 §4.1 Fig.5/period table, thin-plate theory where applicable | Period table direct entry; displacement curves may be digitized; CPU/GPU diff separate | Source algorithm ≠ ENOG automatically; thin-plate vs numerical period is model error not GPU error |
| A3 | Window paper D4/D7 tables, COMSOL/corresponding standards | Prefer digitized L2D, Uf; profiles from raw data if available | Contour plots not exact probe truth; do not treat pseudo-time as real transient |
| A4 | Multiphase FSI 2022 §4.2 Figs 8/9/11/12/13 | Front, water level, pressure curves and interfaces at listed times, digitize if needed | Current DL=5.3H/DH=2H/probe 0.2H; paper 5.366H/2.5H/0.19H. Quantitative external validation needs frozen matching setup |
| A5 | CPC §10.3 Fig.10.5; multiresolution FSI original paper | Amp/freq table, tail displacement curves and representative fields | Fixed D/U and material; confirm period established; backends must not each pick favorable windows |
| B2 | **CPC §10.1 Fig.10.1 and appendix** | Front, downstream wall y=0.2 mid-width pressure, representative fields; digitize experiment and old numerical curves separately | Main geometry/properties/probes verified same; old CPU vs new CK algorithm difference must be stated, ≠ GPU error |
| B3 | Same-source CPU numerical comparison; ENOG §4.6 fields as conditional aid | Save section twist/off-axis trajectory, energy, morphology; do not invent time curves from field images | Source nu=0.45, amplitude 300; paper nu=0.49 or 0.499, some figures amplitude 400, not same-setup quantitative truth |
| B1 | Initial state, geometric distance and registered mass target | Save geometry hash, mass distribution and time-to-same-mass | Shape similarity alone insufficient; cannot early-stop to fake speedup |
| C group | Original mature engineering validation and cross-device consistency | Same frozen input/IC/window; no new physics studies | Local files not verified; do not fake absolute duration or reference error |

B2 correction: CPC does have 3D dam-break reference; no longer “must find another matching case”. From CPC appendix and public source line-by-line: tank 5.366×2×0.5, water column 2×1×0.5, rho=g=1, c=20, probes include (DL,0.2,0.5DW). Pressure/front per nondimensional definitions in figures. **Not all reference curves digitized yet**; this file states collection and reference docking requirements, not a reference dataset.

## 5. Common performance quantities and run counts

- Each run: record once input/source/build/particle hash, precision, actual device/CPU threads/group, dp/N, physics model, sampling/output policy at startup.
- Each call accumulates: solver wall clock, stage times and calls, per-level steps/dt, sort/relation updates, actual particle update counts; summarize at end, no performance curves vs physical time.
- Required host work/transfer/wait/coupling inside solver; VTP host transfer and write separate; wait and device events may overlap, do not double-count.
- Resource monitoring ~1 s wall clock; expensive neighbor/cell stats start/mid/end only; detailed profiler representative short window only, not all points.
- A group one full validation per tier per backend; B/C three independent performance repeats per formal config. Filling fields is not an excuse to reduce repeats.
- Anti rework: before start verify each writer/observer real fields, units/probes, ≥2 short-test records and VTP fields. One job submission may auto-complete all modes and reps.
- If a physics quantity found unimplemented during compute, record blocker first; do not fill new results with 0, old paper numbers, or fabricated samples.

## 6. Release boundaries

A1 final steady, A3 residual/heat balance, A5 period establishment still need numerical checks; table end time alone does not mean pass. Thresholds registered before pilot per reference accuracy goals; formal batch cannot relax ad hoc. A4 external validation setup and B3 reference limits must be in manifest. Formal paired runs share frozen end/IC/diagnostics; window change bumps experiment version and reruns affected pairs, no stitching old single-backend times.

For B2/B3, if full 0—10 / 0—0.5 window too short on target device for noise, extend window uniformly or declared independent repeat strategy first; forbid one card running longer without normalization. Pilot over budget → report and adjust uniformly, no estimates as measurements.

## 7. Literature links

- [SPHinXsys CPC 2021](https://doi.org/10.1016/j.cpc.2021.108066): B2 Fig.10.1, A5 Fig.10.5, appendix parameters.
- [ENOG 2023](https://doi.org/10.1016/j.cma.2023.115915): A2/B3.
- [Multiphase FSI preprint](https://arxiv.org/abs/2205.00707): A4.
- [Window heat preprint](https://arxiv.org/abs/2501.08795): A3.
- [Multiresolution FSI preprint](https://arxiv.org/abs/1911.13255): A5.

Appendix below keeps source/time-scale audit; optional times there are archival only — formal collection uses the master table in the first half.

---

# Appendix: Source and literature basis for run times (B2 reference corrected)

Date: 2026-11-03. Status: execution recommendations after source/literature cross-check; no local/remote numeric pilot run claimed. Public source baseline: Xiangyu-Hu/SPHinXsys, master commit `1612330e44c8947406f24b6756449e80dcd7158e`. If user paper branch differs, verify row by row; does not claim remote local worktree was read.

## Concrete durations

| Case | Verified source default end | Suggested full end this round | Main physics comparison interval | Formal performance window | Basis and status |
|---|---|---|---|---|---|
| A1 mixed Poiseuille | 2.0 s | **4.0 s** | Final steady profile; convergence check 3—4 s | A group no main perf triple | 4 s conservative this round, not literature original; still need flow/profile/rate checks |
| A2 2D beam | 1.0 s | **2.0 s** | Full 0—2 s; amp/freq on public continuous period window | A group no main perf triple | ENOG 2023 §4.1 Fig.5 covers 0—2 s; geometry/properties/drive largely match, algorithm diff must be stated |
| A3 window D4 (D7 alt) | **0.02 computational time units**, source comment for steady state | **First to 0.02 and accept steady**; if not, continue same trajectory to 0.04, 0.08, freeze common end | Final temperature field, probes, heat flux and steady residual; not real transient curves | A group no main perf triple | Iteration/pseudo-time; cannot honestly give real physical seconds; converged end needs numerical verification |
| A4 2D two-phase dam break | 20.0 s; H=1, g=1 so tau=t | **10.0 s** (when H=1, g=1) | 0—10; interface at tau=6, 7.14; local densification at pressure events | A group no main perf triple | tau=t sqrt(g/H) to 10; current source geometry ≠ paper; quantitative literature validation needs aligned or other matching reference |
| A5 cylinder flexible tail FSI | 200.0 s; D=1, U=1 so t*=t | **200.0 s** | Full startup overview; **175—200 s** candidate stable curve window, must verify periodic motion | A group no main perf triple | Keep repo full duration, consistent with FSI literature nondimensional to 200; do not shrink to 50 s only. If not stable, acceptance failed — cannot quietly pick windows per backend |
| B2 3D dam break | 20.0 s; H=1, g=1 | **10.0 s** | Display 0—10, minimum physics consistency diagnostics same window | **0—10 s** solver loop, 3 independent repeats | 10 s performance window choice; CPC §10.1 Fig.10.1 and appendix give 3D reference for same main geometry/properties/probes; also verify numerical BCs and sampling; short-test load and budget first |
| B3 3D twisting column | 0.5 s | **0.5 s** | 0—0.5 s; pick figures by deformation/recovery/reversal, no stable four cycles | **0—0.5 s** solver loop, 3 independent repeats | Keep repo end; no longer mistake paper final field 0.3055 s as this case end. Current nu=0.45 vs paper 0.49/0.499 |

**Scope:** A-group suggested ends unify for three resolution tiers, CPU FP64, CPU FP32, GPU FP32; same case cannot truncate freely per backend. B2/B3 unify for five tiers, CPU/GPU common points, group and thread scans; if pilot shows window too short or budget unsuitable, only bump unified experiment version and reset all paired windows, no single-backend window swap. Without pilot data, cannot claim 10 s or 0.5 s guarantees small enough timing noise.

## Why A1 suggests 4 s

Current source channel height DH=0.001 m, length DL=0.004 m, rho=1000, Re=50, inlet/outlet Δp=0.1; source formulas give mu=0.00025 Pa·s, nu=2.5e-7 m²/s, inlet startup exponential time constant 0.1 s. Parallel-plate viscous diffusion slowest mode estimate DH²/(π² nu)=0.4053 s; 2 s ≈4.93 time constants, 4 s ≈9.87.

This only supports extending to 4 s scaling-wise, not exact transient analytical solution for current mixed BC flow, nor measured residual. Final decision from final profile, flow, and steady check in last window. Do not use that exponential estimate directly as numerical error.

## How to execute A3 end

Current D4 and D7 main programs both T0=0.02, End_Time=T0. Window paper states rho and heat capacity 1 for steady-state convenience; advance steps are not real thermal transient time. Report axis should say computational time/pseudo-time or iteration count, not “real thermal steady at 0.02 s”.

Pilot from 0 to 0.02; if preregistered temperature change and heat-flux balance thresholds not met, keep state and advance to next checkpoint, do not restart from 0. Freeze common end and convergence thresholds per tier/backend before formal validation matrix. Cannot declare steady only because 0.02 reached, nor extend without bound to hide thermal BC errors.

## A4 reference matching required

Current CK source: tank length 5.3H, height 2H, pressure probe y/H=0.2; 2022 multiphase FSI §4.2: length 5.366H, height 2.5H, probe y/H=0.19. Initial water column both width 2H, height H. Also check initial pressure, wall BCs, interphase model and reference experiment probe definitions.

For paper reference configuration, store labeled configuration separately (cannot silently change original case), CPU/GPU all use same set. Current original config still OK for backend consistency, but cannot attribute mismatched pressure curve error to GPU. 10 s duration does not fix setup mismatch.

Generic end T=10 sqrt(g/H). If H=1 m and g=9.81 m/s², T=3.19275 s; example conversion if gravity changed, not current source default. Changing g requires recomputing sound speed, velocity scales, related nondimensional parameters.

## A2/B3 model matching

A2 source PL=0.2, PH=0.02, rho=1000, E=2e6, nu=0.3975, vf=0.05, matches ENOG Fig.5 basic setup. Current solid integrator is not automatically same algorithm as paper ENOG; thin-plate vs numerical period is model/discretization error — report separately from CPU/GPU diff.

B3 source column length 6, cross-section 1×1, rho=1100, E=17 MPa, nu=0.45, angular_0=-300 rad/s, NeoHookeanSolid, twist about X. Paper Fig.20 uses 300 rad/s and nu=0.49, Fig.22 400 rad/s; axial remap/rotation sign convertible but nu and drive amplitude cannot be ignored. B3 main performance keep mature current setup and 0.5 s; do not temporarily change properties to match one paper figure. Quantitative comparison needs separately frozen matching setup, not mixed into same-config main performance.

## Link to output plan

- Unchanged V4 representative split: A group only 4090 GPU FP32 L2 with VTP; B group showcase only, three benchmarks VTP/restart off.
- A1 optional VTP: 0.2, 0.5, 1, 2, 3, 4 s, six sets.
- A2 optional VTP: 0, 0.05, 0.10, 0.15, 0.20, 0.25, 1, 2 s, eight sets; chosen times this round, not claiming paper field times. Max deformation from original trajectory, swap frames if needed.
- A3: 0.004, 0.008, 0.012, 0.016, 0.02 computational time units five sets; if end extended add final convergence frame, do not call old 0.02 frame final steady.
- A4 literature-matched: tau=2.12, 3.22, 5.65, 5.96, 6, 6.66, 7.14, 7.67, 8.48, 9.28, ten sets. Current H=g=1 numerically equals seconds; scale others. Unmatched config evolution only, not strict same-time validation.
- A5 optional VTP: 175, 178, 181, 184, 187, 190, 195, 200 s, eight sets; representative window targets, not guaranteed extrema per frame, pilot may swap phases.
- B2 showcase optional VTP: 0, 1, 2, 3, 4, 6, 8, 10 s, eight sets; performance does not output these fields.
- B3 showcase optional VTP: 0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50 s, eight sets; points for current setup, do not copy different material-case conclusions.
- CSV still separates full overview vs feature windows per V4: A2 2 s has multiple periods, 100 full points may be insufficient for amplitude accuracy; A5 200 s 100 pts not for precise amp/freq. Keep 175—200 s etc. feature windows; amp/freq/impact peaks need pilot downsampling check; local densification not canceled because this table fixed ends.
- B2 minimum diagnostics 51 pts spacing 0.2 s, B3 51 pts spacing 0.01 s. For cross-backend summary consistency, not resolving all pressure peaks or high-frequency structural vibration. Benchmark diagnostics policy consistent per backend, cost in solver.

## Source evidence (public commit, not user local branch measured)

All links pinned to commit for traceability.

- [A1 mixed_poiseuille_flow.cpp](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/tests_sycl/2d_examples/test_2d_mixed_poiseuille_flow_sycl/mixed_poiseuille_flow.cpp): geometry/properties L14—31, inlet tau L54, end_time L332.
- [A2 oscillating_beam.cpp](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/tests_sycl/2d_examples/test_2d_oscillating_beam_sycl/oscillating_beam.cpp): end L14, geometry/properties/drive L15—36.
- [A3 D4](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/2d_examples/test_2d_windows_frame_diffusion_D4/windows_frame_diffusion_D4.cpp): T0=0.02 L114.
- [A3 D7](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/2d_examples/test_2d_windows_frame_diffusion_D7/windows_frame_diffusion_D7.cpp): T0=0.02 L133.
- [A4 two_phase_dambreak.cpp](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/tests_sycl/2d_examples/test_2d_two_phase_dambreak_ck/two_phase_dambreak.cpp): L14—31.
- [A5 fsi2.cpp](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/2d_examples/test_2d_fsi2/fsi2.cpp): end_time L191; [fsi2.h](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/2d_examples/test_2d_fsi2/fsi2.h) D=1, U=1, rho/E/nu etc. Traditional CPU config check does not prove GPU port complete.
- [B2 dambreak.cpp](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/tests_sycl/3d_examples/test_3d_dambreak_sycl/dambreak.cpp): H and g both 1, end_time L167.
- [B3 twisting_column.cpp](https://github.com/Xiangyu-Hu/SPHinXsys/blob/1612330e44c8947406f24b6756449e80dcd7158e/tests/tests_sycl/3d_examples/test_3d_twisting_column_sycl/twisting_column.cpp): L13—34.

## Literature evidence

1. Wu et al., An essentially non-hourglass formulation for total Lagrangian smoothed particle hydrodynamics, CMAME 407 (2023) 115915: §4.1 Fig.5, §4.6 Figs 19—22; user supplied formal PDF.
2. Zhang et al., A multi-resolution SPH framework: Application to multi-phase fluid-structure interactions, arXiv:2205.00707v1: §4.2, Figs 8/9/12/13 and Table 2; user supplied PDF.
3. Ji et al., Heat transfer simulation of window frames with SPHinXsys, arXiv:2501.08795: §3.3 steady iteration time explanation.
4. Zhang et al., A multi-resolution SPH method for fluid-structure interactions, arXiv:1911.13255: §4.1, t*>50 period establishment and stats to 200. Early preprint candidate times used; do not claim all newer code stable at same instants.

## Execution conclusion for Cursor

Cross-check local commit and parameters; if same, fill suggested ends from this table and update absolute output times. A1=4, A2=2, A4=10 (current H=g=1), A5=200, B2=10, B3=0.5; A3 first 0.02 pseudo-time and check convergence. Keep status for A4 geometry mismatch, A3 convergence unverified, A5 GPU implementation/period unverified — do not release whole case because table has numbers. Do not treat table numbers as pass measurements from runs.