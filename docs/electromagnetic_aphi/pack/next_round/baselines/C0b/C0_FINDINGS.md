# C0 findings (fb08, 2026-11-29)

## Run

- Binary: `test_3d_aphi_ck_team7_native_source_induction_c0`
- Case: `multires_legacy_dp3_l2` staged from fb08
- GMRES: tol=`5e-3`, max_outer=`200`, diagnostic_max_true_rel=`0.01`
- Log: `logs/c0_source_induction.log`

## Results

| metric | value |
| --- | ---: |
| vacuum true_rel | 0.429% |
| vacuum resid/rhs | 0.429% (gate OK) |
| split true_rel (on RHS′) | 0.493% |
| mono true_rel | 0.499% |
| A1 split vs mono B L2 (max 0°/90°) | 5.89% |
| A2 split vs mono B L2 | 5.46% |
| split max L2 vs TEAM7 ref | 12.21% |
| mono max L2 vs TEAM7 ref | 10.36% |
| algebraic_equivalence_ok | 0 |

Phase detail (`c0_split_vs_mono_l2.csv`): A1 4.19%/5.89%, A2 4.03%/5.46%.

## Interpretation

1. Finite-domain vacuum `A_src` is a consistent discrete vacuum solve (`resid/rhs≈true_rel`).
2. Conductive `A = A_src + A_ind` vs monolith is **not** within a tight probe gate at current GMRES tol; B differs ~4–6%, and split is slightly **worse** vs TEAM7 than monolith.
3. Likely contributors: (a) split residual is relative to `RHS′=b−L(A_src)`, so absolute `A_ind` error can be larger on total field; (b) two independent ~0.5%-true-rel solutions need not agree to 2% on curl probes. Next: report `‖b−L(A_tot)‖/‖b‖` and `‖A_tot−A_mono‖/‖A_mono‖`, then C0b with tighter GMRES.

## Next

- C0b: same path, `TEAM7_GMRES_TOL=1e-3`, keep particle-A and total-residual diagnostics.
- Only if total residual and A-field L2 tighten toward monolith: proceed to open-space `A_src` (C1).
- Do not treat C0 alone as a path to ≤10% four-L2 yet.
