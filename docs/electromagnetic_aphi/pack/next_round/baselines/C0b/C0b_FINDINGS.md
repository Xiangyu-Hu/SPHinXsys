# C0b findings (fb08, tighter GMRES)

## Settings

- `TEAM7_GMRES_TOL=1e-3`, `MAX_OUTER=400`, `DIAGNOSTIC_MAX_TRUE_REL=0.005`
- Same finite-domain vacuum `A_src` + conductive `A_ind` vs monolith

## Key numbers

| metric | C0 (5e-3) | C0b (1e-3) |
| --- | ---: | ---: |
| vacuum resid/rhs | 0.43% | 0.18% |
| ‖b−L(A_tot)‖/‖b‖ | (n/a) | **0.25%** |
| ‖A_tot−A_mono‖/‖A_mono‖ | (n/a) | **5.99%** |
| A1/A2 B split vs mono (max) | 5.9% / 5.5% | **1.85% / 2.00%** |
| split max vs TEAM7 | 12.2% | 11.15% |
| mono max vs TEAM7 | 10.4% | 10.47% |

## Verdict

1. **Split algebra is correct**: reconstructed `A_tot` has total residual comparable to monolith true_rel.
2. **A-field non-uniqueness / weak gauge**: ~6% particle-A gap with both residuals ~0.25%; curl B agrees much better (~2%).
3. **No TEAM7 gain** from vacuum `A_src` split (same information as monolith; slightly worse vs ref).
4. Finite-domain vacuum source is still the known ~10% vacuum error (A-V1). Proceed to **C1 open-space / BS `A_src`**, not further C0 tightening.
