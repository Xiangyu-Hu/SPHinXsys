# A3 SYCL/CK port notes (2026-11-05)

## Status
**GPU SYCL build passed** (`test_2d_gpu_paper_a3_windows_frame_D4`).

## Library changes
- `LocalIsotropicDiffusion::InterParticleCoeff` (device reads `ThermalConductivity`)
- `Robin<DiffusionType>` CK (extra_src overlay + `diffusion_dynamics_ck.*`)
- Contact heat variable naming: `PhiTransferFrom{ContactBody}` (aligned with classic; R5 M1 reverted wrong `TransferWith{SourceBody}`)
- Host `Average` heat-flux reduction must `prepareForOutput` on Transfer* first (otherwise GPU stays 0)

## API
`DiffusionRelaxationCK` + RK2 + `Robin<LocalIsotropicDiffusion>` × inner/outer convection boundaries.

## Backend meta
`sycl_ck_gpu` (not classic).