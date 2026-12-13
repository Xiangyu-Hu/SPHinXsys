# Windows port patches (do **not** edit upstream `src/`)

Canonical location for OPHELIE Windows-only patches against SPHinXsys core headers.
Apply on a Windows build tree only; **never commit the patched result into `src/`**.

| Patch | Target | Why |
|---|---|---|
| `implementation_sycl.h.windows-local.patch` | `src/src_sycl/.../implementation_sycl.h` | `SPHINXSYS_SYCL_DEVICE=cpu\|gpu` selector + device log |
| `multi_polygon_shape.h.windows-local.patch` | `src/for_2D_build/.../multi_polygon_shape.h` | Windows `near`/`far` macros; SYCL Boost `rounding_error` stub |

## Apply (from repo root, clean `src/`)

```bat
git apply --check tests\extra_source_and_tests\extra_src\shared\windows_port\implementation_sycl.h.windows-local.patch
git apply tests\extra_source_and_tests\extra_src\shared\windows_port\implementation_sycl.h.windows-local.patch
git apply tests\extra_source_and_tests\extra_src\shared\windows_port\multi_polygon_shape.h.windows-local.patch
```

Or: `powershell -File tests\extra_source_and_tests\extra_src\shared\windows_port\apply_windows_port_patches.ps1`

Mirror copy under `docs/ophelie/software/windows/local_patches/` is for the Windows software workspace docs only; **this `extra_src` directory is authoritative**.

## Related changes that already live outside `src/`

- FZG `near` → `near_surface` rename: `tests/.../test_3d_fzg_typec_piv_relax.cpp`
- TEAM7 Reload.xml / stage-before-check: `tests/.../team7_aphi_ck/extra_src_shared/...`
