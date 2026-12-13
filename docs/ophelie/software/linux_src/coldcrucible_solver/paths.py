from __future__ import annotations

import os
from pathlib import Path

_MODULE_DIR = Path(__file__).resolve().parent


def _find_repo_root(start: Path) -> Path:
    """Walk up until CMakeLists.txt + tests/ look like SPHinXsys repo root.

    Also supports the Windows/Linux zip layout:
      <pack>/share/coldcrucible_solver/  →  REPO_ROOT = <pack>
    without requiring a full git checkout (no parents[5] IndexError).
    """
    for p in [start, *start.parents]:
        if (p / "CMakeLists.txt").is_file() and (p / "tests").is_dir() and (p / "src").is_dir():
            return p
    # Packaged zip: .../share/coldcrucible_solver → pack root
    if start.parent.name == "share":
        return start.parent.parent
    # Dev handoff: linux_src/coldcrucible_solver → repo (parents[5] when deep enough)
    # coldcrucible_solver(0)->linux_src(1)->software(2)->ophelie(3)->docs(4)->repo(5)
    if len(start.parents) > 5:
        return start.parents[5]
    # Last resort: treat pack/dev parent as root (export can still use client_templates)
    return start.parent


REPO_ROOT = Path(os.environ["OPHELIE_REPO_ROOT"]).resolve() if os.environ.get("OPHELIE_REPO_ROOT") else _find_repo_root(_MODULE_DIR)

# Packaged under docs/ophelie/software/linux_src (dev handoff layout)
LINUX_SRC_ROOT = _MODULE_DIR.parent  # .../linux_src or .../share
IN_BUNDLE = (_MODULE_DIR.parent.name == "share")

_DEFAULT_BUILD_ENV = os.environ.get("OPHELIE_BUILD") or os.environ.get("OPHELIE_BUILD_ROOT")
if _DEFAULT_BUILD_ENV:
    DEFAULT_BUILD = Path(_DEFAULT_BUILD_ENV)
elif IN_BUNDLE and (REPO_ROOT / "runtime").is_dir():
    DEFAULT_BUILD = REPO_ROOT / "runtime"
else:
    DEFAULT_BUILD = REPO_ROOT / "build"
EXTRA_3D = DEFAULT_BUILD / "tests/extra_source_and_tests/3d_examples"
EXTRA_2D = DEFAULT_BUILD / "tests/extra_source_and_tests/2d_examples"

# Zheng formal binary often lives in a separate CPU FSI build tree.
_ZHENG_ALT_BUILD = Path(os.environ.get("OPHELIE_ZHENG_BUILD", REPO_ROOT / "build_cpu_fsi2"))

TARGETS = {
    "nc_relax": EXTRA_3D / "test_3d_ophelie_client_nc_glass_relax/bin/test_3d_ophelie_client_nc_glass_relax",
    "nc_run": EXTRA_3D
    / "test_3d_ophelie_french_natural_convection_frozen_q/bin/test_3d_ophelie_french_natural_convection_frozen_q",
    "stir_relax": EXTRA_3D / "test_3d_ophelie_client_stirring_glass_relax/bin/test_3d_ophelie_client_stirring_glass_relax",
    # Doc248 default stirring: prescribed rigid paddle + volumetric heat
    "stir_rigid": EXTRA_3D
    / "test_3d_ophelie_client_stirring_rigid_heated/bin/test_3d_ophelie_client_stirring_rigid_heated",
    # Optional elastic FSI (advanced; not product default)
    "stir_f0": EXTRA_3D / "test_3d_ophelie_client_stirring_f0_elastic_fsi/bin/test_3d_ophelie_client_stirring_f0_elastic_fsi",
    "stir_f1": EXTRA_3D / "test_3d_ophelie_client_stirring_f1_heated_elastic/bin/test_3d_ophelie_client_stirring_f1_heated_elastic",
    # Validation menu (TEAM7 / Rushton still deferred)
    "val_cylinder": EXTRA_3D
    / "test_3d_ophelie_analytic_cylinder_skin/bin/test_3d_ophelie_analytic_cylinder_skin",
    "val_dvd": EXTRA_2D
    / "test_2d_ophelie_natural_convection_validation/bin/test_2d_ophelie_natural_convection_validation",
    "val_zheng": _ZHENG_ALT_BUILD
    / "tests/extra_source_and_tests/2d_examples/test_2d_ophelie_zheng_fig12_cht/bin/test_2d_ophelie_zheng_fig12_cht",
    "val_order_viscous": EXTRA_2D
    / "test_2d_ophelie_verify_interior_viscous_spatial_order/bin/test_2d_ophelie_verify_interior_viscous_spatial_order",
    "val_order_heat": EXTRA_2D
    / "test_2d_ophelie_verify_interior_heat_spatial_order/bin/test_2d_ophelie_verify_interior_heat_spatial_order",
    "val_french_stir_relax": EXTRA_3D
    / "test_3d_ophelie_french_stirring_glass_relax/bin/test_3d_ophelie_french_stirring_glass_relax",
    "val_french_stir": EXTRA_3D
    / "test_3d_ophelie_french_stirring_em/bin/test_3d_ophelie_french_stirring_em",
    "val_team7": DEFAULT_BUILD
    / "tests/extra_source_and_tests/team7_aphi_ck/3d_examples"
    / "test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
    / "test_3d_aphi_ck_team7_native_geometry_bz_reference_probe",
    "val_fzg_relax": EXTRA_3D / "test_3d_fzg_typec_piv_relax/bin/test_3d_fzg_typec_piv_relax",
    "val_fzg": EXTRA_3D / "test_3d_fzg_typec_piv_ck/bin/test_3d_fzg_typec_piv_ck",
}

_BUNDLE_NAME_MAP = {
    "nc_relax": "test_3d_ophelie_client_nc_glass_relax",
    "nc_run": "test_3d_ophelie_french_natural_convection_frozen_q",
    "stir_relax": "test_3d_ophelie_client_stirring_glass_relax",
    "stir_rigid": "test_3d_ophelie_client_stirring_rigid_heated",
    "stir_f0": "test_3d_ophelie_client_stirring_f0_elastic_fsi",
    "stir_f1": "test_3d_ophelie_client_stirring_f1_heated_elastic",
    "val_cylinder": "test_3d_ophelie_analytic_cylinder_skin",
    "val_dvd": "test_2d_ophelie_natural_convection_validation",
    "val_zheng": "test_2d_ophelie_zheng_fig12_cht",
    "val_order_viscous": "test_2d_ophelie_verify_interior_viscous_spatial_order",
    "val_order_heat": "test_2d_ophelie_verify_interior_heat_spatial_order",
    "val_french_stir_relax": "test_3d_ophelie_french_stirring_glass_relax",
    "val_french_stir": "test_3d_ophelie_french_stirring_em",
    "val_team7": "test_3d_aphi_ck_team7_native_geometry_bz_reference_probe",
    "val_fzg_relax": "test_3d_fzg_typec_piv_relax",
    "val_fzg": "test_3d_fzg_typec_piv_ck",
}


def validation_catalog() -> dict[str, str]:
    """binary_key → human label for packaged validation menu (Rushton still deferred)."""
    return {
        "val_french_stir": "冷坩埚搅拌 EM",
        "val_team7": "TEAM7 A-phi",
        "val_cylinder": "圆柱趋肤",
        "val_dvd": "方腔自然对流 / 方腔加热",
        "val_zheng": "Zheng 共轭换热",
        "val_order_viscous": "内域粘性二阶",
        "val_order_heat": "内域导热二阶",
        "val_fzg": "FZG 机械搅拌速度",
    }


def team7_frozen_reload_dir(preset: str = "multires_legacy_dp3_l2_fb08") -> Path:
    """Local-only TEAM7 frozen reload (gitignored under team7_aphi_ck/frozen_assets)."""
    env = os.environ.get("OPHELIE_TEAM7_RELOAD")
    if env:
        return Path(env)
    return (
        REPO_ROOT
        / "tests/extra_source_and_tests/team7_aphi_ck/frozen_assets/reload_cases"
        / preset
    )


def french_stir_reload_preset_dir(preset: str = "g0_h215_d340") -> Path:
    """Doc251 G0 Reload: prefer bundled copy, else physics build tree."""
    candidates = [
        REPO_ROOT / "solver" / "test_3d_ophelie_french_stirring_glass_relax" / f"reload_{preset}",
        EXTRA_3D / "test_3d_ophelie_french_stirring_glass_relax" / "bin" / f"reload_{preset}",
    ]
    for c in candidates:
        if (c / "Reload.xml").is_file():
            return c
    return candidates[-1]


def fzg_reload_preset_dir(preset: str = "dp12_v0") -> Path:
    """FZG Type C relax Reload (Gear24/Pinion16/Wall)."""
    env = os.environ.get("OPHELIE_FZG_RELOAD")
    if env:
        return Path(env)
    candidates = [
        REPO_ROOT / "solver" / "test_3d_fzg_typec_piv_relax" / f"reload_{preset}",
        EXTRA_3D / "test_3d_fzg_typec_piv_relax" / "bin" / f"reload_{preset}",
        EXTRA_3D / "test_3d_fzg_typec_piv_relax" / "bin" / "reload",
        EXTRA_3D / "test_3d_fzg_typec_piv_ck" / "bin" / "reload",
    ]
    for c in candidates:
        if (c / "Reload.xml").is_file():
            return c
    return candidates[1]


def examples_root() -> Path:
    env = os.environ.get("OPHELIE_EXAMPLES_ROOT")
    if env:
        return Path(env).resolve()
    if IN_BUNDLE:
        return REPO_ROOT / "examples"
    cand = LINUX_SRC_ROOT / "examples"
    if cand.is_dir():
        return cand
    return REPO_ROOT / "software/examples"


def _with_platform_exe(path: Path) -> Path:
    """On Windows, CMake emits *.exe; keep Linux paths suffix-free."""
    if os.name == "nt" and path.suffix.lower() != ".exe":
        exe = path.with_suffix(path.suffix + ".exe") if path.suffix else Path(str(path) + ".exe")
        # Prefer existing .exe; otherwise return .exe path so MISSING_BINARY points at the real name.
        if exe.is_file() or not path.is_file():
            return exe
    return path


def resolve_binary(key: str) -> Path:
    env_key = f"OPHELIE_BIN_{key.upper()}"
    override = os.environ.get(env_key)
    if override:
        return _with_platform_exe(Path(override))
    if IN_BUNDLE:
        name = _BUNDLE_NAME_MAP.get(key)
        if name:
            bundled = REPO_ROOT / "solver" / name / name
            bundled = _with_platform_exe(bundled)
            if bundled.is_file():
                return bundled
    path = _with_platform_exe(TARGETS[key])
    # Zheng: fall back to default build tree if alt build missing.
    if key == "val_zheng" and not path.is_file():
        alt = _with_platform_exe(
            EXTRA_2D
            / "test_2d_ophelie_zheng_fig12_cht/bin/test_2d_ophelie_zheng_fig12_cht"
        )
        if alt.is_file():
            return alt
    return path
