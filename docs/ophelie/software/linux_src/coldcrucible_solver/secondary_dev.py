"""Client secondary-development slots: export / import templates + rebuild solvers.

Unlike Fluent UDF hot-load, OPHELIE compiles custom buoyancy / paddle constitutive
into nc_run / stir_f0 / stir_f1. The desktop drives this module so 甲方 does not
need a separate developer machine workflow.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

from .events import emit, log
from .paths import DEFAULT_BUILD, IN_BUNDLE, LINUX_SRC_ROOT, REPO_ROOT

SLOT_DIR = (
    REPO_ROOT
    / "tests/extra_source_and_tests/extra_src/shared/electromagnetic_ophelie"
)


def _official_template_candidates() -> list[Path]:
    """Official exportable .h locations (dev slots first, then packaged client_templates)."""
    return [
        SLOT_DIR,
        REPO_ROOT / "client_templates" / "secondary_dev",
        REPO_ROOT / "share" / "client_templates" / "secondary_dev",
        LINUX_SRC_ROOT / "client_templates" / "secondary_dev",
        LINUX_SRC_ROOT.parent / "client_templates" / "secondary_dev",
        LINUX_SRC_ROOT.parent / "windows" / "client_templates" / "secondary_dev",
    ]


def _resolve_template_src(filename: str) -> Path:
    for root in _official_template_candidates():
        cand = root / filename
        if cand.is_file():
            return cand
    return SLOT_DIR / filename

SLOTS: dict[str, dict[str, Any]] = {
    "buoyancy": {
        "file": "electromagnetic_ophelie_user_buoyancy.h",
        "markers": (
            "CLIENT SECONDARY DEVELOPMENT",
            "UserBuoyancyForceCK",
            "ELECTROMAGNETIC_OPHELIE_USER_BUOYANCY_H",
        ),
        "cmake_targets": ("test_3d_ophelie_french_natural_convection_frozen_q",),
        "ui_select": "material.buoyancy_model=custom",
        "label_zh": "浮力模型",
    },
    "constitutive": {
        "file": "electromagnetic_ophelie_user_solid.h",
        "markers": (
            "CLIENT SECONDARY DEVELOPMENT",
            "OphelieUserPaddleSolid",
            "ELECTROMAGNETIC_OPHELIE_USER_SOLID_H",
        ),
        "cmake_targets": (
            "test_3d_ophelie_client_stirring_f0_elastic_fsi",
            "test_3d_ophelie_client_stirring_f1_heated_elastic",
        ),
        "ui_select": "stirring.paddle_constitutive=custom",
        "label_zh": "桨本构",
    },
}


def slot_path(kind: str) -> Path:
    if kind not in SLOTS:
        raise ValueError(f"unknown secondary-dev kind={kind!r}; use buoyancy|constitutive")
    return SLOT_DIR / str(SLOTS[kind]["file"])


def validate_template(kind: str, text: str) -> list[str]:
    """Return list of missing required markers (empty = OK)."""
    missing: list[str] = []
    for m in SLOTS[kind]["markers"]:
        if m not in text:
            missing.append(m)
    return missing


def export_templates(out_dir: Path) -> dict[str, Any]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    copied: list[str] = []
    src_roots_used: list[str] = []
    for kind, meta in SLOTS.items():
        src = _resolve_template_src(str(meta["file"]))
        if not src.is_file():
            tried = [str(p / str(meta["file"])) for p in _official_template_candidates()]
            raise FileNotFoundError(
                "slot template missing: "
                + str(src)
                + "; looked in: "
                + " | ".join(tried)
                + (f" (IN_BUNDLE={IN_BUNDLE}, REPO_ROOT={REPO_ROOT})" if IN_BUNDLE else "")
            )
        dest = out_dir / src.name
        shutil.copy2(src, dest)
        copied.append(str(dest))
        src_roots_used.append(str(src.parent))
    readme_src = _resolve_template_src("README_secondary_dev.txt")
    readme = out_dir / "README_secondary_dev.txt"
    if readme_src.is_file():
        shutil.copy2(readme_src, readme)
    else:
        readme.write_text(
            "OPHELIE secondary-dev templates (buoyancy / paddle constitutive)\n"
            "==============================================================\n"
            "1. Edit only the CLIENT SECONDARY DEVELOPMENT regions.\n"
            "2. In the desktop app: Secondary-dev… → Import & apply (overwrites slot headers).\n"
            "3. Rebuild the solver; then select Custom in the case UI.\n"
            "4. Not a Fluent hot-load UDF: you must rebuild nc_run / stir_f0 / stir_f1.\n"
            f"Slot dir: {SLOT_DIR}\n"
            f"Build dir: {DEFAULT_BUILD}\n"
            f"Source dirs used: {src_roots_used}\n",
            encoding="utf-8",
        )
    return {
        "ok": True,
        "out_dir": str(out_dir),
        "files": copied,
        "readme": str(readme),
        "source_dirs": sorted(set(src_roots_used)),
    }


def import_and_apply(kind: str, src_file: Path, *, backup: bool = True) -> dict[str, Any]:
    src_file = Path(src_file)
    if not src_file.is_file():
        raise FileNotFoundError(str(src_file))
    text = src_file.read_text(encoding="utf-8", errors="replace")
    missing = validate_template(kind, text)
    if missing:
        return {
            "ok": False,
            "kind": kind,
            "error": "TEMPLATE_MARKERS_MISSING",
            "missing_markers": missing,
            "hint": "请从软件导出的官方模板改起，保留类名与 CLIENT SECONDARY DEVELOPMENT 标记。",
        }
    dest = slot_path(kind)
    dest.parent.mkdir(parents=True, exist_ok=True)
    backup_path = None
    if backup and dest.is_file():
        backup_path = dest.with_suffix(dest.suffix + ".bak")
        shutil.copy2(dest, backup_path)
    shutil.copy2(src_file, dest)
    return {
        "ok": True,
        "kind": kind,
        "applied": str(dest),
        "backup": str(backup_path) if backup_path else None,
        "next": f"rebuild targets={list(SLOTS[kind]['cmake_targets'])}; then UI select {SLOTS[kind]['ui_select']}",
    }


def rebuild(kind: str, *, jobs: int | None = None) -> dict[str, Any]:
    if kind not in SLOTS:
        raise ValueError(f"unknown kind={kind}")
    build = Path(os.environ.get("OPHELIE_BUILD", str(DEFAULT_BUILD)))
    if not (build / "build.ninja").is_file() and not (build / "CMakeCache.txt").is_file():
        return {
            "ok": False,
            "error": "BUILD_DIR_MISSING",
            "build_dir": str(build),
            "hint": "本机需已配置 OPHELIE_BUILD（含 CMake 缓存）。纯安装包若无源码构建树，请联系交付方提供重编环境。",
        }
    j = jobs if jobs and jobs > 0 else max(1, (os.cpu_count() or 4))
    targets = list(SLOTS[kind]["cmake_targets"])
    cmd = ["cmake", "--build", str(build), "--target", *targets, "-j", str(j)]
    # Progress on stderr only — final report JSON goes to stdout (desktop parses it).
    log(f"rebuild {' '.join(targets)} in {build}")
    log(f"$ {' '.join(cmd)}")
    proc = subprocess.run(cmd, cwd=str(build), capture_output=True, text=True)
    out = (proc.stdout or "")[-8000:]
    err = (proc.stderr or "")[-4000:]
    ok = proc.returncode == 0
    if ok:
        log(f"rebuild OK kind={kind}")
    else:
        log(f"rebuild failed rc={proc.returncode}")
        emit("error", stage="secondary_dev", message=f"rebuild failed rc={proc.returncode}")
    return {
        "ok": ok,
        "kind": kind,
        "return_code": proc.returncode,
        "build_dir": str(build),
        "targets": targets,
        "stdout_tail": out,
        "stderr_tail": err,
        "ui_select": SLOTS[kind]["ui_select"],
    }


def status() -> dict[str, Any]:
    rows = []
    for kind, meta in SLOTS.items():
        p = slot_path(kind)
        rows.append(
            {
                "kind": kind,
                "label_zh": meta["label_zh"],
                "path": str(p),
                "exists": p.is_file(),
                "targets": list(meta["cmake_targets"]),
                "ui_select": meta["ui_select"],
            }
        )
    return {
        "repo_root": str(REPO_ROOT),
        "build_dir": str(DEFAULT_BUILD),
        "slot_dir": str(SLOT_DIR),
        "slots": rows,
        "note": "import replaces slot header; rebuild required before custom takes effect",
    }
