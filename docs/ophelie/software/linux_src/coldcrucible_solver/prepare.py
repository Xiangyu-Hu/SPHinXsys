from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

from .backend import apply_backend_env, backend_from_case, ensure_backend_or_raise
from .case_io import asset_path, mechanics_mode, stirring_enabled
from .display_particles import generate_display_body
from .events import emit, log
from .paths import resolve_binary
from .validate import validate_case
from .validation import is_validation_case, prepare_validation


def _fingerprint(case: dict[str, Any]) -> str:
    if is_validation_case(case):
        payload = {
            "case_kind": "validation",
            "case_id": case.get("case_id"),
            "binary_key": case.get("binary_key"),
            "argv": case.get("argv"),
        }
    else:
        payload = {
            "stirring": stirring_enabled(case),
            "mechanics": mechanics_mode(case),
            "dp": (case.get("numerics") or {}).get("dp_m"),
            "melt_height": (case.get("geometry") or {}).get("melt_height_m"),
            "roles": (case.get("assembly") or {}).get("roles"),
            "prepare_bodies": (case.get("numerics") or {}).get("prepare_bodies"),
            "relax_steps": (case.get("numerics") or {}).get("relax_steps"),
            "display_dp_coil_m": (case.get("numerics") or {}).get("display_dp_coil_m"),
            "display_dp_cooling_m": (case.get("numerics") or {}).get("display_dp_cooling_m"),
        }
    raw = json.dumps(payload, sort_keys=True).encode()
    return hashlib.sha256(raw).hexdigest()[:16]


def _run_streaming(cmd: list[str], cwd: Path, env: dict[str, str] | None = None) -> int:
    log(f"$ {' '.join(cmd)}  (cwd={cwd})")
    proc = subprocess.Popen(
        cmd,
        cwd=str(cwd),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    )
    assert proc.stdout is not None
    step = 0
    total = 0
    for line in proc.stdout:
        line = line.rstrip()
        if not line:
            continue
        log(line)
        # Parse "[ophelie][client-nc-relax] step 20 / 1000"
        m = None
        if " step " in line and " / " in line:
            try:
                tail = line.split(" step ", 1)[1]
                a, b = tail.split("/", 1)
                step = int(a.strip())
                total = int(b.strip().split()[0])
                m = True
            except (ValueError, IndexError):
                m = None
        if m:
            frac = (step / total) if total else 0.0
            emit(
                "progress",
                stage="prepare",
                message=line,
                step=step,
                total=total,
                pseudo_time=frac,
                dt_kind="relax_pseudo_step",
            )
        elif "[ophelie]" in line.lower() or "relax" in line.lower():
            emit("progress", stage="prepare", message=line, step=step, total=total or None)
    return int(proc.wait())


_SOLVER_BODIES = {"glass", "rotor", "wall"}
_DISPLAY_BODIES = {"coil", "cooling_pipes"}


def _prepare_bodies(case: dict[str, Any]) -> list[str]:
    numerics = case.get("numerics") or {}
    raw = numerics.get("prepare_bodies")
    if isinstance(raw, list) and raw:
        return [str(x).strip().lower() for x in raw if str(x).strip()]
    if isinstance(raw, str) and raw.strip():
        return [x.strip().lower() for x in raw.split(",") if x.strip()]
    if stirring_enabled(case):
        return ["glass", "rotor", "wall", "coil", "cooling_pipes"]
    return ["glass", "coil", "cooling_pipes"]


def _copy_particle_vtps(work: Path, prepared: Path, bodies: list[str]) -> dict[str, Any]:
    """Copy last VTP per body from solver output/ into prepared/particles/."""
    out = work / "output"
    particles = prepared / "particles"
    if particles.exists():
        shutil.rmtree(particles)
    particles.mkdir(parents=True, exist_ok=True)

    # Map relax body names to VTP prefixes used by SPHinXsys IO
    prefix_map = {
        "glass": ("GlassBody", "glass"),
        "rotor": ("Rotor", "rotor", "SolidBody", "paddle"),
        "wall": ("Wall", "wall"),
    }
    wanted_prefixes: list[str] = []
    for b in bodies:
        wanted_prefixes.extend(prefix_map.get(b, (b,)))

    by_body: dict[str, Path] = {}
    if out.is_dir():
        for f in sorted(out.glob("*.vtp")):
            name = f.name
            if name.startswith("ShapeSPH"):
                continue
            body_key = name.split("_ite_")[0] if "_ite_" in name else f.stem
            # filter by requested bodies when possible
            if wanted_prefixes:
                ok = any(body_key.lower().startswith(p.lower()) or p.lower() in body_key.lower() for p in wanted_prefixes)
                # NC always GlassBody
                if bodies == ["glass"] and body_key.startswith("GlassBody"):
                    ok = True
                if not ok:
                    continue
            by_body[body_key] = f  # sorted → last iteration wins

    copied = []
    for body_key, src in by_body.items():
        dest = particles / f"{body_key}.vtp"
        shutil.copy2(src, dest)
        copied.append({"body": body_key, "file": dest.name, "bytes": dest.stat().st_size})

    # also keep a tiny index
    index = {"bodies": copied, "source_output": str(out)}
    (particles / "index.json").write_text(json.dumps(index, indent=2) + "\n", encoding="utf-8")
    return index


def prepare(case: dict[str, Any], output_dir: Path, *, backend_override: str | None = None) -> int:
    if is_validation_case(case):
        # One fingerprint dir so desktop projectPreparedDir() still resolves.
        # Always write prepared/latest — desktop run passes the parent prepared/ root,
        # and multiple old fingerprints must not block _resolve_prepared.
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        fp = _fingerprint(case)
        prepared = output_dir / fp
        rc = prepare_validation(case, prepared)
        if rc == 0:
            (output_dir / "latest").write_text(fp + "\n", encoding="utf-8")
        return rc

    report = validate_case(case)
    if not report["ok"]:
        emit("error", stage="validate", issues=report["issues"])
        return 2

    try:
        backend_name = backend_from_case(case, backend_override)
        backend_info = ensure_backend_or_raise(backend_name, require_enumeration=False)
    except (ValueError, RuntimeError) as e:
        emit("error", stage="backend", message=str(e))
        return 2
    run_env = apply_backend_env(backend_info["backend"])

    fp = _fingerprint(case)
    prepared = output_dir / fp
    prepared.mkdir(parents=True, exist_ok=True)
    bodies = _prepare_bodies(case)
    emit(
        "start",
        stage="prepare",
        fingerprint=fp,
        output=str(prepared),
        backend=backend_info["backend"],
        device_selector=backend_info["selector"],
        prepare_bodies=bodies,
    )

    stir = stirring_enabled(case)
    numerics = case.get("numerics") or {}
    geom = case.get("geometry") or {}
    dp = float(numerics.get("dp_m", 0.010 if not stir else 0.005))
    melt_h = float(geom.get("melt_height_m", 0.180))
    relax_steps = int(numerics.get("relax_steps", 1000 if not stir else 200))
    vtp_every = int(numerics.get("relax_vtp_every", 100))
    # Ensure GUI sees pseudo-timestep progress (relax binary prints every vtp_every)
    progress_every = max(1, min(vtp_every, max(1, relax_steps // 20)))

    if not stir:
        bin_path = resolve_binary("nc_relax")
        work = bin_path.parent
        need_solver = any(b in _SOLVER_BODIES for b in bodies)
        if need_solver and "glass" not in bodies:
            emit("error", stage="prepare", message="自然对流求解粒子至少勾选熔体(glass)")
            return 2
        if need_solver:
            emit(
                "progress",
                stage="prepare",
                message=f"NC relax start: steps={relax_steps} print_every={progress_every} dp={dp}",
                step=0,
                total=relax_steps,
                pseudo_time=0.0,
            )
            rc = _run_streaming(
                [
                    str(bin_path),
                    f"--dp={dp}",
                    f"--melt-height={melt_h}",
                    f"--relax-steps={relax_steps}",
                    f"--relax-vtp-every={progress_every}",
                    "--output-meta-dir=./client_nc_relax_meta",
                ],
                work,
                run_env,
            )
            if rc != 0:
                emit("error", stage="prepare", code=rc, message="nc_relax failed")
                return rc
            reload_src = work / "reload"
        else:
            # display-only generation (coil/pipes) — still require a prior reload for later run
            reload_src = work / "reload"
            if not (reload_src / "Reload.xml").is_file():
                emit(
                    "warning",
                    stage="prepare",
                    message="仅生成展示粒子；尚无 Reload，随后「计算」前仍需勾选 glass 生成求解粒子",
                )
    else:
        bin_path = resolve_binary("stir_relax")
        work = bin_path.parent
        sel = [b for b in bodies if b in _SOLVER_BODIES]
        if not sel:
            emit("error", stage="prepare", message="搅拌至少勾选 glass/rotor/wall 之一作为求解体")
            return 2
        body_arg = "all" if set(sel) == _SOLVER_BODIES else ",".join(sel)
        # Must pass --dp/--melt-height: binary defaults particle_spacing_m=0.010 if omitted,
        # which made GUI "5 mm" cases actually generate ~9–10 mm particles.
        roles = (case.get("assembly") or {}).get("roles") or {}
        rotor_rel = roles.get("paddle_solver") or roles.get("paddle")
        stir_cmd = [
            str(bin_path),
            f"--bodies={body_arg}",
            f"--dp={dp}",
            f"--melt-height={melt_h}",
            f"--relax-steps={relax_steps}",
            f"--relax-vtp-every={progress_every}",
        ]
        if rotor_rel:
            try:
                rotor = asset_path(case, rotor_rel)
                if rotor.is_file():
                    # Prefer solver-local data/ copy when present (cwd of binary)
                    data_rotor = work / "data" / "client_stir_paddle_solver_m.stl"
                    stir_cmd.append(f"--rotor-stl={data_rotor if data_rotor.is_file() else rotor}")
            except Exception:  # noqa: BLE001
                pass
        emit(
            "progress",
            stage="prepare",
            message=f"stir relax start: steps={relax_steps} print_every={progress_every} dp={dp} H={melt_h}",
            step=0,
            total=relax_steps,
            pseudo_time=0.0,
        )
        rc = _run_streaming(stir_cmd, work, run_env)
        if rc != 0:
            emit("error", stage="prepare", code=rc, message="stir_relax failed")
            return rc
        reload_src = work / "reload"

    reload_dst = prepared / "reload"
    if reload_dst.exists():
        shutil.rmtree(reload_dst)
    if "reload_src" in locals() and reload_src.is_dir() and (reload_src / "Reload.xml").is_file():
        shutil.copytree(reload_src, reload_dst)
    elif any(b in _SOLVER_BODIES for b in bodies):
        emit("error", stage="prepare", message=f"reload missing after relax: {reload_src}")
        return 2
    else:
        emit("warning", stage="prepare", message="no Reload copied (display-only prepare)")

    solver_bodies = [b for b in bodies if b in _SOLVER_BODIES]
    display_bodies = [b for b in bodies if b in _DISPLAY_BODIES]
    particle_index = _copy_particle_vtps(work, prepared, solver_bodies if solver_bodies else ["glass"])
    # Display-only particles for coil / cooling pipes (STL sampling + coil field mapping)
    particles_dir = prepared / "particles"
    particles_dir.mkdir(parents=True, exist_ok=True)
    display_copied = []
    for role in display_bodies:
        try:
            stl = asset_path(case, ((case.get("assembly") or {}).get("roles") or {}).get(role))
            if not stl.is_file():
                emit("warning", stage="prepare", message=f"display body {role}: STL missing")
                continue
            out = particles_dir / f"Display_{role}.vtp"
            info = generate_display_body(stl, out, role=role, case=case)
            display_copied.append(info)
            emit("progress", stage="prepare", message=f"display particles {role}: n={info['n_points']}")
        except Exception as e:  # noqa: BLE001
            emit("warning", stage="prepare", message=f"display particles {role} failed: {e}")
    all_particles = list(particle_index.get("bodies") or []) + display_copied
    if not all_particles:
        emit(
            "warning",
            stage="prepare",
            message="relax finished but no VTP found under output/; GUI may not show particles",
        )

    meta = {
        "schema_version": "prepared-2026-11-21",
        "fingerprint": fp,
        "stirring_enabled": stir,
        "mechanics_mode": mechanics_mode(case) if stir else "none",
        "dp_m": dp,
        "melt_height_m": melt_h,
        "prepare_bodies": bodies,
        "solver_bodies": solver_bodies,
        "display_bodies": display_bodies,
        "relax_steps": relax_steps,
        "backend": backend_info["backend"],
        "device_selector": backend_info["selector"],
        "reload_dir": "reload",
        "particles_dir": "particles",
        "particles": all_particles,
        "source_binary": str(bin_path),
        "note": "Reload for solver; particles/ includes solver VTP + display-only coil/pipe samples. Coil fields are mapped metadata, not EM solve.",
    }
    (prepared / "prepared.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    (output_dir / "latest").write_text(fp + "\n", encoding="utf-8")
    emit(
        "end",
        stage="prepare",
        status="completed",
        fingerprint=fp,
        prepared=str(prepared),
        dp_m=dp,
        particles=all_particles,
    )
    return 0
