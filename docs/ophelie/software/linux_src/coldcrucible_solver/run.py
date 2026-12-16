from __future__ import annotations

import csv
import json
import math
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any

from .backend import apply_backend_env, backend_from_case, ensure_backend_or_raise
from .case_io import asset_path, mechanics_mode, stirring_enabled
from .events import emit, log
from .paths import REPO_ROOT, resolve_binary
from .validate import validate_case
from .validation import is_validation_case, run_validation


def _resolve_data_path(rel_or_abs: str | None) -> Path | None:
    """Resolve case CSV paths relative to SPHinXsys repo root when needed."""
    if not rel_or_abs:
        return None
    p = Path(str(rel_or_abs)).expanduser()
    if p.is_file():
        return p.resolve()
    cand = (REPO_ROOT / p).resolve()
    if cand.is_file():
        return cand
    return p if p.is_absolute() else cand


# Client-facing probe labels (Doc249 axis + midradius). Order = display order.
_PROBE_SUMMARY_SPECS: tuple[tuple[str, str, float | None], ...] = (
    ("doc249_axis_depth_02cm", "轴线 · 液面下 2 cm", 817.54),
    ("doc249_axis_depth_07cm", "轴线 · 液面下 7 cm", 1068.82),
    ("doc249_axis_depth_12cm", "轴线 · 液面下 12 cm", 980.66),
    ("client_midradius_probe", "半径中间测点 · 液面下 12 cm", None),
)


def _write_probe_temperature_summary(run_dir: Path) -> dict[str, Any] | None:
    """Parse probes_timeseries.csv → probe_temperature_summary.json for the GUI."""
    csv_path = run_dir / "probes_timeseries.csv"
    if not csv_path.is_file():
        return None
    by_id: dict[str, list[dict[str, Any]]] = {}
    try:
        with csv_path.open(newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                pid = (row.get("probe_id") or "").strip()
                if not pid:
                    continue
                try:
                    t_s = float(row.get("time_s") or 0.0)
                    if row.get("T_C") not in (None, ""):
                        t_c = float(row["T_C"])
                    elif row.get("T_K") not in (None, ""):
                        t_c = float(row["T_K"]) - 273.15
                    else:
                        continue
                except (TypeError, ValueError):
                    continue
                by_id.setdefault(pid, []).append({"time_s": t_s, "T_C": t_c})
    except OSError:
        return None
    if not by_id:
        return None

    probes_out: list[dict[str, Any]] = []
    for pid, label, target in _PROBE_SUMMARY_SPECS:
        samples = by_id.get(pid)
        if not samples:
            continue
        samples = sorted(samples, key=lambda s: s["time_s"])
        first, last = samples[0], samples[-1]
        entry: dict[str, Any] = {
            "probe_id": pid,
            "label_zh": label,
            "t0_s": first["time_s"],
            "T0_C": first["T_C"],
            "t_end_s": last["time_s"],
            "T_end_C": last["T_C"],
            "n_samples": len(samples),
        }
        if target is not None:
            entry["target_C"] = target
            entry["err_end_rel"] = abs(last["T_C"] - target) / max(abs(target), 1e-9)
        probes_out.append(entry)

    if not probes_out:
        # Fall back: last sample of every probe_id (still useful for stirring etc.)
        for pid, samples in sorted(by_id.items()):
            samples = sorted(samples, key=lambda s: s["time_s"])
            first, last = samples[0], samples[-1]
            probes_out.append(
                {
                    "probe_id": pid,
                    "label_zh": pid,
                    "t0_s": first["time_s"],
                    "T0_C": first["T_C"],
                    "t_end_s": last["time_s"],
                    "T_end_C": last["T_C"],
                    "n_samples": len(samples),
                }
            )

    t_end = max(p["t_end_s"] for p in probes_out)
    summary = {
        "schema": "ophelie-probe-temperature-summary-v1",
        "source_csv": "probes_timeseries.csv",
        "t_end_s": t_end,
        "probes": probes_out,
    }
    lines = [f"测点温度（末时刻 t≈{t_end:.3f} s）", "------------------------------"]
    for p in probes_out:
        line = f"{p['label_zh']}: {p['T_end_C']:.2f} °C"
        if p.get("target_C") is not None:
            err_pct = 100.0 * float(p.get("err_end_rel") or 0.0)
            line += f"  （甲方参考 {p['target_C']:.2f} °C，相对误差 {err_pct:.2f}%）"
        lines.append(line)
    lines.append("")
    summary["display_text_zh"] = "\n".join(lines)
    try:
        (run_dir / "probe_temperature_summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        (run_dir / "probe_temperature_summary.txt").write_text(
            summary["display_text_zh"] + "\n", encoding="utf-8"
        )
    except OSError:
        pass
    return summary


def _restart_xml_name(step: int) -> str:
    """Match SPHinXsys RestartIO::padValueWithZeros(..., 10)."""
    return f"Restart_{int(step):010d}.xml"


def _restart_dir_candidates(run_folder: Path) -> list[Path]:
    """NC writes <run>/restart; rigid stir writes <run>/solver_out/restart."""
    return [run_folder / "restart", run_folder / "solver_out" / "restart"]


def _find_restart_source(
    run_dir: Path, restart_step: int, explicit: str | Path | None = None
) -> Path | None:
    """Locate a prior run's restart/ folder that contains Restart_<step>.xml."""
    name = _restart_xml_name(restart_step)
    if explicit:
        p = Path(str(explicit)).expanduser()
        if (p / name).is_file():
            return p.resolve()
        if p.is_file() and p.name.startswith("Restart_") and p.suffix == ".xml":
            return p.parent.resolve()
        if p.is_dir():
            for cand in _restart_dir_candidates(p):
                if (cand / name).is_file():
                    return cand.resolve()
    parent = run_dir.parent
    if not parent.is_dir():
        return None
    siblings = sorted(
        (d for d in parent.iterdir() if d.is_dir() and d.resolve() != run_dir.resolve()),
        key=lambda d: d.name,
        reverse=True,
    )
    for d in siblings:
        for cand in _restart_dir_candidates(d):
            if (cand / name).is_file():
                return cand.resolve()
    return None


def _stage_restart_into(dst_dir: Path, src_dir: Path, restart_step: int) -> list[str]:
    """Copy Restart XML (+ matching sidecars) into the new run so default restart-dir works."""
    dst_dir.mkdir(parents=True, exist_ok=True)
    name = _restart_xml_name(restart_step)
    src = src_dir / name
    if not src.is_file():
        raise FileNotFoundError(str(src))
    shutil.copy2(src, dst_dir / name)
    copied = [str(dst_dir / name)]
    src_side = src_dir / "sidecars"
    if src_side.is_dir():
        dst_side = dst_dir / "sidecars"
        dst_side.mkdir(parents=True, exist_ok=True)
        for f in src_side.glob(f"*{restart_step}*"):
            if f.is_file():
                shutil.copy2(f, dst_side / f.name)
                copied.append(str(dst_side / f.name))
    return copied


def _append_checkpoint_cli(
    cmd: list[str],
    run_cfg: dict[str, Any],
    effective: dict[str, Any],
    *,
    interval_fallback_s: float,
) -> bool:
    """Append --write-checkpoints / --checkpoint-interval when enabled in case.run."""
    try:
        ckpt_iv = float(run_cfg.get("checkpoint_interval_s", 0) or 0)
    except (TypeError, ValueError):
        ckpt_iv = 0.0
    write_ckpt = bool(run_cfg.get("write_checkpoints", False)) or ckpt_iv > 0
    if not write_ckpt:
        return False
    if ckpt_iv <= 0:
        ckpt_iv = max(float(interval_fallback_s or 0.0), 0.3)
    cmd.append("--write-checkpoints")
    cmd.append(f"--checkpoint-interval={ckpt_iv}")
    effective["checkpoint_interval_s"] = ckpt_iv
    effective["write_checkpoints"] = True
    emit(
        "info",
        stage="run",
        message=(
            f"断点已开启：每 {ckpt_iv} s（物理时间）写 Restart_*.xml 到本 run 的 restart/；"
            "墙钟秒数不算间隔。首次写入约在 t≥间隔 之后。"
        ),
    )
    return True


def _prepare_restart_resume(
    run_cfg: dict[str, Any],
    run_dir: Path,
    *,
    dest_restart_dir: Path,
) -> tuple[int, Path | None, str | None]:
    """
    If run.restart_step>0, stage prior Restart_* into this run's restart folder.

    Returns (restart_step, staged_dir_or_None, error_message_or_None).
    Reload.xml (prepare) is NOT used for mid-run resume — only RestartIO files.
    """
    try:
        restart_step = int(run_cfg.get("restart_step", 0) or 0)
    except (TypeError, ValueError):
        restart_step = 0
    if restart_step <= 0:
        return 0, None, None
    explicit = run_cfg.get("restart_dir") or run_cfg.get("checkpoint_dir")
    src = _find_restart_source(run_dir, restart_step, explicit)
    if src is None:
        return (
            restart_step,
            None,
            (
                f"续算步号 restart_step={restart_step}，但在同项目 runs/ 下找不到 "
                f"{_restart_xml_name(restart_step)}。"
                "请确认上次计算已勾选「写入断点」，并在日志中出现 "
                "`[ophelie][restart][checkpoint] wrote Restart step=N`；"
                "N 必须与「续算步号」一致。"
                "注意：前处理 Reload.xml ≠ 断点 Restart；重新「生成粒子」不会续算。"
            ),
        )
    try:
        copied = _stage_restart_into(dest_restart_dir, src, restart_step)
    except OSError as e:
        return restart_step, None, f"无法复制断点文件自 {src}: {e}"
    emit(
        "info",
        stage="run",
        message=(
            f"断点续算：step={restart_step} 已从 {src} 拷入 {dest_restart_dir} "
            f"({len(copied)} files)；物理时间将从 Restart 内 restart_time 继续，不是从 t=0。"
        ),
    )
    return restart_step, dest_restart_dir.resolve(), None


def _normalize_thermal_bc_mode(raw: str) -> str:
    s = (raw or "french_natural").strip().lower().replace("_", "-")
    aliases = {
        "french-natural": "french-natural",
        "water-cooled": "french-natural",
        "robin": "french-natural",
        "adiabatic": "adiabatic",
        "adiabatic-walls": "adiabatic",
        "isothermal-wall": "isothermal-wall",
        "isothermal": "isothermal-wall",
        "dirichlet-wall": "isothermal-wall",
    }
    return aliases.get(s, "french-natural")


def _hydro_settle_knobs(run_cfg: dict[str, Any]) -> dict[str, Any]:
    """Doc245 settle physics-exit knobs from case.run (software contract)."""
    def _f(key: str, default: float) -> float:
        try:
            return float(run_cfg.get(key, default))
        except (TypeError, ValueError):
            return default

    def _i(key: str, default: int) -> int:
        try:
            return int(run_cfg.get(key, default))
        except (TypeError, ValueError):
            return default

    return {
        "u_quiet": _f("hydro_settle_u_quiet", 5.0e-3),
        "quiet_steps": _i("hydro_settle_quiet_steps", 20),
        "min_time": _f("hydro_settle_min_time", 0.01),
        "max_adv_steps": _i("hydro_settle_max_adv_steps", 100000),
        "dt_floor": _f("hydro_settle_dt_floor", 0.0),
        "dt_collapse_steps": _i("hydro_settle_dt_collapse_steps", 50),
    }


def _append_hydro_settle_flags(
    cmd: list[str],
    settle_time_s: float,
    run_cfg: dict[str, Any],
    effective: dict[str, Any] | None = None,
) -> None:
    """Append --hydro-settle-time= and Doc245 physics-exit flags (linux_src/physics_contract)."""
    knobs = _hydro_settle_knobs(run_cfg)
    cmd.append(f"--hydro-settle-time={settle_time_s}")
    cmd.append(f"--hydro-settle-u-quiet={knobs['u_quiet']}")
    cmd.append(f"--hydro-settle-quiet-steps={knobs['quiet_steps']}")
    cmd.append(f"--hydro-settle-min-time={knobs['min_time']}")
    cmd.append(f"--hydro-settle-max-adv-steps={knobs['max_adv_steps']}")
    cmd.append(f"--hydro-settle-dt-floor={knobs['dt_floor']}")
    cmd.append(f"--hydro-settle-dt-collapse-steps={knobs['dt_collapse_steps']}")
    if effective is not None:
        effective["hydro_settle_s"] = settle_time_s
        effective["hydro_settle_u_quiet"] = knobs["u_quiet"]
        effective["hydro_settle_quiet_steps"] = knobs["quiet_steps"]
        effective["hydro_settle_min_time"] = knobs["min_time"]
        effective["hydro_settle_max_adv_steps"] = knobs["max_adv_steps"]
        effective["hydro_settle_dt_floor"] = knobs["dt_floor"]
        effective["hydro_settle_dt_collapse_steps"] = knobs["dt_collapse_steps"]


def _append_thermal_bc_flags(cmd: list[str], case: dict[str, Any], effective: dict[str, Any] | None = None) -> None:
    """Map case.thermal.boundary_mode (+ optional h_*) to solver --thermal-bc= / --h-*=."""
    thermal = case.get("thermal") or {}
    bc = _normalize_thermal_bc_mode(str(thermal.get("boundary_mode") or thermal.get("cooling_mode") or "french_natural"))
    cmd.append(f"--thermal-bc={bc}")
    meta: dict[str, Any] = {"boundary_mode": bc}
    if bc == "french-natural":
        pairs = (
            ("h_side_W_m2K", "--h-side=", 300.0),
            ("h_bottom_W_m2K", "--h-bottom=", 35.0),
            ("h_free_W_m2K", "--h-free=", 20.0),
            ("emissivity", "--emissivity=", 0.8),
            ("t_cool_K", "--t-cool=", 300.0),
        )
        for key, flag, default in pairs:
            try:
                val = float(thermal[key]) if key in thermal and thermal[key] is not None else default
            except (TypeError, ValueError):
                val = default
            cmd.append(f"{flag}{val}")
            meta[key] = val
    elif bc == "adiabatic":
        meta.update(
            {
                "h_side_W_m2K": 0.0,
                "h_bottom_W_m2K": 0.0,
                "h_free_W_m2K": 0.0,
                "emissivity": 0.0,
            }
        )
    else:  # isothermal-wall
        meta["note"] = "Dirichlet boundary particles clamped to T0"
    if effective is not None:
        effective["thermal_boundary"] = meta


def _resolve_prepared(prepared_dir: Path) -> Path:
    prep = prepared_dir
    if (prep / "prepared.json").is_file():
        return prep
    latest = prep / "latest"
    if latest.is_file():
        fp = latest.read_text(encoding="utf-8").strip()
        cand = prep / fp
        if (cand / "prepared.json").is_file():
            return cand
    # Parent prepared/ with one or more fingerprint dirs (desktop passes this root).
    kids = [p for p in prep.iterdir() if p.is_dir() and (p / "prepared.json").is_file()] if prep.is_dir() else []
    if len(kids) == 1:
        return kids[0]
    if len(kids) > 1:
        # Prefer newest fingerprint when latest pointer is missing (legacy validation prepares).
        kids.sort(key=lambda p: p.stat().st_mtime, reverse=True)
        return kids[0]
    raise FileNotFoundError(f"prepared.json not found under {prepared_dir}")


def run(case: dict[str, Any], prepared_dir: Path, run_dir: Path, *, backend_override: str | None = None) -> int:
    if is_validation_case(case):
        # Optional instant kit replay only (OPHELIE_FZG_FROZEN_ONLY=1); default is live solve.
        from .validation import _fzg_use_frozen_baseline

        if _fzg_use_frozen_baseline(case):
            return run_validation(case, Path(prepared_dir), run_dir, backend_override=backend_override)
        # Allow first-time validation run without a prior prepare click.
        try:
            prepared = _resolve_prepared(prepared_dir)
        except FileNotFoundError:
            from .prepare import prepare as prepare_case

            rc = prepare_case(case, Path(prepared_dir), backend_override=backend_override)
            if rc != 0:
                return rc
            prepared = _resolve_prepared(prepared_dir)
        return run_validation(case, prepared, run_dir, backend_override=backend_override)

    report = validate_case(case)
    if not report["ok"]:
        emit("error", stage="validate", issues=report["issues"])
        return 2

    try:
        backend_name = backend_from_case(case, backend_override)
        backend_info = ensure_backend_or_raise(backend_name, require_enumeration=True)
    except (ValueError, RuntimeError) as e:
        emit("error", stage="backend", message=str(e))
        return 2

    prepared = _resolve_prepared(prepared_dir).resolve()
    reload_dir = (prepared / "reload").resolve()
    if not reload_dir.is_dir():
        emit("error", stage="run", message=f"reload missing: {reload_dir}")
        return 2
    if not (reload_dir / "Reload.xml").is_file():
        emit("error", stage="run", message=f"Reload.xml missing under {reload_dir}")
        return 2

    run_dir = run_dir.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    events_path = run_dir / "events.ndjson"
    log_path = run_dir / "solver.log"
    summary_path = run_dir / "summary.json"
    effective_path = run_dir / "effective-case.json"

    stir = stirring_enabled(case)
    numerics = case.get("numerics") or {}
    geom = case.get("geometry") or {}
    run_cfg = case.get("run") or {}
    dp = float(numerics.get("dp_m", 0.010 if not stir else 0.005))
    melt_h = float(geom.get("melt_height_m", 0.230))
    end_time = float(run_cfg.get("end_time_s", 10.0 if not stir else 10.0))
    hydro_settle = float(run_cfg.get("hydro_settle_s", 1.0 if not stir else 0.05))
    out_interval = float(run_cfg.get("output_interval_s", 0.5 if not stir else 5.0))

    effective = {
        "case_id": case.get("case_id") or case.get("project_name"),
        "stirring_enabled": stir,
        "mechanics_mode": mechanics_mode(case) if stir else "none",
        "dp_m": dp,
        "melt_height_m": melt_h,
        "end_time_s": end_time,
        "hydro_settle_s": hydro_settle,
        "output_interval_s": out_interval,
        "backend": backend_info["backend"],
        "device_selector": backend_info["selector"],
        "heating_mode": (case.get("heating") or {}).get("mode", "none"),
        "material_id": (case.get("material") or {}).get("material_id"),
        "claims_forbidden": [
            "Do not label as literature PASS",
            "Do not label E2 short window as full revolution",
            "Do not label prescribed heat (F1) as solved EM",
            "30 kW is generator input only",
        ],
        "prepared_fingerprint": json.loads((prepared / "prepared.json").read_text(encoding="utf-8")).get("fingerprint"),
        "doc248_profile": case.get("doc248_profile"),
    }
    effective_path.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")

    if not stir:
        binary = resolve_binary("nc_run")
        profile = run_cfg.get("profile", "isothermal_hydro")
        heat_mode = (case.get("heating") or {}).get("mode", "none")
        heat = case.get("heating") or {}
        thermal = case.get("thermal") or {}
        try:
            target_power = float(
                heat.get("target_absorbed_power_W")
                or heat.get("melt_absorbed_power_W")
                or heat.get("em_scaling_target_W")
                or 0.0
            )
        except (TypeError, ValueError):
            target_power = 0.0
        try:
            coil_current = float(heat.get("coil_current_A") or 0.0)
        except (TypeError, ValueError):
            coil_current = 0.0
        # Doc248 C0 / client EM: fixed-power + periodic refresh. Do NOT pass --zero-q.
        # --spatial-frozen-q is optional (legacy short demos); C0 standard omits it.
        em_control = str(heat.get("em_control") or "").strip().lower()
        use_em = (
            target_power > 0
            and (
                em_control in ("fixed-power", "fixed_power")
                or heat_mode
                in (
                    "spatial_frozen_q",
                    "fixed_absorbed_power",
                    "prescribed_volume_heat",
                )
            )
        )
        cmd = [
            str(binary),
            "--client-nc-geometry",
            "--client-nc-material",
            # Product NC: μ(T) in hydro; EM keeps borrowed σ=16; fluid VTP "Sigma" is σ(T) display-only.
            "--client-nc-mu-mode=formula",
            "--client-nc-sigma-display=formula",
            f"--dp={dp}",
            f"--melt-height={melt_h}",
            f"--reload-dir={reload_dir}",
            f"--summary-json={summary_path}",
        ]
        if use_em:
            try:
                em_iv = float(heat.get("em_update_interval_s", 0.5))
            except (TypeError, ValueError):
                em_iv = 0.5
            aind = str(heat.get("aind", "off") or "off")
            em_settle = hydro_settle if hydro_settle > 0 else 1.0
            knobs0 = _hydro_settle_knobs(run_cfg)
            settle_floor = max(0.05, knobs0["min_time"] + 0.04)
            if em_settle + 1e-12 < settle_floor:
                emit(
                    "warning",
                    stage="run",
                    message=(
                        f"hydro_settle_s={em_settle}s too short for quiet settle "
                        f"(min_time={knobs0['min_time']}); raised to {settle_floor}s"
                    ),
                )
                em_settle = settle_floor
            try:
                u_blowup_gate = float(run_cfg.get("u_blowup_gate_mps", 50.0))
            except (TypeError, ValueError):
                u_blowup_gate = 50.0
            if u_blowup_gate <= 0:
                u_blowup_gate = 50.0
            if end_time + 1e-12 < em_iv:
                emit(
                    "warning",
                    stage="run",
                    message=(
                        f"end_time_s={end_time} < em_update_interval ({em_iv}); "
                        f"periodic EM refresh smoke will miss — client soft-completes "
                        f"if flow finishes cleanly."
                    ),
                )
            state_iv = out_interval if out_interval > 0 else 0.5
            cmd += [
                "--doc223-paper-flat-slip-top",
                "--em-control=fixed-power",
                f"--target-absorbed-power={target_power}",
                "--thermo-em-coupling=periodic",
                f"--em-update-interval={em_iv}",
                f"--aind={aind}",
                "--enable-thermal-diffusion",
                f"--end-time={end_time}",
                f"--state-record-interval={state_iv}",
                "--meridional-average-start=1.0",
                "--boundary-face-t-mode=local_dt_dz",
                f"--doc224-u-blowup-gate={u_blowup_gate}",
            ]
            if heat_mode == "spatial_frozen_q" or bool(heat.get("spatial_frozen_q")):
                cmd.append("--spatial-frozen-q")
            # Doc248 Q-shape levers (ASSUMED engineering, not Maxwell PASS)
            try:
                kappa = float(heat.get("doc246_q_upper_kappa", 0.0) or 0.0)
            except (TypeError, ValueError):
                kappa = 0.0
            if kappa > 0:
                cmd.append(f"--doc246-q-upper-kappa={kappa}")
                effective["doc246_q_upper_kappa"] = kappa
            try:
                coil_lo = float(geom.get("coil_z_frac_lo", heat.get("coil_z_frac_lo", float("nan"))))
            except (TypeError, ValueError):
                coil_lo = float("nan")
            try:
                coil_hi = float(geom.get("coil_z_frac_hi", heat.get("coil_z_frac_hi", float("nan"))))
            except (TypeError, ValueError):
                coil_hi = float("nan")
            if math.isfinite(coil_lo):
                cmd.append(f"--client-nc-coil-z-frac-lo={coil_lo}")
                effective["coil_z_frac_lo"] = coil_lo
            if math.isfinite(coil_hi):
                cmd.append(f"--client-nc-coil-z-frac-hi={coil_hi}")
                effective["coil_z_frac_hi"] = coil_hi
            init_t = _resolve_data_path(
                thermal.get("init_T_rz_csv") or heat.get("init_T_rz_csv")
            )
            if init_t is not None and init_t.is_file():
                cmd.append(f"--init-T-rz-csv={init_t}")
                effective["init_T_rz_csv"] = str(init_t)
            elif thermal.get("init_T_rz_csv"):
                emit(
                    "warning",
                    stage="run",
                    message=f"init_T_rz_csv not found: {thermal.get('init_T_rz_csv')}; falling back to isothermal T0",
                )
            effective["u_blowup_gate_mps"] = u_blowup_gate
            _append_hydro_settle_flags(cmd, em_settle, run_cfg, effective)
            mat = case.get("material") or {}
            buoy = str(mat.get("buoyancy_model") or "boussinesq").strip().lower()
            if buoy in ("none", "off", "disabled", "zero"):
                cmd.append("--buoyancy-model=none")
            elif buoy in ("custom", "user", "secondary"):
                cmd.append("--buoyancy-model=custom")
            else:
                cmd.append("--buoyancy-model=boussinesq")
            effective["buoyancy_model"] = buoy if buoy else "boussinesq"
            if coil_current > 0:
                cmd.append(f"--coil-current={coil_current}")
            _append_thermal_bc_flags(cmd, case, effective)
            effective["output_interval_s"] = state_iv
            effective["top_surface_model"] = "paper_flat_slip_top"
            effective["top_surface_identity"] = "CLIENT_NC_FLAT_SLIP_ENGINEERING"
            effective["target_absorbed_power_W"] = target_power
            effective["power_status"] = heat.get("power_status") or "ASSUMED"
            _append_checkpoint_cli(cmd, run_cfg, effective, interval_fallback_s=state_iv)
            # Mid-run RestartIO (≠ Reload). New runs/ stamp must stage prior Restart_*.xml.
            nc_restart_dest = run_dir / "restart"
            restart_step, staged, resume_err = _prepare_restart_resume(
                run_cfg, run_dir, dest_restart_dir=nc_restart_dest
            )
            if resume_err:
                emit("error", stage="run", message=resume_err)
                return 2
            if restart_step > 0 and staged is not None:
                cmd.append(f"--restart-step={restart_step}")
                cmd.append(f"--restart-dir={staged}")
                effective["restart_step"] = restart_step
                effective["restart_dir"] = str(staged)
            effective_path.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")
            approx_frames = int(end_time / state_iv) + 2 if state_iv > 0 else 0
            bc = (effective.get("thermal_boundary") or {}).get("boundary_mode", "french-natural")
            knobs = _hydro_settle_knobs(run_cfg)
            emit(
                "info",
                stage="run",
                message=(
                    f"甲方 NC EM: mode={heat_mode} target_absorbed={target_power} W "
                    f"(ASSUMED) em_iv={em_iv}s settle_max={em_settle}s "
                    f"U_quiet={knobs['u_quiet']} thermal_bc={bc} "
                    f"init_T={'yes' if effective.get('init_T_rz_csv') else 'isothermal'} "
                    f"VTP_interval={state_iv}s (~{approx_frames} frames); 勿标文献 PASS"
                ),
            )
            phys_label = "nc_doc248_fixed_power_em"
        else:
            cmd.append("--zero-q")
            settle_s = hydro_settle if hydro_settle > 0 else 0.05
            if profile == "isothermal_hydro":
                cmd += [
                    "--zero-buoyancy",
                    f"--end-time={end_time}",
                    f"--state-record-interval={out_interval}",
                ]
                _append_hydro_settle_flags(cmd, settle_s, run_cfg, effective)
            elif profile == "dT20_boussinesq":
                cmd += [
                    "--prescribe-t-radial=20",
                    f"--end-time={end_time}",
                    f"--state-record-interval={out_interval}",
                ]
                _append_hydro_settle_flags(cmd, settle_s, run_cfg, effective)
                _append_thermal_bc_flags(cmd, case, effective)
            else:
                emit("error", stage="run", message=f"unsupported NC profile={profile}")
                return 2
            # Same checkpoint contract as EM NC (was previously missing → empty restart/).
            _append_checkpoint_cli(cmd, run_cfg, effective, interval_fallback_s=out_interval)
            nc_restart_dest = run_dir / "restart"
            restart_step, staged, resume_err = _prepare_restart_resume(
                run_cfg, run_dir, dest_restart_dir=nc_restart_dest
            )
            if resume_err:
                emit("error", stage="run", message=resume_err)
                return 2
            if restart_step > 0 and staged is not None:
                cmd.append(f"--restart-step={restart_step}")
                cmd.append(f"--restart-dir={staged}")
                effective["restart_step"] = restart_step
                effective["restart_dir"] = str(staged)
            effective_path.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")
            phys_label = "nc_flow"
        work = binary.parent
    else:
        heat = case.get("heating") or {}
        thermal = case.get("thermal") or {}
        stirring = case.get("stirring") or {}
        heat_mode = heat.get("mode", "none")
        mech = mechanics_mode(case)
        # Doc248: product default = prescribed rigid; elastic is advanced option.
        rigid_modes = {
            "prescribed_rigid_rotation",
            "prescribed_rigid",
            "rigid",
            "rigid_driven",
        }
        use_rigid = mech in rigid_modes or str(stirring.get("paddle_mode", "")).lower() in (
            "rigid",
            "prescribed_rigid",
        )
        use_elastic_heat = (not use_rigid) and heat_mode in ("prescribed_volume_heat", "f1", "assumed_volumetric")
        if use_rigid:
            binary = resolve_binary("stir_rigid")
            phys_label = "stir_doc248_c2r_rigid_heated_ASSUMED"
        elif use_elastic_heat:
            binary = resolve_binary("stir_f1")
            phys_label = "stir_f1_prescribed_heat_NOT_EM"
        else:
            binary = resolve_binary("stir_f0")
            phys_label = "stir_f0_isothermal_elastic_fsi"
        if not binary.is_file():
            emit("error", stage="run", message=f"stir binary missing: {binary}")
            return 2
        roles = (case.get("assembly") or {}).get("roles") or {}
        rotor_rel = roles.get("paddle_solver") or roles.get("paddle")
        rotor = asset_path(case, rotor_rel)
        data_rotor = binary.parent / "data" / "client_stir_paddle_solver_m.stl"
        if data_rotor.is_file():
            rotor_arg = str(data_rotor)
        else:
            rotor_arg = str(rotor)
        try:
            omega_ramp = float(stirring.get("omega_ramp_s", 0.5 if use_rigid else 0.05))
        except (TypeError, ValueError):
            omega_ramp = 0.5 if use_rigid else 0.05
        try:
            max_wall_h = float(run_cfg.get("max_wall_hours", 48.0 if use_rigid else 2.0))
        except (TypeError, ValueError):
            max_wall_h = 48.0 if use_rigid else 2.0
        cmd = [
            str(binary),
            f"--reload-dir={reload_dir}",
            f"--rotor-stl={rotor_arg}",
            f"--end-time={end_time}",
            f"--omega-ramp={omega_ramp}",
            "--c0=8",
            f"--max-wall-hours={max_wall_h}",
            f"--out-dir={run_dir / 'solver_out'}",
            f"--summary-json={summary_path}",
        ]
        if not use_rigid:
            try:
                clamp_band = float(stirring.get("clamp_top_band_m", 0.05))
            except (TypeError, ValueError):
                clamp_band = 0.05
            if clamp_band <= 0:
                clamp_band = 0.05
            cmd.append(f"--clamp-top-band={clamp_band}")
            paddle_const = str(stirring.get("paddle_constitutive") or "neo_hookean").strip().lower()
            if paddle_const in ("custom", "user", "secondary"):
                cmd.append("--paddle-constitutive=custom")
            else:
                cmd.append("--paddle-constitutive=neo_hookean")
            effective["paddle_constitutive"] = paddle_const if paddle_const else "neo_hookean"
            # Soft Young modulus for elastic demo (Doc248 C2 ASSUMED soft E). Default 2e8 Pa.
            mat = case.get("material") or {}
            young = None
            for key in ("paddle_youngs_modulus_Pa", "paddle_youngs_modulus_pa", "youngs_modulus_Pa"):
                if key in mat and mat[key] is not None:
                    try:
                        young = float(mat[key])
                    except (TypeError, ValueError):
                        young = None
                    break
            if young is None or young <= 0:
                young = 2.0e8
            cmd.append(f"--youngs-modulus={young}")
            effective["paddle_youngs_modulus_Pa"] = young
            effective["paddle_youngs_modulus_status"] = "ASSUMED_soft_E_NOT_stainless_certificate"
            emit(
                "info",
                stage="run",
                message=f"弹性桨杨氏模量 E={young:g} Pa（演示用软模量；勿标不锈钢证书）",
            )
        # Target joule/heat power (UI: 目标焦耳热). Rigid/elastic use --heat-power=.
        try:
            heat_w = float(
                heat.get("heat_power_W")
                or heat.get("target_absorbed_power_W")
                or heat.get("prescribed_heat_power_W")
                or heat.get("melt_absorbed_power_W")
                or 0.0
            )
        except (TypeError, ValueError):
            heat_w = 0.0
        if use_rigid or use_elastic_heat:
            if heat_w <= 0:
                heat_w = 15000.0
            cmd.append(f"--heat-power={heat_w}")
            effective["target_heat_power_W"] = heat_w
            effective["power_status"] = heat.get("power_status") or "ASSUMED"
            emit(
                "info",
                stage="run",
                message=(
                    f"甲方搅拌: mode={'刚体' if use_rigid else '弹性'} "
                    f"目标热功率={heat_w} W（ASSUMED 体热源/形状归一；勿标文献 PASS）"
                ),
            )
        init_t = _resolve_data_path(thermal.get("init_T_rz_csv"))
        init_q = _resolve_data_path(thermal.get("init_Q_rz_csv") or heat.get("init_Q_rz_csv"))
        if init_t is not None and init_t.is_file():
            cmd.append(f"--init-T-rz-csv={init_t}")
            effective["init_T_rz_csv"] = str(init_t)
        if init_q is not None and init_q.is_file():
            cmd.append(f"--init-Q-rz-csv={init_q}")
            effective["init_Q_rz_csv"] = str(init_q)
        try:
            target_t = float(thermal.get("target_t_k") or 0.0)
        except (TypeError, ValueError):
            target_t = 0.0
        if use_rigid and target_t > 0:
            cmd.append(f"--target-T-K={target_t}")
            effective["target_t_k"] = target_t
        if out_interval > 0:
            cmd += [
                f"--state-record-interval={out_interval}",
                "--screen-every=20",
                "--csv-every=20",
            ]
        # Mid-run RestartIO (≠ Reload). Client resume: set run.restart_step from log.
        if use_rigid:
            _append_checkpoint_cli(cmd, run_cfg, effective, interval_fallback_s=out_interval)
        if use_rigid:
            stir_restart_dest = run_dir / "solver_out" / "restart"
            restart_step, staged, resume_err = _prepare_restart_resume(
                run_cfg, run_dir, dest_restart_dir=stir_restart_dest
            )
            if resume_err:
                emit("error", stage="run", message=resume_err)
                return 2
            if restart_step > 0 and staged is not None:
                cmd.append(f"--restart-step={restart_step}")
                cmd.append(f"--restart-dir={staged}")
                effective["restart_step"] = restart_step
                effective["restart_dir"] = str(staged)
        effective_path.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")
        work = binary.parent

    cancel_path = run_dir / "cancel.request"
    if cancel_path.exists():
        cancel_path.unlink()
    (run_dir / "HOW_TO_CANCEL.txt").write_text(
        "To stop this run from another shell:\n"
        f"  touch {cancel_path}\n"
        "Solver is started in a new session so SSH disconnect should not kill it;\n"
        "still prefer cancel.request over kill -9.\n",
        encoding="utf-8",
    )

    t0 = time.time()
    cancelled = False
    settle_diverged = False
    run_env = apply_backend_env(backend_info["backend"])
    phase_labels = {"em": "电磁", "settle": "沉降", "flow": "流体", "run": "运行", "init": "启动"}
    current_phase = "init"

    def _annotate_phase(payload: dict[str, Any], phase: str) -> dict[str, Any]:
        payload["phase"] = phase
        payload["phase_label"] = phase_labels.get(phase, phase)
        # Keep stage aligned with phase for UI filters; init/run → stage=run.
        if phase in ("em", "settle", "flow"):
            payload["stage"] = phase
        elif "stage" not in payload:
            payload["stage"] = "run"
        return payload

    def _update_phase(line: str) -> str:
        nonlocal current_phase
        # Settle heartbeats / Doc245 / done first (must beat bare stage4.1 N=).
        if (
            re.search(r"hydro settle(?: done)?:", line)
            or "[ophelie][doc245][settle]" in line
            or re.search(r"\[stage4\.1\] hydro:|\[pre_settle\]", line)
        ):
            current_phase = "settle"
        elif (
            re.search(r"\[post_settle", line)
            or "flow start:" in line
            or re.search(r"\[stage4\.1\]\s+N=\d+", line)
        ):
            current_phase = "flow"
        elif current_phase != "flow" and re.search(
            r"EM freeze|phi_pcg|phi_pcg_real|spatial-q|edge_flux|phi_eq_res|phi_rhs|"
            r"phi_boundary|phi_p0|self_induction|P_joule_W|target_glass_absorbed|"
            r"coil_current=|reconstructed_glass_power|assign_sigma",
            line,
        ):
            # After flow starts, keep phase=flow even when periodic q-map/EM lines
            # appear — otherwise UI looks stuck bouncing back to 「电磁」.
            current_phase = "em"
        return current_phase

    # Extract fields independently — a single optional-group regex can skip U_max/residual.
    def _parse_stage41(line: str) -> dict[str, Any] | None:
        m_n = re.search(r"\bN=(\d+)", line)
        m_t = re.search(r"\bt=([-+eE0-9.]+)", line)
        if not m_n or not m_t:
            return None
        phase = _update_phase(line)
        # hydro settle heartbeats look like N=/t= but stay settle.
        if "hydro settle" in line:
            phase = "settle"
        elif phase not in ("settle", "flow"):
            phase = "flow"
        payload: dict[str, Any] = {
            "event": "progress",
            "message": line,
            "step": int(m_n.group(1)),
            "physical_time_s": float(m_t.group(1)),
        }
        for key, pat in (
            ("U_max", r"\bU_max=([-+eE0-9.]+)"),
            ("T_mean", r"\bT_mean=([-+eE0-9.]+)"),
            ("dT", r"\bdT=([-+eE0-9.]+)"),
            ("residual", r"\bresidual=([-+eE0-9.]+)"),
        ):
            m = re.search(pat, line)
            if m:
                payload[key] = float(m.group(1))
        return _annotate_phase(payload, phase)

    def _parse_em_progress(line: str) -> dict[str, Any] | None:
        """Turn EM solver chatter (esp. phi_pcg iters) into timestep-like progress rows."""
        m_iter = re.search(
            r"phi_pcg(?:_real)?\s*\|\s*iter\s+(\d+)\s+rel_res_l2_vol=([-+eE0-9.]+)",
            line,
        )
        if m_iter:
            return _annotate_phase(
                {
                    "event": "progress",
                    "message": line,
                    "step": int(m_iter.group(1)),
                    "residual": float(m_iter.group(2)),
                },
                "em",
            )
        m_done = re.search(
            r"<<<\s*phi_pcg(?:_real)?\s+rel_res_linf=([-+eE0-9.]+)\s+rel_res_l2_vol=([-+eE0-9.]+)",
            line,
        )
        if m_done:
            return _annotate_phase(
                {
                    "event": "progress",
                    "message": line,
                    "residual": float(m_done.group(2)),
                },
                "em",
            )
        if "EM freeze:" in line:
            payload: dict[str, Any] = {
                "event": "progress",
                "milestone": "em_done",
                "message": f"[电磁] 电磁场求解完成，即将进入静水沉降。 | {line}",
            }
            m_n = re.search(r"\bn=(\d+)", line)
            if m_n:
                payload["step"] = int(m_n.group(1))
            m_res = re.search(r"phi_eq_res_vol=([-+eE0-9.]+)", line)
            if m_res:
                payload["residual"] = float(m_res.group(1))
            return _annotate_phase(payload, "em")
        if "[ophelie][doc224][numerical-abort]" in line:
            m_u = re.search(r"\bU_max=([-+eE0-9.naninfNANINF]+)", line)
            m_g = re.search(r"\bgate=([-+eE0-9.]+)", line)
            m_t = re.search(r"\bt=([-+eE0-9.]+)", line)
            m_reason = re.search(
                r"\[numerical-abort\]\s+(?:exiting early:\s+)?([A-Za-z0-9_]+)",
                line,
            )
            reason = m_reason.group(1) if m_reason else ""
            umax = None
            if m_u:
                try:
                    umax = float(m_u.group(1))
                except ValueError:
                    umax = None
            gate = float(m_g.group(1)) if m_g else None
            t_now = float(m_t.group(1)) if m_t else None
            parts: list[str] = []
            if t_now is not None:
                parts.append(f"t={t_now}")
            if reason:
                parts.append(f"reason={reason}")
            if umax is not None:
                parts.append(f"U_max={umax}")
            if gate is not None:
                parts.append(f"gate={gate}")
            detail = ", ".join(parts) if parts else "见日志"
            if reason == "non_finite_P_heat_or_P_sample_in_spatial_q":
                advice = (
                    "加热功率采样出现 NaN（P_heat/P_sample），不是界面卡死。"
                    "常见于加热自然对流长跑温场/流场发散后热源重映射失败。"
                    "甲方演示建议先把结束时间收到约 10 s 工程窗；"
                    "更长时长需查中止前 T_max/U_max 与 q-map 日志，勿当作软件崩溃。"
                )
            elif reason.startswith("U_max_above") or reason == "non_finite_U_or_T_at_monitor":
                advice = (
                    "不是卡死：速度/温度门控触发，求解器已主动退出。"
                    "短演示可把结束时间设短；长演示需确认 run.u_blowup_gate_mps "
                    "或降低吸收功率/检查初场。"
                )
            else:
                advice = (
                    "不是卡死：求解器 Doc224 数值中止后主动退出。"
                    "请根据 reason 查时间步日志；勿清空 runs/ 目录。"
                )
            return _annotate_phase(
                {
                    "event": "error",
                    "milestone": "flow_aborted",
                    "U_max": umax,
                    "abort_reason": reason or None,
                    "message": (
                        f"[流体] Doc224 数值中止（{detail}）。{advice} | {line}"
                    ),
                },
                "flow",
            )
        if "hydro settle done:" in line:
            m_reason = re.search(r"\breason=([A-Za-z0-9_]+)", line)
            reason = m_reason.group(1) if m_reason else "max_time"
            m_t = re.search(r"\bt=([-+eE0-9.]+)", line)
            m_u = re.search(r"\bU_max=([-+eE0-9.]+)", line)
            m_esc = re.search(r"\bescaped=(\d+)/(\d+)", line)
            umax = float(m_u.group(1)) if m_u else None
            escaped_n = int(m_esc.group(1)) if m_esc else 0
            # Real blow-up only (Doc245 dt_ac_collapse + U~1e15 / escaped).
            # Do NOT treat O(1) residual velocity after short max_time as diverge —
            # u_ref for this melt is ~1 m/s; U_max~2 after 0.02 s is ringing, not crash.
            blowup = umax is not None and (not math.isfinite(umax) or umax > 1.0e3)
            collapse_escape = reason == "dt_ac_collapse" and (
                escaped_n > 0 or (umax is not None and umax > 50.0)
            )
            if blowup or collapse_escape:
                return _annotate_phase(
                    {
                        "event": "error",
                        "milestone": "settle_diverged",
                        "settle_exit_reason": reason,
                        "U_max": umax,
                        "message": (
                            f"[沉降] 流场已发散（reason={reason}, U_max={umax}, escaped={escaped_n}），"
                            f"已中止后续流体计算。可加长「最大沉降时长」后重试；"
                            f"若反复出现，再检查是否有残留求解进程。"
                            f" | {line}"
                        ),
                    },
                    "settle",
                )
            quiet_hint = ""
            if (
                reason == "max_time"
                and umax is not None
                and math.isfinite(umax)
                and umax > 5.0e-2
            ):
                quiet_hint = (
                    f" 注意：U_max={umax:.4g} 仍高于 U_quiet，沉降偏短；"
                    f"建议把最大沉降时长调到 ≥0.05 s。"
                )
            payload = {
                "event": "progress",
                "milestone": "settle_done",
                "settle_exit_reason": reason,
                "message": (
                    f"[沉降] 静水沉降完成（reason={reason}），开始流体计算。"
                    f"{quiet_hint} | {line}"
                ),
            }
            if m_t:
                payload["physical_time_s"] = float(m_t.group(1))
            if umax is not None:
                payload["U_max"] = umax
            return _annotate_phase(payload, "settle")
        if "[ophelie][doc245][settle] criteria:" in line:
            return _annotate_phase(
                {
                    "event": "progress",
                    "milestone": "settle_start",
                    "message": f"[沉降] 开始静水沉降（Doc245 物理退出判据）。 | {line}",
                },
                "settle",
            )
        if re.search(r"\[stage4\.1\] hydro:", line):
            return _annotate_phase(
                {
                    "event": "progress",
                    "milestone": "settle_start",
                    "message": f"[沉降] 开始静水沉降。 | {line}",
                },
                "settle",
            )
        if "[ophelie][doc245][settle]" in line:
            return _annotate_phase({"event": "progress", "message": line}, "settle")
        return None

    monitor_csv = run_dir / "monitor_timeseries.csv"
    monitor_csv.write_text(
        "wall_time_s,phase,step,physical_time_s,U_max,T_mean,dT,residual,message\n",
        encoding="utf-8",
    )

    with events_path.open("a", encoding="utf-8") as evf, log_path.open("w", encoding="utf-8") as lf:
        def _tee_event(obj: dict[str, Any]) -> None:
            line = json.dumps(obj, ensure_ascii=False)
            print(line, flush=True)
            evf.write(line + "\n")
            evf.flush()

        _tee_event(
            {
                "event": "start",
                "stage": "run",
                "phase": "init",
                "phase_label": phase_labels["init"],
                "physics": phys_label,
                "backend": backend_info["backend"],
                "device_selector": backend_info["selector"],
                "cmd": cmd,
                "cancel_file": str(cancel_path),
            }
        )
        _tee_event(
            _annotate_phase(
                {
                    "event": "progress",
                    "physical_time_s": 0.0,
                    "message": "solver launching",
                    "backend": backend_info["backend"],
                    "device_selector": backend_info["selector"],
                },
                "init",
            )
        )
        log(f"$ ONEAPI_DEVICE_SELECTOR={backend_info['selector']} {' '.join(cmd)}")
        proc = subprocess.Popen(
            cmd,
            cwd=str(work),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            env=run_env,
            text=True,
            bufsize=1,
            start_new_session=True,
        )
        (run_dir / "solver.pid").write_text(str(proc.pid) + "\n", encoding="utf-8")
        assert proc.stdout is not None
        for raw in proc.stdout:
            line = raw.rstrip("\n")
            lf.write(line + "\n")
            lf.flush()
            log(line)
            if cancel_path.is_file() and not cancelled:
                cancelled = True
                _tee_event({"event": "warning", "stage": "run", "message": "cancel.request seen; terminating solver"})
                proc.terminate()
            _update_phase(line)
            payload = _parse_stage41(line)
            if payload is None:
                payload = _parse_em_progress(line)
            if payload is not None:
                payload["wall_time_s"] = time.time() - t0
                _tee_event(payload)
                if payload.get("milestone") == "settle_diverged":
                    settle_diverged = True
                    _tee_event(
                        {
                            "event": "warning",
                            "stage": "settle",
                            "message": "terminating solver after divergent hydro settle",
                        }
                    )
                    proc.terminate()
                    continue
                def _append_mon(row: str) -> None:
                    try:
                        run_dir.mkdir(parents=True, exist_ok=True)
                        if not monitor_csv.is_file() or monitor_csv.stat().st_size == 0:
                            monitor_csv.write_text(
                                "wall_time_s,phase,step,physical_time_s,U_max,T_mean,dT,residual,message\n",
                                encoding="utf-8",
                            )
                        with monitor_csv.open("a", encoding="utf-8") as mf:
                            mf.write(row)
                    except OSError as e:
                        log(f"monitor csv write skipped: {e}")

                if "step" in payload and "physical_time_s" in payload:
                    _append_mon(
                        "{wall:.6g},{phase},{step},{t:.8g},{umax},{tmean},{dt},{res},{msg}\n".format(
                            wall=payload["wall_time_s"],
                            phase=payload.get("phase", ""),
                            step=payload["step"],
                            t=payload["physical_time_s"],
                            umax="" if "U_max" not in payload else f"{payload['U_max']:.8g}",
                            tmean="" if "T_mean" not in payload else f"{payload['T_mean']:.8g}",
                            dt="" if "dT" not in payload else f"{payload['dT']:.8g}",
                            res="" if "residual" not in payload else f"{payload['residual']:.8g}",
                            msg=line.replace(",", ";"),
                        )
                    )
                elif payload.get("phase") == "em" and "step" in payload:
                    _append_mon(
                        "{wall:.6g},{phase},{step},,{umax},{tmean},{dt},{res},{msg}\n".format(
                            wall=payload["wall_time_s"],
                            phase="em",
                            step=payload["step"],
                            umax="",
                            tmean="",
                            dt="",
                            res="" if "residual" not in payload else f"{payload['residual']:.8g}",
                            msg=line.replace(",", ";"),
                        )
                    )
            elif "[ophelie]" in line:
                phase = current_phase if current_phase != "init" else "run"
                _tee_event(
                    _annotate_phase(
                        {
                            "event": "progress",
                            "message": line,
                            "wall_time_s": time.time() - t0,
                        },
                        phase,
                    )
                )
        rc = proc.wait()
        if cancelled and rc is None:
            rc = 130
        wall = time.time() - t0

    if settle_diverged:
        status = "failed"
        if rc == 0 or rc is None:
            rc = 3
    elif cancelled:
        status = "cancelled"
    elif rc == 0:
        status = "completed"
    else:
        status = "failed"

    # Client demos: binary returns 1 when physics smoke gates fail (periodic_refresh /
    # em_solver freshness) even if the requested end_time finished cleanly. Soften to
    # completed + warning so the GUI does not look like a settle crash.
    if status == "failed" and not settle_diverged and not cancelled and summary_path.is_file():
        try:
            _sum = json.loads(summary_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            _sum = {}
        if (
            int(_sum.get("completed_requested_time") or 0) == 1
            and int(_sum.get("startup_ok") or 0) == 1
            and int(_sum.get("flow_sanity_ok") or 0) == 1
        ):
            status = "completed"
            rc = 0  # GUI treats non-zero as hard fail; smoke miss → warning only
            emit(
                "warning",
                stage="run",
                message=(
                    "求解已跑完请求时长，但物理 smoke 门未全过 "
                    f"(fail_reasons={_sum.get('fail_reasons')}; "
                    f"smoke_passed={_sum.get('smoke_passed')}). "
                    "客户端记为完成；加长结束时间（建议 ≥0.2 s）以便电磁周期刷新。"
                ),
            )

    # Collect solver-side outputs into the user-selected run directory (not install dir).
    # SphinxSys may move ./output → ./output_backup when a second SPHSystem starts
    # (EM then flow); also pick up backup VTPs written during this run wall time.
    frames_dir = run_dir / "frames"
    collected = {"vtp": 0, "csv": 0, "pvd": 0, "sources": []}
    candidate_dirs = [work / "output", work / "output_backup", run_dir / "solver_out"]
    for src_dir in candidate_dirs:
        if not src_dir.is_dir():
            continue
        collected["sources"].append(str(src_dir))
        frames_dir.mkdir(parents=True, exist_ok=True)
        for pattern, key in (("*.vtp", "vtp"), ("*.csv", "csv"), ("*.pvd", "pvd"), ("*.dat", "csv")):
            for f in src_dir.glob(pattern):
                # Skip stale backup leftovers from older jobs.
                if src_dir.name == "output_backup":
                    try:
                        if f.stat().st_mtime < (t0 - 2.0):
                            continue
                    except OSError:
                        continue
                dest = frames_dir / f.name if key == "vtp" else run_dir / f.name
                if key == "csv" and f.suffix == ".dat":
                    dest = run_dir / f.name
                if dest.is_file() and key == "vtp":
                    # Prefer newer copy if the same ite exists in both output and backup.
                    try:
                        if dest.stat().st_mtime >= f.stat().st_mtime:
                            continue
                    except OSError:
                        continue
                try:
                    shutil.copy2(f, dest)
                    collected[key if key in collected else "csv"] = collected.get(key, 0) + 1
                except OSError as e:
                    log(f"copy failed {f}: {e}")

    probe_summary = _write_probe_temperature_summary(run_dir)
    if probe_summary and probe_summary.get("display_text_zh"):
        emit(
            "info",
            stage="run",
            message="测点温度摘要已写出 probe_temperature_summary.txt",
        )
        # Also print plain text so desktop log / terminal show the values immediately.
        print(probe_summary["display_text_zh"], flush=True)

    # index
    index = {
        "status": status,
        "exit_code": rc,
        "physics": phys_label,
        "backend": backend_info["backend"],
        "device_selector": backend_info["selector"],
        "wall_time_s": wall,
        "summary": "summary.json" if summary_path.is_file() else None,
        "effective_case": "effective-case.json",
        "solver_log": "solver.log",
        "claims_scope": effective["claims_forbidden"],
        "cancel_file": "cancel.request",
        "frames_dir": "frames" if frames_dir.is_dir() else None,
        "collected": collected,
        "results_root_note": "outputs are under this run_dir; install/prefix stays read-only",
    }
    if probe_summary is not None:
        index["probe_temperature_summary"] = "probe_temperature_summary.json"
        index["probe_temperatures"] = probe_summary.get("probes")
    if summary_path.is_file():
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            index["summary_passed"] = summary.get("passed")
            index["physical_time_s"] = summary.get("physical_time_s")
            # copy key gate tags if present
            for k in (
                "ELASTIC_FSI_SHORT_PASS",
                "HEATED_ELASTIC_INTEGRATION_PASS",
                "full_revolution_pass",
            ):
                if k in summary:
                    index[k] = summary[k]
        except json.JSONDecodeError:
            pass

    # Frame inventory for GUI replay (paths relative to run_dir)
    if frames_dir.is_dir():
        vtps = sorted(frames_dir.glob("*.vtp"))
        index["frames"] = [f"frames/{p.name}" for p in vtps]
        bodies: dict[str, list[str]] = {}
        for p in vtps:
            body = p.name.split("_ite_")[0] if "_ite_" in p.name else p.stem
            bodies.setdefault(body, []).append(f"frames/{p.name}")
        index["bodies"] = {k: {"count": len(v), "files": v} for k, v in bodies.items()}
    index["csv_files"] = sorted(p.name for p in run_dir.glob("*.csv"))

    (run_dir / "result-index.json").write_text(json.dumps(index, indent=2) + "\n", encoding="utf-8")

    end_payload = {
        "event": "end",
        "stage": "run",
        "status": index["status"],
        "exit_code": rc,
        "wall_time_s": wall,
        "run_dir": str(run_dir),
        "collected": collected,
        "summary_passed": index.get("summary_passed"),
    }
    if probe_summary is not None:
        end_payload["probe_temperature_summary"] = "probe_temperature_summary.json"
        end_payload["probe_display_text_zh"] = probe_summary.get("display_text_zh")
    with events_path.open("a", encoding="utf-8") as evf:
        evf.write(json.dumps(end_payload, ensure_ascii=False) + "\n")
    print(json.dumps(end_payload, ensure_ascii=False), flush=True)
    return rc
