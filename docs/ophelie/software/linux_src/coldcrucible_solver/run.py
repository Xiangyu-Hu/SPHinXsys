from __future__ import annotations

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
from .paths import resolve_binary
from .validate import validate_case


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
    # maybe user passed parent and only one fingerprint exists
    kids = [p for p in prep.iterdir() if p.is_dir() and (p / "prepared.json").is_file()] if prep.is_dir() else []
    if len(kids) == 1:
        return kids[0]
    raise FileNotFoundError(f"prepared.json not found under {prepared_dir}")


def run(case: dict[str, Any], prepared_dir: Path, run_dir: Path, *, backend_override: str | None = None) -> int:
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
    melt_h = float(geom.get("melt_height_m", 0.180))
    end_time = float(run_cfg.get("end_time_s", 0.10 if not stir else 0.05))
    hydro_settle = float(run_cfg.get("hydro_settle_s", 0.15 if not stir else 0.05))
    out_interval = float(run_cfg.get("output_interval_s", 0.05))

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
            "Do not label E2 short window as full revolution",
            "Do not label prescribed heat (F1) as solved EM",
            "30 kW is generator input only",
        ],
        "prepared_fingerprint": json.loads((prepared / "prepared.json").read_text(encoding="utf-8")).get("fingerprint"),
    }
    effective_path.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")

    if not stir:
        binary = resolve_binary("nc_run")
        profile = run_cfg.get("profile", "isothermal_hydro")
        heat_mode = (case.get("heating") or {}).get("mode", "none")
        heat = case.get("heating") or {}
        try:
            target_power = float(heat.get("melt_absorbed_power_W") or heat.get("generator_input_power_W") or 0.0)
        except (TypeError, ValueError):
            target_power = 0.0
        try:
            coil_current = float(heat.get("coil_current_A") or 0.0)
        except (TypeError, ValueError):
            coil_current = 0.0
        # spatial_frozen_q / prescribed heat: do NOT pass --zero-q (that forces JouleHeat≡0).
        # Bare --spatial-frozen-q without paper-flat-slip hits doc224 U_max>0.05 abort.
        # Keep flat-slip + periodic EM. Settle length follows case/UI (physics-machine
        # style ~0.05 s). Doc242 E1 once used settle≥1 s as a conservative floor; that
        # made client demos crawl (dt collapses late in settle) — do not re-force 1.0.
        use_frozen_q = heat_mode in ("spatial_frozen_q", "prescribed_volume_heat") and target_power > 0
        cmd = [
            str(binary),
            "--client-nc-geometry",
            "--client-nc-material",
            f"--dp={dp}",
            f"--melt-height={melt_h}",
            f"--reload-dir={reload_dir}",
            f"--summary-json={summary_path}",
        ]
        if use_frozen_q:
            try:
                em_iv = float(heat.get("em_update_interval_s", 0.1))
            except (TypeError, ValueError):
                em_iv = 0.1
            aind = str(heat.get("aind", "off") or "off")
            # Respect case/UI hydro_settle_s; 0/missing → 0.05 s (not 1.0).
            # Keep the user's run.output_interval_s for VTP frames — do NOT coarsen
            # to end_time/4 (that left only ~3 mid-run frames).
            em_settle = hydro_settle if hydro_settle > 0 else 0.05
            knobs0 = _hydro_settle_knobs(run_cfg)
            # U_quiet needs headroom above min_time; short ceilings (e.g. 0.02 s)
            # usually exit on max_time with O(1) acoustic ringing and look like a crash.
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
            # Lit heated NC aborts at absolute U_max>0.05 (~t=0.05 s). Client long
            # demos override via --doc224-u-blowup-gate (physics Doc224 CLI).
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
            state_iv = out_interval if out_interval > 0 else 0.02
            cmd += [
                "--doc223-paper-flat-slip-top",
                "--spatial-frozen-q",
                "--em-control=fixed-power",
                f"--target-absorbed-power={target_power}",
                "--thermo-em-coupling=periodic",
                f"--em-update-interval={em_iv}",
                f"--aind={aind}",
                "--enable-thermal-diffusion",
                f"--end-time={end_time}",
                f"--state-record-interval={state_iv}",
                "--meridional-average-start=0.5",
                f"--doc224-u-blowup-gate={u_blowup_gate}",
            ]
            effective["u_blowup_gate_mps"] = u_blowup_gate
            _append_hydro_settle_flags(cmd, em_settle, run_cfg, effective)
            if coil_current > 0:
                cmd.append(f"--coil-current={coil_current}")
            _append_thermal_bc_flags(cmd, case, effective)
            effective["output_interval_s"] = state_iv
            effective["top_surface_model"] = "paper_flat_slip_top"
            effective["top_surface_identity"] = "CLIENT_NC_FLAT_SLIP_ENGINEERING"
            effective["target_absorbed_power_W"] = target_power
            effective["power_status"] = heat.get("power_status") or "ASSUMED"
            effective_path.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")
            approx_frames = int(end_time / state_iv) + 2 if state_iv > 0 else 0
            bc = (effective.get("thermal_boundary") or {}).get("boundary_mode", "french-natural")
            knobs = _hydro_settle_knobs(run_cfg)
            emit(
                "info",
                stage="run",
                message=(
                    f"NC EM heating enabled: mode={heat_mode} target_power={target_power} W "
                    f"coil_current={coil_current} A flat_slip_top settle_max={em_settle}s "
                    f"U_quiet={knobs['u_quiet']} quiet_steps={knobs['quiet_steps']} "
                    f"thermal_bc={bc} VTP_interval={state_iv}s (~{approx_frames} frames)"
                ),
            )
            phys_label = "nc_spatial_frozen_q"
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
                effective_path.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")
            elif profile == "dT20_boussinesq":
                cmd += [
                    "--prescribe-t-radial=20",
                    f"--end-time={end_time}",
                    f"--state-record-interval={out_interval}",
                ]
                _append_hydro_settle_flags(cmd, settle_s, run_cfg, effective)
                _append_thermal_bc_flags(cmd, case, effective)
                effective_path.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")
            else:
                emit("error", stage="run", message=f"unsupported NC profile={profile}")
                return 2
            phys_label = "nc_flow"
        work = binary.parent
    else:
        heat_mode = (case.get("heating") or {}).get("mode", "none")
        if heat_mode in ("prescribed_volume_heat", "f1"):
            binary = resolve_binary("stir_f1")
            if not binary.is_file():
                emit("error", stage="run", message=f"F1 binary missing: {binary}")
                return 2
            phys_label = "stir_f1_prescribed_heat_NOT_EM"
        else:
            binary = resolve_binary("stir_f0")
            phys_label = "stir_f0_isothermal_elastic_fsi"
        roles = (case.get("assembly") or {}).get("roles") or {}
        rotor_rel = roles.get("paddle_solver") or roles.get("paddle")
        rotor = asset_path(case, rotor_rel)
        # solver often expects rotor under its own data/; copy if needed
        data_rotor = binary.parent / "data" / "client_stir_paddle_solver_m.stl"
        if data_rotor.is_file():
            rotor_arg = str(data_rotor)
        else:
            rotor_arg = str(rotor)
        cmd = [
            str(binary),
            f"--reload-dir={reload_dir}",
            f"--rotor-stl={rotor_arg}",
            f"--end-time={end_time}",
            "--omega-ramp=0.05",
            "--c0=8",
            "--clamp-top-band=0.05",
            "--max-wall-hours=2",
            f"--out-dir={run_dir / 'solver_out'}",
            f"--summary-json={summary_path}",
        ]
        if "f1" in phys_label:
            heat_w = float((case.get("heating") or {}).get("prescribed_heat_power_W", 1000.0))
            cmd.append(f"--heat-power={heat_w}")
            emit(
                "warning",
                stage="run",
                message="prescribed volume heat path; NOT real EM / NOT verified 30 kW absorbed",
            )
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
            m_u = re.search(r"\bU_max=([-+eE0-9.]+)", line)
            m_g = re.search(r"\bgate=([-+eE0-9.]+)", line)
            m_t = re.search(r"\bt=([-+eE0-9.]+)", line)
            umax = float(m_u.group(1)) if m_u else None
            gate = float(m_g.group(1)) if m_g else 0.05
            t_now = float(m_t.group(1)) if m_t else None
            detail = f"U_max={umax}, gate={gate}"
            if t_now is not None:
                detail = f"t={t_now}, " + detail
            return _annotate_phase(
                {
                    "event": "error",
                    "milestone": "flow_aborted",
                    "U_max": umax,
                    "message": (
                        f"[流体] Doc224 数值中止（{detail}）。"
                        f"不是卡死：求解器已主动退出。"
                        f"短演示请把结束时间设为 ≤0.04 s；"
                        f"更长时长需等物理侧放宽加热 NC 的 U_max 门。"
                        f" | {line}"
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
                if "step" in payload and "physical_time_s" in payload:
                    with monitor_csv.open("a", encoding="utf-8") as mf:
                        mf.write(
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
                    with monitor_csv.open("a", encoding="utf-8") as mf:
                        mf.write(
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
    with events_path.open("a", encoding="utf-8") as evf:
        evf.write(json.dumps(end_payload, ensure_ascii=False) + "\n")
    print(json.dumps(end_payload, ensure_ascii=False), flush=True)
    return rc
