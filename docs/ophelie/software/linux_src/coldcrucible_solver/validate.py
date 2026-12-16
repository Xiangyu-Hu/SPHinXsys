from __future__ import annotations

from pathlib import Path
from typing import Any

from . import SCHEMA_VERSION, VALIDATION_SCHEMA_VERSION
from .backend import BACKENDS, normalize_backend
from .case_io import asset_path, mechanics_mode, stirring_enabled
from .paths import resolve_binary
from .validation import is_validation_case, validate_validation_case


def _issue(path: str, severity: str, code: str, message: str) -> dict[str, str]:
    return {"path": path, "severity": severity, "code": code, "message": message}


def validate_case(case: dict[str, Any]) -> dict[str, Any]:
    if is_validation_case(case):
        return validate_validation_case(case)

    issues: list[dict[str, str]] = []

    name = str(case.get("project_name") or "").strip()
    if not name or name in ("(未命名)", "unnamed", "未命名"):
        issues.append(_issue("project_name", "error", "PROJECT_NAME", "请填写项目名称（用于保存/区分 case）"))

    schema = case.get("schema_version")
    if schema not in (SCHEMA_VERSION, "client-case-2026-11-20", "ophelie-case-2026-11-21", VALIDATION_SCHEMA_VERSION):
        issues.append(_issue("schema_version", "error", "SCHEMA", f"unsupported schema_version={schema!r}"))

    assembly = case.get("assembly") or {}
    roles = assembly.get("roles") or {}
    required = ["crucible", "coil", "cooling_pipes", "thermocouple"]
    for role in required:
        rel = roles.get(role)
        if not rel:
            issues.append(_issue(f"assembly.roles.{role}", "error", "MISSING_ROLE", f"missing STL role: {role}"))
            continue
        p = asset_path(case, rel)
        if not p.is_file():
            issues.append(_issue(f"assembly.roles.{role}", "error", "MISSING_STL", f"STL not found: {p}"))

    stir_on = stirring_enabled(case)
    mode = mechanics_mode(case)
    if stir_on:
        paddle = roles.get("paddle")
        if not paddle:
            issues.append(_issue("assembly.roles.paddle", "error", "MISSING_PADDLE", "启用搅拌时需要桨 STL"))
        else:
            p = asset_path(case, paddle)
            if not p.is_file():
                issues.append(_issue("assembly.roles.paddle", "error", "MISSING_STL", f"paddle STL not found: {p}"))
        # Doc248: prescribed rigid is the product default; elastic remains allowed.
        allowed_mech = {
            "elastic_driven",
            "prescribed_rigid_rotation",
            "prescribed_rigid",
            "rigid",
            "rigid_driven",
        }
        if mode not in allowed_mech:
            issues.append(
                _issue(
                    "stirring.mechanics_mode",
                    "error",
                    "MECHANICS",
                    f"stirring mechanics_mode={mode!r} unsupported; use prescribed_rigid_rotation (default) or elastic_driven",
                )
            )
        solver_paddle = roles.get("paddle_solver")
        if solver_paddle and not asset_path(case, solver_paddle).is_file():
            issues.append(_issue("assembly.roles.paddle_solver", "error", "MISSING_STL", "paddle_solver STL missing"))
    else:
        if mode not in ("none", "", None):
            issues.append(
                _issue("stirring.mechanics_mode", "warning", "MECHANICS_IGNORED", "stirring off; mechanics_mode ignored for solve")
            )

    geom = case.get("geometry") or {}
    numerics = case.get("numerics") or {}
    run_cfg = case.get("run") or {}
    material = case.get("material") or {}
    thermal = case.get("thermal") or {}
    heating = case.get("heating") or {}
    stirring = case.get("stirring") or {}

    try:
        melt_h = float(geom.get("melt_height_m", 0.18))
        id_m = float(geom.get("crucible_inner_diameter_m", 0.283))
        # Doc248 C0 may store dp under geometry when numerics is empty.
        dp = float(numerics.get("dp_m", geom.get("dp_m", 0.005)))
        end_t = float(run_cfg.get("end_time_s", 0.5))
        out_dt = float(run_cfg.get("output_interval_s", 0.02))
        hydro = float(run_cfg.get("hydro_settle_s", 0.01))
        t0 = float(thermal.get("t_initial_k", 1273.0))
        rho = float(material.get("rho_kg_m3", 2700))
        mu = float(material.get("mu_Pa_s_at_ref", 1.0))
        power = float(heating.get("melt_absorbed_power_W") or heating.get("generator_input_power_W") or 0)
        rpm = float(stirring.get("rpm", 0) or 0)
        paddle_h = float(stirring.get("paddle_lowest_height_m", 0) or 0)
        coil_dp = float(numerics.get("display_dp_coil_m") or max(0.0008, 0.35 * dp))
        cool_dp = float(numerics.get("display_dp_cooling_m") or max(0.0008, 0.35 * dp))
        relax = int(numerics.get("relax_steps", 20))
    except (TypeError, ValueError) as e:
        issues.append(_issue("parameters", "error", "PARSE", f"参数无法解析为数值: {e}"))
        errors = [i for i in issues if i["severity"] == "error"]
        return {"ok": len(errors) == 0, "schema_version": SCHEMA_VERSION, "issues": issues}

    # Domain / stability sanity checks
    if melt_h <= 0.01 or melt_h > 0.6:
        issues.append(_issue("geometry.melt_height_m", "error", "MELT_HEIGHT", f"液位 {melt_h} m 不合理（建议 0.01–0.6 m）"))
    if id_m < 0.05 or id_m > 0.8:
        issues.append(_issue("geometry.crucible_inner_diameter_m", "error", "INNER_D", f"坩埚内径 {id_m} m 离谱（建议 0.05–0.8 m）"))
    # No melt-height vs diameter aspect check: client cup is squat; a bad UI save of D=50 mm
    # previously produced a nonsense "H/D too high" message and confused operators.
    if dp <= 0 or dp > 0.05:
        issues.append(_issue("numerics.dp_m", "error", "DP", f"熔体粒子间距 {dp} m 离谱（建议 0.001–0.02 m）"))
    if dp > melt_h / 3.0:
        issues.append(_issue("numerics.dp_m", "error", "DP_VS_HEIGHT", f"粒子间距 {dp} m 大于液位的 1/3，离散化不足"))
    if dp > id_m / 8.0:
        issues.append(_issue("numerics.dp_m", "warning", "DP_VS_DIAMETER", f"粒子间距相对内径偏大（dp={dp}, D={id_m}）"))
    # Rough particle count gate (cylinder)
    n_est = (3.1416 * (0.5 * id_m) ** 2 * melt_h) / max(dp**3, 1e-18)
    if n_est > 2.5e6:
        issues.append(
            _issue(
                "numerics.dp_m",
                "error",
                "TOO_MANY_PARTICLES",
                f"估计粒子数约 {n_est:.0f}，过大易爆内存/算崩；请增大间距或减小几何",
            )
        )
    if n_est < 200:
        issues.append(_issue("numerics.dp_m", "warning", "TOO_FEW_PARTICLES", f"估计粒子数约 {n_est:.0f}，过少结果无意义"))

    # No upper cap: client NC long holds may be many ks; only reject non-positive duration.
    if end_t <= 0:
        issues.append(_issue("run.end_time_s", "error", "END_TIME", f"模拟时长 {end_t} s 须为正"))
    if out_dt <= 0 or out_dt > end_t:
        issues.append(_issue("run.output_interval_s", "error", "OUT_DT", f"输出间隔 {out_dt} s 须满足 0 < 间隔 ≤ 模拟时长"))
    if hydro < 0 or hydro > end_t:
        issues.append(_issue("run.hydro_settle_s", "error", "HYDRO", f"静水沉降 {hydro} s 须在 [0, 模拟时长]"))
    if t0 < 250 or t0 > 2500:
        issues.append(_issue("thermal.t_initial_k", "error", "T0", f"初始温度 {t0} K 离谱"))
    if rho < 100 or rho > 20000:
        issues.append(_issue("material.rho_kg_m3", "error", "RHO", f"密度 {rho} 离谱"))
    if mu <= 0 or mu > 1e6:
        issues.append(_issue("material.mu_Pa_s_at_ref", "error", "MU", f"粘度 {mu} 离谱或非正"))
    if power < 0 or power > 5e6:
        issues.append(_issue("heating.melt_absorbed_power_W", "error", "POWER", f"功率 {power} W 离谱"))
    if coil_dp <= 0 or coil_dp > 0.05:
        issues.append(_issue("numerics.display_dp_coil_m", "error", "COIL_DP", "线圈粒子间距离谱"))
    if cool_dp <= 0 or cool_dp > 0.05:
        issues.append(_issue("numerics.display_dp_cooling_m", "error", "COOL_DP", "水冷壁粒子间距离谱"))
    if relax < 1 or relax > 200000:
        issues.append(_issue("numerics.relax_steps", "error", "RELAX", f"松弛步数 {relax} 离谱"))

    if stir_on:
        if rpm < 0 or rpm > 3000:
            issues.append(_issue("stirring.rpm", "error", "RPM", f"转速 {rpm} rpm 离谱"))
        if paddle_h < 0 or paddle_h > 0.6:
            issues.append(
                _issue(
                    "stirring.paddle_lowest_height_m",
                    "error",
                    "PADDLE_HEIGHT",
                    f"桨叶最低高度 {paddle_h} m 离谱（建议 0–0.6 m，以外底为基准）",
                )
            )
        # 甲方 CAD：桨叶最低约 180 mm；液面必须高于桨叶，否则桨在空气中无法搅拌。
        # 桨叶轴向厚度约 40–50 mm，建议浸没 ≥ 40 mm。
        immerse = melt_h - paddle_h
        if paddle_h > 0 and immerse <= 0:
            issues.append(
                _issue(
                    "geometry.melt_height_m",
                    "error",
                    "PADDLE_NOT_IMMERSED",
                    f"液位 {melt_h*1000:.0f} mm ≤ 桨叶最低 {paddle_h*1000:.0f} mm，桨叶在液面之上无法搅拌。"
                    f"请提高液位（甲方杯壳外高约 250 mm；建议液位约 220–240 mm）。",
                )
            )
        elif paddle_h > 0 and immerse < 0.04:
            issues.append(
                _issue(
                    "geometry.melt_height_m",
                    "warning",
                    "PADDLE_SHALLOW_IMMERSE",
                    f"桨叶浸深仅 {immerse*1000:.0f} mm（液位−桨底）。甲方桨叶厚度约 40–50 mm，建议液位至少比桨底高 40 mm。",
                )
            )

    heat_mode = heating.get("mode", "none")
    current = heating.get("coil_current_A")
    if heat_mode in ("online_em", "given_current") and (current in (None, 0, "unknown")):
        issues.append(_issue("heating.coil_current_A", "error", "CURRENT_UNKNOWN", "电流未知；不能启用给定电流 EM"))

    backend_raw = run_cfg.get("backend", "nvidia_sycl_gpu")
    backend_name = None
    try:
        backend_name = normalize_backend(backend_raw)
    except ValueError as e:
        issues.append(_issue("run.backend", "error", "BACKEND", str(e)))

    if not stir_on:
        need = ["nc_relax", "nc_run"]
    else:
        rigid = mode in {
            "prescribed_rigid_rotation",
            "prescribed_rigid",
            "rigid",
            "rigid_driven",
        }
        need = ["stir_relax", "stir_rigid" if rigid else "stir_f0"]
    for key in need:
        b = resolve_binary(key)
        if not b.is_file():
            issues.append(_issue("backend.binaries", "error", "MISSING_BIN", f"solver binary missing: {b}"))

    errors = [i for i in issues if i["severity"] == "error"]
    return {
        "ok": len(errors) == 0,
        "schema_version": SCHEMA_VERSION,
        "stirring_enabled": stir_on,
        "mechanics_mode": mode if stir_on else "none",
        "backend": backend_name,
        "supported_backends": sorted(BACKENDS),
        "estimated_particles": n_est,
        "issues": issues,
    }
