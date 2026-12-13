#!/usr/bin/env python3
"""Merge Linux client case physics into Windows desktop case.json (keep solver/backend)."""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]  # .../windows/scripts -> repo
PACK = Path(r"D:/ophelie-dist/OPHELIE-Windows-CPU-2026-12-05/examples")
WIN = ROOT / "docs/ophelie/software/windows/examples"
LINUX = ROOT / "docs/ophelie/software/linux_src/examples"


def upsert(args: list[str], key: str, value) -> list[str]:
    pref = key if key.endswith("=") else key + "="
    out: list[str] = []
    found = False
    for a in args:
        if a.startswith(pref):
            out.append(pref + str(value))
            found = True
        else:
            out.append(a)
    if not found:
        out.append(pref + str(value))
    return out


def merge_nc() -> None:
    old = json.loads((PACK / "natural-convection/case.json").read_text(encoding="utf-8"))
    new = json.loads((LINUX / "natural-convection/case.json").read_text(encoding="utf-8"))
    out = dict(new)
    out["schema_version"] = "ophelie-desktop-2026-11-22"
    out["preset_id"] = old.get("preset_id", "client_nc_delivery_em_frozen_q")
    out["display_name"] = new.get("project_name", "自然对流")
    out["mechanics_mode"] = "none"
    out["backend"] = {
        "platform": "windows",
        "sycl_device": "cpu",
        "env": {"SPHINXSYS_SYCL_DEVICE": "cpu"},
    }

    g = dict(new.get("geometry") or {})
    g["data_dir_rel"] = old["geometry"]["data_dir_rel"]
    g["roles"] = (new.get("assembly") or {}).get("roles") or old["geometry"].get("roles")
    out["geometry"] = g

    heat_w = float((new.get("heating") or {}).get("target_absorbed_power_W") or 18000)
    therm = new.get("thermal") or {}
    run = new.get("run") or {}
    num = new.get("numerics") or {}
    out["ui"] = {
        "heating_mode": "em_frozen_q",
        "absorbed_power_kW": heat_w / 1000.0,
        "initial_temperature_K": float(therm.get("t_initial_k") or 1273.2),
        "buoyancy_model": (new.get("material") or {}).get("buoyancy_model", "boussinesq"),
        "crucible_geometry_mode": "stl_display",
        "crucible_diameter_mm": float(g.get("crucible_inner_diameter_m") or 0.283) * 1000.0,
    }

    solver = dict(old["solver"])
    mh = float(g.get("melt_height_m") or 0.23)
    dp = float(num.get("dp_m") or g.get("dp_m") or 0.01)
    end_t = float(run.get("end_time_s") or 10)
    out_int = float(run.get("output_interval_s") or 1)
    hydro = float(run.get("hydro_settle_s") or 1)
    relax_steps = int(num.get("relax_steps") or 1000)
    relax_vtp = int(num.get("relax_vtp_every") or 200)
    run_args = [
        "--client-nc-geometry",
        "--client-nc-material",
        f"--dp={dp:.3f}",
        f"--melt-height={mh}",
        f"--end-time={end_t}",
        f"--hydro-settle-time={hydro}",
        f"--state-record-interval={out_int}",
        f"--target-power={heat_w:.0f}",
        "--em-control=fixed-power",
        "--enable-thermal-diffusion",
        "--spatial-frozen-q",
        "--thermal-bc=french-natural",
        f"--h-side={float(therm.get('h_side_W_m2K') or 70)}",
        f"--h-bottom={float(therm.get('h_bottom_W_m2K') or 35)}",
        f"--h-free={float(therm.get('h_free_W_m2K') or 10)}",
        f"--emissivity={float(therm.get('emissivity') or 0.4)}",
        f"--t-cool={float(therm.get('t_cool_K') or 300)}",
        "--write-checkpoints",
        f"--checkpoint-interval={float(run.get('checkpoint_interval_s') or 2)}",
    ]
    init_csv = therm.get("init_T_rz_csv")
    if init_csv:
        run_args.append(f"--init-T-rz-csv={init_csv}")
    if g.get("coil_z_frac_lo") is not None:
        run_args.append(f"--client-nc-coil-z-frac-lo={g['coil_z_frac_lo']}")
    if g.get("coil_z_frac_hi") is not None:
        run_args.append(f"--client-nc-coil-z-frac-hi={g['coil_z_frac_hi']}")
    solver["smoke"] = {
        "relax_args": [
            f"--dp={dp:.3f}",
            f"--melt-height={mh}",
            f"--relax-steps={relax_steps}",
            f"--relax-vtp-every={relax_vtp}",
            "--output-meta-dir=./client_nc_relax_meta",
        ],
        "run_args": run_args,
    }
    out["solver"] = solver
    out["labels"] = {
        "notes": [
            "Windows CPU delivery: SYCL CPU + EM frozen spatial Q + GPT H230 IC",
            "target-power is melt absorbed power (W), ASSUMED 18 kW; generator ledger 30 kW",
            "Default ~10 s engineering window — not long-hold probe proof / literature PASS",
        ]
    }
    path = WIN / "natural-convection/case.json"
    path.write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("wrote", path)


def merge_stir() -> None:
    old = json.loads((PACK / "mechanical-stirring/case.json").read_text(encoding="utf-8"))
    new = json.loads((LINUX / "mechanical-stirring/case.json").read_text(encoding="utf-8"))
    out = dict(new)
    out["schema_version"] = "ophelie-desktop-2026-11-22"
    out["preset_id"] = old.get("preset_id", "client_stir_rigid_delivery")
    out["display_name"] = new.get("project_name", "机械搅拌")
    out["mechanics_mode"] = (new.get("stirring") or {}).get("mechanics_mode") or "prescribed_rigid_rotation"
    out["backend"] = {
        "platform": "windows",
        "sycl_device": "cpu",
        "env": {"SPHINXSYS_SYCL_DEVICE": "cpu"},
    }

    g = dict(new.get("geometry") or {})
    g["data_dir_rel"] = old["geometry"].get("data_dir_rel") or (
        "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_glass_relax/data"
    )
    g["roles"] = (new.get("assembly") or {}).get("roles") or old["geometry"].get("roles")
    out["geometry"] = g

    heat_w = float((new.get("heating") or {}).get("target_absorbed_power_W") or 30000)
    run = new.get("run") or {}
    num = new.get("numerics") or {}
    therm = new.get("thermal") or {}
    mat = new.get("material") or {}
    out["ui"] = {
        "heating_mode": "em_frozen_q",
        "absorbed_power_kW": heat_w / 1000.0,
        "initial_temperature_K": float(therm.get("t_initial_k") or 1273.15),
        "spin_direction": "cw",
        "paddle_E_GPa": float(mat.get("paddle_youngs_modulus_Pa") or 2.0e8) / 1.0e9,
        "paddle_rho_kg_m3": 7900.0,
        "paddle_poisson": 0.30,
        "paddle_z_min_mm": 20.0,
        "crucible_geometry_mode": "stl_display",
        "crucible_diameter_mm": float(g.get("crucible_inner_diameter_m") or 0.283) * 1000.0,
    }

    solver = dict(old["solver"])
    mh = float(g.get("melt_height_m") or 0.23)
    dp = float(num.get("dp_m") or 0.004)
    end_t = float(run.get("end_time_s") or 0.2)
    smoke = dict(solver.get("smoke") or {})
    smoke["relax_args"] = upsert(upsert(list(smoke.get("relax_args") or []), "--melt-height", mh), "--dp", dp)
    rua = list(smoke.get("run_args") or [])
    rua = upsert(rua, "--melt-height", mh)
    rua = upsert(rua, "--dp", dp)
    rua = upsert(rua, "--heat-power", f"{heat_w:.0f}")
    rua = upsert(rua, "--end-time", end_t)
    smoke["run_args"] = rua
    solver["smoke"] = smoke
    out["solver"] = solver
    out["labels"] = old.get("labels") or {"notes": ["Windows CPU stirring delivery"]}
    path = WIN / "mechanical-stirring/case.json"
    path.write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("wrote", path, "end_time", end_t)


if __name__ == "__main__":
    merge_nc()
    merge_stir()
    print("done")
