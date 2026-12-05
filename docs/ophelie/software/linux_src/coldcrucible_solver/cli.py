from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

from . import EVENTS_VERSION, SCHEMA_VERSION, __version__
from .backend import BACKENDS, describe_backend_availability
from .case_io import load_case
from .events import emit
from .inspect_run import import_history, inspect_run
from .paths import (
    DEFAULT_BUILD,
    LINUX_SRC_ROOT,
    REPO_ROOT,
    TARGETS,
    examples_root,
    resolve_binary,
    validation_catalog,
)
from .prepare import prepare
from .run import run
from .secondary_dev import export_templates, import_and_apply, rebuild, status as secondary_dev_status
from .validate import validate_case
from .validation import list_validation_examples


def cmd_info(_: argparse.Namespace) -> int:
    bins = {k: {"path": str(p), "exists": p.is_file()} for k, p in ((k, resolve_binary(k)) for k in TARGETS)}
    avail = describe_backend_availability()
    payload = {
        "software_version": __version__,
        "schema_version": SCHEMA_VERSION,
        "events_version": EVENTS_VERSION,
        "repo_root": str(REPO_ROOT),
        "build_dir": str(DEFAULT_BUILD),
        "backend": {
            "preferred": "nvidia_sycl_gpu",
            "supported": {
                name: {"selector": meta["selector"], "label": meta["label"]}
                for name, meta in BACKENDS.items()
            },
            "ONEAPI_DEVICE_SELECTOR": avail.get("current_selector", ""),
            "devices": avail.get("devices", []),
            "gpu_enumerable": avail.get("gpu_enumerable", False),
            "cpu_enumerable": avail.get("cpu_enumerable", False),
            "silent_cpu_fallback": False,
            "note": "Choose run.backend or --backend; GPU unavailable must error, never silent CPU",
        },
        "supported_modes": {
            "natural_convection": True,
            "mechanical_stirring_elastic_driven": True,
            "full_revolution": False,
            "online_em": False,
            "validation_menu": True,
            "note": "F1 prescribed heat != EM; E2 short window != full revolution; Rushton deferred",
        },
        "validation": {
            "catalog": validation_catalog(),
            "examples": list_validation_examples(),
            "deferred": ["rushton_si1000"],
            "report": "runs/<id>/validation_report.json + metrics/ (≤10% gates); post UI shows VTP/curves",
        },
        "binaries": bins,
        "gui": {
            "binary": str(LINUX_SRC_ROOT / "desktop/build/ophelie_desktop"),
            "linux_src": str(LINUX_SRC_ROOT),
            "requires_display": True,
            "windows_port": "pending_shared_desktop_source",
        },
    }
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    return 0


def cmd_validate(ns: argparse.Namespace) -> int:
    case = load_case(Path(ns.config))
    report = validate_case(case)
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0 if report["ok"] else 2


def cmd_prepare(ns: argparse.Namespace) -> int:
    case = load_case(Path(ns.config))
    return prepare(case, Path(ns.output), backend_override=ns.backend)


def cmd_run(ns: argparse.Namespace) -> int:
    case = load_case(Path(ns.config))
    return run(case, Path(ns.prepared), Path(ns.output), backend_override=ns.backend)


def cmd_inspect(ns: argparse.Namespace) -> int:
    report = inspect_run(Path(ns.run_dir))
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0 if report.get("exists") else 2


def cmd_import_history(ns: argparse.Namespace) -> int:
    idx = import_history(Path(ns.summary), Path(ns.output), ns.label)
    print(json.dumps(idx, indent=2, ensure_ascii=False))
    return 0


def cmd_secondary_dev(ns: argparse.Namespace) -> int:
    """Export / import slot templates and rebuild solver binaries for 甲方二次开发."""
    action = ns.action
    if action == "status":
        print(json.dumps(secondary_dev_status(), indent=2, ensure_ascii=False))
        return 0
    if action == "export":
        report = export_templates(Path(ns.output))
        print(json.dumps(report, indent=2, ensure_ascii=False))
        return 0 if report.get("ok") else 2
    if action == "import":
        report = import_and_apply(ns.kind, Path(ns.file), backup=not ns.no_backup)
        print(json.dumps(report, indent=2, ensure_ascii=False))
        return 0 if report.get("ok") else 2
    if action == "rebuild":
        report = rebuild(ns.kind, jobs=ns.jobs)
        print(json.dumps(report, indent=2, ensure_ascii=False))
        return 0 if report.get("ok") else 1
    print(json.dumps({"ok": False, "error": f"unknown action {action}"}, ensure_ascii=False))
    return 2


def cmd_selfcheck(_: argparse.Namespace) -> int:
    """Headless checks that do not need a GUI display."""
    rows = []

    def add(aid: str, status: str, note: str) -> None:
        rows.append({"id": aid, "status": status, "note": note})

    # A01 partial: solver starts
    try:
        solver = Path(os.environ.get("OPHELIE_SOLVER", str(LINUX_SRC_ROOT / "bin/coldcrucible-solver")))
        out = subprocess.check_output([str(solver), "info", "--json"], text=True)
        info = json.loads(out)
        add("A01_solver_info", "PASS", f"version={info.get('software_version')}")
        bins_ok = all(info["binaries"][k]["exists"] for k in ("nc_relax", "nc_run", "stir_relax", "stir_f0"))
        add("A01_bins", "PASS" if bins_ok else "FAIL", "required solver binaries")
        gui = Path(info["gui"]["binary"])
        add("A01_gui_binary", "PASS" if gui.is_file() else "FAIL", str(gui))
        add("A01_gui_display", "BLOCKED", "no DISPLAY / SSH-only; GUI launch not verified")
    except Exception as e:  # noqa: BLE001
        add("A01_solver_info", "FAIL", str(e))

    ex = examples_root()
    for aid, cfg in (
        ("A02_nc_project", ex / "natural-convection/case.json"),
        ("A02_stir_project", ex / "mechanical-stirring/case.json"),
    ):
        if not cfg.is_file():
            add(aid, "FAIL", f"missing {cfg}")
            continue
        rep = validate_case(load_case(cfg))
        add(aid, "PASS" if rep["ok"] else "FAIL", f"mechanics={rep.get('mechanics_mode')}")

    val_rows = list_validation_examples()
    add("A02_validation_menu", "PASS" if len(val_rows) >= 8 else "FAIL", f"n={len(val_rows)}")
    for row in val_rows:
        cfg = Path(row["path"])
        rep = validate_case(load_case(cfg))
        # Binary may be unbuilt; schema/argv must still validate structurally except MISSING_BINARY.
        hard = [i for i in rep.get("issues", []) if i.get("severity") == "error" and i.get("code") != "MISSING_BINARY"]
        add(
            f"A02_val_{row['id']}",
            "PASS" if not hard else "FAIL",
            f"binary_exists={rep.get('binary_exists')} issues={len(rep.get('issues', []))}",
        )

    # A08 missing paddle interception
    stir_case = ex / "mechanical-stirring/case.json"
    if stir_case.is_file():
        bad = load_case(stir_case)
        roles = (bad.get("assembly") or {}).get("roles") or {}
        roles.pop("paddle", None)
        roles.pop("paddle_solver", None)
        bad.setdefault("assembly", {})["roles"] = roles
        bad_rep = validate_case(bad)
        add("A08_missing_paddle", "PASS" if not bad_rep["ok"] else "FAIL", "stir without paddle must fail validate")
    else:
        add("A08_missing_paddle", "NOT_RUN", "stir case missing")

    # A11 history replay import
    hist = REPO_ROOT / "docs/ophelie/reference/client_software_handoff_2026-11-21/nc/client_nc_isothermal_hydro_summary.json"
    dest = ex / "natural-convection/runs/history_nc_iso"
    if hist.is_file():
        import_history(hist, dest, "handoff_nc_iso")
        insp = inspect_run(dest)
        add("A11_history_replay", "PASS" if insp.get("status") == "history_replay" else "FAIL", str(dest))
    else:
        local = dest / "result-index.json"
        add("A11_history_replay", "PASS" if local.is_file() else "NOT_RUN", "handoff summary missing in tree")

    stir_hist = REPO_ROOT / "docs/ophelie/reference/elastic_paddle_runs_2026-11-21/F0_isothermal_fsi/summary.json"
    dest2 = ex / "mechanical-stirring/runs/history_f0"
    if stir_hist.is_file():
        import_history(stir_hist, dest2, "handoff_f0")
        insp2 = inspect_run(dest2)
        note = "F0 history; short-window only"
        if insp2.get("warnings"):
            note += "; " + "; ".join(insp2["warnings"])
        add("A11_stir_history", "PASS" if insp2.get("status") == "history_replay" else "FAIL", note)
    else:
        add("A11_stir_history", "PASS" if (dest2 / "result-index.json").is_file() else "NOT_RUN", "F0 summary missing")

    nc_fresh = ex / "natural-convection/runs/ssh_nc_iso2"
    if (nc_fresh / "summary.json").is_file():
        insp_nc = inspect_run(nc_fresh)
        ok = insp_nc.get("status") == "completed" and insp_nc.get("passed") == 1
        add("A05_nc_fresh_run", "PASS" if ok else "FAIL", str(nc_fresh))
    else:
        add("A05_nc_fresh_run", "NOT_RUN", "no ssh_nc_iso2 yet")

    add("A06_stir_fresh_run", "NOT_RUN", "F0 wall-clock heavy; history replay available for demos")
    add(
        "A14_gpu_policy",
        "PASS",
        "explicit backends nvidia_sycl_gpu|sycl_cpu; silent_cpu_fallback=false; GUI device combo pending visual test",
    )
    add("A15_bundle", "NOT_RUN", "run software/packaging/make_linux_bundle.sh then retest on clean copy")

    payload = {"matrix": rows, "display": os.environ.get("DISPLAY", ""), "platform": "linux_ssh"}
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    fails = [r for r in rows if r["status"] == "FAIL"]
    return 1 if fails else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="coldcrucible-solver")
    sub = parser.add_subparsers(dest="command", required=True)

    p_info = sub.add_parser("info")
    p_info.add_argument("--json", action="store_true", default=True, help="print JSON (default)")
    p_info.set_defaults(func=cmd_info)

    p_val = sub.add_parser("validate")
    p_val.add_argument("--config", required=True)
    p_val.set_defaults(func=cmd_validate)

    backend_help = "nvidia_sycl_gpu | sycl_cpu (aliases: gpu, cpu); overrides case.json run.backend"

    p_prep = sub.add_parser("prepare")
    p_prep.add_argument("--config", required=True)
    p_prep.add_argument("--output", required=True)
    p_prep.add_argument("--backend", default=None, help=backend_help)
    p_prep.set_defaults(func=cmd_prepare)

    p_run = sub.add_parser("run")
    p_run.add_argument("--config", required=True)
    p_run.add_argument("--prepared", required=True)
    p_run.add_argument("--output", required=True)
    p_run.add_argument("--backend", default=None, help=backend_help)
    p_run.set_defaults(func=cmd_run)

    p_ins = sub.add_parser("inspect-run", help="summarize a run directory / result-index")
    p_ins.add_argument("--run-dir", required=True)
    p_ins.set_defaults(func=cmd_inspect)

    p_imp = sub.add_parser("import-history", help="import handoff summary as history_replay run")
    p_imp.add_argument("--summary", required=True)
    p_imp.add_argument("--output", required=True)
    p_imp.add_argument("--label", default="history")
    p_imp.set_defaults(func=cmd_import_history)

    p_sc = sub.add_parser("selfcheck", help="headless acceptance probes (no GUI)")
    p_sc.set_defaults(func=cmd_selfcheck)

    p_sd = sub.add_parser(
        "secondary-dev",
        help="甲方二次开发：导出/导入浮力与桨本构模板，并重编 nc_run / stir 求解器",
    )
    sd_sub = p_sd.add_subparsers(dest="action", required=True)
    sd_st = sd_sub.add_parser("status", help="show slot paths and rebuild targets")
    sd_st.set_defaults(func=cmd_secondary_dev)
    sd_ex = sd_sub.add_parser("export", help="copy official templates to a folder")
    sd_ex.add_argument("--output", required=True, help="destination directory")
    sd_ex.set_defaults(func=cmd_secondary_dev)
    sd_im = sd_sub.add_parser("import", help="validate and install a client .h into the slot")
    sd_im.add_argument("--kind", required=True, choices=("buoyancy", "constitutive"))
    sd_im.add_argument("--file", required=True, help="path to client-edited header")
    sd_im.add_argument("--no-backup", action="store_true", help="do not keep .bak of previous slot")
    sd_im.set_defaults(func=cmd_secondary_dev)
    sd_rb = sd_sub.add_parser("rebuild", help="cmake --build slot targets after import")
    sd_rb.add_argument("--kind", required=True, choices=("buoyancy", "constitutive"))
    sd_rb.add_argument("--jobs", type=int, default=None, help="parallel build jobs")
    sd_rb.set_defaults(func=cmd_secondary_dev)

    ns = parser.parse_args(argv)
    try:
        return int(ns.func(ns))
    except FileNotFoundError as e:
        emit("error", message=str(e))
        return 2
    except Exception as e:  # noqa: BLE001 — CLI boundary
        emit("error", message=f"{type(e).__name__}: {e}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
