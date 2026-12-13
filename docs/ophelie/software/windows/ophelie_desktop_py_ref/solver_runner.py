from __future__ import annotations

import os
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path

from .paths import default_build_root, resolve_under


@dataclass
class RunResult:
    ok: bool
    exit_code: int
    command: list[str]
    cwd: str
    log_path: Path
    elapsed_s: float
    message: str = ""
    artifacts: list[str] = field(default_factory=list)


def _oneapi_setvars() -> Path | None:
    p = Path(r"C:\Program Files (x86)\Intel\oneAPI\setvars.bat")
    return p if p.exists() else None


def build_env(case: dict) -> dict[str, str]:
    env = os.environ.copy()
    backend = case.get("backend", {})
    for k, v in (backend.get("env") or {}).items():
        env[str(k)] = str(v)
    env.setdefault("SPHINXSYS_SYCL_DEVICE", "cpu")
    # Avoid broken selector string on oneAPI 2025.3 Windows.
    env.pop("ONEAPI_DEVICE_SELECTOR", None)
    return env


def wrap_cmd_with_setvars(args: list[str], env: dict[str, str]) -> tuple[list[str], dict[str, str]]:
    """On Windows, invoke through cmd so setvars.bat affects the child process."""
    setvars = _oneapi_setvars()
    if os.name != "nt" or setvars is None:
        return args, env
    # Build: cmd /c "call setvars.bat intel64 && set SPHINXSYS_SYCL_DEVICE=cpu && exe ..."
    parts = [f'call "{setvars}" intel64']
    parts.append("set SPHINXSYS_SYCL_DEVICE=cpu")
    quoted = " ".join(f'"{a}"' if (" " in a or "\\" in a) else a for a in args)
    parts.append(quoted)
    cmdline = " && ".join(parts)
    return ["cmd.exe", "/c", cmdline], env


def run_solver_stage(
    case: dict,
    stage: str,
    build_root: Path | None = None,
    extra_args: list[str] | None = None,
    timeout_s: float | None = 1800.0,
) -> RunResult:
    """
    stage: 'relax' | 'run'
    """
    build_root = build_root or default_build_root()
    solver = case.get("solver", {})
    smoke = solver.get("smoke", {})
    if stage == "relax":
        exe_rel = solver["relax_exe_rel"]
        args = list(smoke.get("relax_args", []))
        work_rel = Path(exe_rel).parent.as_posix()
    elif stage == "run":
        exe_rel = solver["run_exe_rel"]
        args = list(smoke.get("run_args", []))
        work_rel = Path(exe_rel).parent.as_posix()
    else:
        raise ValueError(f"unknown stage: {stage}")

    if extra_args:
        args.extend(extra_args)

    exe = resolve_under(build_root, exe_rel)
    cwd = resolve_under(build_root, work_rel)
    if not exe.exists():
        return RunResult(
            ok=False,
            exit_code=-1,
            command=[str(exe), *args],
            cwd=str(cwd),
            log_path=cwd / f"desktop_{stage}.log",
            elapsed_s=0.0,
            message=f"executable not found: {exe}",
        )

    # Wire NC reload / stirring reload automatically when possible.
    if stage == "run" and not case.get("stirring", {}).get("enabled", False):
        reload = build_root / "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_nc_glass_relax/bin/reload"
        if reload.exists() and not any(a.startswith("--reload-dir=") for a in args):
            args.append(f"--reload-dir={reload}")
        summary = cwd / "desktop_nc_smoke_summary.json"
        if not any(a.startswith("--summary-json=") for a in args):
            args.append(f"--summary-json={summary}")
    if stage == "run" and case.get("stirring", {}).get("enabled", False):
        reload = build_root / "tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_glass_relax/bin/reload"
        out_dir = build_root / "windows_runs" / "desktop_F0_smoke"
        out_dir.mkdir(parents=True, exist_ok=True)
        if reload.exists() and not any(a.startswith("--reload-dir=") for a in args):
            args.append(f"--reload-dir={reload}")
        if not any(a.startswith("--out-dir=") for a in args):
            args.append(f"--out-dir={out_dir}")
        if not any(a.startswith("--summary-json=") for a in args):
            args.append(f"--summary-json={out_dir / 'summary.json'}")

    cmd = [str(exe), *args]
    env = build_env(case)
    launch_cmd, env = wrap_cmd_with_setvars(cmd, env)
    log_path = cwd / f"desktop_{stage}.log"
    t0 = time.time()
    try:
        with log_path.open("w", encoding="utf-8", errors="replace") as log:
            log.write("CMD: " + " ".join(cmd) + "\n")
            log.write("CWD: " + str(cwd) + "\n\n")
            log.flush()
            proc = subprocess.run(
                launch_cmd,
                cwd=str(cwd),
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=timeout_s,
                check=False,
            )
        elapsed = time.time() - t0
        text = log_path.read_text(encoding="utf-8", errors="replace")
        ok = proc.returncode == 0 and ("is_cpu=1" in text or "[sphinxsys][sycl]" in text or "passed=1" in text or "ELASTIC_FSI_SHORT_PASS=1" in text or stage == "relax")
        # Relax may not print is_cpu until LevelSet; treat exit 0 as ok for smoke.
        if stage == "relax":
            ok = proc.returncode == 0
        return RunResult(
            ok=ok,
            exit_code=proc.returncode,
            command=cmd,
            cwd=str(cwd),
            log_path=log_path,
            elapsed_s=elapsed,
            message="ok" if ok else f"failed exit={proc.returncode}; see {log_path}",
            artifacts=[str(log_path)],
        )
    except subprocess.TimeoutExpired:
        return RunResult(
            ok=False,
            exit_code=-2,
            command=cmd,
            cwd=str(cwd),
            log_path=log_path,
            elapsed_s=time.time() - t0,
            message=f"timeout after {timeout_s}s",
        )
    except OSError as exc:
        return RunResult(
            ok=False,
            exit_code=-3,
            command=cmd,
            cwd=str(cwd),
            log_path=log_path,
            elapsed_s=time.time() - t0,
            message=str(exc),
        )
