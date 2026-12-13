"""Explicit compute backend selection. No silent GPU→CPU fallback."""

from __future__ import annotations

import os
import shutil
import subprocess
from typing import Any

# case.json run.backend values ↔ ONEAPI_DEVICE_SELECTOR
BACKENDS: dict[str, dict[str, Any]] = {
    "nvidia_sycl_gpu": {
        "selector": "cuda:gpu",
        "label": "NVIDIA SYCL GPU",
        "requires_gpu": True,
    },
    "sycl_cpu": {
        "selector": "opencl:cpu",
        "label": "SYCL CPU (OpenCL)",
        "requires_gpu": False,
    },
}

# Linux product default remains NVIDIA SYCL GPU.
# Windows product default is SYCL CPU (explicit product policy; not a silent GPU→CPU fallback).
DEFAULT_BACKEND_LINUX = "nvidia_sycl_gpu"
DEFAULT_BACKEND_WINDOWS = "sycl_cpu"
DEFAULT_BACKEND = DEFAULT_BACKEND_WINDOWS if os.name == "nt" else DEFAULT_BACKEND_LINUX
ALIASES = {
    "gpu": "nvidia_sycl_gpu",
    "cuda": "nvidia_sycl_gpu",
    "cuda:gpu": "nvidia_sycl_gpu",
    "cpu": "sycl_cpu",
    "opencl:cpu": "sycl_cpu",
}


def platform_default_backend() -> str:
    """Honor OPHELIE_DEFAULT_BACKEND, else Windows→CPU / Linux→GPU."""
    env = os.environ.get("OPHELIE_DEFAULT_BACKEND", "").strip()
    if env:
        return normalize_backend(env)
    return DEFAULT_BACKEND


def normalize_backend(name: str | None) -> str:
    if not name:
        return platform_default_backend()
    key = str(name).strip().lower()
    if key in BACKENDS:
        return key
    if key in ALIASES:
        return ALIASES[key]
    raise ValueError(f"unknown backend={name!r}; expected one of {sorted(BACKENDS)} or aliases {sorted(ALIASES)}")


def backend_from_case(case: dict[str, Any], override: str | None = None) -> str:
    if override:
        return normalize_backend(override)
    run = case.get("run") or {}
    # On Windows product hosts: if case asks for GPU but none is enumerable, refuse silent
    # fallback unless OPHELIE_ALLOW_CPU_FOR_GPU_CASES=1 (explicit Windows CPU product path).
    requested = run.get("backend") or platform_default_backend()
    name = normalize_backend(requested)
    if (
        os.name == "nt"
        and name == "nvidia_sycl_gpu"
        and os.environ.get("OPHELIE_ALLOW_CPU_FOR_GPU_CASES", "").strip() in ("1", "true", "TRUE", "yes")
    ):
        avail = describe_backend_availability()
        if not avail.get("gpu_enumerable"):
            return "sycl_cpu"
    return name


def selector_for(backend: str) -> str:
    return str(BACKENDS[normalize_backend(backend)]["selector"])


def sycl_device_lines() -> list[str]:
    sycl_ls = shutil.which("sycl-ls")
    if not sycl_ls:
        return []
    try:
        out = subprocess.check_output([sycl_ls], text=True, stderr=subprocess.STDOUT, timeout=30)
    except (subprocess.SubprocessError, OSError):
        return []
    return [ln.strip() for ln in out.splitlines() if ln.strip() and not ln.startswith("INFO:")]


def describe_backend_availability() -> dict[str, Any]:
    lines = sycl_device_lines()
    joined = "\n".join(lines).lower()
    gpu_ok = ("cuda" in joined and "gpu" in joined) or "[cuda:gpu]" in joined
    cpu_ok = ("opencl" in joined and "cpu" in joined) or "opencl:cpu" in joined
    # Some hosts only show platform lines; keep evidence for the caller.
    return {
        "devices": lines,
        "gpu_enumerable": gpu_ok,
        "cpu_enumerable": cpu_ok,
        "sycl_ls_present": shutil.which("sycl-ls") is not None,
        "current_selector": os.environ.get("ONEAPI_DEVICE_SELECTOR", ""),
    }


def ensure_backend_or_raise(backend: str, *, require_enumeration: bool = False) -> dict[str, Any]:
    """Resolve backend; optionally refuse when the requested device class is not enumerable.

    Enumeration failure is treated as hard error only when require_enumeration=True
    (e.g. run). Prepare may still attempt launch so build-less hosts get a clear
    binary-missing error first; run always sets require_enumeration for GPU.
    """
    name = normalize_backend(backend)
    meta = BACKENDS[name]
    avail = describe_backend_availability()
    info = {
        "backend": name,
        "selector": meta["selector"],
        "label": meta["label"],
        "requires_gpu": meta["requires_gpu"],
        "silent_cpu_fallback": False,
        **avail,
    }
    if require_enumeration:
        if meta["requires_gpu"] and not avail["gpu_enumerable"]:
            raise RuntimeError(
                "backend=nvidia_sycl_gpu requested but no CUDA GPU via sycl-ls; "
                "refusing silent CPU fallback. Fix driver/ONEAPI or choose sycl_cpu."
            )
        if name == "sycl_cpu" and avail["sycl_ls_present"] and not avail["cpu_enumerable"] and avail["devices"]:
            # Devices listed but no CPU — still warn via exception for clarity.
            raise RuntimeError(
                "backend=sycl_cpu requested but opencl:cpu not found in sycl-ls output; "
                "check oneAPI OpenCL CPU runtime."
            )
    return info


def apply_backend_env(backend: str, env: dict[str, str] | None = None) -> dict[str, str]:
    out = dict(os.environ if env is None else env)
    out["ONEAPI_DEVICE_SELECTOR"] = selector_for(backend)
    return out
