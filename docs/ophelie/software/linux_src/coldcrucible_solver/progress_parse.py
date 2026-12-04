"""Shared solver-log → UI progress parsers (product NC/stir + validation)."""

from __future__ import annotations

import re
from typing import Any


def parse_stage41_or_stirring(line: str) -> dict[str, Any] | None:
    """Parse [stage4.1] or [stirring-em] heartbeats into progress fields."""
    if "[stirring-em]" not in line and not re.search(r"\[stage4\.1\]", line):
        # Still allow bare N=/t= heartbeats used by some builds.
        if not (re.search(r"\bN=\d+", line) and re.search(r"\bt=[-+eE0-9.]+", line)):
            return None
    m_n = re.search(r"\bN=(\d+)", line)
    m_t = re.search(r"\bt=([-+eE0-9.]+)", line)
    if not m_n or not m_t:
        return None
    payload: dict[str, Any] = {
        "event": "progress",
        "stage": "run",
        "phase": "flow" if "[stirring-em]" in line or "stage4.1" in line else "run",
        "message": line[:500],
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
    m_rev = re.search(r"\brev=([-+eE0-9.]+)", line)
    if m_rev:
        payload["rev"] = float(m_rev.group(1))
    return payload


def parse_em_residual(line: str) -> dict[str, Any] | None:
    m_iter = re.search(
        r"phi_pcg(?:_real)?\s*\|\s*iter\s+(\d+)\s+rel_res_l2_vol=([-+eE0-9.]+)",
        line,
    )
    if m_iter:
        return {
            "event": "progress",
            "stage": "em",
            "phase": "em",
            "message": line[:500],
            "step": int(m_iter.group(1)),
            "residual": float(m_iter.group(2)),
        }
    m_done = re.search(
        r"<<<\s*phi_pcg(?:_real)?\s+rel_res_linf=([-+eE0-9.]+)\s+rel_res_l2_vol=([-+eE0-9.]+)",
        line,
    )
    if m_done:
        return {
            "event": "progress",
            "stage": "em",
            "phase": "em",
            "message": line[:500],
            "step": 0,
            "residual": float(m_done.group(2)),
        }
    return None


def parse_qmax_gate(line: str) -> dict[str, Any] | None:
    """French-stir Doc250 Qmax line → Qmax / err_Qmax for monitor curves."""
    if "[doc250][Qmax]" not in line and "err_vs_6.64e6=" not in line:
        return None
    m_q = re.search(r"Qmax_Wm3=([-+eE0-9.]+)", line)
    m_e = re.search(r"err_vs_6\.64e6=([-+eE0-9.]+)", line)
    m_t = re.search(r"t_s=([-+eE0-9.]+)", line)
    m_u = re.search(r"update=(\d+)", line)
    if not m_q:
        return None
    payload: dict[str, Any] = {
        "event": "progress",
        "stage": "run",
        "phase": "em",
        "message": line[:500],
        "Qmax": float(m_q.group(1)),
    }
    if m_e:
        payload["err_Qmax"] = float(m_e.group(1))
        # Map into residual slot so existing UI residual series still moves.
        payload["residual"] = float(m_e.group(1))
    if m_t:
        payload["physical_time_s"] = float(m_t.group(1))
    if m_u:
        payload["step"] = int(m_u.group(1))
    return payload


def parse_fzg_ck(line: str) -> dict[str, Any] | None:
    """FZG Type C CK heartbeat: [fzg][ck] step=… t=…"""
    if "[fzg][ck]" not in line:
        return None
    m_step = re.search(r"\bstep=(\d+)", line)
    m_t = re.search(r"\bt=([-+eE0-9.]+)", line)
    if not m_t:
        return None
    payload: dict[str, Any] = {
        "event": "progress",
        "stage": "run",
        "phase": "flow",
        "message": line[:500],
        "physical_time_s": float(m_t.group(1)),
    }
    if m_step:
        payload["step"] = int(m_step.group(1))
    return payload


def parse_validation_line(line: str) -> dict[str, Any] | None:
    for fn in (parse_qmax_gate, parse_fzg_ck, parse_stage41_or_stirring, parse_em_residual):
        hit = fn(line)
        if hit is not None:
            return hit
    return None
