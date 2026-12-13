from __future__ import annotations

import json
import os
from pathlib import Path


def repo_root() -> Path:
    # software/ophelie_desktop/paths.py -> repo root
    return Path(__file__).resolve().parents[2]


def software_root() -> Path:
    return Path(__file__).resolve().parents[1]


def default_build_root() -> Path:
    env = os.environ.get("OPHELIE_BUILD_ROOT", "").strip()
    if env:
        return Path(env)
    hint = Path("D:/sxbuild")
    if hint.exists():
        return hint
    return repo_root() / "build-sycl-cpu"


def resolve_under(root: Path, rel: str) -> Path:
    p = Path(rel)
    if p.is_absolute():
        return p
    return (root / p).resolve()


def load_case(case_path: Path) -> dict:
    with case_path.open("r", encoding="utf-8") as f:
        return json.load(f)


def example_cases() -> list[Path]:
    ex = software_root() / "examples"
    return sorted(ex.glob("*/case.json"))
