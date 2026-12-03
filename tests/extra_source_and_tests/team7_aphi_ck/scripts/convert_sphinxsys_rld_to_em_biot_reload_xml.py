#!/usr/bin/env python3
"""Convert sphinxsys Team7 per-body *_rld.xml into EM-Biot unified Reload.xml.

EM-Biot ParticleGenerator<..., Reload> reads:
  <reload_data>
    <body name="Coil"> <particle .../> ... </body>
    ...
  </reload_data>

sphinxsys Team7 snapshots store:
  Coil_rld.xml / Plate_rld.xml / Air_rld.xml  with root <particles>.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

PARTICLE_OPEN = re.compile(r"^\s*<particle\b")


def stream_particles(src: Path, out, indent: str = "        ") -> int:
    n = 0
    with src.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if PARTICLE_OPEN.match(line):
                out.write(indent + line.lstrip())
                n += 1
    return n


def convert(case_dir: Path, out_path: Path, bodies: list[tuple[str, str]]) -> None:
    case_dir = case_dir.resolve()
    out_path = out_path.resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as out:
        out.write("<reload_data>\n")
        for body_name, file_name in bodies:
            src = case_dir / file_name
            if not src.is_file():
                raise FileNotFoundError(f"missing {src}")
            out.write(f'    <body name="{body_name}">\n')
            n = stream_particles(src, out)
            out.write("    </body>\n")
            print(f"{body_name}: {n} particles from {src.name}")
        out.write("</reload_data>\n")
    tmp.replace(out_path)
    print(f"wrote {out_path} ({out_path.stat().st_size} bytes)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case_dir", type=Path, help="Directory with Coil/Plate/Air_rld.xml")
    ap.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Output Reload.xml (default: <case_dir>/Reload.xml)",
    )
    args = ap.parse_args()
    bodies = [
        ("Coil", "Coil_rld.xml"),
        ("Plate", "Plate_rld.xml"),
        ("Air", "Air_rld.xml"),
    ]
    out = args.output or (args.case_dir / "Reload.xml")
    convert(args.case_dir, out, bodies)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
