#!/usr/bin/env python3
"""Offline + post-run compare for R3 plate3mm (fb08) vs plate1p5 diagnose outputs."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def load_metric_csv(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    out: dict[str, str] = {}
    with path.open() as f:
        reader = csv.DictReader(f)
        for row in reader:
            key = (row.get("metric") or "").strip()
            if key:
                out[key] = (row.get("value") or "").strip()
    return out


def fnum(d: dict[str, str], key: str) -> str:
    return d.get(key, "NA")


def parse_log_kv(path: Path, prefixes: tuple[str, ...]) -> list[str]:
    if not path.is_file():
        return []
    lines = []
    for line in path.read_text(errors="replace").splitlines():
        if any(line.startswith(p) or p in line for p in prefixes):
            lines.append(line.rstrip())
    return lines


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rep", type=Path, required=True, help="reports/R3_plate1p5_diagnose dir")
    ap.add_argument("--legacy-rep", type=Path, default=None, help="optional prior R3_plate_refine dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    tags = ("plate3mm_fb08", "plate1p5mm")
    rows = []
    for tag in tags:
        base = args.rep / tag / "total"
        if not base.is_dir() and args.legacy_rep is not None:
            base = args.legacy_rep / tag / "total"
        summary = load_metric_csv(base / "summary.csv")
        jn = load_metric_csv(base / "plate_jn_stats.csv")
        census = load_metric_csv(base / "contact_census.csv")
        four = (args.rep / tag / "four_l2.txt")
        if not four.is_file() and args.legacy_rep is not None:
            four = args.legacy_rep / tag / "four_l2.txt"
        four_txt = four.read_text() if four.is_file() else "(missing four_l2)\n"
        rows.append((tag, summary, jn, census, four_txt))

    lines: list[str] = []
    lines.append("===== R3 plate1p5 diagnose compare =====")
    for tag, summary, jn, census, four_txt in rows:
        lines.append(f"\n--- {tag} ---")
        lines.append(
            "solver: true_rel={0} solver_ok={1} A1_max_abs_Bz_mT={2}".format(
                fnum(summary, "final_true_rel"),
                fnum(summary, "solver_ok"),
                fnum(summary, "A1_B1_max_abs_Bz_mT"),
            )
        )
        lines.append(
            "joule/jn: plate_joule={0} shell={1} rms_jn_im/jref={2}".format(
                fnum(jn, "plate_joule_integral"),
                fnum(jn, "shell_count"),
                fnum(jn, "rms_jn_im_over_jref"),
            )
        )
        if census:
            lines.append(
                "census: sph_ref={0} dp_plate={1} plate_n={2} air_n={3}".format(
                    fnum(census, "sph_reference_dp_m"),
                    fnum(census, "dp_plate_m"),
                    fnum(census, "plate_particles"),
                    fnum(census, "air_particles"),
                )
            )
            lines.append(
                "h_ratio air[min/mean/max]={0}/{1}/{2} plate={3}/{4}/{5}".format(
                    fnum(census, "air_h_ratio_min"),
                    fnum(census, "air_h_ratio_mean"),
                    fnum(census, "air_h_ratio_max"),
                    fnum(census, "plate_h_ratio_min"),
                    fnum(census, "plate_h_ratio_mean"),
                    fnum(census, "plate_h_ratio_max"),
                )
            )
            lines.append(
                "plate_to_air with_nb={0}/{1} nb_mean={2} nb_mean_nz={3}".format(
                    fnum(census, "plate_to_air_with_nb"),
                    fnum(census, "plate_to_air_n"),
                    fnum(census, "plate_to_air_nb_mean"),
                    fnum(census, "plate_to_air_nb_mean_nz"),
                )
            )
            lines.append(
                "air_to_plate_near with_nb={0}/{1} nb_mean={2} nb_mean_nz={3}".format(
                    fnum(census, "air_to_plate_near_plate_with_nb"),
                    fnum(census, "air_to_plate_near_plate_n"),
                    fnum(census, "air_to_plate_near_plate_nb_mean"),
                    fnum(census, "air_to_plate_near_plate_nb_mean_nz"),
                )
            )
        else:
            lines.append("census: (missing contact_census.csv — re-run with TEAM7_CONTACT_CENSUS=1)")
        lines.append("four_l2:")
        lines.extend("  " + ln for ln in four_txt.strip().splitlines())

    # Relative joule collapse flag from existing numbers if present
    j0 = load_metric_csv(
        (args.rep / "plate3mm_fb08" / "total" / "plate_jn_stats.csv")
        if (args.rep / "plate3mm_fb08" / "total" / "plate_jn_stats.csv").is_file()
        else (
            args.legacy_rep / "plate3mm_fb08" / "total" / "plate_jn_stats.csv"
            if args.legacy_rep
            else Path()
        )
    )
    j1 = load_metric_csv(
        (args.rep / "plate1p5mm" / "total" / "plate_jn_stats.csv")
        if (args.rep / "plate1p5mm" / "total" / "plate_jn_stats.csv").is_file()
        else (
            args.legacy_rep / "plate1p5mm" / "total" / "plate_jn_stats.csv"
            if args.legacy_rep
            else Path()
        )
    )
    try:
        ratio = float(j1["plate_joule_integral"]) / float(j0["plate_joule_integral"])
        lines.append(f"\nplate_joule_ratio_1p5_over_3mm={ratio:.6g}")
    except Exception:
        pass

    lines.append(
        "\nhypothesis_check: if sph_ref_dp drops to 1.5mm while air finest stays 3mm, "
        "expect h_ratio/contact support mismatch and joule collapse."
    )

    text = "\n".join(lines) + "\n"
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
