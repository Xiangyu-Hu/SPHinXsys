#!/usr/bin/env python3
"""A2 tip_y amplitude/period + downsample sensitivity (window 0.8–1.9 s).

Usage:
  python3 postprocess_a2_tip_metrics.py <run_dir> [t0=0.8] [t1=1.9]
Writes tip_metrics.json next to probes.csv. Does NOT invent ENOG table error;
prints measured metrics for manual/host comparison.
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path


def load_tip_y(probes: Path):
    rows = []
    with probes.open() as f:
        for r in csv.DictReader(f):
            if r.get("quantity") == "tip_y":
                rows.append((float(r["physical_time_s"]), float(r["value"])))
    rows.sort()
    # unique by time (keep last)
    out = {}
    for t, y in rows:
        out[t] = y
    return sorted(out.items())


def local_extrema(series):
    peaks, troughs = [], []
    for i in range(1, len(series) - 1):
        t, y = series[i]
        y0, y1 = series[i - 1][1], series[i + 1][1]
        if y >= y0 and y >= y1 and y > 0:
            peaks.append((t, y))
        if y <= y0 and y <= y1 and y < 0:
            troughs.append((t, y))
    return peaks, troughs


def metrics_from(series, t0, t1):
    win = [(t, y) for t, y in series if t0 - 1e-12 <= t <= t1 + 1e-12]
    if len(win) < 5:
        return {"ok": False, "reason": "too_few_samples", "n": len(win)}
    peaks, troughs = local_extrema(win)
    amp = None
    if peaks and troughs:
        amp = 0.5 * (sum(p[1] for p in peaks) / len(peaks) - sum(t[1] for t in troughs) / len(troughs))
    elif peaks:
        amp = sum(p[1] for p in peaks) / len(peaks)
    periods = []
    if len(peaks) >= 2:
        periods = [peaks[i + 1][0] - peaks[i][0] for i in range(len(peaks) - 1)]
    period = sorted(periods)[len(periods) // 2] if periods else None
    return {
        "ok": True,
        "n_samples": len(win),
        "n_peaks": len(peaks),
        "n_troughs": len(troughs),
        "amplitude_mean_half_peak_trough": amp,
        "period_median_peak_peak": period,
        "peak_times": [p[0] for p in peaks],
        "y_min": min(y for _, y in win),
        "y_max": max(y for _, y in win),
    }


def downsample(series, stride: int):
    return series[::stride]


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    run_dir = Path(sys.argv[1])
    t0 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.8
    t1 = float(sys.argv[3]) if len(sys.argv) > 3 else 1.9
    probes = run_dir / "probes.csv"
    series = load_tip_y(probes)
    full = metrics_from(series, 0.0, 2.0)
    win = metrics_from(series, t0, t1)
    sens = {}
    for stride in (1, 2, 4):
        sens[f"stride_{stride}"] = metrics_from(downsample(series, stride), t0, t1)
    # relative change vs stride 1
    base_amp = sens["stride_1"].get("amplitude_mean_half_peak_trough")
    base_T = sens["stride_1"].get("period_median_peak_peak")
    for k, v in sens.items():
        if base_amp and v.get("amplitude_mean_half_peak_trough") is not None:
            v["amp_rel_delta_vs_stride1"] = (v["amplitude_mean_half_peak_trough"] - base_amp) / abs(base_amp)
        if base_T and v.get("period_median_peak_peak") is not None:
            v["period_rel_delta_vs_stride1"] = (v["period_median_peak_peak"] - base_T) / abs(base_T)
    out = {
        "run_dir": str(run_dir),
        "window": [t0, t1],
        "overview_0_2": full,
        "window_metrics": win,
        "downsample_sensitivity": sens,
        "note": "ENOG table comparison not embedded; compare period/amplitude manually to ENOG §4.1",
    }
    out_path = run_dir / "tip_metrics.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    print(f"wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
