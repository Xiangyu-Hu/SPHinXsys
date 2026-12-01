#!/usr/bin/env bash
# Compare SPH Hall-height phase CSV to Hall LDA reference.
# Usage: run_hall_compare.sh path/to/sph_hall_height.csv [out_dir]
# Default out_dir: alongside the SPH CSV under output/compare_hall_height (not under docs/).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
KIT="$(cd "$HERE/.." && pwd)"
SPH_CSV="${1:?usage: $0 path/to/sph_hall_height.csv [out_dir]}"
SPH_CSV="$(cd "$(dirname "$SPH_CSV")" && pwd)/$(basename "$SPH_CSV")"
OUT="${2:-$(dirname "$SPH_CSV")/compare_hall_height}"
mkdir -p "$OUT"
python3 "$HERE/compare_velocity.py" \
  "$KIT/reference/RUSHTON_RE28_HALL_EXP_RICE_FIG4_5A.csv" \
  "$SPH_CSV" \
  "$OUT"
echo "Wrote $OUT/velocity_summary.csv"
cat "$OUT/velocity_summary.csv"
