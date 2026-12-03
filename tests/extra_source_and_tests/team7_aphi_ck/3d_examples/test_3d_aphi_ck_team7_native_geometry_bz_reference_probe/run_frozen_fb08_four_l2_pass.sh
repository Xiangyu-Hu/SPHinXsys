#!/usr/bin/env bash
# Wrapper: canonical script lives at team7_aphi_ck/run_frozen_fb08_four_l2_pass.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec bash "$HERE/../../../run_frozen_fb08_four_l2_pass.sh" "$@"
