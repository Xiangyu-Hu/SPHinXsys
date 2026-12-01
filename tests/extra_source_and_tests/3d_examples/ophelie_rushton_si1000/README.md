# Ophelie Rushton Si1000 — runnable kit

Independent Si1000 Rushton validation (Hall Re≈28). **Build and run live under this tree’s sibling cases**, not under `docs/`.

| Path | Role |
|------|------|
| `../test_3d_ophelie_rushton_si1000_glass_relax/` | Lattice / relax → `Reload.xml` (`data/*.stl`) |
| `../test_3d_ophelie_rushton_si1000_rigid/` | Isothermal prescribed-rigid transient |
| `../../extra_src/shared/electromagnetic_ophelie/electromagnetic_ophelie_rushton_*.h` | Geometry + phase probe |
| `tools/` | `compare_velocity.py`, `run_hall_compare.sh`, `check_geometry.py` |
| `reference/` | Hall LDA CSV (tracked); large PDFs/zips stay local |
| `configs/` | Nominal JSON (documentation of case knobs) |
| `geometry/` | Preprocess script + mm STL sources |

Docs / plans only: `docs/ophelie/tests/Mechanical stirring/` (`STATUS_zh.md`, `RUNBOOK_4090.md`, task/plan markdown).

## Build & run (from an existing OPHELIE SYCL build tree)

```bash
export OPHELIE_BUILD=/path/to/build-rushton   # or your build dir
KIT="$OPHELIE_BUILD/../tests/extra_source_and_tests/3d_examples/ophelie_rushton_si1000"
# If build is out-of-source, KIT is the source path:
KIT=/path/to/Ophelie-software/tests/extra_source_and_tests/3d_examples/ophelie_rushton_si1000

cmake --build "$OPHELIE_BUILD" --target \
  test_3d_ophelie_rushton_si1000_glass_relax \
  test_3d_ophelie_rushton_si1000_rigid -j"$(nproc)"

RELAX=$OPHELIE_BUILD/tests/extra_source_and_tests/3d_examples/test_3d_ophelie_rushton_si1000_glass_relax/bin
RUN=$OPHELIE_BUILD/tests/extra_source_and_tests/3d_examples/test_3d_ophelie_rushton_si1000_rigid/bin

cd "$RELAX"
./test_3d_ophelie_rushton_si1000_glass_relax \
  --geometry=hall_nominal --bodies=all \
  --dp=0.0005 --freeboard=0.005 --relax-steps=300

cd "$RUN"
./test_3d_ophelie_rushton_si1000_rigid \
  --geometry=hall_nominal \
  --reload-dir="$RELAX/reload" \
  --dp=0.0005 --freeboard=0.005 \
  --hydrostatic-ic --hydro-settle=0.05 \
  --end-time=0.5 --omega-ramp=0.05 --omega-sign=-1 \
  --sample-start-revs=8 --sample-stop-revs=18 --sample-every=2 \
  --breach-every=25 --no-state-recording

# Compare (writes under RUN/output/compare_* — gitignored)
"$KIT/tools/run_hall_compare.sh" "$RUN/output/sph_hall_height.csv" \
  "$RUN/output/compare_hall_height"
```

**Do not commit** `output/`, `reload/`, `*.vtp`, monitor/summary, or compare CSV dumps.
