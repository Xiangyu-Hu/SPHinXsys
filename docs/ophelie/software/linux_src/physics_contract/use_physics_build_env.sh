# Source before launching the desktop / run.py so nc_run uses the physics-tree Doc245 binary
# until that commit is merged into this software branch.
#
#   source docs/ophelie/software/linux_src/physics_contract/use_physics_build_env.sh
#
export OPHELIE_BUILD="${OPHELIE_BUILD:-$HOME/SPHinXsys/build}"
export OPHELIE_BIN_NC_RUN="${OPHELIE_BIN_NC_RUN:-$OPHELIE_BUILD/tests/extra_source_and_tests/3d_examples/test_3d_ophelie_french_natural_convection_frozen_q/bin/test_3d_ophelie_french_natural_convection_frozen_q}"
echo "OPHELIE_BUILD=$OPHELIE_BUILD"
echo "OPHELIE_BIN_NC_RUN=$OPHELIE_BIN_NC_RUN"
test -x "$OPHELIE_BIN_NC_RUN" && echo "nc_run binary: OK" || echo "nc_run binary: MISSING"
