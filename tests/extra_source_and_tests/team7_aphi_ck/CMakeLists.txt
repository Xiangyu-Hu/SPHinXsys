# Isolated TEAM7 A-phi CK stack (from ~/sphinxsys).
# NOT linked into Ophelie / electromagnetic_ophelie / generic extra_sources_3d.

option(SPHINXSYS_BUILD_TEAM7_APHI_CK
  "Build isolated TEAM7 A-phi CK Bz reference probe (+ particle_generation_em)"
  ON)

if(NOT SPHINXSYS_BUILD_TEAM7_APHI_CK)
  return()
endif()

if(NOT SPHINXSYS_3D)
  message(WARNING "SPHINXSYS_BUILD_TEAM7_APHI_CK ignored: SPHINXSYS_3D is OFF")
  return()
endif()

# Header-only electromagnetic_dynamics tree; include root exposes
# #include "electromagnetic_dynamics/..."
add_library(team7_aphi_ck_electromagnetics INTERFACE)
target_include_directories(team7_aphi_ck_electromagnetics INTERFACE
  ${CMAKE_CURRENT_SOURCE_DIR}/extra_src_shared
  ${CMAKE_CURRENT_SOURCE_DIR}/extra_src_shared/electromagnetic_dynamics
  ${CMAKE_CURRENT_SOURCE_DIR}/extra_src_shared/electromagnetic_dynamics/alternate_krylov
  ${CMAKE_CURRENT_SOURCE_DIR}/extra_src_shared/electromagnetic_dynamics/benchmark
  ${CMAKE_CURRENT_SOURCE_DIR}/extra_src_shared/electromagnetic_dynamics/diagnostics
  ${CMAKE_CURRENT_SOURCE_DIR}/extra_src_shared/electromagnetic_dynamics/test_helpers
)
target_link_libraries(team7_aphi_ck_electromagnetics INTERFACE sphinxsys_3d)

set(TEAM7_APHI_CK_ROOT ${CMAKE_CURRENT_SOURCE_DIR})
set(TEAM7_APHI_CK_EXAMPLES_DIR ${CMAKE_CURRENT_SOURCE_DIR}/3d_examples)
set(TEAM7_APHI_CK_FROZEN_RELOAD_CASES
  ${CMAKE_CURRENT_SOURCE_DIR}/frozen_assets/reload_cases)

add_subdirectory(3d_examples/particle_generation_em)
add_subdirectory(3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe)

message(STATUS "TEAM7 A-phi CK: isolated under tests/extra_source_and_tests/team7_aphi_ck")
