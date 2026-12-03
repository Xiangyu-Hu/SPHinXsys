STRING(REGEX REPLACE ".*/(.*)" "\\1" CURRENT_FOLDER ${CMAKE_CURRENT_SOURCE_DIR})
PROJECT("${CURRENT_FOLDER}")
SET(EXECUTABLE_OUTPUT_PATH "${PROJECT_BINARY_DIR}/bin/")
SET(BUILD_INPUT_PATH "${EXECUTABLE_OUTPUT_PATH}/input")
SET(BUILD_RELOAD_PATH "${EXECUTABLE_OUTPUT_PATH}/reload")
SET(BUILD_REFERENCE_PATH "${EXECUTABLE_OUTPUT_PATH}/reference_data/team7")

file(MAKE_DIRECTORY ${BUILD_INPUT_PATH})
file(MAKE_DIRECTORY ${BUILD_RELOAD_PATH})
file(MAKE_DIRECTORY ${BUILD_REFERENCE_PATH})

# Prefer frozen assets shipped with this isolated kit; fall back to sync cmake logic.
if(DEFINED TEAM7_APHI_CK_FROZEN_RELOAD_CASES AND EXISTS "${TEAM7_APHI_CK_FROZEN_RELOAD_CASES}/multires_legacy_dp3_l2_fb08")
  set(TEAM7_NATIVE_RELOAD_DIR
    "${TEAM7_APHI_CK_FROZEN_RELOAD_CASES}/multires_legacy_dp3_l2_fb08"
    CACHE PATH "TEAM7 native SI reload XML dir" FORCE)
endif()

include(${CMAKE_CURRENT_SOURCE_DIR}/../cmake/team7_native_reload_sync.cmake)

# Also stage reload_cases aliases used by --team7-reload-case=
if(DEFINED TEAM7_APHI_CK_FROZEN_RELOAD_CASES AND EXISTS "${TEAM7_APHI_CK_FROZEN_RELOAD_CASES}")
  file(COPY "${TEAM7_APHI_CK_FROZEN_RELOAD_CASES}/"
       DESTINATION "${EXECUTABLE_OUTPUT_PATH}/reload_cases")
endif()

add_executable(${PROJECT_NAME} test_3d_aphi_ck_team7_native_geometry_bz_reference_probe.cpp)
target_link_libraries(${PROJECT_NAME} PRIVATE sphinxsys_3d team7_aphi_ck_electromagnetics)
set_target_properties(${PROJECT_NAME} PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY "${EXECUTABLE_OUTPUT_PATH}")
