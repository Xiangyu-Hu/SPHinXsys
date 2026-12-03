# Unique target name: repo already has 3d_examples/particle_generation_em.
set(TEAM7_APHI_PARTICLE_GEN_TARGET particle_generation_em_team7_aphi)
project(${TEAM7_APHI_PARTICLE_GEN_TARGET})

SET(LIBRARY_OUTPUT_PATH ${PROJECT_BINARY_DIR}/lib)
SET(EXECUTABLE_OUTPUT_PATH "${PROJECT_BINARY_DIR}/bin/")
SET(BUILD_INPUT_PATH "${EXECUTABLE_OUTPUT_PATH}/input")

file(MAKE_DIRECTORY ${BUILD_INPUT_PATH})
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/data)
  file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/data/ DESTINATION ${BUILD_INPUT_PATH})
endif()
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/input/comsol_team7_raw)
  file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/input/comsol_team7_raw/ DESTINATION ${BUILD_INPUT_PATH}/comsol_team7_raw)
endif()

# Install frozen reload_cases next to this tool's bin for local regenerations / copies.
if(DEFINED TEAM7_APHI_CK_FROZEN_RELOAD_CASES AND EXISTS "${TEAM7_APHI_CK_FROZEN_RELOAD_CASES}")
  file(COPY "${TEAM7_APHI_CK_FROZEN_RELOAD_CASES}/"
       DESTINATION "${EXECUTABLE_OUTPUT_PATH}/reload_cases")
endif()

add_executable(${TEAM7_APHI_PARTICLE_GEN_TARGET} particle_generation_em.cpp)
target_link_libraries(${TEAM7_APHI_PARTICLE_GEN_TARGET} PRIVATE sphinxsys_3d team7_aphi_ck_electromagnetics)
set_target_properties(${TEAM7_APHI_PARTICLE_GEN_TARGET} PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY "${EXECUTABLE_OUTPUT_PATH}")
