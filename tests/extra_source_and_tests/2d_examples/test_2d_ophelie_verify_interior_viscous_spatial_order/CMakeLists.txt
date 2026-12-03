# KEEP · OPHELIE spatial-order verification · 2D interior viscous (dual-periodic, no walls)
STRING(REGEX REPLACE ".*/(.*)" "\\1" CURRENT_FOLDER ${CMAKE_CURRENT_SOURCE_DIR})
PROJECT("${CURRENT_FOLDER}")

SET(EXECUTABLE_OUTPUT_PATH "${PROJECT_BINARY_DIR}/bin/")

add_executable(${PROJECT_NAME} test_2d_ophelie_verify_interior_viscous_spatial_order.cpp)
target_link_libraries(${PROJECT_NAME} sphinxsys_2d)

set_target_properties(${PROJECT_NAME} PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY "${EXECUTABLE_OUTPUT_PATH}")

add_test(NAME ${PROJECT_NAME}
  COMMAND ${PROJECT_NAME} --levels=20,40,80
  WORKING_DIRECTORY ${EXECUTABLE_OUTPUT_PATH})
set_tests_properties(${PROJECT_NAME} PROPERTIES LABELS "ophelie;spatial-order;viscous;interior;verification")
