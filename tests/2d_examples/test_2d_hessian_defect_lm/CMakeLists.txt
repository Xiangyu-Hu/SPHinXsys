CMAKE_MINIMUM_REQUIRED(VERSION 3.10)
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${SPHINXSYS_PROJECT_DIR}/cmake) # main (top) cmake dir

set(CMAKE_VERBOSE_MAKEFILE on)

STRING(REGEX REPLACE ".*/(.*)" "\\1" CURRENT_FOLDER ${CMAKE_CURRENT_SOURCE_DIR})
PROJECT("${CURRENT_FOLDER}")

SET(EXECUTABLE_OUTPUT_PATH "${PROJECT_BINARY_DIR}/bin/")
SET(LIBRARY_OUTPUT_PATH ${PROJECT_BINARY_DIR}/lib)

aux_source_directory(. DIR_SRCS)
ADD_EXECUTABLE(${PROJECT_NAME} ${DIR_SRCS})
set_target_properties(${PROJECT_NAME} PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY "${EXECUTABLE_OUTPUT_PATH}")
target_link_libraries(${PROJECT_NAME} sphinxsys_2d)

# Regression test at dp 0.1 with the continuation rho = 0.25, 0.45, 0.6 (the direct rho = 0.6 run stalls at this
# resolution from the P-relaxed state of seed 1234). It runs the P relaxation, the optimization and the gradient
# comparison; settings and the other resolutions: README.md.
add_test(NAME ${PROJECT_NAME}_dp0.1 COMMAND ${PROJECT_NAME} --state_recording=${TEST_STATE_RECORDING}
    WORKING_DIRECTORY ${EXECUTABLE_OUTPUT_PATH})
set_tests_properties(${PROJECT_NAME}_dp0.1 PROPERTIES ENVIRONMENT "DEFECT_DP=0.1;DEFECT_RHO=0.25,0.45,0.6")

# A start that violates the spacing constraint (limit 0.99 dp, the P-relaxed state has smaller distances) must be reported as
# such, not as a failure of the optimization, and nothing may be optimized.
add_test(NAME ${PROJECT_NAME}_infeasible_start COMMAND ${PROJECT_NAME} --state_recording=${TEST_STATE_RECORDING}
    WORKING_DIRECTORY ${EXECUTABLE_OUTPUT_PATH})
set_tests_properties(${PROJECT_NAME}_infeasible_start PROPERTIES
    ENVIRONMENT "DEFECT_DP=0.1;DEFECT_NN_MIN=0.99;DEFECT_EXPECT_INFEASIBLE=1")
