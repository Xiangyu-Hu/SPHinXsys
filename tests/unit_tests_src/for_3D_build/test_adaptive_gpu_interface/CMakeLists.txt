STRING(REGEX REPLACE ".*/(.*)" "\\1" CURRENT_FOLDER ${CMAKE_CURRENT_SOURCE_DIR})
PROJECT("${CURRENT_FOLDER}")

SET(EXECUTABLE_OUTPUT_PATH "${PROJECT_BINARY_DIR}/bin/")

# Default-interface coverage is built with GPU OFF or ON. GPU-only drivers
# (fail inject, six-case numerical dump, Kokkos session object) stay behind
# SPHINXSYS_USE_ADAPTIVE_GPU so OFF never compiles private GPU headers.

ADD_EXECUTABLE(${PROJECT_NAME} test_adaptive_gpu_interface.cpp)
target_link_libraries(${PROJECT_NAME} sphinxsys_3d GTest::gtest GTest::gtest_main)
if(SPHINXSYS_USE_ADAPTIVE_GPU)
    # GPU archive must precede the test helper archive. Both instantiate ArborX
    # CUDA templates as weak symbols; the first archive on the link line wins.
    target_link_libraries(${PROJECT_NAME}
        sphinxsys_adaptive_gpu sphinxsys_adaptive_gpu_test_backend)
    target_include_directories(${PROJECT_NAME} PRIVATE ${SPHINXSYS_PROJECT_DIR}/src/adaptive_gpu)
    target_compile_definitions(${PROJECT_NAME} PRIVATE SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER)
endif()
add_test(NAME ${PROJECT_NAME} COMMAND ${PROJECT_NAME} WORKING_DIRECTORY ${EXECUTABLE_OUTPUT_PATH})

ADD_EXECUTABLE(test_adaptive_gpu_runtime_owned test_adaptive_gpu_runtime_owned.cpp)
target_link_libraries(test_adaptive_gpu_runtime_owned sphinxsys_3d)
if(SPHINXSYS_USE_ADAPTIVE_GPU)
    target_link_libraries(test_adaptive_gpu_runtime_owned
        sphinxsys_adaptive_gpu sphinxsys_adaptive_gpu_test_backend)
    target_include_directories(test_adaptive_gpu_runtime_owned PRIVATE ${SPHINXSYS_PROJECT_DIR}/src/adaptive_gpu)
    target_compile_definitions(test_adaptive_gpu_runtime_owned PRIVATE SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER)
endif()

ADD_EXECUTABLE(test_adaptive_gpu_runtime_external test_adaptive_gpu_runtime_external.cpp)
target_link_libraries(test_adaptive_gpu_runtime_external sphinxsys_3d)
if(SPHINXSYS_USE_ADAPTIVE_GPU)
    add_library(kokkos_external_session STATIC kokkos_external_session.cu)
    target_include_directories(kokkos_external_session PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    set_target_properties(kokkos_external_session PROPERTIES
        POSITION_INDEPENDENT_CODE ON
        CUDA_STANDARD 20
        CXX_STANDARD 20)
    if(DEFINED Kokkos_CUDA_ARCHITECTURES AND NOT Kokkos_CUDA_ARCHITECTURES STREQUAL "")
        set_property(TARGET kokkos_external_session PROPERTY CUDA_ARCHITECTURES ${Kokkos_CUDA_ARCHITECTURES})
    endif()
    target_compile_options(kokkos_external_session PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>
        $<$<COMPILE_LANGUAGE:CUDA>:-expt-relaxed-constexpr>)
    target_link_libraries(kokkos_external_session PRIVATE Kokkos::kokkos)
    target_link_libraries(test_adaptive_gpu_runtime_external
        sphinxsys_adaptive_gpu sphinxsys_adaptive_gpu_test_backend kokkos_external_session)
    target_include_directories(test_adaptive_gpu_runtime_external PRIVATE
        ${SPHINXSYS_PROJECT_DIR}/src/adaptive_gpu
        ${CMAKE_CURRENT_SOURCE_DIR})
    target_compile_definitions(test_adaptive_gpu_runtime_external PRIVATE SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER)
endif()

ADD_EXECUTABLE(test_minimal_consumer test_minimal_consumer.cpp)
target_link_libraries(test_minimal_consumer sphinxsys_3d)

ADD_EXECUTABLE(test_cpu_regression_3d test_cpu_regression_3d.cpp)
target_link_libraries(test_cpu_regression_3d sphinxsys_3d)

if(SPHINXSYS_USE_ADAPTIVE_GPU)
    ADD_EXECUTABLE(test_adaptive_gpu_fail_inject test_adaptive_gpu_fail_inject.cpp)
    set_property(TARGET test_adaptive_gpu_fail_inject PROPERTY SPHINXSYS_AGPU_BACKEND instrumented)
    target_link_libraries(test_adaptive_gpu_fail_inject
        sphinxsys_3d sphinxsys_adaptive_gpu_instrumented sphinxsys_adaptive_gpu_test_backend)
    target_include_directories(test_adaptive_gpu_fail_inject PRIVATE ${SPHINXSYS_PROJECT_DIR}/src/adaptive_gpu)
    target_compile_definitions(test_adaptive_gpu_fail_inject PRIVATE SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER)
    add_test(NAME test_adaptive_gpu_fail_inject COMMAND test_adaptive_gpu_fail_inject
             WORKING_DIRECTORY ${EXECUTABLE_OUTPUT_PATH})

    ADD_EXECUTABLE(test_adaptive_gpu_small_cases test_adaptive_gpu_small_cases.cpp)
    target_link_libraries(test_adaptive_gpu_small_cases sphinxsys_3d)
    target_include_directories(test_adaptive_gpu_small_cases PRIVATE ${SPHINXSYS_PROJECT_DIR}/src/adaptive_gpu)
    target_compile_definitions(test_adaptive_gpu_small_cases PRIVATE SPHINXSYS_ADAPTIVE_GPU_TEST_DRIVER)
    add_test(NAME test_adaptive_gpu_small_cases COMMAND test_adaptive_gpu_small_cases
             WORKING_DIRECTORY ${EXECUTABLE_OUTPUT_PATH})
endif()
