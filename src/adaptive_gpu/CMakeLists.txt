set(SPHINXSYS_ADAPTIVE_GPU_SOURCES
    adaptive_gpu_runtime.cu
    adaptive_gpu_backend.cu
    adaptive_gpu_validate.cpp
    impl/host_band.cu
    impl/query_resident.cu
    impl/adaptive_tree.cu
    impl/leaf_classify.cu
    impl/arborx_bvh.cpp
    impl/arborx_query.cpp
    impl/device_tables.cu
    impl/device_contain.cu
    impl/device_neighborhood.cu
    impl/pseudonormal.cpp
    impl/point_triangle.cpp
    impl/build_diag.cpp)

add_library(sphinxsys_adaptive_gpu STATIC ${SPHINXSYS_ADAPTIVE_GPU_SOURCES})

target_include_directories(sphinxsys_adaptive_gpu
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    PRIVATE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/impl>)

# Kokkos imported target on this machine requires cxx_std_20.
set_target_properties(sphinxsys_adaptive_gpu PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    CUDA_SEPARABLE_COMPILATION OFF
    CUDA_STANDARD 20
    CUDA_STANDARD_REQUIRED ON
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON)
if(DEFINED Kokkos_CUDA_ARCHITECTURES AND NOT Kokkos_CUDA_ARCHITECTURES STREQUAL "")
    set_property(TARGET sphinxsys_adaptive_gpu PROPERTY CUDA_ARCHITECTURES ${Kokkos_CUDA_ARCHITECTURES})
endif()

# Keep Kokkos/CUDA usage requirements inside this library so sphinxsys_3d
# host translation units stay on the normal C++ compiler.
target_compile_features(sphinxsys_adaptive_gpu PRIVATE cxx_std_20)
# Kokkos imported flags are attached to CXX only; these .cu files compile as CUDA.
target_compile_options(sphinxsys_adaptive_gpu PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>
    $<$<COMPILE_LANGUAGE:CUDA>:-expt-relaxed-constexpr>
    $<$<COMPILE_LANGUAGE:CUDA>:-O3>)
target_link_libraries(sphinxsys_adaptive_gpu
    PUBLIC
        CUDA::cudart
        $<LINK_ONLY:Kokkos::kokkos>
        $<LINK_ONLY:ArborX::ArborX>
    PRIVATE
        Kokkos::kokkos
        ArborX::ArborX)

if(SPHINXSYS_BUILD_TESTS)
add_library(sphinxsys_adaptive_gpu_instrumented STATIC
    ${SPHINXSYS_ADAPTIVE_GPU_SOURCES}
    test_alloc_hooks.cu)
target_include_directories(sphinxsys_adaptive_gpu_instrumented
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    PRIVATE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/impl>)
set_target_properties(sphinxsys_adaptive_gpu_instrumented PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    CUDA_SEPARABLE_COMPILATION OFF
    CUDA_STANDARD 20
    CUDA_STANDARD_REQUIRED ON
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON)
if(DEFINED Kokkos_CUDA_ARCHITECTURES AND NOT Kokkos_CUDA_ARCHITECTURES STREQUAL "")
    set_property(TARGET sphinxsys_adaptive_gpu_instrumented PROPERTY CUDA_ARCHITECTURES ${Kokkos_CUDA_ARCHITECTURES})
endif()
target_compile_definitions(sphinxsys_adaptive_gpu_instrumented PRIVATE SPHINXSYS_ADAPTIVE_GPU_TEST)
target_compile_features(sphinxsys_adaptive_gpu_instrumented PRIVATE cxx_std_20)
target_compile_options(sphinxsys_adaptive_gpu_instrumented PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>
    $<$<COMPILE_LANGUAGE:CUDA>:-expt-relaxed-constexpr>
    $<$<COMPILE_LANGUAGE:CUDA>:-O3>)
target_link_libraries(sphinxsys_adaptive_gpu_instrumented
    PUBLIC
        CUDA::cudart
        $<LINK_ONLY:Kokkos::kokkos>
        $<LINK_ONLY:ArborX::ArborX>
    PRIVATE
        Kokkos::kokkos
        ArborX::ArborX)

add_library(sphinxsys_adaptive_gpu_test_backend STATIC
    adaptive_gpu_test_backend.cu
    adaptive_gpu_probe.cu)
target_include_directories(sphinxsys_adaptive_gpu_test_backend
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>)
set_target_properties(sphinxsys_adaptive_gpu_test_backend PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    CUDA_STANDARD 20
    CXX_STANDARD 20)
if(DEFINED Kokkos_CUDA_ARCHITECTURES AND NOT Kokkos_CUDA_ARCHITECTURES STREQUAL "")
    set_property(TARGET sphinxsys_adaptive_gpu_test_backend PROPERTY CUDA_ARCHITECTURES ${Kokkos_CUDA_ARCHITECTURES})
endif()
target_compile_options(sphinxsys_adaptive_gpu_test_backend PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>
    $<$<COMPILE_LANGUAGE:CUDA>:-expt-relaxed-constexpr>)
# Test helpers do not pick a GPU implementation. The final executable
# supplies either the production or the instrumented archive.
target_link_libraries(sphinxsys_adaptive_gpu_test_backend
    PRIVATE
        CUDA::cudart
        Kokkos::kokkos
        ArborX::ArborX)
endif()
