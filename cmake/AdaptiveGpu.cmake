# Optional Adaptive GPU backend. Included only when SPHINXSYS_USE_ADAPTIVE_GPU is ON.
enable_language(CUDA)
find_package(CUDAToolkit REQUIRED)

find_package(Kokkos REQUIRED)
find_package(ArborX REQUIRED)

if(NOT Kokkos_ENABLE_CUDA)
    message(FATAL_ERROR "SPHINXSYS_USE_ADAPTIVE_GPU requires a Kokkos installation with CUDA enabled.")
endif()

if((NOT DEFINED CMAKE_CUDA_ARCHITECTURES OR CMAKE_CUDA_ARCHITECTURES STREQUAL "") AND
   DEFINED Kokkos_CUDA_ARCHITECTURES AND NOT Kokkos_CUDA_ARCHITECTURES STREQUAL "")
    set(CMAKE_CUDA_ARCHITECTURES "${Kokkos_CUDA_ARCHITECTURES}" CACHE STRING
        "CUDA architectures inherited from the imported Kokkos package" FORCE)
endif()

message(STATUS "Adaptive GPU: Kokkos ${Kokkos_VERSION} CUDA=${Kokkos_ENABLE_CUDA}")
message(STATUS "Adaptive GPU: ArborX ${ArborX_VERSION}")
message(STATUS "Adaptive GPU: CUDA toolkit ${CUDAToolkit_VERSION}")
