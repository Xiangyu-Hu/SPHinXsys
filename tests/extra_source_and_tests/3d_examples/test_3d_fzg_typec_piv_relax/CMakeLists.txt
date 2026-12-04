STRING(REGEX REPLACE ".*/(.*)" "\\1" CURRENT_FOLDER ${CMAKE_CURRENT_SOURCE_DIR})
PROJECT("${CURRENT_FOLDER}")

SET(LIBRARY_OUTPUT_PATH ${PROJECT_BINARY_DIR}/lib)
SET(EXECUTABLE_OUTPUT_PATH "${PROJECT_BINARY_DIR}/bin/")
SET(BUILD_DATA_PATH "${EXECUTABLE_OUTPUT_PATH}/data")
SET(BUILD_RELOAD_PATH "${EXECUTABLE_OUTPUT_PATH}/reload")

# STLs live once, next to the ck case.
set(FZG_DATA "${CMAKE_CURRENT_SOURCE_DIR}/../test_3d_fzg_typec_piv_ck/data")
file(MAKE_DIRECTORY ${BUILD_DATA_PATH})
file(MAKE_DIRECTORY ${BUILD_RELOAD_PATH})
file(COPY ${FZG_DATA}/ DESTINATION ${BUILD_DATA_PATH})

add_executable(${PROJECT_NAME} test_3d_fzg_typec_piv_relax.cpp)
target_link_libraries(${PROJECT_NAME} sphinxsys_3d extra_sources_3d)

add_custom_command(TARGET ${PROJECT_NAME} POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory
            ${FZG_DATA}
            ${BUILD_DATA_PATH})

if(SPHINXSYS_USE_SYCL)
    file(GLOB UR_LOADER_CANDIDATES "/opt/intel/oneapi/compiler/*/lib/libur_loader.so*")
    list(SORT UR_LOADER_CANDIDATES)
    if(UR_LOADER_CANDIDATES)
        set(UR_LOADER_LIBRARY "")
        foreach(_cand IN LISTS UR_LOADER_CANDIDATES)
            if(_cand MATCHES "libur_loader\\.so\\.0\\.11")
                set(UR_LOADER_LIBRARY "${_cand}")
                break()
            endif()
        endforeach()
        if(NOT UR_LOADER_LIBRARY)
            list(GET UR_LOADER_CANDIDATES -1 UR_LOADER_LIBRARY)
        endif()
        target_link_libraries(${PROJECT_NAME} ${UR_LOADER_LIBRARY})
    endif()
endif()

set_target_properties(${PROJECT_NAME} PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY "${EXECUTABLE_OUTPUT_PATH}")
