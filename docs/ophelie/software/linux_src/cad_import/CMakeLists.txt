cmake_minimum_required(VERSION 3.16)
project(ophelie_cad_import LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Prefer an explicit OCCT prefix (vcpkg or extracted debs). Never touches repo /src.
set(OPHELIE_OCCT_ROOT "" CACHE PATH "OCCT prefix containing include/opencascade and lib/")
if(OPHELIE_OCCT_ROOT STREQUAL "")
  if(DEFINED ENV{OPHELIE_OCCT_ROOT} AND NOT "$ENV{OPHELIE_OCCT_ROOT}" STREQUAL "")
    set(OPHELIE_OCCT_ROOT "$ENV{OPHELIE_OCCT_ROOT}")
  elseif(EXISTS "/home/ubuntu/vcpkg/installed/x64-linux/share/opencascade/OpenCASCADEConfig.cmake")
    set(OPHELIE_OCCT_ROOT "/home/ubuntu/vcpkg/installed/x64-linux")
  elseif(EXISTS "D:/VCPKG/vcpkg/installed/x64-windows/share/opencascade/OpenCASCADEConfig.cmake")
    set(OPHELIE_OCCT_ROOT "D:/VCPKG/vcpkg/installed/x64-windows")
  elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../third_party/occt/usr/include/opencascade/STEPControl_Reader.hxx")
    set(OPHELIE_OCCT_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../third_party/occt/usr")
  endif()
endif()

if(OPHELIE_OCCT_ROOT STREQUAL "")
  message(FATAL_ERROR "Set -DOPHELIE_OCCT_ROOT=... to an OCCT install (vcpkg x64-linux/x64-windows or third_party/occt/usr)")
endif()

list(PREPEND CMAKE_PREFIX_PATH "${OPHELIE_OCCT_ROOT}")

find_package(OpenCASCADE CONFIG REQUIRED)
find_package(Freetype REQUIRED)

message(STATUS "OpenCASCADE ${OpenCASCADE_MAJOR_VERSION}.${OpenCASCADE_MINOR_VERSION}.${OpenCASCADE_MAINTENANCE_VERSION}")
message(STATUS "  include: ${OpenCASCADE_INCLUDE_DIR}")
message(STATUS "  libdir:  ${OpenCASCADE_LIBRARY_DIR}")

add_executable(ophelie-cad-import
  src/main.cpp
  src/sha256.cpp
  src/sha256.hpp
)

target_include_directories(ophelie-cad-import PRIVATE
  "${OpenCASCADE_INCLUDE_DIR}"
  "${CMAKE_CURRENT_SOURCE_DIR}/src"
)

# OCCT 7.8 (vcpkg): TKDESTEP / TKDEIGES / TKDESTL
# OCCT 7.6 (deb):   TKSTEP  / TKIGES  / TKSTL
set(_occt_candidates
  TKDESTL TKSTL
  TKDESTEP TKSTEP TKSTEP209 TKSTEPAttr TKSTEPBase
  TKDEIGES TKIGES
  TKDE TKXSBase
  TKMesh
  TKShHealing
  TKTopAlgo TKGeomAlgo
  TKBO TKBool TKPrim
  TKBRep TKGeomBase TKG3d TKG2d
  TKMath TKernel
)

set(_occt_link "")
foreach(_lib IN LISTS _occt_candidates)
  if(EXISTS "${OpenCASCADE_LIBRARY_DIR}/lib${_lib}${CMAKE_SHARED_LIBRARY_SUFFIX}"
     OR EXISTS "${OpenCASCADE_LIBRARY_DIR}/lib${_lib}.a"
     OR EXISTS "${OpenCASCADE_LIBRARY_DIR}/lib${_lib}.so"
     OR EXISTS "${OpenCASCADE_LIBRARY_DIR}/${_lib}.lib"
     OR EXISTS "${OpenCASCADE_LIBRARY_DIR}/${_lib}${CMAKE_SHARED_LIBRARY_SUFFIX}")
    list(APPEND _occt_link "${_lib}")
  endif()
endforeach()

# Deduplicate while preserving order
list(REMOVE_DUPLICATES _occt_link)
if(_occt_link STREQUAL "")
  message(FATAL_ERROR "No OCCT toolkit libraries found under ${OpenCASCADE_LIBRARY_DIR}")
endif()
message(STATUS "  linking: ${_occt_link}")

target_link_directories(ophelie-cad-import PRIVATE "${OpenCASCADE_LIBRARY_DIR}")
target_link_libraries(ophelie-cad-import PRIVATE
  ${_occt_link}
  Freetype::Freetype
  ${CMAKE_DL_LIBS}
)
if(UNIX AND NOT APPLE)
  target_link_libraries(ophelie-cad-import PRIVATE pthread)
endif()

# Static OCCT may need fontconfig / zlib via freetype's interface; pull common deps.
find_package(ZLIB)
if(ZLIB_FOUND)
  target_link_libraries(ophelie-cad-import PRIVATE ZLIB::ZLIB)
endif()

install(TARGETS ophelie-cad-import RUNTIME DESTINATION bin)
