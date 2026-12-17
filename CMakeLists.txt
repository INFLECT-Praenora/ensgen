cmake_minimum_required(VERSION 3.20)
# The version is set once, in the public header (ENSGEN_VERSION_MAJOR/MINOR/PATCH).
file(STRINGS ${CMAKE_CURRENT_LIST_DIR}/include/ensgen.h _ensgen_version_lines
  REGEX "^#define ENSGEN_VERSION_(MAJOR|MINOR|PATCH) [0-9]+$")
foreach(_part MAJOR MINOR PATCH)
  string(REGEX MATCH "ENSGEN_VERSION_${_part} ([0-9]+)" _m "${_ensgen_version_lines}")
  if(NOT _m)
    message(FATAL_ERROR "ENSGEN_VERSION_${_part} not found in include/ensgen.h")
  endif()
  set(_ensgen_version_${_part} ${CMAKE_MATCH_1})
endforeach()
project(ensgen
  VERSION ${_ensgen_version_MAJOR}.${_ensgen_version_MINOR}.${_ensgen_version_PATCH}
  LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_C_STANDARD 99)

option(ENSGEN_BUILD_TESTS "Build the tests" ON)
option(ENSGEN_WERROR "Treat compiler warnings as errors" OFF)
# Emscripten has no ordinary shared libraries, so only the static library is built there.
if(EMSCRIPTEN)
  set(ENSGEN_SHARED_DEFAULT OFF)
else()
  set(ENSGEN_SHARED_DEFAULT ON)
endif()
# The C API turns C++ exceptions into status codes, so exception catching must be on (Emscripten disables it
# by default).
if(EMSCRIPTEN)
  add_compile_options(-fexceptions)
  add_link_options(-fexceptions)
endif()

option(ENSGEN_BUILD_SHARED "Build the shared library" ${ENSGEN_SHARED_DEFAULT})

# --- SUNDIALS CVODE (spec section 2: the only runtime dependency) ---------------------------------------------
# Uses an installed SUNDIALS 5.x if SUNDIALS_DIR points at one; otherwise downloads the official 5.7.0 release,
# checks its SHA-256, and builds only CVODE as static, position-independent libraries in the build directory.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
find_package(SUNDIALS 5 CONFIG QUIET)
if(NOT SUNDIALS_FOUND)
  include(FetchContent)
  set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
  set(BUILD_STATIC_LIBS ON CACHE BOOL "" FORCE)
  set(BUILD_CVODE ON CACHE BOOL "" FORCE)
  foreach(pkg ARKODE CVODES IDA IDAS KINSOL)
    set(BUILD_${pkg} OFF CACHE BOOL "" FORCE)
  endforeach()
  set(EXAMPLES_ENABLE_C OFF CACHE BOOL "" FORCE)
  set(EXAMPLES_ENABLE_CXX OFF CACHE BOOL "" FORCE)
  set(EXAMPLES_INSTALL OFF CACHE BOOL "" FORCE)
  set(SUNDIALS_INDEX_SIZE 64 CACHE STRING "" FORCE)
  # EnsGen doesn't use SUNDIALS' timers; skipping their check avoids a try_compile project whose
  # cmake_minimum_required(3.0.2) CMake 4 rejects.
  set(SUNDIALS_POSIX_TIMERS OFF CACHE BOOL "" FORCE)
  set(_ensgen_fetch_opts)
  if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.28)
    list(APPEND _ensgen_fetch_opts EXCLUDE_FROM_ALL)
  endif()
  FetchContent_Declare(sundials
    URL https://github.com/LLNL/sundials/releases/download/v5.7.0/sundials-5.7.0.tar.gz
    URL_HASH SHA256=48da7baa8152ddb22aed1b02d82d1dbb4fbfea22acf67634011aa0303a100a43
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    # Short directories: SUNDIALS' nested target directories can exceed the Windows path limit.
    SOURCE_DIR ${CMAKE_BINARY_DIR}/sd-src
    BINARY_DIR ${CMAKE_BINARY_DIR}/sd
    ${_ensgen_fetch_opts})
  FetchContent_MakeAvailable(sundials)
endif()
set(ENSGEN_SUNDIALS_LIBS
  SUNDIALS::cvode_static SUNDIALS::nvecserial_static
  SUNDIALS::sunmatrixdense_static SUNDIALS::sunlinsoldense_static)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)  # DLLs next to the test programs on Windows

configure_file(src/version.hpp.in ${CMAKE_CURRENT_BINARY_DIR}/generated/version.hpp @ONLY)

set(ENSGEN_SOURCES
  src/api.cpp
  src/config.cpp
  src/data.cpp
  src/engine.cpp
  src/ensemble.cpp
  src/export.cpp
  src/expr.cpp
  src/library.cpp
  src/model.cpp
  src/mutate.cpp
  src/run.cpp
)

function(ensgen_warnings target)
  if(MSVC)
    target_compile_options(${target} PRIVATE /W4 /permissive- /utf-8)
    if(ENSGEN_WERROR)
      target_compile_options(${target} PRIVATE /WX)
    endif()
  else()
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    if(ENSGEN_WERROR)
      target_compile_options(${target} PRIVATE -Werror)
    endif()
  endif()
endfunction()

find_package(Threads REQUIRED)
include(GNUInstallDirs)

function(ensgen_library target kind)
  add_library(${target} ${kind} ${ENSGEN_SOURCES})
  target_include_directories(${target}
    PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include> $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_BINARY_DIR}/generated)
  target_link_libraries(${target} PRIVATE ${ENSGEN_SUNDIALS_LIBS})
  # The worker pool (spec section 11). PUBLIC: a static library's users must link the thread library too.
  target_link_libraries(${target} PUBLIC Threads::Threads)
  set_target_properties(${target} PROPERTIES
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
    OUTPUT_NAME ensgen)
  ensgen_warnings(${target})
endfunction()

# Static library: used by the unit tests (they also reach the internal headers).
ensgen_library(ensgen_static STATIC)
target_compile_definitions(ensgen_static PUBLIC ENSGEN_STATIC)
if(MSVC)
  # Avoid a name clash with the shared library's import library ensgen.lib.
  set_target_properties(ensgen_static PROPERTIES OUTPUT_NAME ensgen_static)
endif()

if(ENSGEN_BUILD_SHARED)
  ensgen_library(ensgen SHARED)
  target_compile_definitions(ensgen PRIVATE ENSGEN_BUILDING)
  set_target_properties(ensgen PROPERTIES VERSION ${PROJECT_VERSION} SOVERSION ${PROJECT_VERSION_MAJOR})
endif()

# ensgen::ensgen is what a host links, in this build tree as after find_package(ensgen): the shared library, or
# the static one where there is none (WebAssembly).
if(TARGET ensgen)
  add_library(ensgen::ensgen ALIAS ensgen)
else()
  add_library(ensgen::ensgen ALIAS ensgen_static)
endif()

# --- Install (M10): the shared library, the header, a CMake package and the API reference -----------------------
# `cmake --install build --prefix <dir>` gives <dir>/include/ensgen.h, the library (bin/ensgen.dll and
# lib/ensgen.lib on Windows, lib/libensgen.so.1 or lib/libensgen.1.dylib elsewhere) and
# lib/cmake/ensgen/ensgenConfig.cmake, so a host does find_package(ensgen) and links ensgen::ensgen.
# The static library is not installed: it would need SUNDIALS installed with it.
if(TARGET ensgen)
  include(CMakePackageConfigHelpers)
  set(ENSGEN_INSTALL_CMAKEDIR ${CMAKE_INSTALL_LIBDIR}/cmake/ensgen)
  install(TARGETS ensgen EXPORT ensgenTargets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
  install(FILES include/ensgen.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(EXPORT ensgenTargets NAMESPACE ensgen:: DESTINATION ${ENSGEN_INSTALL_CMAKEDIR})
  configure_package_config_file(cmake/ensgenConfig.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/ensgenConfig.cmake
    INSTALL_DESTINATION ${ENSGEN_INSTALL_CMAKEDIR})
  # Same major version = compatible: the C ABI only grows within a major version.
  write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/ensgenConfigVersion.cmake
    COMPATIBILITY SameMajorVersion)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/ensgenConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/ensgenConfigVersion.cmake
    DESTINATION ${ENSGEN_INSTALL_CMAKEDIR})
  install(FILES docs/api.md README.md LICENSE DESTINATION ${CMAKE_INSTALL_DOCDIR})
  install(DIRECTORY examples/ DESTINATION ${CMAKE_INSTALL_DOCDIR}/examples)
endif()

if(ENSGEN_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
  add_subdirectory(examples)
endif()
