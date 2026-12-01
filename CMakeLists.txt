cmake_minimum_required(VERSION 3.20)
project(ensgen VERSION 0.0.1 LANGUAGES C CXX)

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

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)  # DLLs next to the test programs on Windows

configure_file(src/version.hpp.in ${CMAKE_CURRENT_BINARY_DIR}/generated/version.hpp @ONLY)

set(ENSGEN_SOURCES
  src/api.cpp
  src/config.cpp
  src/expr.cpp
  src/library.cpp
  src/model.cpp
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

function(ensgen_library target kind)
  add_library(${target} ${kind} ${ENSGEN_SOURCES})
  target_include_directories(${target}
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_BINARY_DIR}/generated)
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

if(ENSGEN_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
