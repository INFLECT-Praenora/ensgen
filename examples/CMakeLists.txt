# EnsGen example host (M10). Builds two ways:
#
# - Standalone, against an installed EnsGen (what a host project does):
#     cmake -S examples -B build-examples -DCMAKE_PREFIX_PATH=<install prefix>
#     cmake --build build-examples --config Release
#     ctest --test-dir build-examples -C Release --output-on-failure
#   Run from the source tree, it also builds the C ABI check (tests/c_abi_check.c) against the installed library.
#
# - Inside EnsGen's own build (added by the top-level CMakeLists.txt), against the library just built.
cmake_minimum_required(VERSION 3.21)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  project(ensgen_examples LANGUAGES C CXX)
  find_package(ensgen 1 REQUIRED CONFIG)
  enable_testing()
  set(_ensgen_standalone ON)
else()
  set(_ensgen_standalone OFF)
endif()

add_executable(ensgen_host host.c)
target_link_libraries(ensgen_host PRIVATE ensgen::ensgen)
# Linking the static library (WebAssembly) also needs the C++ runtime.
get_target_property(_ensgen_type ensgen::ensgen TYPE)
if(_ensgen_type STREQUAL "STATIC_LIBRARY")
  set_target_properties(ensgen_host PROPERTIES LINKER_LANGUAGE CXX)
endif()
if(NOT MSVC)
  target_link_libraries(ensgen_host PRIVATE m)
endif()
if(COMMAND ensgen_warnings)
  ensgen_warnings(ensgen_host)
endif()
if(EMSCRIPTEN)
  target_link_options(ensgen_host PRIVATE -sALLOW_MEMORY_GROWTH=1)
endif()
add_test(NAME example_host COMMAND ensgen_host)
set_tests_properties(example_host PROPERTIES TIMEOUT 600)

set(_ensgen_abi_check ${CMAKE_CURRENT_SOURCE_DIR}/../tests/c_abi_check.c)
if(_ensgen_standalone AND EXISTS ${_ensgen_abi_check})
  add_executable(c_abi_check_installed ${_ensgen_abi_check})
  target_link_libraries(c_abi_check_installed PRIVATE ensgen::ensgen)
  add_test(NAME c_abi_check_installed COMMAND c_abi_check_installed)
endif()

# Windows has no rpath: copy the installed DLL next to the programs so they run as built.
if(_ensgen_standalone AND WIN32)
  foreach(_t ensgen_host c_abi_check_installed)
    if(TARGET ${_t})
      add_custom_command(TARGET ${_t} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_RUNTIME_DLLS:${_t}> $<TARGET_FILE_DIR:${_t}>
        COMMAND_EXPAND_LISTS)
    endif()
  endforeach()
endif()
