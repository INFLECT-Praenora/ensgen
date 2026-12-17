include(FetchContent)
FetchContent_Declare(doctest
  URL https://github.com/doctest/doctest/archive/refs/tags/v2.4.11.tar.gz
  URL_HASH SHA256=632ed2c05a7f53fa961381497bf8069093f0d6628c5f26286161fbd32a560186
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  # Header only: download it but don't add its CMake project (its cmake_minimum_required is too old for CMake 4).
  SOURCE_SUBDIR no-cmake-project)
FetchContent_MakeAvailable(doctest)

add_executable(ensgen_tests
  test_main.cpp
  test_config.cpp
  test_api.cpp
  test_expr.cpp
  test_model.cpp
  test_library.cpp
  test_engine.cpp
  test_ensemble.cpp
  test_export.cpp
  test_data.cpp
  test_mutate.cpp
  test_run.cpp
  test_speciation.cpp
  test_streaming.cpp)
# doctest is a system include, so newer compilers' warnings about its own code don't fail -Werror / /WX builds.
target_include_directories(ensgen_tests SYSTEM PRIVATE ${doctest_SOURCE_DIR}/doctest)
target_include_directories(ensgen_tests PRIVATE
  ${PROJECT_SOURCE_DIR}/src
  ${PROJECT_BINARY_DIR}/generated)
target_link_libraries(ensgen_tests PRIVATE ensgen_static)
target_compile_definitions(ensgen_tests PRIVATE ENSGEN_TEST_TMPDIR="${CMAKE_CURRENT_BINARY_DIR}"
  ENSGEN_TEST_DATADIR="${CMAKE_CURRENT_SOURCE_DIR}/data"
  ENSGEN_DOCS_DIR="${PROJECT_SOURCE_DIR}/docs"
  # Include the standard headers instead of forward-declaring std types (newer MSVC rejects the latter).
  DOCTEST_CONFIG_USE_STD_HEADERS)
find_package(Threads REQUIRED)
target_link_libraries(ensgen_tests PRIVATE Threads::Threads)
ensgen_warnings(ensgen_tests)
if(EMSCRIPTEN)
  # Node.js: let the tests read and write real files (config file tests).
  target_link_options(ensgen_tests PRIVATE -sNODERAWFS=1 -sALLOW_MEMORY_GROWTH=1)
endif()
add_test(NAME unit COMMAND ensgen_tests)

# The C ABI check: a program written in C that calls the public header. It links the shared library
# where there is one, otherwise the static library (then the C++ runtime must be linked too).
add_executable(c_abi_check c_abi_check.c)
if(TARGET ensgen)
  target_link_libraries(c_abi_check PRIVATE ensgen)
else()
  target_link_libraries(c_abi_check PRIVATE ensgen_static)
  set_target_properties(c_abi_check PROPERTIES LINKER_LANGUAGE CXX)
endif()
ensgen_warnings(c_abi_check)
add_test(NAME c_abi_check COMMAND c_abi_check)

# M10: every function and type of the header is documented in docs/api.md.
add_test(NAME api_docs COMMAND ${CMAKE_COMMAND} -DHEADER=${PROJECT_SOURCE_DIR}/include/ensgen.h
  -DDOC=${PROJECT_SOURCE_DIR}/docs/api.md -P ${CMAKE_CURRENT_SOURCE_DIR}/check_api_docs.cmake)

# M1 microbenchmark: rate evaluation of BIOMD0000000427. Prints timings; meaningful in an optimized build.
add_executable(bench_rates bench_rates.cpp)
target_include_directories(bench_rates PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(bench_rates PRIVATE ensgen_static)
ensgen_warnings(bench_rates)
add_test(NAME bench_rates COMMAND bench_rates)

# Test tool for the Python cross-checks: canonical export and simulation of a model file.
add_executable(ensgen_sim tools/ensgen_sim.cpp)
target_include_directories(ensgen_sim PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(ensgen_sim PRIVATE ensgen_static)
ensgen_warnings(ensgen_sim)

# Experiment tool for the M6 acceptance runs (not a test): see the comment at the top of the source.
add_executable(evolve_trial tools/evolve_trial.cpp)
target_include_directories(evolve_trial PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(evolve_trial PRIVATE ensgen_static)
ensgen_warnings(evolve_trial)

# M7 scaling check (not a test): ensemble wall time at several thread counts, through the C API.
add_executable(ensemble_bench tools/ensemble_bench.cpp)
target_include_directories(ensemble_bench PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(ensemble_bench PRIVATE ensgen_static)
ensgen_warnings(ensemble_bench)

# M9 test harness (spec section 13): runs a scenario end to end through the C API and evaluates the ensemble.
add_executable(ensgen_harness harness/harness.cpp)
target_include_directories(ensgen_harness PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(ensgen_harness PRIVATE ensgen_static)
ensgen_warnings(ensgen_harness)
if(EMSCRIPTEN)
  # Node.js: the harness reads scenario files and writes its reports to the real file system.
  target_link_options(ensgen_harness PRIVATE -sNODERAWFS=1 -sALLOW_MEMORY_GROWTH=1)
endif()
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/scenarios)
add_test(NAME harness_smoke COMMAND ensgen_harness ${CMAKE_CURRENT_SOURCE_DIR}/scenarios/smoke.scn
         --out ${CMAKE_CURRENT_BINARY_DIR}/scenarios --repeat 2 --threads 2)
# The reference scenarios R1-R5 (M9 acceptance) take minutes each: registered only on request, label "scenario".
option(ENSGEN_SCENARIOS "Register the reference scenarios R1-R5 as tests (slow)" OFF)
if(ENSGEN_SCENARIOS)
  foreach(r r1 r2 r3 r4 r5)
    add_test(NAME scenario_${r} COMMAND ensgen_harness ${CMAKE_CURRENT_SOURCE_DIR}/scenarios/${r}.scn
             --out ${CMAKE_CURRENT_BINARY_DIR}/scenarios --repeat 2)
    set_tests_properties(scenario_${r} PROPERTIES LABELS scenario TIMEOUT 7200)
  endforeach()
endif()
