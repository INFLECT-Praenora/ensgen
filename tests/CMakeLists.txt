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
  test_api.cpp)
target_include_directories(ensgen_tests PRIVATE
  ${doctest_SOURCE_DIR}/doctest
  ${PROJECT_SOURCE_DIR}/src
  ${PROJECT_BINARY_DIR}/generated)
target_link_libraries(ensgen_tests PRIVATE ensgen_static)
target_compile_definitions(ensgen_tests PRIVATE ENSGEN_TEST_TMPDIR="${CMAKE_CURRENT_BINARY_DIR}")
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
