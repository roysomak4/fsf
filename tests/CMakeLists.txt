add_executable(fsf_tests test_core.cpp)
target_link_libraries(fsf_tests PRIVATE fsf_core)
# The toolchain files always set CMAKE_SYSTEM_NAME, so CMake calls even native builds
# cross-compiling. Register the tests whenever the host can run the target's binaries.
string(TOLOWER "${CMAKE_HOST_SYSTEM_PROCESSOR}" _host)
string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" _target)
if(_host STREQUAL _target OR (_host STREQUAL "arm64" AND _target STREQUAL "aarch64")
   OR (_host STREQUAL "amd64" AND _target STREQUAL "x86_64") OR CMAKE_CROSSCOMPILING_EMULATOR)
  add_test(NAME core COMMAND fsf_tests)
  # End-to-end: fsf prep-lib + fsf run -J on a slice of the Fusion RM sample (tests/e2e/README.md).
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_FOUND)
    add_test(NAME e2e COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/e2e/run_e2e.py
                              --fsf $<TARGET_FILE:fsf> --work ${CMAKE_CURRENT_BINARY_DIR}/e2e)
    set_tests_properties(e2e PROPERTIES TIMEOUT 600)
  else()
    message(WARNING "python3 not found: the end-to-end test is not registered")
  endif()
endif()
