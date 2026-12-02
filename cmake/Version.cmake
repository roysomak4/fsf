# FSF_GIT_DESCRIBE: commit the binary was built from ("unknown" outside a git checkout).
# Resolved at configure time; reconfigure (cmake --preset ...) to refresh it.
find_package(Git QUIET)
set(FSF_GIT_DESCRIBE "unknown")
if(GIT_FOUND)
  execute_process(
    COMMAND ${GIT_EXECUTABLE} -c safe.directory=* describe --always --dirty --abbrev=12
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE _desc OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET RESULT_VARIABLE _rc)
  if(_rc EQUAL 0 AND _desc)
    set(FSF_GIT_DESCRIBE "${_desc}")
  endif()
endif()
