# Superbuild (FSF_DIST=ON): builds the three release binaries as separate sub-builds and copies
# them, with their .debug files, into <source>/dist/.
include(ExternalProject)

set(FSF_DIST_DIR "${CMAKE_SOURCE_DIR}/dist" CACHE PATH "Where the release binaries go")

function(fsf_dist name toolchain x86_level)
  ExternalProject_Add(fsf-${name}
    SOURCE_DIR       ${CMAKE_SOURCE_DIR}
    BINARY_DIR       ${CMAKE_BINARY_DIR}/${name}
    CMAKE_ARGS       -DCMAKE_TOOLCHAIN_FILE=${CMAKE_SOURCE_DIR}/cmake/toolchains/${toolchain}.cmake
                     -DCMAKE_BUILD_TYPE=Release -DFSF_X86_LEVEL=${x86_level} -DFSF_TESTS=OFF
    INSTALL_COMMAND  ${CMAKE_COMMAND} -E make_directory ${FSF_DIST_DIR}
            COMMAND  ${CMAKE_COMMAND} -E copy <BINARY_DIR>/fsf ${FSF_DIST_DIR}/fsf-${name}
            COMMAND  ${CMAKE_COMMAND} -E copy <BINARY_DIR>/fsf.debug ${FSF_DIST_DIR}/fsf-${name}.debug
    BUILD_ALWAYS     ON
    USES_TERMINAL_BUILD ON)
endfunction()

fsf_dist(linux-amd64-v3 linux-amd64 v3)
fsf_dist(linux-amd64-v2 linux-amd64 v2)
fsf_dist(linux-arm64    linux-arm64 v3)   # x86 level is ignored for arm64
