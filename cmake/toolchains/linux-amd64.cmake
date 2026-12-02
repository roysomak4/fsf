# Linux x86-64 with GNU tools. Native on an x86-64 host, cross from arm64
# (apt: g++-x86-64-linux-gnu libc6-dev-amd64-cross). The micro-architecture level comes from
# FSF_X86_LEVEL (v2 or v3), not from this file.
set(CMAKE_SYSTEM_NAME Linux)
set(CMAKE_SYSTEM_PROCESSOR x86_64)
set(CMAKE_C_COMPILER   x86_64-linux-gnu-gcc)
set(CMAKE_CXX_COMPILER x86_64-linux-gnu-g++)
set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE ONLY)
