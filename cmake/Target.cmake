# Works out which of the three release targets this build is, from the compiler's target triple.
#   FSF_ARCH         amd64 | arm64
#   FSF_TARGET_NAME  linux-amd64-v2 | linux-amd64-v3 | linux-arm64
#   FSF_ARCH_FLAGS   -march/-mtune flags
#   FSF_CPU_LEVEL    2 or 3 for amd64 (checked at start-up), 0 for arm64

if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
  set(FSF_ARCH amd64)
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64)$")
  set(FSF_ARCH arm64)
else()
  message(FATAL_ERROR "Unsupported target processor: ${CMAKE_SYSTEM_PROCESSOR}")
endif()

if(FSF_ARCH STREQUAL "amd64")
  if(NOT FSF_X86_LEVEL MATCHES "^v[23]$")
    message(FATAL_ERROR "FSF_X86_LEVEL must be v2 or v3, got '${FSF_X86_LEVEL}'")
  endif()
  set(FSF_TARGET_NAME "linux-amd64-${FSF_X86_LEVEL}")
  set(FSF_ARCH_FLAGS -march=x86-64-${FSF_X86_LEVEL} -mtune=generic)
  string(SUBSTRING "${FSF_X86_LEVEL}" 1 1 FSF_CPU_LEVEL)
else()
  set(FSF_TARGET_NAME "linux-arm64")
  set(FSF_ARCH_FLAGS -march=armv8.2-a)
  set(FSF_CPU_LEVEL 0)
endif()

message(STATUS "fsf target: ${FSF_TARGET_NAME} (${FSF_ARCH_FLAGS})")
