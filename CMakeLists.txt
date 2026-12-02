cmake_minimum_required(VERSION 3.25)

# fsf: a C++ rewrite of STAR-Fusion v1.15.1.
#
#   cmake --preset release-arm64      && cmake --build --preset release-arm64       # arm64
#   cmake --preset release-amd64-v3   && cmake --build --preset release-amd64-v3    # x86-64 with AVX2
#   cmake --preset release-amd64-v2   && cmake --build --preset release-amd64-v2    # x86-64 without AVX2
#   cmake --preset dist               && cmake --build --preset dist                # all three -> dist/

project(fsf VERSION 1.0.0 LANGUAGES C CXX)

option(FSF_DIST "Superbuild: build all three release binaries into dist/" OFF)

if(FSF_DIST)
  include(cmake/Dist.cmake)
  return()
endif()

set(FSF_X86_LEVEL "v3" CACHE STRING "x86-64 micro-architecture level for amd64 builds (v2 or v3)")
set_property(CACHE FSF_X86_LEVEL PROPERTY STRINGS v2 v3)
option(FSF_STATIC "Link a fully static executable" ON)
option(FSF_SANITIZE "Build with AddressSanitizer and UBSan (needs FSF_STATIC=OFF)" OFF)
option(FSF_TESTS "Build unit tests" ON)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

include(cmake/Target.cmake)   # sets FSF_TARGET_NAME, FSF_ARCH_FLAGS, FSF_CPU_LEVEL
include(cmake/Version.cmake)  # sets FSF_GIT_DESCRIBE

if(FSF_SANITIZE AND FSF_STATIC)
  message(FATAL_ERROR "FSF_SANITIZE needs FSF_STATIC=OFF (sanitizers can't link statically)")
endif()

# ---- flags shared by every target ---------------------------------------------------------------
add_library(fsf_flags INTERFACE)
target_compile_options(fsf_flags INTERFACE
  ${FSF_ARCH_FLAGS}
  -ffp-contract=off            # no fused multiply-add: EM and FFPM must round like Perl on every CPU
  -fno-exceptions -fno-rtti
  -Wall -Wextra -Wshadow -Wno-unused-parameter
  -g)
target_compile_definitions(fsf_flags INTERFACE
  FSF_TARGET_NAME="${FSF_TARGET_NAME}" FSF_CPU_LEVEL=${FSF_CPU_LEVEL})
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  target_compile_options(fsf_flags INTERFACE -O3)
  set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
endif()
if(FSF_SANITIZE)
  # The stack-use-after-return check (ASan fake stacks) slows this code down ~1000x; leave it off.
  target_compile_options(fsf_flags INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer
    --param asan-use-after-return=0)
  target_link_options(fsf_flags INTERFACE -fsanitize=address,undefined)
endif()
if(FSF_STATIC)
  # --fatal-warnings turns glibc's "Using 'getpwnam' in statically linked applications..." into errors,
  # so NSS, dlopen and iconv calls can't slip into the binary.
  target_link_options(fsf_flags INTERFACE -static -Wl,--fatal-warnings)
endif()
find_package(Threads REQUIRED)
target_link_libraries(fsf_flags INTERFACE Threads::Threads)

# ---- vendored zlib 1.3.1 (third_party/zlib, zlib licence) ---------------------------------------
add_library(fsf_zlib STATIC
  third_party/zlib/adler32.c third_party/zlib/compress.c third_party/zlib/crc32.c
  third_party/zlib/deflate.c third_party/zlib/gzclose.c third_party/zlib/gzlib.c
  third_party/zlib/gzread.c third_party/zlib/gzwrite.c third_party/zlib/infback.c
  third_party/zlib/inffast.c third_party/zlib/inflate.c third_party/zlib/inftrees.c
  third_party/zlib/trees.c third_party/zlib/uncompr.c third_party/zlib/zutil.c)
target_include_directories(fsf_zlib SYSTEM PUBLIC third_party/zlib)
target_compile_definitions(fsf_zlib PRIVATE HAVE_UNISTD_H _LARGEFILE64_SOURCE=1)
target_compile_options(fsf_zlib PRIVATE ${FSF_ARCH_FLAGS} -O3 -w)

# ---- vendored htslib 1.21 (third_party/htslib, MIT/Expat + Modified BSD; see third_party/htslib-fsf) --
file(GLOB FSF_HTS_SOURCES CONFIGURE_DEPENDS
  third_party/htslib/*.c third_party/htslib/cram/*.c third_party/htslib/htscodecs/htscodecs/*.c)
add_library(fsf_hts STATIC ${FSF_HTS_SOURCES})
target_include_directories(fsf_hts PRIVATE third_party/htslib-fsf third_party/htslib)
target_include_directories(fsf_hts SYSTEM PUBLIC third_party/htslib)
target_compile_options(fsf_hts PRIVATE ${FSF_ARCH_FLAGS} -O2 -w)
target_link_libraries(fsf_hts PUBLIC fsf_zlib Threads::Threads m)

# ---- core library --------------------------------------------------------------------------------
add_library(fsf_core STATIC
  src/core/common.cpp
  src/core/intern.cpp
  src/core/mapped_file.cpp
  src/core/junction.cpp
  src/core/cigar.cpp
  src/core/exon_index.cpp
  src/core/pair_table.cpp
  src/core/gene_spans.cpp
  src/core/json_scan.cpp
  src/core/file_util.cpp
  src/core/delim.cpp
  src/core/fasta_index.cpp
  src/core/bdb_reader.cpp
  src/core/json_dom.cpp
  src/core/sha256.cpp
  src/core/annot_rule.cpp
  src/core/progress.cpp
  src/core/log.cpp)
target_include_directories(fsf_core PUBLIC src)
target_include_directories(fsf_core SYSTEM PUBLIC third_party)
target_link_libraries(fsf_core PUBLIC fsf_flags fsf_zlib fsf_hts)

# The CPU check runs before main and before any code built for the target level, so it is
# compiled for the baseline ISA of the architecture.
add_library(fsf_cpucheck OBJECT src/cli/cpu_check.cpp)
target_link_libraries(fsf_cpucheck PRIVATE fsf_flags)
if(FSF_ARCH STREQUAL "amd64")
  target_compile_options(fsf_cpucheck PRIVATE -march=x86-64 -mtune=generic -fno-lto)
endif()

configure_file(src/cli/version.hpp.in ${CMAKE_CURRENT_BINARY_DIR}/gen/version.hpp @ONLY)

# igv-reports 1.8.0's fusion report template (MIT; third_party/igv-reports), embedded for fsf fi-html.
add_custom_command(
  OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/gen/igv_fusion_template.cpp
  COMMAND ${CMAKE_COMMAND} -DIN=${CMAKE_CURRENT_SOURCE_DIR}/third_party/igv-reports/fusion_template.html
          -DOUT=${CMAKE_CURRENT_BINARY_DIR}/gen/igv_fusion_template.cpp -DSYMBOL=kIgvFusionTemplate
          -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/embed_file.cmake
  DEPENDS third_party/igv-reports/fusion_template.html cmake/embed_file.cmake
  VERBATIM)
add_custom_command(
  OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/gen/fi_tracks_json.cpp
  COMMAND ${CMAKE_COMMAND} -DIN=${CMAKE_CURRENT_SOURCE_DIR}/third_party/fusioninspector/tracks.json
          -DOUT=${CMAKE_CURRENT_BINARY_DIR}/gen/fi_tracks_json.cpp -DSYMBOL=kFiTracksJson
          -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/embed_file.cmake
  DEPENDS third_party/fusioninspector/tracks.json cmake/embed_file.cmake
  VERBATIM)

add_executable(fsf
  src/cli/main.cpp
  src/stages/map.cpp
  src/stages/prep_lib.cpp
  src/stages/multimap.cpp
  src/stages/predict.cpp
  src/stages/filter.cpp
  src/stages/post_filter.cpp
  src/stages/coding_effect.cpp
  src/stages/evidence_reads.cpp
  src/stages/fi_contigs.cpp
  src/stages/fi_star.cpp
  src/stages/fi_reads.cpp
  src/stages/fi_calls.cpp
  src/stages/fi_tracks.cpp
  src/stages/fi_report.cpp
  ${CMAKE_CURRENT_BINARY_DIR}/gen/igv_fusion_template.cpp
  src/stages/inspect.cpp
  ${CMAKE_CURRENT_BINARY_DIR}/gen/fi_tracks_json.cpp
  src/stages/run.cpp
  $<TARGET_OBJECTS:fsf_cpucheck>)
target_include_directories(fsf PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/gen)
target_link_libraries(fsf PRIVATE fsf_core)

# Keep debug info in a separate file for profiling; ship the stripped binary.
if(CMAKE_OBJCOPY)
  add_custom_command(TARGET fsf POST_BUILD
    COMMAND ${CMAKE_OBJCOPY} --only-keep-debug $<TARGET_FILE:fsf> $<TARGET_FILE:fsf>.debug
    COMMAND ${CMAKE_OBJCOPY} --strip-debug --add-gnu-debuglink=$<TARGET_FILE:fsf>.debug $<TARGET_FILE:fsf>
    VERBATIM)
endif()
if(FSF_STATIC)
  add_custom_command(TARGET fsf POST_BUILD
    COMMAND ${CMAKE_COMMAND} -DREADELF=${CMAKE_READELF} -DBIN=$<TARGET_FILE:fsf> -DARCH=${FSF_ARCH}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CheckStatic.cmake
    VERBATIM)
endif()
install(TARGETS fsf RUNTIME DESTINATION bin)

if(FSF_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
