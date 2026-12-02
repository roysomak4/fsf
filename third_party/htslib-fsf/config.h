/* htslib 1.21 config.h for fsf, written by hand instead of running configure, so every build of
 * fsf (arm64, amd64 v2 and v3, static glibc) gets the same htslib: no plugins, no network
 * (libcurl, S3, GCS), no bzip2/lzma/libdeflate (fsf reads and writes BAM only; CRAM codecs that
 * need those libraries report an error), no compile-time SIMD selection. */
#ifndef _XOPEN_SOURCE
#define _XOPEN_SOURCE 600
#endif
#define HAVE_LIBZ 1
#define HAVE_DRAND48 1
#define HAVE_FSYNC 1
#define HAVE_FDATASYNC 1
#define HAVE_GETPAGESIZE 1
#define HAVE_GMTIME_R 1
#define HAVE_MMAP 1
#define HAVE_CLOCK_GETTIME_CPUTIME 1
#define HAVE_ATTRIBUTE_CONSTRUCTOR 1
#define HAVE_INTTYPES_H 1
#define HAVE_STDINT_H 1
#define HAVE_STDIO_H 1
#define HAVE_STDLIB_H 1
#define HAVE_STRINGS_H 1
#define HAVE_STRING_H 1
#define HAVE_SYS_PARAM_H 1
#define HAVE_SYS_STAT_H 1
#define HAVE_SYS_TYPES_H 1
#define HAVE_UNISTD_H 1
#define STDC_HEADERS 1
#define PACKAGE_NAME "HTSlib"
#define PACKAGE_TARNAME "htslib"
#define PACKAGE_VERSION "1.21"
#define PACKAGE_STRING "HTSlib 1.21"
#define PACKAGE_BUGREPORT "samtools-help@lists.sourceforge.net"
#define PACKAGE_URL "http://www.htslib.org/"
