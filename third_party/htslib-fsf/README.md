# htslib for fsf

`third_party/htslib` holds the library sources of the htslib 1.21 release
(https://github.com/samtools/htslib/releases/download/1.21/htslib-1.21.tar.bz2,
sha256 84b510e735f4963641f26fd88c8abdee81ff4cb62168310ae716636aac0f1823), unmodified, with the
bundled htscodecs. Left out: the command-line tools, tests, man pages, build scripts, and the
network and plugin sources (`hfile_libcurl.c`, `hfile_gcs.c`, `hfile_s3*.c`, `plugin.c`).
Licences: MIT/Expat, with Modified BSD for `cram/` and htscodecs (see the LICENSE files).

This folder holds what `configure` and `make` would generate, written by hand so the build runs no
downloaded scripts and is the same on every target: `config.h`, `config_vars.h` and `version.h`.
