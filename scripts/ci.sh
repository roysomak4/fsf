#!/bin/bash
# Configures, builds and tests one preset inside the build container, as CI does.
# Usage: scripts/ci.sh <preset>     e.g. release-amd64-v3, release-amd64-v2, release-arm64, debug-arm64
# The preset must match the host architecture, so that the tests can run.
# Static presets also run the link checks: --fatal-warnings (NSS, dlopen, iconv) and
# cmake/CheckStatic.cmake (no interpreter, no shared libraries, right machine type).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IMG=fsf-build:ubuntu24.04
preset="${1:?usage: scripts/ci.sh <preset>}"

if [ "${2:-}" = --inside ]; then
  cd /src
  cmake --preset "$preset"
  cmake --build --preset "$preset" -j "$(nproc)"
  # --no-tests=error: tests are only registered when the host can run the target's binaries.
  ctest --test-dir "build/$preset" --output-on-failure --no-tests=error
  "build/$preset/fsf" --version
  exit 0
fi

docker build -q -t $IMG -f "$ROOT/docker/build.Dockerfile" "$ROOT/docker" >/dev/null
docker run --rm -u "$(id -u):$(id -g)" -v "$ROOT:/src" -w /src $IMG bash /src/scripts/ci.sh "$preset" --inside
