#!/bin/bash
# Builds fsf-linux-amd64-v3, fsf-linux-amd64-v2 and fsf-linux-arm64 in the build container and
# checks each one. Output: dist/ (binaries, .debug files, SHA256SUMS). Usage: scripts/build_dist.sh
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IMG=fsf-build:ubuntu24.04

if [ "${1:-}" = --inside ]; then
  cd /src
  rm -rf build/dist
  cmake --preset dist >/dev/null
  cmake --build --preset dist 2>&1 | grep -E "error|warning|static check" || true
  cd dist
  for b in fsf-linux-amd64-v3 fsf-linux-amd64-v2 fsf-linux-arm64; do
    test -x $b || { echo "missing $b"; exit 1; }
    info=$(file -b $b)
    case "$info" in *"statically linked"*) ;; *) echo "$b is not static: $info"; exit 1 ;; esac
    echo "$b: $(stat -c %s $b) bytes, $(echo "$info" | cut -d, -f2), statically linked"
  done
  sha256sum fsf-linux-amd64-v3 fsf-linux-amd64-v2 fsf-linux-arm64 > SHA256SUMS
  exit 0
fi

docker build -q -t $IMG -f "$ROOT/docker/build.Dockerfile" "$ROOT/docker" >/dev/null
docker run --rm -u "$(id -u):$(id -g)" -v "$ROOT:/src" -w /src $IMG bash /src/scripts/build_dist.sh --inside
# The arm64 binary can run here if this is an arm64 host.
if [ "$(uname -m)" = aarch64 ]; then "$ROOT/dist/fsf-linux-arm64" --version; fi
