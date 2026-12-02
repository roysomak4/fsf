# Build container for fsf: native and cross GCC 13 for both architectures, so any host (amd64 or
# arm64) builds all three static binaries.
#   docker build -t fsf-build -f docker/build.Dockerfile docker
#   scripts/build_dist.sh            # runs the dist preset inside it, writes dist/
FROM ubuntu:24.04
ARG DEBIAN_FRONTEND=noninteractive
RUN set -eux; \
    arch="$(dpkg --print-architecture)"; \
    if [ "$arch" = arm64 ]; then cross="g++-x86-64-linux-gnu libc6-dev-amd64-cross"; \
    else cross="g++-aarch64-linux-gnu libc6-dev-arm64-cross"; fi; \
    apt-get update; \
    apt-get install -y --no-install-recommends g++ cmake make git file python3 ca-certificates $cross; \
    rm -rf /var/lib/apt/lists/*; \
    x86_64-linux-gnu-g++ --version | head -1; aarch64-linux-gnu-g++ --version | head -1; cmake --version | head -1
WORKDIR /src
