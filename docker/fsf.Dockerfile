# fsf + STAR in one Ubuntu 24.04 image: everything `fsf run` needs to go from FASTQs to
# STAR-Fusion and FusionInspector results. The genome library is not in the image; mount it.
#
# Build from the repository root (the build context is the whole repository; .dockerignore keeps
# work/, build/ and dist/ out of it):
#
#   docker build -f docker/fsf.Dockerfile -t fsf:latest .                                 # amd64 host: x86-64-v3 (AVX2)
#   docker build -f docker/fsf.Dockerfile --build-arg X86_LEVEL=v2 -t fsf:latest-v2 .     # older x86 CPUs without AVX2
#   (on an arm64 host the same command builds an arm64 image)
#   docker build -f docker/fsf.Dockerfile --build-arg STAR_COMMIT=<sha> -t fsf:latest .   # another STAR commit
#   docker buildx build -f docker/fsf.Dockerfile --platform linux/amd64,linux/arm64 -t <registry>/fsf:1.0 --push .
#                                                                                         # multi-arch (README.md: native builds + imagetools, or QEMU)
#
# Run (see README.md for the genome library and the one-time `fsf prep-lib`):
#
#   docker run --rm -u $(id -u):$(id -g) -v /path/to/ctat_genome_lib:/ref:ro -v $PWD:/data -w /data \
#       -e FSF_PREP_DIR=/ref_prep -v /path/to/fsf_prep:/ref_prep:ro \
#       fsf:latest fsf run --left-fq R1.fq.gz --right-fq R2.fq.gz --genome-lib-dir /ref --cpu 16 -O out \
#       --fusion-inspector inspect --examine-coding-effect
#
# Both programs are compiled from source, as static binaries, in separate build stages (BuildKit runs
# them in parallel); the runtime stage takes only the two binaries and their licences.
#   - STAR from github.com/roysomak4/STAR, branch master: STAR 2.7.11b with performance changes
#     (huge pages for the genome and suffix arrays, BAM compression outside the output lock, and
#     others). It has no release tarball, so it is cloned and checked out at a pinned commit
#     (STAR_COMMIT); the build stops if the branch no longer contains it. `STAR --version` prints
#     2.7.11b; the commit is in /usr/share/doc/star/STAR_COMMIT and at the top of STAR's Log.out.
#     STAR's own prebuilt binary is x86-64 only and needs AVX2, so STAR is built for the image's
#     CPU level: -mavx2 for X86_LEVEL=v3, -msse4.2 for v2, and SIMDe's portable code on arm64.
#   - fsf from this repository, with the same CMake presets as scripts/build_dist.sh.
#
# The STAR changes are on by default. To get stock STAR behaviour for a comparison:
#   -e STAR_NO_HUGEPAGES=1    no madvise(MADV_HUGEPAGE) on the genome and suffix arrays
#   -e STAR_SERIAL_BGZF=1     BAM compression back under the output lock
# Huge pages need the host's /sys/kernel/mm/transparent_hugepage/enabled at `madvise` or `always`;
# containers inherit the host setting.

ARG STAR_REPO=https://github.com/roysomak4/STAR.git
ARG STAR_BRANCH=master
ARG STAR_COMMIT=e3d23ca92798eeb7d066202fe082b651f7503094

# ---- toolchain shared by both build stages ---------------------------------------------------------
FROM ubuntu:24.04 AS toolchain
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
 && apt-get install -y --no-install-recommends g++ make cmake git file ca-certificates xxd zlib1g-dev \
 && rm -rf /var/lib/apt/lists/*

# ---- STAR, static ----------------------------------------------------------------------------------
FROM toolchain AS star
ARG TARGETARCH
ARG X86_LEVEL=v3
ARG STAR_REPO
ARG STAR_BRANCH
ARG STAR_COMMIT
# The .git directory is kept during the build so that STAR's Makefile records the branch and commit
# in the binary (printed at the top of Log.out).
RUN set -eux; \
    git clone --branch "${STAR_BRANCH}" --single-branch "${STAR_REPO}" /opt/star; \
    cd /opt/star; \
    git checkout --detach "${STAR_COMMIT}"; \
    test "$(git rev-parse HEAD)" = "$(git rev-parse "${STAR_COMMIT}^{commit}")"; \
    git merge-base --is-ancestor HEAD "origin/${STAR_BRANCH}"; \
    git log -1 --format="STAR ${STAR_REPO} ${STAR_BRANCH} %H %s" > /opt/star/STAR_COMMIT; \
    cat /opt/star/STAR_COMMIT; \
    arch="${TARGETARCH:-$(dpkg --print-architecture)}"; \
    case "$arch" in \
      amd64) case "${X86_LEVEL}" in v3) simd="-mavx2";; v2) simd="-msse4.2";; *) echo "X86_LEVEL must be v2 or v3"; exit 1;; esac;; \
      arm64) simd="";; \
      *) echo "unsupported architecture: $arch"; exit 1;; \
    esac; \
    make -C /opt/star/source -j"$(nproc)" STARstatic CXXFLAGS_SIMD="$simd"; \
    file /opt/star/source/STAR | grep -q "statically linked"; \
    /opt/star/source/STAR --version

# ---- fsf, static -----------------------------------------------------------------------------------
FROM toolchain AS fsf
ARG TARGETARCH
ARG X86_LEVEL=v3
COPY . /src
RUN set -eux; \
    arch="${TARGETARCH:-$(dpkg --print-architecture)}"; \
    case "$arch" in \
      amd64) case "${X86_LEVEL}" in v2|v3) preset="release-amd64-${X86_LEVEL}";; *) echo "X86_LEVEL must be v2 or v3"; exit 1;; esac;; \
      arm64) preset="release-arm64";; \
      *) echo "unsupported architecture: $arch"; exit 1;; \
    esac; \
    cd /src; \
    rm -rf "build/$preset"; \
    cmake --preset "$preset"; \
    cmake --build --preset "$preset" -j"$(nproc)"; \
    install -m 0755 "build/$preset/fsf" /usr/local/bin/fsf; \
    file /usr/local/bin/fsf | grep -q "statically linked"; \
    /usr/local/bin/fsf --version

# ---- runtime ---------------------------------------------------------------------------------------
FROM ubuntu:24.04
ARG STAR_REPO
ARG STAR_BRANCH
ARG STAR_COMMIT
LABEL org.opencontainers.image.title="fsf" \
      org.opencontainers.image.description="fsf (STAR-Fusion v1.15.1 and FusionInspector in C++) with STAR ${STAR_BRANCH}@${STAR_COMMIT} from ${STAR_REPO}" \
      org.opencontainers.image.base.name="ubuntu:24.04"
# Both binaries are static; the base image supplies /bin/sh, /bin/bash and gunzip, which fsf uses to
# run STAR and its own steps on gzipped FASTQs.
COPY --from=star /opt/star/source/STAR /usr/local/bin/STAR
COPY --from=star /opt/star/LICENSE /usr/share/doc/star/LICENSE
COPY --from=star /opt/star/STAR_COMMIT /usr/share/doc/star/STAR_COMMIT
COPY --from=fsf /usr/local/bin/fsf /usr/local/bin/fsf
COPY --from=fsf /src/third_party /usr/share/doc/fsf/third_party
RUN STAR --version && cat /usr/share/doc/star/STAR_COMMIT && fsf --version
WORKDIR /data
CMD ["fsf", "--help"]
