#!/bin/bash
# Writes the draft release notes for a tag to stdout, as Markdown. The release workflow runs it
# and puts the result on a draft GitHub Release, to be edited before it is published.
# Usage: scripts/release_notes.sh <tag> <dist dir> <image>
#   e.g. scripts/release_notes.sh v1.0.0 dist ghcr.io/roysomak4/fsf
set -euo pipefail
tag="${1:?usage: scripts/release_notes.sh <tag> <dist dir> <image>}"
dist="${2:?dist dir}"
image="${3:?image}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

version="${tag#v}"
repo_url="$(git remote get-url origin | sed -E 's#^git@github.com:#https://github.com/#; s#\.git$##')"
download="$repo_url/releases/download/$tag"
prev="$(git describe --tags --abbrev=0 --match 'v*' "$tag^" 2>/dev/null || true)"
star_repo="$(sed -n 's/^ARG STAR_REPO=//p' docker/fsf.Dockerfile | sed 's/\.git$//')"
star_commit="$(sed -n 's/^ARG STAR_COMMIT=//p' docker/fsf.Dockerfile)"
size() { awk -v b="$(stat -c %s "$dist/$1")" 'BEGIN { printf "%.1f MB", b / 1048576 }'; }

cat <<EOF
<!-- Draft written by the release workflow. Edit it, then publish the release. Publishing moves
     the :latest and :latest-v2 image tags to this release. -->

## Highlights

<!-- What changed for users, in a few lines. Delete this section if the list below says enough. -->

EOF

if [ -n "$prev" ]; then
  echo "## Changes since $prev"
  range="$prev..$tag"
else
  echo "## Commits in this release"
  range="$tag"
fi
echo
git log --no-merges --reverse --format="- %s (%h)" "$range"
[ -n "$prev" ] && echo && echo "Full diff: $repo_url/compare/$prev...$tag"

cat <<EOF

## Binaries

Static Linux binaries. STAR is not included: \`fsf run -J\` doesn't need it; aligning from
FASTQs and FusionInspector do (see the README).

| File | CPU | Size |
| --- | --- | --- |
| \`fsf-linux-amd64-v3\` | x86-64 with AVX2 (AMD EPYC, Intel since Haswell) | $(size fsf-linux-amd64-v3) |
| \`fsf-linux-amd64-v2\` | x86-64 without AVX2 | $(size fsf-linux-amd64-v2) |
| \`fsf-linux-arm64\` | arm64 | $(size fsf-linux-arm64) |

\`\`\`
curl -LO $download/fsf-linux-amd64-v3
curl -LO $download/SHA256SUMS
sha256sum -c --ignore-missing SHA256SUMS
sudo install -m 0755 fsf-linux-amd64-v3 /usr/local/bin/fsf
fsf --version
\`\`\`

## Docker image

fsf and STAR 2.7.11b with performance changes ([${star_repo#https://github.com/}]($star_repo) at
\`${star_commit:0:12}\`), on Ubuntu 24.04.

| Image | Platforms |
| --- | --- |
| \`$image:$version\` | linux/amd64 (AVX2), linux/arm64 |
| \`$image:$version-v2\` | linux/amd64 without AVX2 |

\`\`\`
docker pull $image:$version
docker run --rm $image:$version fsf --version
\`\`\`

## Checksums (SHA-256)

\`\`\`
$(cat "$dist/SHA256SUMS")
\`\`\`
EOF
