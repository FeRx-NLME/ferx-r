#!/bin/bash
# Fail if a Docker image carries the CC BY-NC naproxen MBMA dataset (#831).
#
#   tools/check-image-no-mbma-naproxen.sh <image>
#
# The authors' permission to ship that dataset covers the ferx R package, not
# the container images, so .dockerignore keeps the mbma_naproxen example out
# of the build context. This checks the built image itself, by name and by
# content:
#
#   - any file or directory whose name contains "mbma_naproxen", or the
#     upstream supplement's name "PSP4-7-288-s007";
#   - any regular file whose sha256 is the bundled CSV's or the upstream
#     supplement's (both recorded in inst/examples/mbma_naproxen/README.md),
#     whatever it is called or its extension. Only files of exactly those two
#     byte sizes are hashed, so the scan stays cheap. A compressed or
#     reformatted copy is out of reach of any byte check: .dockerignore is
#     what keeps those out.
#
# It runs as root (--user 0) so no directory is unreadable, over the image's
# root filesystem only (-xdev), in bash with pipefail: an error from find or
# sha256sum is "could not check", never "clean".
#
# Exit: 0 clean, 1 dataset found (names it), 2 could not check.
set -u
image="${1:?usage: tools/check-image-no-mbma-naproxen.sh <image>}"

# sha256 of inst/examples/data/mbma_naproxen.csv (ferx-core's relabelling) and
# of the article's supplementary file PSP4-7-288-s007.csv.
bundled=4370af48bfda41872f4b7f09a44a4a31c72c80582099c58aa67c965c84641ab4
upstream=c3753cea5dd664c19b32b11117d9baafdef44a81e2808df1582f49e3b69d9190
# Their sizes in bytes.
bundled_size=4737
upstream_size=3709

# --pull never: the image is local (a smoke build, or pulled by digest first);
# a missing one is "could not check", not a registry lookup.
out="$(docker run --rm --pull never --user 0 --entrypoint bash "$image" -c 'set -euo pipefail
  find / -xdev \( -name "*mbma_naproxen*" -o -name "*PSP4-7-288-s007*" \) -print \
    | sed "s/^/name: /"
  find / -xdev -type f \( -size "${3}c" -o -size "${4}c" \) -exec sha256sum {} + \
    | awk -v a="$1" -v b="$2" "\$1 == a || \$1 == b { print \"content: \" \$2 }"
  echo "check-complete"
' bash "$bundled" "$upstream" "$bundled_size" "$upstream_size" 2>&1)"
code=$?

if [ "$code" -ne 0 ] || [ "$(printf '%s\n' "$out" | tail -n 1)" != "check-complete" ]; then
  echo "check-image-no-mbma-naproxen: could not check $image (exit $code):" >&2
  printf '%s\n' "$out" >&2
  exit 2
fi
found="$(printf '%s\n' "$out" | grep -E '^(name|content): ' || true)"
if [ -n "$found" ]; then
  echo "check-image-no-mbma-naproxen: $image carries the CC BY-NC mbma_naproxen dataset (#831):" >&2
  printf '%s\n' "$found" | sed 's/^/  /' >&2
  exit 1
fi
echo "check-image-no-mbma-naproxen: $image is clean"
