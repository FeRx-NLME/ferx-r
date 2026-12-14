#!/bin/bash
# Fail if a Docker image carries one of the non-commercial example datasets:
# mbma_naproxen (CC BY-NC 4.0, #831) or mbma_canakinumab (CC BY-NC-ND 4.0).
#
#   tools/check-image-no-nc-datasets.sh <image>
#
# The authors' permissions to ship those datasets cover the ferx R package,
# not the container images, so .dockerignore keeps both examples out of the
# build context. This checks the built image itself, by name and by content:
#
#   - any file or directory whose name contains one of NAMES below: the
#     example names and the upstream supplements' names;
#   - any regular file whose sha256 is one of CONTENT below, whatever it is
#     called or its extension. Only files of exactly those byte sizes are
#     hashed, so the scan stays cheap. A compressed or reformatted copy is out
#     of reach of any byte check: .dockerignore is what keeps those out.
#
# The canakinumab upstream file (data_9studies.csv, sha256 d71c7e08...3b27) is
# matched by name only: its byte size is not recorded anywhere this script can
# read, and the size is what keeps the content scan cheap.
#
# It runs as root (--user 0) so no directory is unreadable, over the image's
# root filesystem only (-xdev), in bash with pipefail: an error from find or
# sha256sum is "could not check", never "clean".
#
# Exit: 0 clean, 1 dataset found (names it), 2 could not check.
set -u
image="${1:?usage: tools/check-image-no-nc-datasets.sh <image>}"

NAMES="mbma_naproxen PSP4-7-288-s007 mbma_canakinumab PSP4-15-e70158 data_9studies"
# sha256:size-in-bytes of
#   inst/examples/data/mbma_naproxen.csv (ferx-core's relabelling) and the
#     naproxen article's supplementary file PSP4-7-288-s007.csv (both in
#     inst/examples/mbma_naproxen/README.md);
#   inst/examples/data/mbma_canakinumab.csv (in
#     inst/examples/mbma_canakinumab/README.md).
CONTENT="4370af48bfda41872f4b7f09a44a4a31c72c80582099c58aa67c965c84641ab4:4737
c3753cea5dd664c19b32b11117d9baafdef44a81e2808df1582f49e3b69d9190:3709
ecc4a9fb284983c8be7f66b84bf295ffa09ff714f10e8e4d00c962a78c8cf738:5563"

# Runs inside the image: $1 is NAMES, $2 is CONTENT.
read -r -d '' scan <<'EOF'
set -euo pipefail
by_name=(); for n in $1; do by_name+=(-o -name "*$n*"); done
by_size=(); for c in $2; do by_size+=(-o -size "${c#*:}c"); done
find / -xdev \( "${by_name[@]:1}" \) -print | sed "s/^/name: /"
find / -xdev -type f \( "${by_size[@]:1}" \) -exec sha256sum {} + \
  | awk -v want="$2" 'BEGIN { n = split(want, c, /[[:space:]]+/)
                              for (i = 1; i <= n; i++) { split(c[i], p, ":"); h[p[1]] = 1 } }
                      $1 in h { print "content: " $2 }'
echo "check-complete"
EOF

# --pull never: the image is local (a smoke build, or pulled by digest first);
# a missing one is "could not check", not a registry lookup.
out="$(docker run --rm --pull never --user 0 --entrypoint bash "$image" -c "$scan" \
  bash "$NAMES" "$CONTENT" 2>&1)"
code=$?

if [ "$code" -ne 0 ] || [ "$(printf '%s\n' "$out" | tail -n 1)" != "check-complete" ]; then
  echo "check-image-no-nc-datasets: could not check $image (exit $code):" >&2
  printf '%s\n' "$out" >&2
  exit 2
fi
found="$(printf '%s\n' "$out" | grep -E '^(name|content): ' || true)"
if [ -n "$found" ]; then
  echo "check-image-no-nc-datasets: $image carries a non-commercial example dataset (mbma_naproxen or mbma_canakinumab):" >&2
  printf '%s\n' "$found" | sed 's/^/  /' >&2
  exit 1
fi
echo "check-image-no-nc-datasets: $image is clean"
