#!/bin/bash
# Regression test for tools/check-image-no-mbma-naproxen.sh: plant the dataset
# in throwaway images built on <base image> and require the check to find it.
# Run by .github/workflows/docker.yml after the slim build.
#
#   tools/test-check-image-no-mbma-naproxen.sh <base image>
#
# Plants, one image each:
#   renamed  - the bundled CSV under another name and extension (.txt), in a
#              root-only directory: found by content.
#   named    - an unrelated file whose name contains mbma_naproxen: found by
#              name.
# Both plants end with USER 1000, as the slim image does (USER ferx), so the
# root-only directory is unreadable unless the check runs as root itself.
# Then: <base image> itself must be clean (exit 0), and an image that cannot
# be run must be "could not check" (exit 2), never clean.
set -u
base="${1:?usage: tools/test-check-image-no-mbma-naproxen.sh <base image>}"
here="$(cd "$(dirname "$0")" && pwd)"
check="$here/check-image-no-mbma-naproxen.sh"
csv="$here/../inst/examples/data/mbma_naproxen.csv"
work="$(mktemp -d)"
cleanup() {
  rm -rf "$work"
  docker image rm -f ferx-dataset-test:renamed ferx-dataset-test:named >/dev/null 2>&1
}
trap cleanup EXIT
fail=0

cp "$csv" "$work/data.csv" || { echo "test-check-image-no-mbma-naproxen: FAIL no $csv"; exit 1; }
cat > "$work/Dockerfile.renamed" <<EOF
FROM $base
USER root
COPY data.csv /root/hidden/arms.txt
RUN chmod 700 /root /root/hidden
USER 1000
EOF
cat > "$work/Dockerfile.named" <<EOF
FROM $base
USER root
RUN echo x > /srv/notes_mbma_naproxen.txt
USER 1000
EOF

expect() { # expect <exit code> <must-contain or ""> <image>
  local want="$1" needle="$2" img="$3" out code
  out="$("$check" "$img" 2>&1)"; code=$?
  if [ "$code" -ne "$want" ]; then
    echo "test-check-image-no-mbma-naproxen: FAIL $img exit $code, want $want:"; echo "$out"; fail=1
  elif [ -n "$needle" ] && ! printf '%s\n' "$out" | grep -qF "$needle"; then
    echo "test-check-image-no-mbma-naproxen: FAIL $img output lacks '$needle':"; echo "$out"; fail=1
  else
    echo "ok: $img -> exit $code"
  fi
}

for p in renamed named; do
  docker build -q -t "ferx-dataset-test:$p" -f "$work/Dockerfile.$p" "$work" >/dev/null \
    || { echo "test-check-image-no-mbma-naproxen: FAIL could not build the $p image"; exit 1; }
done

expect 1 "content: /root/hidden/arms.txt" ferx-dataset-test:renamed
expect 1 "name: /srv/notes_mbma_naproxen.txt" ferx-dataset-test:named
expect 0 "" "$base"
expect 2 "could not check" ferx-dataset-test:does-not-exist

[ "$fail" -eq 0 ] && echo "test-check-image-no-mbma-naproxen: all checks passed"
exit "$fail"
