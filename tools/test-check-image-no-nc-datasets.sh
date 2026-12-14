#!/bin/bash
# Regression test for tools/check-image-no-nc-datasets.sh: plant each dataset
# in throwaway images built on <base image> and require the check to find it.
# Run by .github/workflows/docker.yml after the slim build.
#
#   tools/test-check-image-no-nc-datasets.sh <base image>
#
# Plants, one image each:
#   naproxen-renamed    - the bundled mbma_naproxen CSV under another name and
#                         extension (.txt), in a root-only directory: found by
#                         content.
#   canakinumab-renamed - the same for the bundled mbma_canakinumab CSV.
#   named               - one unrelated file per name in the check's NAMES,
#                         each found by name. NAMES is read from the check
#                         and compared with EXPECTED_NAMES below, so a name
#                         dropped from the check fails here.
# Every plant ends with USER 1000, as the slim image does (USER ferx), so the
# root-only directory is unreadable unless the check runs as root itself.
# Then: <base image> itself must be clean (exit 0), and an image that cannot
# be run must be "could not check" (exit 2), never clean.
set -u
base="${1:?usage: tools/test-check-image-no-nc-datasets.sh <base image>}"
here="$(cd "$(dirname "$0")" && pwd)"
check="$here/check-image-no-nc-datasets.sh"
data="$here/../inst/examples/data"
plants="naproxen-renamed canakinumab-renamed named"
work="$(mktemp -d)"
cleanup() {
  rm -rf "$work"
  for p in $plants; do docker image rm -f "ferx-dataset-test:$p" >/dev/null 2>&1; done
}
trap cleanup EXIT
fail=0

for ds in naproxen canakinumab; do
  cp "$data/mbma_$ds.csv" "$work/$ds.csv" \
    || { echo "test-check-image-no-nc-datasets: FAIL no $data/mbma_$ds.csv"; exit 1; }
  cat > "$work/Dockerfile.$ds-renamed" <<EOF
FROM $base
USER root
COPY $ds.csv /root/hidden/arms.txt
RUN chmod 700 /root /root/hidden
USER 1000
EOF
done
names="$(sed -n 's/^NAMES="\(.*\)"$/\1/p' "$check")"
EXPECTED_NAMES="mbma_naproxen PSP4-7-288-s007 mbma_canakinumab PSP4-15-e70158 data_9studies"
if [ "$names" != "$EXPECTED_NAMES" ]; then
  echo "test-check-image-no-nc-datasets: FAIL the check's NAMES are '$names', want '$EXPECTED_NAMES'"
  exit 1
fi
{
  echo "FROM $base"
  echo "USER root"
  for n in $names; do echo "RUN echo x > /srv/notes_$n.txt"; done
  echo "USER 1000"
} > "$work/Dockerfile.named"

expect() { # expect <exit code> <must-contain or ""> <image>
  local want="$1" needle="$2" img="$3" out code
  out="$("$check" "$img" 2>&1)"; code=$?
  if [ "$code" -ne "$want" ]; then
    echo "test-check-image-no-nc-datasets: FAIL $img exit $code, want $want:"; echo "$out"; fail=1
  elif [ -n "$needle" ] && ! printf '%s\n' "$out" | grep -qF "$needle"; then
    echo "test-check-image-no-nc-datasets: FAIL $img output lacks '$needle':"; echo "$out"; fail=1
  else
    echo "ok: $img -> exit $code${needle:+ ($needle)}"
  fi
}

for p in $plants; do
  docker build -q -t "ferx-dataset-test:$p" -f "$work/Dockerfile.$p" "$work" >/dev/null \
    || { echo "test-check-image-no-nc-datasets: FAIL could not build the $p image"; exit 1; }
done

expect 1 "content: /root/hidden/arms.txt" ferx-dataset-test:naproxen-renamed
expect 1 "content: /root/hidden/arms.txt" ferx-dataset-test:canakinumab-renamed
for n in $names; do
  expect 1 "name: /srv/notes_$n.txt" ferx-dataset-test:named
done
expect 0 "" "$base"
expect 2 "could not check" ferx-dataset-test:does-not-exist

[ "$fail" -eq 0 ] && echo "test-check-image-no-nc-datasets: all checks passed"
exit "$fail"
