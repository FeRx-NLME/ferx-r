#!/usr/bin/env bash
# Check that src/rust/Cargo.lock still pins every ferx-core repository crate
# (ferx-core, ferx-tools, ferx-search: FERX_CRATES in tools/ferx-core-lock-lib.sh)
# to the ferx-core GitHub repository, on one revision, with no [[patch.unused]]
# tables.
#
# Why: any cargo command that resolves while a [patch] to a sibling ../ferx-core
# checkout is in place rewrites the lock. An applied patch deletes every
# `source = "git+..."` lines (unpinning the crates for CI and everyone who
# builds without the sibling); an unused one appends [[patch.unused]] tables
# instead. Since #353 only tools/sibling-cargo-build.sh passes such a patch, to
# its own cargo run, and it restores the lock afterwards - but a checkout that
# has not been rebuilt since then still has the old [patch] in
# src/rust/.cargo/config.toml, and `cargo update` and a `kill -9` reach the lock
# either way.
#
# Runs no cargo, so it is always safe. Used by the R-CMD-check workflow and by
# tools/update-ferx-core-lock.sh, and exercised by tools/test-check-ferx-core-pin.sh.
# Exits 0 when the pin is intact, 1 otherwise.
#
# Usage: tools/check-ferx-core-pin.sh [path/to/Cargo.lock]

set -euo pipefail

TOOLS_DIR="$(cd "$(dirname "$0")" && pwd)"
# The lock parsing is shared with tools/sibling-cargo-build.sh, which reports
# per crate what a local sibling build resolved.
# shellcheck source=tools/ferx-core-lock-lib.sh
. "$TOOLS_DIR/ferx-core-lock-lib.sh"

LOCK="${1:-$TOOLS_DIR/../src/rust/Cargo.lock}"
status=0

fail() {
  if [[ "${GITHUB_ACTIONS:-}" == true ]]; then
    echo "::error file=src/rust/Cargo.lock::$1"
  else
    echo "error: $1" >&2
  fi
  status=1
}

if [[ ! -f "$LOCK" ]]; then
  fail "$LOCK not found"
  exit 1
fi

for pkg in $FERX_CRATES; do
  case "$(ferx_lock_source_of "$pkg" "$LOCK")" in
    "$FERX_GIT_SOURCE_PREFIX"*) ;;
    *) fail "$pkg lacks a git source pin - a cargo run with the sibling ../ferx-core [patch] applied strips it." ;;
  esac
done

rev_of() { ferx_lock_source_of "$1" "$LOCK" | sed -E 's/.*#([0-9a-f]+).*/\1/'; }
core_rev=$(rev_of ferx-core)
for pkg in $FERX_CRATES; do
  [[ "$pkg" == ferx-core ]] && continue
  rev=$(rev_of "$pkg")
  if [[ -n "$core_rev" && -n "$rev" && "$core_rev" != "$rev" ]]; then
    fail "ferx-core ($core_rev) and $pkg ($rev) are pinned to different revisions of the same repository."
  fi
done

if grep -q '^\[\[patch\.unused\]\]' "$LOCK"; then
  fail "Cargo.lock carries [[patch.unused]] tables - written by a cargo run whose sibling [patch] went unused; they belong to no change."
fi

if [[ "$status" -ne 0 ]]; then
  if [[ "${GITHUB_ACTIONS:-}" == true ]]; then
    cat <<'EOF'
The committed Cargo.lock is broken, so there is nothing local to check out. Locally,
if this PR leaves src/rust/Cargo.toml's ferx-core branch as its base has it, restore the
base's lock (`git checkout origin/<base> -- src/rust/Cargo.lock`) and redo any wanted
lock change the way AGENTS.md's "ferx-core dependency" section describes. If this PR
bumps the pin or changes that branch (so the base's lock names another git source),
re-run tools/update-ferx-core-lock.sh instead, which moves the pin to that branch's
head; to keep a specific revision, run `cargo update -p ferx-core --precise <sha>` in
src/rust and then python3 tools/third-party-notices.py. Then commit the lock, and
inst/THIRD-PARTY-NOTICES.txt with it.
EOF
  else
    cat >&2 <<'EOF'
Read `git diff src/rust/Cargo.lock` before restoring:
- only the damage above: `git checkout -- src/rust/Cargo.lock`.
- a pin bump you meant: re-run tools/update-ferx-core-lock.sh, which moves the pin to the
  head of the ferx-core branch Cargo.toml tracks; to pin a specific revision instead,
  `git checkout -- src/rust/Cargo.lock`, run `cargo update -p ferx-core --precise <sha>` in
  src/rust, then python3 tools/third-party-notices.py.
- any other change you meant (e.g. a new dependency): `git checkout -- src/rust/Cargo.lock`,
  run cargo in src/rust (e.g. `cargo metadata --format-version 1 >/dev/null`), and run this
  check again. A plain cargo run there carries no [patch], so it records that change and
  nothing else. Not the bump script: its whole-graph `cargo update` also moves the pin to
  the head of the ferx-core branch Cargo.toml tracks.
EOF
  fi
  exit 1
fi

echo "$(ferx_crates_phrase) pinned to $core_rev"
