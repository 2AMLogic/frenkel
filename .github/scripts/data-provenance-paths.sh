#!/usr/bin/env bash
# Path-existence guard for docs/data-provenance.md: fail when a cited
# repository-relative `crates/...` path is not in the tree.
#
# CLAUDE.md makes that file load-bearing ("Every dataset gets a row in
# docs/data-provenance.md"), and its source-file column is how a reader finds
# where a constant or model comes from. The module-directory split series
# (#568, #615, #621, #623, #630, #636) left docs/ untouched each time, so
# nine citations of crates/frenkel/src/integrator.rs stayed behind after the
# file became integrator/mod.rs, and nothing failed (#643). This check turns
# that drift into a failing job.
#
# CHECKED: every token that starts with `crates/` as a whole path segment and
# continues in path characters [A-Za-z0-9_./-], wherever it appears in the
# file: inside or outside backticks, in any column, more than once on a line.
# Sentence punctuation that follows a path (.,;:) is not part of it. A path
# that ends in `/` is a directory citation and passes when the directory
# exists. Each distinct path is tested once with `test -e` against the
# working tree at the repository root.
#
# NOT CAUGHT, deliberately:
#   - A path that exists but no longer holds the cited item. After #642 the
#     EnergyLoss definition lives in crates/frenkel/src/conduction/stack/
#     injection.rs while crates/frenkel/src/conduction/stack.rs still exists
#     and re-exports it, so a citation of stack.rs passes this check and still
#     sends the reader to the wrong file. This is a floor, not a complete
#     answer: finding that shape means resolving a symbol in a free-text table
#     cell, which needs a parser this check does not have.
#   - Paths not under `crates/`. `docs/...` citations are left to the reader,
#     and `tests/...` or `examples/...` spellings in the file are relative to
#     a crate (tests/conduction_barrier.rs is crates/frenkel/tests/), so a
#     root-relative existence test would be wrong for them.
#   - Citations in other documents.
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

doc=docs/data-provenance.md

[ -f "$doc" ] || { echo "data-provenance-paths: $doc not found under $(pwd)" >&2; exit 1; }

# The leading alternative keeps `crates/` a whole path segment: a longer path
# that merely ends in `crates/` is not a repository-relative citation. When a
# match has that leading character it is a separator, and the first sed removes
# it; `c` is a path character, so a match that starts at `crates/` keeps it all.
# grep exits 1 on no match; that is reported below, not an error here.
paths=$(grep -oE '(^|[^A-Za-z0-9_./-])crates/[A-Za-z0-9_./-]+' "$doc" \
  | sed -E 's|^[^A-Za-z0-9_./-]||; s|[.,;:]+$||' \
  | sort -u || true)

# An empty list is a broken extraction, not a clean file: the table cites
# dozens of paths.
if [ -z "$paths" ]; then
  echo "data-provenance-paths: no crates/ path found in $doc; check the pattern in $0" >&2
  exit 1
fi

missing=""
while IFS= read -r p; do
  [ -e "$p" ] || missing+="  $p"$'\n'
done <<< "$paths"

if [ -n "$missing" ]; then
  echo "data-provenance-paths: cited in $doc but not in the tree:" >&2
  printf '%s' "$missing" >&2
  echo "Repoint each citation at the file that holds the item now, or at the module directory. This check tests existence only; see the header of $0." >&2
  exit 1
fi

echo "data-provenance-paths: every cited crates/ path exists ($(printf '%s\n' "$paths" | wc -l) distinct)"
