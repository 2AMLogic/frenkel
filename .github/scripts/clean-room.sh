#!/usr/bin/env bash
# Clean-room gate: fail if a tracked file carries a copyleft license NOTICE.
#
# This catches copied files (GPL/LGPL/AGPL headers), not paraphrase. A
# function rewritten from copyleft source has no header to find, so the
# clean-room rules in CONTRIBUTING.md still depend on authors following them.
#
# It matches notice phrases, not bare words: CONTRIBUTING.md and docs/ say
# "GPL" legitimately. Vendored tool trees, LICENSE and this script are skipped.
#
# A second pass fails on committed raw output of closed simulators (Tier C in
# CONTRIBUTING.md), found by the header the tool writes at the top of its
# export files. It catches committed raw output files only. It does not catch
# data that was retyped or fitted from such output; CONTRIBUTING.md still
# governs that, and reviewers enforce it. Markdown files are skipped so prose
# can quote a marker.
#
# Detected: COMSOL text exports (see the pattern below).
# Not detected, because no public format document with a reliable marker was
# found (patterns are never guessed):
#   - Synopsys Sentaurus (DF-ISE / TDR files)
#   - Silvaco (Atlas / TonyPlot logs and structure files)
#   - Applied Materials Ginestra
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

pattern='GNU (Lesser |Affero )?General Public License|SPDX-License-Identifier:.*(A|L)?GPL|This program is free software'

hits=$(git ls-files -z \
    ':(exclude).loom' ':(exclude).claude' ':(exclude).codex' ':(exclude).agents' \
    ':(exclude)LICENSE' ':(exclude).github/scripts/clean-room.sh' \
  | xargs -0 -r grep -I -l -E -- "$pattern" || true)

if [ -n "$hits" ]; then
  echo "clean-room: copyleft license notice found in:" >&2
  echo "$hits" >&2
  exit 1
fi

# Simulator-output headers. Only the first lines of each file are inspected,
# so a marker quoted deep in source does not trip the gate.
#
# COMSOL text export: commented header block whose first lines are
#   % Model: <name>.mph
#   % Version: COMSOL <x.y.z.build>
# Source: COMSOL Multiphysics documentation, "Exporting Results" example
# https://doc.comsol.com/6.3/doc/com.comsol.help.llmatlab/llmatlab_introduction.2.20.html
header_pattern='^% (Model: .*\.mph[[:space:]]*$|Version: COMSOL [0-9])'

header_hits=""
while IFS= read -r -d '' f; do
  [ -f "$f" ] || continue
  if head -n 5 -- "$f" | grep -I -q -E -- "$header_pattern"; then
    header_hits+="$f"$'\n'
  fi
done < <(git ls-files -z \
    ':(exclude).loom' ':(exclude).claude' ':(exclude).codex' ':(exclude).agents' \
    ':(exclude)LICENSE' ':(exclude).github/scripts/clean-room.sh' ':(exclude)*.md')

if [ -n "$header_hits" ]; then
  echo "clean-room: third-party simulator output header found in:" >&2
  printf '%s' "$header_hits" >&2
  exit 1
fi
echo "clean-room: no copyleft notices or simulator output headers found"
