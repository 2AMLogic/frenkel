#!/usr/bin/env bash
# Clean-room gate: fail if a tracked file carries a copyleft license NOTICE.
#
# This catches copied files (GPL/LGPL/AGPL headers), not paraphrase. A
# function rewritten from copyleft source has no header to find, so the
# clean-room rules in CONTRIBUTING.md still depend on authors following them.
#
# It matches notice phrases, not bare words: CONTRIBUTING.md and docs/ say
# "GPL" legitimately. Vendored tool trees, LICENSE and this script are skipped.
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
echo "clean-room: no copyleft notices found"
