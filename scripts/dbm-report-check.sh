#!/usr/bin/env bash
# Release check of the two ignored dbm_stats report tests (issue #190, item 4):
# the full radial + size blocks and the rim-check block of
# docs/reports/m7-dbm-statistics.md against the library output. One invocation,
# run on a dedicated Spot instance through `repo-script`; never on a shared host.
# Output lands under dbm-report-check-out/ (the declared output):
#   driver.log, machine.txt, apt.log, rustup.log, build.log, rustc.txt,
#   test.log, exit-status.txt (test harness status), wall-seconds.txt.
# Run it from the source root. The script exits non-zero if the harness fails
# or does not report exactly 2 passed, so a drifted report block or a filter
# that matches nothing fails the job rather than looking like a pass.
set -u
out="dbm-report-check-out"
mkdir -p "$out"
log() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$out/driver.log"; }
{ uname -a; lscpu | grep -E 'Model name|^CPU\(s\)'; grep MemTotal /proc/meminfo; } > "$out/machine.txt" 2>&1
export DEBIAN_FRONTEND=noninteractive
( apt-get update -qq && apt-get install -y -qq gcc binutils ) > "$out/apt.log" 2>&1 \
  || log "apt gcc/binutils install failed (see apt.log)"
if ! command -v rustc >/dev/null; then
  curl -fsS -o "$out/rustup-init.sh" https://sh.rustup.rs > "$out/rustup.log" 2>&1 \
    && sh "$out/rustup-init.sh" -y --profile minimal --default-toolchain none >> "$out/rustup.log" 2>&1
fi
export PATH="$HOME/.cargo/bin:$PATH" CARGO_TERM_COLOR=never
# rust-toolchain.toml pins the channel; rustup installs it on first use.
cargo test --release -p frenkel --test dbm_stats --no-run > "$out/build.log" 2>&1 \
  || { log "build failed"; tail -20 "$out/build.log"; exit 1; }
rustc --version > "$out/rustc.txt"
log "start"
start=$(date +%s)
cargo test --release -p frenkel --test dbm_stats -- --ignored --test-threads 1 --nocapture --exact \
  radial_full_and_size_blocks_of_the_report_are_the_library_output \
  rim_check_block_of_the_report_is_the_library_output \
  > "$out/test.log" 2>&1
rc=$?
# `--exact` with a name that matches no test is a success in libtest (0 run,
# rc 0), so a renamed test or a dropped `--ignored` would look like a pass.
# Require the harness to report exactly the two tests passed.
if [ "$rc" -eq 0 ] && ! grep -q 'test result: ok\. 2 passed' "$out/test.log"; then
  log "FAILED: expected 2 passed; the --exact test names may no longer match"
  rc=1
fi
echo "$rc" > "$out/exit-status.txt"
echo "$(( $(date +%s) - start ))" > "$out/wall-seconds.txt"
log "done rc=$rc"
exit "$rc"
