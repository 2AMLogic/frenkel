#!/usr/bin/env bash
# One shard of the M7 fractal-dimension ensemble (issue #196).
#
#   scripts/m7-dimension-shard.sh <case> <first> <count>
#
# Grows samples `first .. first + count` of the radial case `<case>`
# (`resolve`, the 1300-run discriminating ensemble, or `ci`, the reduced case
# that proves this script end to end in seconds) and writes their growth
# records under the declared output directory `shard-out/`. Nothing is
# reduced here: a shard produces growth records, never a statistic. The merge
# (`cargo run --release --example m7_dbm_statistics -- merge <dir>`) reduces
# the whole ensemble once, so the split cannot change a number.
#
# Run it from the source root, on a machine that is yours for the duration:
# a batch instance, or a dedicated host. It is **not** for a shared worker —
# the `resolve` case is hours of all-core work. It takes the machine as it
# finds it and installs only into the source tree (CARGO_HOME and the target
# directory both land under the working directory), so it leaves no state
# behind outside it.
#
# What it needs: network access to the Rust toolchain server, crates.io and
# the two pinned git dependencies (all public), a C toolchain for the linker,
# and `curl`. A missing one is reported and the shard fails; nothing is worked
# around silently.
#
# Outputs, all under shard-out/:
#   <case>-<first>.records   the growth records (the reduction's input)
#   <case>-<first>.log       the run's own stderr, with the measured rate
#   machine.txt              CPU, memory, toolchain and wall time of this shard
set -uo pipefail

case_name="${1:?usage: m7-dimension-shard.sh <case> <first> <count>}"
first="${2:?usage: m7-dimension-shard.sh <case> <first> <count>}"
count="${3:?usage: m7-dimension-shard.sh <case> <first> <count>}"

out="shard-out"
mkdir -p "$out"
stem="$out/$case_name-$first"
log() { echo "[m7-shard $(date -u +%FT%TZ)] $*" | tee -a "$out/driver.log"; }

started=$(date +%s)

# ---- machine record ---------------------------------------------------------
# Read into the output so the report can state what the run actually ran on
# without trusting a plan.
{
  uname -srm
  lscpu 2>/dev/null | grep -E 'Model name|^CPU\(s\)|Thread|Core|Socket' || nproc
  grep -E '^MemTotal' /proc/meminfo 2>/dev/null
  echo "nproc=$(nproc)"
} > "$out/machine.txt" 2>&1

# ---- toolchain --------------------------------------------------------------
# Keep every installed byte inside the working directory: this script may run
# on a machine whose tools are shared.
export CARGO_HOME="${CARGO_HOME:-$PWD/.cargo-home}"
export RUSTUP_HOME="${RUSTUP_HOME:-$PWD/.rustup-home}"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/target}"
export PATH="$CARGO_HOME/bin:$PATH"
export CARGO_TERM_COLOR=never

if ! command -v cc >/dev/null && ! command -v gcc >/dev/null; then
  log "no C compiler on PATH; the Rust linker needs one"
  for installer in "sudo -n apt-get" "apt-get"; do
    # shellcheck disable=SC2086
    if DEBIAN_FRONTEND=noninteractive $installer install -y -qq gcc > "$out/cc-install.log" 2>&1; then
      log "installed gcc with: $installer"
      break
    fi
  done
  command -v cc >/dev/null || command -v gcc >/dev/null \
    || { log "FAILED: no C compiler and none could be installed (see cc-install.log)"; exit 2; }
fi

if ! command -v cargo >/dev/null; then
  log "installing the Rust toolchain (rust-toolchain.toml pins the channel)"
  curl -fsS --retry 3 https://sh.rustup.rs \
    | sh -s -- -y --profile minimal --default-toolchain none --no-modify-path \
    > "$out/rustup.log" 2>&1 \
    || { log "FAILED: rustup install (see rustup.log)"; exit 2; }
fi
command -v cargo >/dev/null || { log "FAILED: cargo still not on PATH"; exit 2; }

# ---- build ------------------------------------------------------------------
log "building the example (release)"
cargo build --release -p frenkel --example m7_dbm_statistics \
  > "$out/build.log" 2>&1 \
  || { log "FAILED: build (see build.log)"; tail -30 "$out/build.log"; exit 2; }
{
  rustc --version
  cargo --version
  echo "build_seconds=$(( $(date +%s) - started ))"
} >> "$out/machine.txt" 2>&1

# ---- the shard --------------------------------------------------------------
bin="$CARGO_TARGET_DIR/release/examples/m7_dbm_statistics"
[ -x "$bin" ] || { log "FAILED: no example binary at $bin"; exit 2; }
log "growing $case_name samples $first .. $((first + count))"
run_started=$(date +%s)
"$bin" shard "$case_name" "$first" "$count" "$stem.records" > "$stem.out" 2> "$stem.log"
rc=$?
run_seconds=$(( $(date +%s) - run_started ))
cat "$stem.log"
{
  echo "case=$case_name first=$first count=$count"
  echo "run_seconds=$run_seconds"
  echo "wall_seconds=$(( $(date +%s) - started ))"
  echo "exit_code=$rc"
} >> "$out/machine.txt"

if [ "$rc" -ne 0 ]; then
  log "FAILED: the shard exited $rc; no records were written"
  # A shard that reached the rim names its sample in the log above. Report it
  # rather than widening the rim: the rim is part of the case.
  rm -f "$stem.records"
  exit "$rc"
fi
[ -s "$stem.records" ] || { log "FAILED: $stem.records is empty"; exit 3; }
log "done: $(wc -l < "$stem.records") lines in $stem.records, ${run_seconds}s of growth"
