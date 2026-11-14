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
# Read into the output so the report can state what the run actually ran on,
# and so a failure to bootstrap is diagnosable from the collected files alone
# rather than from a second run.
{
  uname -srm
  lscpu 2>/dev/null | grep -E 'Model name|^CPU\(s\)|Thread|Core|Socket' || nproc
  grep -E '^MemTotal' /proc/meminfo 2>/dev/null
  echo "nproc=$(nproc)"
  echo "user=$(id -un 2>/dev/null) uid=$(id -u 2>/dev/null)"
  grep -E '^(ID|VERSION_ID)=' /etc/os-release 2>/dev/null
  echo "PATH=$PATH"
  for t in cc gcc clang ld ar curl git; do
    echo "have $t: $(command -v "$t" 2>/dev/null || echo no)"
  done
  echo "crt1.o: $(ls /usr/lib/x86_64-linux-gnu/crt1.o 2>/dev/null || echo no)"
} > "$out/machine.txt" 2>&1

# ---- toolchain --------------------------------------------------------------
# Keep every installed byte inside the working directory: this script may run
# on a machine whose tools are shared.
export CARGO_HOME="${CARGO_HOME:-$PWD/.cargo-home}"
export RUSTUP_HOME="${RUSTUP_HOME:-$PWD/.rustup-home}"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/target}"
export PATH="$CARGO_HOME/bin:$PATH"
export CARGO_TERM_COLOR=never

# The Rust linker drives a C compiler and needs the C runtime's startup
# objects. A base image that carries neither is the common case here (an EDA
# image ships tool binaries, not a build environment), so install one; which
# package provides it differs between distributions, so try in order and
# record what each attempt said.
have_cc() { command -v cc >/dev/null || command -v gcc >/dev/null; }
as_root() {
  if [ "$(id -u)" = 0 ]; then "$@"; elif command -v sudo >/dev/null; then sudo -n "$@"; else return 127; fi
}
if ! have_cc; then
  log "no C compiler on PATH; installing one"
  : > "$out/cc-install.log"
  for attempt in "apt-get update" "apt-get install -y -q gcc libc6-dev" \
                 "apt-get install -y -q build-essential" \
                 "dnf install -y gcc glibc-devel" "yum install -y gcc glibc-devel" \
                 "apk add --no-cache build-base"; do
    # shellcheck disable=SC2086
    command -v ${attempt%% *} >/dev/null || continue
    echo "--- $attempt" >> "$out/cc-install.log"
    # shellcheck disable=SC2086
    DEBIAN_FRONTEND=noninteractive as_root $attempt >> "$out/cc-install.log" 2>&1 \
      || echo "(exit $?)" >> "$out/cc-install.log"
    have_cc && break
  done
  if ! have_cc; then
    log "FAILED: no C compiler, and none of the package managers tried could install one"
    log "        (see cc-install.log and machine.txt; this is an image gap, not a repo gap)"
    exit 2
  fi
  log "C compiler: $(command -v cc || command -v gcc)"
  echo "cc installed: $(command -v cc || command -v gcc)" >> "$out/machine.txt"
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
