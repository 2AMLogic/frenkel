#!/usr/bin/env bash
# M10 percolation-slope measurement study (issue #317). Runs as a `repo-script`
# batch shard on a dedicated Spot instance, as root; never on a shared worker.
#
#   run.sh timing   slope passes: THP never / always, 3 passes, plus one as-found
#   run.sh perf     perf stat per size, THP never and always
#   run.sh big      one size of 1e8 cells, THP never and always
#
# Everything lands under study-out/<stage>/ (the declared output). Raw files
# only: the report is written from them by hand, so no number is computed here
# that cannot be read back from a file. A missing capability is recorded, not
# worked around. Protocol of docs/reports/m10-baseline.md: release build,
# one thread, `Face` rule, seed 1 (the example's own), 1 nm lattice constant.
set -u
stage="${1:?stage}"
out="study-out/$stage"
mkdir -p "$out"
log() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$out/driver.log"; }
THP=/sys/kernel/mm/transparent_hugepage/enabled

# ---- machine record ----------------------------------------------------------
{
  uname -a; lscpu | grep -E 'Model name|^CPU\(s\)|L1d|L2|L3|Thread|NUMA node\(s\)|Hypervisor'
  grep -E 'MemTotal' /proc/meminfo
  echo "perf_event_paranoid(as found)=$(cat /proc/sys/kernel/perf_event_paranoid)"
  echo "thp(as found)=$(cat $THP)"; echo "thp defrag=$(cat /sys/kernel/mm/transparent_hugepage/defrag)"
  curl -fsS -m 3 -H "X-aws-ec2-metadata-token: $(curl -fsS -m 3 -X PUT -H 'X-aws-ec2-metadata-token-ttl-seconds: 60' http://169.254.169.254/latest/api/token)" \
    http://169.254.169.254/latest/meta-data/instance-type | sed 's/^/instance-type=/'
  uptime
} > "$out/machine.txt" 2>&1
echo 0 > /proc/sys/kernel/perf_event_paranoid 2>>"$out/driver.log" || log "could not set perf_event_paranoid"

# ---- toolchain: the image has no C compiler or Rust, egress is open ----------
export DEBIAN_FRONTEND=noninteractive
( apt-get update -qq && apt-get install -y -qq gcc binutils ) > "$out/apt.log" 2>&1 \
  || log "apt gcc/binutils install failed (see apt.log)"
if ! command -v rustc >/dev/null; then
  curl -fsS https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain none > "$out/rustup.log" 2>&1
fi
export PATH="$HOME/.cargo/bin:$PATH"
export CARGO_TERM_COLOR=never
# rust-toolchain.toml pins the channel; rustup installs it on first use.
cargo build --release -p frenkel --example m10_percolation_sweep -j8 > "$out/build.log" 2>&1 \
  || { log "build failed"; tail -20 "$out/build.log"; exit 1; }
rustc --version > "$out/rustc.txt"; git log -1 --format=%H 2>/dev/null >> "$out/rustc.txt"
BIN="$(pwd)/target/release/examples/m10_percolation_sweep"
objdump -d "$BIN" | grep -ciE 'prefetch' > "$out/prefetch_count_x86.txt"

# Sizes of docs/reports/m10-baseline.md, with more samples at 1e7 and 4.7e7
# than the baseline so the scatter is small against the 0.07 gap.
SIZES=("100 10 20" "316 10 10" "1000 10 8" "1000 20 4" "1000 47 6")

set_thp() { echo "$1" > $THP; [ "$(sed 's/.*\[\(.*\)\].*/\1/' $THP)" = "$1" ] || log "THP did not take $1"; }
vm() { grep -E '^(thp_fault_alloc|thp_collapse_alloc|thp_fault_fallback)' /proc/vmstat | tr '\n' ' '; }

sweep_all() { # $1=label  $2.. = command prefix (perf etc.), run sizes one process each
  local label="$1"; shift
  : > "$out/$label.txt"
  echo "vmstat-before: $(vm)" >> "$out/$label.txt"
  for s in "${SIZES[@]}"; do
    # shellcheck disable=SC2086
    RAYON_NUM_THREADS=1 "$@" "$BIN" sweep $s face >> "$out/$label.txt" 2> "$out/$label.stderr" || log "sweep $s failed in $label"
  done
  echo "vmstat-after: $(vm)" >> "$out/$label.txt"
  uptime >> "$out/$label.txt"
}

case "$stage" in
timing)
  # Interleave the modes within each pass, so a slow drift hits all three alike.
  for p in 1 2 3; do
    for m in never always; do
      set_thp "$m"; log "timing pass $p thp=$m"; sweep_all "thp-$m-pass$p" env
    done
  done
  set_thp madvise; log "timing as-found (madvise)"; sweep_all "thp-madvise-pass1" env
  ;;
perf)
  # Candidate events; keep the ones this VM's PMU actually counts. Each set of
  # <=4 runs separately so nothing is multiplexed and scaled.
  CAND=(cycles instructions cache-references cache-misses dTLB-loads dTLB-load-misses
        dtlb_load_misses.walk_completed dtlb_load_misses.walk_active
        cycle_activity.stalls_mem_any cycle_activity.stalls_l3_miss cycle_activity.stalls_l2_miss
        mem_load_retired.l1_miss mem_load_retired.l2_miss mem_load_retired.l3_miss
        longest_lat_cache.miss longest_lat_cache.reference LLC-loads LLC-load-misses)
  perf list > "$out/perf-list.txt" 2>&1
  OK=()
  for e in "${CAND[@]}"; do
    r="$(perf stat -x, -e "$e" true 2>&1)"
    if echo "$r" | grep -qE 'not supported|not counted|invalid|Bad event|syntax error|Unknown'; then
      echo "unavailable: $e :: $(echo "$r" | head -1)" >> "$out/events.txt"
    else echo "available: $e" >> "$out/events.txt"; OK+=("$e"); fi
  done
  sets=(); cur=""; n=0
  for e in "${OK[@]}"; do cur+="${cur:+,}$e"; n=$((n+1)); if [ $n -eq 4 ]; then sets+=("$cur"); cur=""; n=0; fi; done
  [ -n "$cur" ] && sets+=("$cur")
  for m in never always; do
    set_thp "$m"
    i=0
    for ev in "${sets[@]}"; do
      i=$((i+1)); log "perf thp=$m set$i $ev"
      sweep_all "perf-thp-$m-set$i" perf stat -x, -o "$out/perf-thp-$m-set$i.csv.part" -e "$ev" --append
      # perf wrote one block per size process into the .part file, in SIZES order
      mv "$out/perf-thp-$m-set$i.csv.part" "$out/perf-thp-$m-set$i.csv" 2>/dev/null
    done
  done
  ;;
big)
  for m in never always; do
    set_thp "$m"; log "big thp=$m"
    { echo "thp=$m"; RAYON_NUM_THREADS=1 timeout 1500 "$BIN" sweep 1000 100 2 face; echo "rc=$?"; uptime; } >> "$out/big-thp-$m.txt" 2>&1
  done
  ;;
arch)
  # aarch64 evidence that needs no Graviton: does the prefetch lower to `prfm`?
  # Library only (no link step, so no aarch64 linker is needed); disassembled
  # with llvm-objdump, which reads aarch64 on an x86 host.
  objdump -d "$BIN" | grep -c 'prefetcht0' > "$out/prefetcht0_count_x86_binary.txt"
  rustup target add aarch64-unknown-linux-gnu > "$out/aarch64-target.log" 2>&1
  rustup component add llvm-tools >> "$out/aarch64-target.log" 2>&1
  cargo build --release -p frenkel --lib --target aarch64-unknown-linux-gnu > "$out/aarch64-build.log" 2>&1 \
    || log "aarch64 lib build failed (see aarch64-build.log)"
  LLVM_OBJDUMP="$(find "$HOME/.rustup" -name llvm-objdump -type f | head -1)"
  : > "$out/aarch64-prfm.txt"
  for r in target/aarch64-unknown-linux-gnu/release/deps/libfrenkel-*.rlib; do
    echo "$r prfm=$("$LLVM_OBJDUMP" -d "$r" 2>/dev/null | grep -c 'prfm')" >> "$out/aarch64-prfm.txt"
  done
  # the same library on x86_64, for the like-for-like count
  : > "$out/x86-prefetcht0-lib.txt"
  for r in target/release/deps/libfrenkel-*.rlib; do
    echo "$r prefetcht0=$(objdump -d "$r" 2>/dev/null | grep -c 'prefetcht0')" >> "$out/x86-prefetcht0-lib.txt"
  done
  ;;
*) log "unknown stage $stage"; exit 2 ;;
esac

log "done"
exit 0
