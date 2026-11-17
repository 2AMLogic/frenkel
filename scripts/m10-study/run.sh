#!/usr/bin/env bash
# M10 percolation-slope measurement study (issue #317). Run it as root on a
# dedicated instance, one stage at a time; never on a shared host.
#
#   run.sh timing   slope passes: THP never / always, 3 passes, plus one as-found
#   run.sh perf     perf stat per size, THP never and always
#   run.sh big      one size of 1e8 cells, THP never and always
#
# The follow-up of the operator ruling of 2026-11-10 adds three more:
#
#   run.sh perfparts  perf stat per BREAKDOWN PART, gated to the part, at 1e7,
#                     4.7e7 and 1e8 cells, THP never and always
#   run.sh chain      union-find `find` hops per defect (mean, p99, histogram)
#   run.sh bigrep     the 1e8 point with an error bar: 3 passes x THP never /
#                     always, with 4.7e7 in the same pass for the local slope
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

# ---- toolchain: the instance has no C compiler or Rust, network access is needed ----------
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
perfparts)
  # Item 1 of the ruling: assign the stall and page-walk share to a PART.
  # `perf stat` counts a whole process, and `breakdown` does its setup and all
  # seven parts in one process, so no counter there can be attributed. Here each
  # part runs alone in its own process and gates the counters to itself:
  # `--delay=-1` starts them disabled and the program enables them around the
  # measured region only (`--control`, FIFOs in PERF_CTL_FIFO/PERF_ACK_FIFO).
  # `none` is the control part: the same setup, an empty gated region, so under
  # a working gate its counts are the gate's own overhead, and with no gate they
  # are the setup cost that recovers a part from its whole-process counts.
  PSIZES=("1000 10" "1000 47" "1000 100")
  PARTS=(none order add nb hash-lookup hash-full dense-lookup dense-full)
  # Only the events this item needs, <=4 per set so nothing is multiplexed and
  # scaled: cycles/instructions to normalise, the page walks, the memory stalls.
  SETS_WANTED=(
    "cycles instructions dtlb_load_misses.walk_completed cycle_activity.stalls_l2_miss"
    "cache-references cache-misses dTLB-load-misses cycle_activity.stalls_mem_any"
  )
  perf list > "$out/perf-list.txt" 2>&1
  SETS=()
  for want in "${SETS_WANTED[@]}"; do
    keep=""
    for e in $want; do
      r="$(perf stat -x, -e "$e" true 2>&1)"
      if echo "$r" | grep -qE 'not supported|not counted|invalid|Bad event|syntax error|Unknown'; then
        echo "unavailable: $e :: $(echo "$r" | head -1)" >> "$out/events.txt"
      else
        echo "available: $e" >> "$out/events.txt"; keep+="${keep:+,}$e"
      fi
    done
    [ -n "$keep" ] && SETS+=("$keep")
  done
  log "event sets kept: ${#SETS[@]}"

  CTL="$out/perf_ctl.fifo"; ACK="$out/perf_ack.fifo"
  # Defects at breakdown per size, once: deterministic in (seed, sample), so
  # every part of a size replays the same order without paying for a sample
  # first. The parts that reach breakdown assert the number they are handed.
  : > "$out/defects.txt"
  declare -A DEF
  for sz in "${PSIZES[@]}"; do
    # shellcheck disable=SC2086  # $sz is "LATERAL LAYERS": the split is wanted
    k="$(RAYON_NUM_THREADS=1 "$BIN" defects $sz 1 2>>"$out/driver.log")"
    DEF["$sz"]="$k"; echo "$sz -> $k" >> "$out/defects.txt"
    log "defects $sz = $k"
  done

  for m in never always; do
    set_thp "$m"
    i=0
    for ev in "${SETS[@]}"; do
      i=$((i+1))
      csv="$out/perf-thp-$m-set$i.csv"
      for sz in "${PSIZES[@]}"; do
        for p in "${PARTS[@]}"; do
          log "perfparts thp=$m set$i size=$sz part=$p"
          echo "# part=$p size=$sz thp=$m set=$i events=$ev" >> "$csv"
          rm -f "$CTL" "$ACK"; mkfifo "$CTL" "$ACK"
          # shellcheck disable=SC2086  # $sz is "LATERAL LAYERS": the split is wanted
          PERF_CTL_FIFO="$CTL" PERF_ACK_FIFO="$ACK" RAYON_NUM_THREADS=1 \
            perf stat -x, -o "$csv" --append --delay=-1 \
              --control fifo:"$CTL","$ACK" -e "$ev" \
              -- "$BIN" part $sz 1 "$p" "${DEF[$sz]}" \
              >> "$out/parts-thp-$m-set$i.txt" 2>> "$out/parts.stderr" \
            || log "part $p $sz failed (thp=$m set$i)"
          rm -f "$CTL" "$ACK"
        done
      done
      # A gate that never armed would report zero counters and look free, so
      # the run says whether it was gated and the driver records any that were not.
      if grep -q 'gated=no' "$out/parts-thp-$m-set$i.txt" 2>/dev/null; then
        log "WARNING: ungated runs in parts-thp-$m-set$i.txt; use the none part to subtract"
      fi
    done
  done
  ;;
chain)
  # Item 2: union-find `find` hops per defect, mean and p99, at each size. A
  # count and not a time, so it does not depend on THP or on a quiet host; both
  # node maps are reported so that their equality is measured, not argued.
  set_thp never
  : > "$out/chain.txt"
  for sz in "1000 10" "1000 47" "1000 100"; do
    # shellcheck disable=SC2086  # $sz is "LATERAL LAYERS": the split is wanted
    k="$(RAYON_NUM_THREADS=1 "$BIN" defects $sz 1 2>>"$out/driver.log")"
    log "chain size=$sz defects=$k"
    echo "# size=$sz defects=$k" >> "$out/chain.txt"
    # shellcheck disable=SC2086  # $sz is "LATERAL LAYERS": the split is wanted
    RAYON_NUM_THREADS=1 "$BIN" chain $sz 1 "$k" >> "$out/chain.txt" 2>>"$out/driver.log" \
      || log "chain $sz failed"
  done
  ;;
bigrep)
  # Item 3: the 1e8 point with an error bar. Three passes under each THP
  # setting, with 4.7e7 cells measured in the SAME pass, so the local slope
  # between them is from one pass and not across two.
  : > "$out/bigrep.txt"
  for p in 1 2 3; do
    for m in never always; do
      set_thp "$m"; log "bigrep pass $p thp=$m"
      {
        echo "pass=$p thp=$m vmstat-before: $(vm)"
        RAYON_NUM_THREADS=1 timeout 1800 "$BIN" sweep 1000 47 3 face; echo "rc47=$?"
        RAYON_NUM_THREADS=1 timeout 1800 "$BIN" sweep 1000 100 2 face; echo "rc100=$?"
        echo "vmstat-after: $(vm)"; uptime
      } >> "$out/bigrep.txt" 2>&1
    done
  done
  ;;
*) log "unknown stage $stage"; exit 2 ;;
esac

log "done"
exit 0
