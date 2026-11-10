#!/usr/bin/env bash
# Capability probe for the M10 slope study (issue #317). Runs on a dedicated
# batch instance and records what the instance can do, so the full driver is
# only written against facts. Writes study-out/probe.txt. Never fails on a
# missing capability: a missing one is the answer.
set -u
mkdir -p study-out
out=study-out/probe.txt
{
  echo "## uname";            uname -a
  echo "## lscpu";            lscpu
  echo "## meminfo";          grep -E 'MemTotal|Hugepagesize' /proc/meminfo
  echo "## id";               id
  echo "## perf_event_paranoid"; cat /proc/sys/kernel/perf_event_paranoid
  echo "## thp enabled";      cat /sys/kernel/mm/transparent_hugepage/enabled
  echo "## thp writable?"
  cur=$(sed 's/.*\[\(.*\)\].*/\1/' /sys/kernel/mm/transparent_hugepage/enabled)
  if echo "$cur" > /sys/kernel/mm/transparent_hugepage/enabled 2>/dev/null; then echo yes; else echo no; fi
  echo "## paranoid writable?"
  p=$(cat /proc/sys/kernel/perf_event_paranoid)
  if echo "$p" > /proc/sys/kernel/perf_event_paranoid 2>/dev/null; then echo yes; else echo no; fi
  echo "## tools"
  for t in perf cargo rustc rustup gcc cc objdump git curl python3; do
    printf '%s: ' "$t"; command -v "$t" || echo missing
  done
  echo "## perf stat smoke"
  perf stat -e cycles,instructions,LLC-load-misses,dTLB-load-misses true 2>&1 | head -20
  echo "## egress"
  for u in https://static.rust-lang.org/dist/channel-rust-stable.toml https://index.crates.io/config.json https://pypi.org/simple/pip/; do
    printf '%s -> ' "$u"; curl -sS -m 10 -o /dev/null -w '%{http_code}\n' "$u" 2>&1 || true
  done
  echo "## toolchain pin"; cat rust-toolchain.toml
  echo "## dmesg virt"; systemd-detect-virt 2>&1
} > "$out" 2>&1
exit 0
