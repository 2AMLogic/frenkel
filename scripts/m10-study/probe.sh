#!/usr/bin/env bash
# Capability probe for the M10 slope study (issue #317). Runs on a dedicated
# instance and records what the instance can do, so the full driver is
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
  # The per-part stage (issue #317 follow-up) depends on `perf stat --control`:
  # the counters start disabled (`--delay=-1`) and the measured program turns
  # them on and off through a FIFO pair, so a counter is attributed to one part
  # and not to the setup around it. Nothing else in the study needs it, and it
  # cannot be rehearsed on a fleet worker (`perf_event_paranoid` is 4 there), so
  # it is probed here. `timeout` bounds it: if `perf` opened the control FIFO
  # read-only it would block before starting the child, and the probe must
  # report that rather than hang.
  echo "## perf --control fifo handshake"
  pctl=/tmp/probe_perf_ctl.fifo; pack=/tmp/probe_perf_ack.fifo
  rm -f "$pctl" "$pack"; mkfifo "$pctl" "$pack" 2>&1
  cat > /tmp/probe_gate.sh <<'GATE'
#!/usr/bin/env bash
# Stand-in for the instrumented example: enable, do countable work, disable.
exec {c}>"$PERF_CTL_FIFO"
exec {a}<"$PERF_ACK_FIFO"
echo enable >&"$c";  read -r -t 10 -u "$a" ack1
n=0; while [ "$n" -lt 2000000 ]; do n=$((n+1)); done
echo disable >&"$c"; read -r -t 10 -u "$a" ack2
echo "child: ack1=${ack1:-NONE} ack2=${ack2:-NONE} counted_loop=$n"
GATE
  chmod +x /tmp/probe_gate.sh
  echo "# gated (counters only between enable and disable)"
  PERF_CTL_FIFO="$pctl" PERF_ACK_FIFO="$pack" \
    timeout 60 perf stat -x, --delay=-1 --control fifo:"$pctl","$pack" \
      -e cycles,instructions -- /tmp/probe_gate.sh 2>&1
  echo "# gated rc=$?  (124 = timed out, so --control blocked: the stage must fall back)"
  echo "# ungated whole process, for the comparison"
  PERF_CTL_FIFO='' PERF_ACK_FIFO='' \
    timeout 60 perf stat -x, -e cycles,instructions -- /tmp/probe_gate.sh 2>&1
  echo "# ungated rc=$?"
  rm -f "$pctl" "$pack"

  echo "## egress"
  for u in https://static.rust-lang.org/dist/channel-rust-stable.toml https://index.crates.io/config.json https://pypi.org/simple/pip/; do
    printf '%s -> ' "$u"; curl -sS -m 10 -o /dev/null -w '%{http_code}\n' "$u" 2>&1 || true
  done
  echo "## toolchain pin"; cat rust-toolchain.toml
  echo "## dmesg virt"; systemd-detect-virt 2>&1
} > "$out" 2>&1
exit 0
