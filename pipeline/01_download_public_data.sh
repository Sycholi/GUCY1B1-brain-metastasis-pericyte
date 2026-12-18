#!/usr/bin/env bash
# S13 single-stream serial downloader (v2): manual resume loop, no curl-internal retry
# (curl --retry restarts a transfer from byte 0 and silently discards the partial file).
set -uo pipefail
MANIFEST="${1:-$HOME/s13_downloads/download_manifest.tsv}"
OUTDIR="${2:-$HOME/s13_downloads/files}"
LOG="${3:-$HOME/s13_downloads/download.log}"
MAX_TRIES="${MAX_TRIES:-30}"
mkdir -p "$OUTDIR"
echo "=== START(v2) $(date '+%F %T') ===" >> "$LOG"
n_ok=0; n_skip=0; n_fail=0
while IFS=$'\t' read -r prio acc fname exp_bytes url; do
  [ -z "$acc" ] && continue
  mkdir -p "$OUTDIR/$acc"
  dest="$OUTDIR/$acc/$fname"
  cur=$(stat -c%s "$dest" 2>/dev/null || echo 0)
  if [ -n "$exp_bytes" ] && [ "$exp_bytes" != "NA" ] && [ "$cur" -eq "$exp_bytes" ]; then
    n_skip=$((n_skip+1)); continue
  fi
  echo "[$(date '+%F %T')] P${prio} $acc $fname (exp=${exp_bytes}, have=${cur})" >> "$LOG"
  try=0
  while [ "$try" -lt "$MAX_TRIES" ]; do
    try=$((try+1))
    curl -sS -L --connect-timeout 30 --speed-limit 5000 --speed-time 180 --max-time 14400 -C - \
      -o "$dest" "$url" -w "  try=${try} http=%{http_code} got=%{size_download} speed=%{speed_download}B/s time=%{time_total}s\n" >> "$LOG" 2>&1
    rc=$?
    cur=$(stat -c%s "$dest" 2>/dev/null || echo 0)
    if [ "$rc" -eq 0 ] || { [ -n "$exp_bytes" ] && [ "$exp_bytes" != "NA" ] && [ "$cur" -ge "$exp_bytes" ]; }; then
      echo "  OK rc=$rc bytes=$cur exp=$exp_bytes" >> "$LOG"; n_ok=$((n_ok+1)); break
    fi
    if [ "$rc" -eq 33 ]; then
      # HTTP range not supported: restart this file from zero
      rm -f "$dest"
    fi
    echo "  RETRY rc=$rc bytes=$cur exp=$exp_bytes" >> "$LOG"
    sleep 15
  done
  if [ "$try" -ge "$MAX_TRIES" ]; then
    echo "  FAIL after ${MAX_TRIES} tries: $acc $fname" >> "$LOG"; n_fail=$((n_fail+1))
  fi
  sleep 3
done < <(tr -d '\r' < "$MANIFEST" | tail -n +2)
echo "=== DONE(v2) $(date '+%F %T') ok=$n_ok skip=$n_skip fail=$n_fail ===" >> "$LOG"
touch "$OUTDIR/../DOWNLOAD_DONE"
