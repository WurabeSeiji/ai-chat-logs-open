#!/usr/bin/env bash
# VM の上で実行する。本走行の進み具合を表示する。
cd "$(dirname "$0")/.."
for d in results/run_N512_*; do
  [ -d "$d" ] || continue
  echo "== $d"
  [ -f "$d/finished.txt" ] && cat "$d/finished.txt" || echo "走行中"
  [ -f "$d/trajectory.tsv" ] && { echo "最後の歩:"; tail -2 "$d/trajectory.tsv"; }
  ls "$d/states" 2>/dev/null | tail -3
done
free -g | head -2; uptime
