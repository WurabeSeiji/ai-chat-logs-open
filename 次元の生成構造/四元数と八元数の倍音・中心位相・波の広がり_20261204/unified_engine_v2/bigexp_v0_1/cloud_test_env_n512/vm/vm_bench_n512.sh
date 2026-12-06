#!/usr/bin/env bash
# VM の上で実行する。N=512 を数歩だけ走らせ、1 歩の時間と実際のメモリ使用量を測る。
# 使い方: vm_bench_n512.sh <歩数> <精度ビット> <スレッド数>
set -euo pipefail
cd "$(dirname "$0")/.."
STEPS="${1:-3}"; PREC="${2:-256}"; THREADS="${3:-$(nproc)}"
OUT="results/bench_N512_p${PREC}_t${THREADS}_s${STEPS}"
rm -rf "$OUT"; mkdir -p "$OUT"
/usr/bin/time -v ./tri_bigexp_mp_engine --init-file inits/init_O8xO8xO8_N512.tri2 --seed 0,1,0,1/10000 \
  --prec "$PREC" --steps "$STEPS" --threads "$THREADS" --save-steps "0,$STEPS" --out-dir "$OUT" \
  > "$OUT/stdout.txt" 2> "$OUT/time_v.txt" || { echo "エンジンが異常終了"; tail -20 "$OUT/time_v.txt"; exit 1; }
RSS_KB=$(grep 'Maximum resident set size' "$OUT/time_v.txt" | awk '{print $NF}')
WALL=$(grep 'Elapsed (wall clock)' "$OUT/time_v.txt" | awk '{print $NF}')
ELAPSED=$(grep -o '"elapsed_sec": [0-9.]*' "$OUT/run_meta.json" | awk '{print $2}')
{
  echo "steps: $STEPS"; echo "prec_bits: $PREC"; echo "threads: $THREADS"
  echo "max_rss_gb: $(awk -v k="$RSS_KB" 'BEGIN{printf "%.2f", k/1048576}')"
  echo "wall_clock: $WALL"
  echo "engine_elapsed_sec: $ELAPSED"
  echo "sec_per_step（初期化を含む平均）: $(awk -v e="$ELAPSED" -v s="$STEPS" 'BEGIN{printf "%.1f", e/s}')"
  echo "tau400_hours（単純比例の見積もり）: $(awk -v e="$ELAPSED" -v s="$STEPS" 'BEGIN{printf "%.1f", e/s*400/3600}')"
} | tee "$OUT/bench_summary.txt"
cat "$OUT/trajectory.tsv"
