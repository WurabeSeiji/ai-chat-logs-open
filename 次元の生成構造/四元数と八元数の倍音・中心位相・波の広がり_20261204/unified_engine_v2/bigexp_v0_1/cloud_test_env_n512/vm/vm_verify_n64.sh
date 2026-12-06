#!/usr/bin/env bash
# N=64 の照合用の走行。Mac でも VM でも同じこのスクリプトを使う。
# 使い方: vm_verify_n64.sh <エンジンの実行ファイル> <出力フォルダ> [スレッド数]
# 出力: <出力フォルダ>/sha256_states.txt（保存状態のハッシュ。Mac と VM で比べる）
set -euo pipefail
ENGINE="$1"; OUT="$2"; THREADS="${3:-4}"
rm -rf "$OUT"; mkdir -p "$OUT"
for PREC in 256 512; do
  "$ENGINE" --init O8xO8 --seed 0,1,0,1/10000 --prec "$PREC" --steps 100 \
    --threads "$THREADS" --save-steps 0,1,2,10,36,45,60,100 --out-dir "$OUT/I1_N64_p$PREC" > "$OUT/log_p$PREC.txt" 2>&1
done
# スレッド数を変えても同じ結果になることの確認（256 ビット、1 スレッド）
"$ENGINE" --init O8xO8 --seed 0,1,0,1/10000 --prec 256 --steps 100 \
  --threads 1 --save-steps 0,1,2,10,36,45,60,100 --out-dir "$OUT/I1_N64_p256_t1" > "$OUT/log_p256_t1.txt" 2>&1
( cd "$OUT" && for f in $(find . -name 'state_tau_*.tri2' | LC_ALL=C sort); do
    if command -v sha256sum >/dev/null 2>&1; then sha256sum "$f"; else shasum -a 256 "$f"; fi
  done ) > "$OUT/sha256_states.txt"
( cd "$OUT" && for d in I1_N64_p256 I1_N64_p512 I1_N64_p256_t1; do
    if command -v sha256sum >/dev/null 2>&1; then sha256sum "$d/trajectory.tsv"; else shasum -a 256 "$d/trajectory.tsv"; fi
  done ) > "$OUT/sha256_trajectory.txt"
echo "保存状態のハッシュ: $OUT/sha256_states.txt ($(wc -l < "$OUT/sha256_states.txt") 個)"
