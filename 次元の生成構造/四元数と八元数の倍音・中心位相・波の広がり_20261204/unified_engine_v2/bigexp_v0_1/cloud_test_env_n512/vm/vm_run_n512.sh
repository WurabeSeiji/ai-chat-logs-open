#!/usr/bin/env bash
# VM の上で実行する。N=512 の本走行。nohup で切り離して走らせ、終わったら VM を止める。
# 使い方: vm_run_n512.sh <歩数> <精度ビット> <スレッド数> <保存する歩の一覧> <何歩ごとに保存> <終了後に止めるか yes/no>
set -euo pipefail
cd "$(dirname "$0")/.."
STEPS="$1"; PREC="$2"; THREADS="$3"; SAVE_STEPS="$4"; SAVE_EVERY="$5"; SHUTDOWN="$6"
OUT="results/run_N512_I1_p${PREC}_tau${STEPS}"
if [ -e "$OUT" ]; then echo "出力先が既にある: $OUT（上書きしない。消すか名前を変えること）"; exit 1; fi
mkdir -p "$OUT"
cat > "$OUT/job.sh" <<JOB
#!/usr/bin/env bash
cd "$PWD"
/usr/bin/time -v ./tri_bigexp_mp_engine --init-file inits/init_O8xO8xO8_N512.tri2 --seed 0,1,0,1/10000 \\
  --prec $PREC --steps $STEPS --threads $THREADS --save-steps $SAVE_STEPS --save-every $SAVE_EVERY \\
  --out-dir $OUT > $OUT/stdout.txt 2> $OUT/time_v.txt
echo "exit_code: \$?" > $OUT/finished.txt
date -u +%Y-%m-%dT%H:%M:%SZ >> $OUT/finished.txt
( cd $OUT && find . -name 'state_tau_*.tri2' | LC_ALL=C sort | xargs sha256sum > sha256_states.txt )
if [ "$SHUTDOWN" = "yes" ]; then sudo shutdown -h +2; fi
JOB
chmod +x "$OUT/job.sh"
nohup "$OUT/job.sh" > "$OUT/nohup.txt" 2>&1 &
echo "開始しました。出力先: $OUT  PID: $!"
