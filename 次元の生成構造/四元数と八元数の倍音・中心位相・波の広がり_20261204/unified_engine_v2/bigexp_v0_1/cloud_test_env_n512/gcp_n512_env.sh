#!/usr/bin/env bash
# Google Cloud の上で N=512 の Tri 走行を行うための操作をまとめたスクリプト。Claude Code、2026-12-06。
# Mac で実行する。エンジンのソースは変えずに VM へ送り、VM の上でコンパイルして走らせる。
#
# 使い方: ./gcp_n512_env.sh <コマンド>
#   check            認証・プロジェクト・課金・vCPU の上限を表示する（何も作らない）
#   create <small|big|huge>   VM を作る（料金が発生する。型と金額を表示し yes の入力を求める）
#   push             ソース・初期値・VM 用スクリプトを VM へ送る
#   build            VM の上でコンパイルする
#   verify           VM で N=64 を走らせ、Mac の基準（reference_mac）と保存状態のハッシュを比べる
#   bench [歩数] [精度]   N=512 を数歩走らせ、1 歩の時間とメモリ使用量を測る
#   run              N=512 の本走行を始める（設定は gcp_config.env）
#   status           本走行の進み具合を見る
#   fetch            VM の results を Mac の results/ へ取り込む
#   stop             VM を止める（ディスク代だけになる）
#   delete           VM とディスクを消す（yes の入力を求める）
#   list             このプロジェクトで動いている VM を一覧する（止め忘れの確認）
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ENGINE_DIR="$(dirname "$HERE")"
# shellcheck disable=SC1091
source "$HERE/gcp_config.env"
[ -n "$GCP_PROJECT" ] || GCP_PROJECT="$(gcloud config get-value project 2>/dev/null)"
G=(gcloud --project "$GCP_PROJECT")
REMOTE_DIR="tri512"
LOG="$HERE/results/gcp_operations.log"
mkdir -p "$HERE/results"
log() { echo "$(date +%Y-%m-%dT%H:%M:%S%z) $*" | tee -a "$LOG"; }
ssh_vm() { "${G[@]}" compute ssh "$VM_NAME" --zone "$GCP_ZONE" --command "$1"; }

cmd="${1:-}"; shift || true
case "$cmd" in
  check)
    echo "プロジェクト: $GCP_PROJECT   ゾーン: $GCP_ZONE"
    echo "課金: $("${G[@]}" billing projects describe "$GCP_PROJECT" --format='value(billingEnabled)' 2>&1 | tail -1)"
    REGION="${GCP_ZONE%-*}"
    echo "vCPU の上限（$REGION。limit が使える上限、usage が使用中）:"
    "${G[@]}" compute regions describe "$REGION" --format=json \
      | /usr/bin/python3 -c 'import json,sys
for q in json.load(sys.stdin)["quotas"]:
    if "CPUS" in q["metric"] and (q["limit"]>0): print("   %-28s limit=%-8g usage=%g"%(q["metric"],q["limit"],q["usage"]))'
    echo "このゾーンで使える型（c4-highmem）:"
    "${G[@]}" compute machine-types list --zones "$GCP_ZONE" --filter='name~^c4-highmem-(2|16|32)$' \
      --format='table(name,guestCpus,memoryMb)'
    ;;
  create)
    size="${1:-}"
    case "$size" in
      small) TYPE="$SMALL_TYPE"; DISK="$SMALL_DISK_GB"; USD="$SMALL_USD_PER_HOUR" ;;
      big)   TYPE="$BIG_TYPE";   DISK="$BIG_DISK_GB";   USD="$BIG_USD_PER_HOUR" ;;
      huge)  TYPE="$HUGE_TYPE";  DISK="$HUGE_DISK_GB";  USD="$HUGE_USD_PER_HOUR" ;;
      *) echo "small / big / huge のどれかを指定してください"; exit 1 ;;
    esac
    echo "これから VM を作ります。料金が発生します。"
    echo "  プロジェクト: $GCP_PROJECT   ゾーン: $GCP_ZONE   名前: $VM_NAME"
    echo "  型: $TYPE   ディスク: ${DISK} GB ($DISK_TYPE)"
    echo "  料金の目安: 1 時間あたり約 $USD 米ドル（ディスク代は別。止めるか消すまで続く）"
    read -r -p "作成してよければ yes と入力: " ans
    [ "$ans" = "yes" ] || { echo "中止しました"; exit 1; }
    log "create $size type=$TYPE zone=$GCP_ZONE"
    "${G[@]}" compute instances create "$VM_NAME" --zone "$GCP_ZONE" --machine-type "$TYPE" \
      --image-family "$IMAGE_FAMILY" --image-project "$IMAGE_PROJECT" \
      --boot-disk-size "${DISK}GB" --boot-disk-type "$DISK_TYPE" --no-restart-on-failure
    ;;
  push)
    log "push"
    [ -f "$HERE/inits/init_O8xO8xO8_N512.tri2" ] || { echo "初期値が無い。先に build_n512_init_claude_v0.py を実行"; exit 1; }
    ssh_vm "mkdir -p $REMOTE_DIR/inits $REMOTE_DIR/vm $REMOTE_DIR/results"
    "${G[@]}" compute scp --zone "$GCP_ZONE" "$ENGINE_DIR/tri_bigexp_mp_engine.cpp" "$VM_NAME:$REMOTE_DIR/"
    "${G[@]}" compute scp --zone "$GCP_ZONE" "$HERE/inits/init_O8xO8xO8_N512.tri2" "$VM_NAME:$REMOTE_DIR/inits/"
    "${G[@]}" compute scp --zone "$GCP_ZONE" "$HERE"/vm/*.sh "$VM_NAME:$REMOTE_DIR/vm/"
    LOCAL_SHA="$(shasum -a 256 "$ENGINE_DIR/tri_bigexp_mp_engine.cpp" | awk '{print $1}')"
    REMOTE_SHA="$(ssh_vm "sha256sum $REMOTE_DIR/tri_bigexp_mp_engine.cpp" | awk '{print $1}')"
    echo "ソースのハッシュ  Mac: $LOCAL_SHA"; echo "                  VM : $REMOTE_SHA"
    [ "$LOCAL_SHA" = "$REMOTE_SHA" ] && echo "一致" || { echo "不一致"; exit 1; }
    ;;
  build)
    log "build"
    ssh_vm "chmod +x $REMOTE_DIR/vm/*.sh && $REMOTE_DIR/vm/vm_setup_and_build.sh"
    "${G[@]}" compute scp --zone "$GCP_ZONE" "$VM_NAME:$REMOTE_DIR/build_info.txt" "$HERE/results/build_info_vm.txt"
    ;;
  verify)
    log "verify"
    REF="$HERE/reference_mac/verify_n64/sha256_states.txt"
    [ -f "$REF" ] || { echo "Mac の基準が無い。先に vm/vm_verify_n64.sh を Mac で実行"; exit 1; }
    ssh_vm "cd $REMOTE_DIR && vm/vm_verify_n64.sh ./tri_bigexp_mp_engine \$PWD/results/verify_n64 \$(nproc)"
    mkdir -p "$HERE/results/verify_n64_vm"
    "${G[@]}" compute scp --zone "$GCP_ZONE" "$VM_NAME:$REMOTE_DIR/results/verify_n64/sha256_*.txt" "$HERE/results/verify_n64_vm/"
    if diff -q "$REF" "$HERE/results/verify_n64_vm/sha256_states.txt" >/dev/null; then
      echo "保存状態 24 個のハッシュが Mac と VM で全部一致"; log "verify: 一致"
    else
      echo "不一致あり:"; diff "$REF" "$HERE/results/verify_n64_vm/sha256_states.txt" || true; log "verify: 不一致"; exit 1
    fi
    diff -q "$HERE/reference_mac/verify_n64/sha256_trajectory.txt" "$HERE/results/verify_n64_vm/sha256_trajectory.txt" >/dev/null \
      && echo "trajectory.tsv も一致" || echo "trajectory.tsv は不一致（倍精度で出す表示用の列の差の可能性。状態の一致とは別）"
    ;;
  bench)
    STEPS="${1:-$BENCH_STEPS}"; PREC="${2:-$BENCH_PREC}"
    log "bench steps=$STEPS prec=$PREC"
    ssh_vm "cd $REMOTE_DIR && vm/vm_bench_n512.sh $STEPS $PREC \$(nproc)"
    mkdir -p "$HERE/results"
    "${G[@]}" compute scp --recurse --zone "$GCP_ZONE" "$VM_NAME:$REMOTE_DIR/results/bench_N512_p${PREC}_*" "$HERE/results/" || true
    ;;
  run)
    echo "本走行: N=512, τ=$RUN_STEPS, $RUN_PREC ビット, 保存点 $RUN_SAVE_STEPS, $RUN_SAVE_EVERY 歩ごとに保存, 終了後に停止=$RUN_SHUTDOWN_WHEN_DONE"
    read -r -p "始めてよければ yes と入力: " ans
    [ "$ans" = "yes" ] || { echo "中止しました"; exit 1; }
    log "run steps=$RUN_STEPS prec=$RUN_PREC"
    ssh_vm "cd $REMOTE_DIR && vm/vm_run_n512.sh $RUN_STEPS $RUN_PREC \$(nproc) $RUN_SAVE_STEPS $RUN_SAVE_EVERY $RUN_SHUTDOWN_WHEN_DONE"
    ;;
  status) ssh_vm "$REMOTE_DIR/vm/vm_status.sh" ;;
  fetch)
    log "fetch"
    "${G[@]}" compute scp --recurse --zone "$GCP_ZONE" "$VM_NAME:$REMOTE_DIR/results/*" "$HERE/results/"
    ;;
  stop)   log "stop";   "${G[@]}" compute instances stop "$VM_NAME" --zone "$GCP_ZONE" ;;
  delete)
    read -r -p "VM $VM_NAME とディスクを消します。結果は fetch 済みですか。消してよければ yes と入力: " ans
    [ "$ans" = "yes" ] || { echo "中止しました"; exit 1; }
    log "delete"; "${G[@]}" compute instances delete "$VM_NAME" --zone "$GCP_ZONE" --quiet ;;
  list)   "${G[@]}" compute instances list --format='table(name,zone.basename(),machineType.basename(),status)' ;;
  *) sed -n '2,20p' "$0"; exit 1 ;;
esac
