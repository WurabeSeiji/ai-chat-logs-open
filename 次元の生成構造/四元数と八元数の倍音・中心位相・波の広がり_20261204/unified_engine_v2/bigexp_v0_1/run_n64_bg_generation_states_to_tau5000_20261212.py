#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64 の背景を作った走行（I1：O8xO8 ＋ 種 (0,1,0) = 1/10000、512 bit）を 5,000 歩まで走らせ直し、
τ = 400 までは N = 512 とそろえた歩、それ以降は一定の間隔で状態を保存する（2026-12-12）。

木原さんの指示: 「5000 歩を、τ = 400 まではいまの刻みで、それ以降を適当な間隔でサンプリングしなおす」。
図化（アニメーション）で、τ >= 350 の移り変わりのあとを長く見るため。

  - 走行: 元の走行 runs/n64_control_bigexp_500/I1_prec512 と同じエンジン（tri_bigexp_mp_engine、無改変）、
          同じ引数（--init O8xO8 --seed 0,1,0,1/10000 --threads 10 --prec 512）。歩数だけ 5,000 にする。
          乱数なし、割り算・正規化の追加なし。
  - 保存する歩:
        τ <= 400     : runs/n64_bg_generation_states_aligned_with_n512_20261212 と同じ歩（フォルダから読む）
        400 < τ <= 1000 : 50 歩おき
        1000 < τ <= 5000: 250 歩おき
    （400 より先の刻みは、2026-12-08 の 5,000 歩の走行 n64_spontaneous_long_20261208/I1_p512 と同じにした。）
  - 照合: 元の走行（τ <= 500）の trajectory.tsv の同じ行と、保存してあった状態ファイルを比べる。
          2026-12-08 の走行（別のエンジン v0_2）とも、同じ歩の状態ファイルを sha256 で比べて個数を記録する。

出力: runs/n64_bg_generation_states_to_tau5000_20261212/
        I1_prec512/（エンジンの出力。states/ に状態ファイル）、summary.json、console.txt
使い方: python3 run_n64_bg_generation_states_to_tau5000_20261212.py
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ENGINE = os.path.join(HERE, "tri_bigexp_mp_engine")
ORIG = os.path.join(HERE, "runs", "n64_control_bigexp_500", "I1_prec512")
ALIGNED = os.path.join(HERE, "runs", "n64_bg_generation_states_aligned_with_n512_20261212", "I1_prec512")
LONG_1208 = os.path.join(HERE, "..", "bigexp_v0_2_sparse", "runs", "n64_spontaneous_long_20261208", "I1_p512")
STEPS = 5000
OUT = os.path.join(HERE, "runs", "n64_bg_generation_states_to_tau5000_20261212")
RUN = os.path.join(OUT, "I1_prec512")
BASE_ARGS = ["--init", "O8xO8", "--seed", "0,1,0,1/10000", "--steps", str(STEPS), "--threads", "10", "--prec", "512"]


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def taus_in(d):
    out = []
    for fn in os.listdir(os.path.join(d, "states")):
        m = re.fullmatch(r"state_tau_(\d+)\.tri2", fn)
        if m:
            out.append(int(m.group(1)))
    return sorted(out)


def main():
    t_orig = taus_in(ORIG)
    t_low = [t for t in taus_in(ALIGNED) if t <= 400]
    t_high = list(range(450, 1001, 50)) + list(range(1250, STEPS + 1, 250))
    t_all = sorted(set(t_low) | set(t_high))
    if os.path.exists(RUN):
        sys.exit(f"出力フォルダが既にあります（上書きしません）: {RUN}")
    os.makedirs(OUT, exist_ok=True)
    args = BASE_ARGS + ["--save-steps", ",".join(str(t) for t in t_all), "--out-dir", RUN]
    t0 = time.time()
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    elapsed = time.time() - t0
    if p.returncode != 0:
        sys.exit(p.stderr)
    got = taus_in(RUN)

    def same_states(ref_dir, taus):
        res = {}
        for t in taus:
            fn = f"state_tau_{t:06d}.tri2"
            a, b = os.path.join(ref_dir, "states", fn), os.path.join(RUN, "states", fn)
            if os.path.exists(a) and os.path.exists(b):
                res[fn] = sha256_file(a) == sha256_file(b)
        return res

    chk_orig = same_states(ORIG, t_orig)
    chk_1208 = same_states(LONG_1208, taus_in(LONG_1208)) if os.path.isdir(os.path.join(LONG_1208, "states")) else {}
    # 元の走行（500 歩）の trajectory は、今回の trajectory の先頭の同じ行数と一致するはず
    with open(os.path.join(ORIG, "trajectory.tsv"), "rb") as f:
        a = f.read()
    with open(os.path.join(RUN, "trajectory.tsv"), "rb") as f:
        b = f.read()
    traj_prefix_same = b[:len(a)] == a
    # 非零成分の数の推移（trajectory.tsv の nz の列）
    nz_changes = []
    with open(os.path.join(RUN, "trajectory.tsv"), "r") as f:
        head = f.readline().rstrip("\n").split("\t")
        c_tau, c_nz = head.index("tau"), head.index("nz")
        prev = None
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[c_nz] != prev:
                nz_changes.append([int(x[c_tau]), int(x[c_nz])])
                prev = x[c_nz]
    size = sum(os.path.getsize(os.path.join(RUN, "states", f)) for f in os.listdir(os.path.join(RUN, "states")))
    summary = {
        "engine": os.path.relpath(ENGINE, HERE), "engine_sha256": sha256_file(ENGINE),
        "engine_args": args[:-2] + ["--out-dir", os.path.relpath(RUN, HERE)],
        "elapsed_sec": round(elapsed, 2), "steps": STEPS,
        "taus_saved": got, "n_saved": len(got), "saved_equals_requested": got == t_all,
        "trajectory_first_500_steps_identical_to_original": traj_prefix_same,
        "original_states_identical": chk_orig, "n_original_states_compared": len(chk_orig),
        "n_original_states_identical": sum(chk_orig.values()),
        "run_20261208_states_identical": chk_1208, "n_run_20261208_states_compared": len(chk_1208),
        "n_run_20261208_states_identical": sum(chk_1208.values()),
        "nz_changes_tau_nz": nz_changes,
        "states_total_bytes": size,
    }
    with open(os.path.join(OUT, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1, ensure_ascii=False)
    keys = ("elapsed_sec", "n_saved", "saved_equals_requested", "trajectory_first_500_steps_identical_to_original",
            "n_original_states_compared", "n_original_states_identical", "n_run_20261208_states_compared",
            "n_run_20261208_states_identical", "nz_changes_tau_nz", "states_total_bytes")
    print(json.dumps({k: summary[k] for k in keys}, ensure_ascii=False))


if __name__ == "__main__":
    main()
