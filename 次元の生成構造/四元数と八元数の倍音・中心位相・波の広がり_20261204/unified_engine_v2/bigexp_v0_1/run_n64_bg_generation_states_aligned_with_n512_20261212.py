#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64 の背景を作った走行（I1：O8xO8 ＋ 種 (0,1,0) = 1/10000、512 bit、500 歩）をやり直し、
状態を保存する歩を N = 512 の背景を作った走行とそろえる（2026-12-12）。

木原さんの指示: 「やり直して、N = 64 で元々取得していたステップ ＋ N = 512 で取得していたステップで
取得していなかったものを取得する」。図化（アニメーション）の材料にするため。

  - 走行: 元の走行 runs/n64_control_bigexp_500/I1_prec512 と同じエンジン（tri_bigexp_mp_engine、無改変）、
          同じ引数（--init O8xO8 --seed 0,1,0,1/10000 --steps 500 --threads 10 --prec 512）。
          変えるのは保存する歩だけ。乱数なし、割り算・正規化の追加なし。
  - 保存する歩: 次の 2 つのフォルダにある状態ファイルの歩の和集合（フォルダから読む。手打ちしない）。
        元の N = 64   : runs/n64_control_bigexp_500/I1_prec512/states
        N = 512 の背景: ../bigexp_v0_2_sparse/runs/n512_uniform_thin_seed_tau400_20261210/run_p512/states
  - 照合: trajectory.tsv と、元の走行が保存していた状態ファイルを sha256 で比べる（全部一致するはず）。

出力: runs/n64_bg_generation_states_aligned_with_n512_20261212/
        I1_prec512/（エンジンの出力。states/ に状態ファイル）、summary.json、console.txt
使い方: python3 run_n64_bg_generation_states_aligned_with_n512_20261212.py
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
N512 = os.path.join(HERE, "..", "bigexp_v0_2_sparse", "runs", "n512_uniform_thin_seed_tau400_20261210", "run_p512")
OUT = os.path.join(HERE, "runs", "n64_bg_generation_states_aligned_with_n512_20261212")
RUN = os.path.join(OUT, "I1_prec512")
BASE_ARGS = ["--init", "O8xO8", "--seed", "0,1,0,1/10000", "--steps", "500", "--threads", "10", "--prec", "512"]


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
    t_512 = taus_in(N512)
    t_all = sorted(set(t_orig) | set(t_512))
    added = [t for t in t_all if t not in t_orig]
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
    check_states = {}
    for t in t_orig:
        fn = f"state_tau_{t:06d}.tri2"
        a, b = os.path.join(ORIG, "states", fn), os.path.join(RUN, "states", fn)
        check_states[fn] = os.path.exists(b) and sha256_file(a) == sha256_file(b)
    traj_same = sha256_file(os.path.join(ORIG, "trajectory.tsv")) == sha256_file(os.path.join(RUN, "trajectory.tsv"))
    size = sum(os.path.getsize(os.path.join(RUN, "states", f)) for f in os.listdir(os.path.join(RUN, "states")))
    summary = {
        "engine": os.path.relpath(ENGINE, HERE), "engine_sha256": sha256_file(ENGINE), "engine_args": args[:-2] + ["--out-dir", os.path.relpath(RUN, HERE)],
        "elapsed_sec": round(elapsed, 2),
        "taus_original_n64": t_orig, "taus_n512_background_run": t_512,
        "taus_saved": got, "taus_newly_added": added,
        "n_original": len(t_orig), "n_n512": len(t_512), "n_saved": len(got), "n_newly_added": len(added),
        "saved_equals_union": got == t_all,
        "trajectory_identical_to_original": traj_same,
        "original_states_identical": check_states,
        "n_original_states_identical": sum(check_states.values()),
        "states_total_bytes": size,
    }
    with open(os.path.join(OUT, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1, ensure_ascii=False)
    print(json.dumps({k: summary[k] for k in ("elapsed_sec", "n_original", "n_n512", "n_saved", "n_newly_added",
                                              "saved_equals_union", "trajectory_identical_to_original",
                                              "n_original_states_identical", "states_total_bytes")}, ensure_ascii=False))
    print("newly added taus:", added)


if __name__ == "__main__":
    main()
