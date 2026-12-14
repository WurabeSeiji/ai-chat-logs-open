#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8 と N = 64 の種なしを、精度を変えて τ = 5000 まで走らせる（2026-12-14）。

目的（同じ日の読出し readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214.py の続き）:
  種なしの N = 64（O8xO8 の表だけ、512 ビット）が τ = 1733〜1782 で 1 個のマスに落ち、
  種なしの N = 8（O8 の表だけ）は τ = 5000 まで動かなかった。種が無いので、落ちるきっかけは丸めしかないはず。
  それを確かめるため、同じ初期値を 256 ビットと 1024 ビットで走らせ、落ちる歩が精度で動くかを見る。
  木原さんの指示（12/14）:「確認してください」。

走行（512 ビットの走行 run_n8_n64_no_seed_tau5000_20261214.py と、精度以外は同じ条件）:
  n8_no_seed_prec256 / n8_no_seed_prec1024   : N = 8 、エンジンの組み込みの表 O8。種なし。
  n64_no_seed_prec256 / n64_no_seed_prec1024 : N = 64、エンジンの組み込みの表 O8xO8。種なし。
  エンジン bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine、10 スレッド、1 本で τ = 5000 まで。
  保存する歩は N = 512 の走行と同じ 89 個。軌跡は毎歩。乱数なし・正規化なし・エンジンは変えない。

エンジンが書く run_meta.json にこのマシンの絶対パスが入っていたら、リポジトリの位置を <repo>/ に置き換える。

使い方: python3 run_n8_n64_no_seed_precision_check_tau5000_20261214.py
出力: runs/n8_n64_no_seed_precision_check_tau5000_20261214/
  <走行名>/（エンジンの出力。states/ は Git に入れない）、progress.txt、summary.json
"""
import hashlib
import json
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
BASE = HERE.parent.parent
REPO = BASE.parent.parent
ENGINE = HERE / "tri_bigexp_sparse_fullsave_engine"
OUT = HERE / "runs" / "n8_n64_no_seed_precision_check_tau5000_20261214"

THREADS = 10
STEPS = 5000
SAVE1 = ([0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 85, 90, 95] + list(range(100, 201, 10))
         + [225, 250, 275, 300, 325, 350, 375, 400])
SAVE2 = [400] + list(range(450, 1001, 50)) + list(range(1250, 5001, 250))
SAVE = sorted(set(SAVE1) | set(SAVE2))

RUNS = [
    {"name": "n8_no_seed_prec256", "N": 8, "init": "O8", "prec": 256},
    {"name": "n8_no_seed_prec1024", "N": 8, "init": "O8", "prec": 1024},
    {"name": "n64_no_seed_prec256", "N": 64, "init": "O8xO8", "prec": 256},
    {"name": "n64_no_seed_prec1024", "N": 64, "init": "O8xO8", "prec": 1024},
]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def sanitize_meta(d):
    p = d / "run_meta.json"
    s = p.read_text(encoding="utf-8")
    t = s.replace(str(REPO) + "/", "<repo>/")
    if t != s:
        p.write_text(t, encoding="utf-8")
    return t != s


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": sha256(ENGINE),
           "threads": THREADS, "steps": STEPS, "save_steps": SAVE, "runs": []}
    note(f"start: engine sha256={res['engine_sha256']}, save steps={len(SAVE)}")
    for r in RUNS:
        d = OUT / r["name"]
        d.mkdir(parents=True, exist_ok=True)
        args = [str(ENGINE), "--init", r["init"], "--prec", str(r["prec"]), "--steps", str(STEPS), "--threads", str(THREADS),
                "--save-steps", ",".join(map(str, SAVE)), "--out-dir", str(d)]
        (d / "run_args.json").write_text(json.dumps([a.replace(str(HERE.parent), "<unified_engine_v2>") for a in args],
                                                    ensure_ascii=False, indent=1), encoding="utf-8")
        t0 = time.time()
        with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
            rc = subprocess.run(args, stdout=so, stderr=se).returncode
        el = round(time.time() - t0, 1)
        note(f"{r['name']}: rc={rc} elapsed={el}s")
        if rc != 0:
            raise SystemExit(f"engine failed for {r['name']}")
        item = {"name": r["name"], "N": r["N"], "init_builtin": r["init"], "n_seeds": 0, "prec": r["prec"],
                "elapsed_sec": el,
                "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
                "trajectory_rows": sum(1 for _ in open(d / "trajectory.tsv")) - 1,
                "run_meta_path_replaced": sanitize_meta(d)}
        res["runs"].append(item)
        (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    note("all done")


if __name__ == "__main__":
    main()
