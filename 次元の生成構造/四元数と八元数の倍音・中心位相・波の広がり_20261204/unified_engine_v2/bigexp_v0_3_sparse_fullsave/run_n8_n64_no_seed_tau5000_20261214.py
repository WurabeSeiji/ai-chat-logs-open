#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8 と N = 64 を、種なしで τ = 5000 まで走らせる（2026-12-14）。

木原さんの指示（12/14）:
  「N=8, N=64 について、シード無しの場合も、同じく、τ=5000 まで走行。再現出来るように全て保存」

同じ日の種ありの 3 本（run_n8_n64_same_form_series_tau5000_20261214.py）と同じデータ取得条件で、種だけを外す:
  n8_no_seed  : N = 8 、初期値はエンジンの組み込みの表 O8（64 個）。種なし。
  n64_no_seed : N = 64、初期値はエンジンの組み込みの表 O8xO8（4,096 個）。種なし。
乱数なし・正規化なし・エンジンは変えない。

データ取得条件（N = 512 の τ = 5000 の走行、および種ありの 3 本と同じ）:
  エンジン bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine、512 ビット、10 スレッド、1 本で τ = 5000 まで。
  保存する歩は N = 512 の段 1（61 個）と段 2（29 個、τ = 400 は共通）を合わせた 89 個。軌跡は毎歩。

走行のあとの確認（このスクリプトの中で行う）:
  τ = 0 の状態が、同じ日の種ありの走行の τ = 0 の状態から種のマスを除いたものと一致するか
  （N = 8 は n8_form_of_n512_eps_1over640000、N = 64 は n64_form_of_n512_eps_1over640000 と比べる。
    マスの集合が「種ありの集合 − 種のマス」と同じで、共通のマスの値が厳密に等しいこと）。

エンジンが書く run_meta.json にこのマシンの絶対パスが入っていたら、リポジトリの位置を <repo>/ に置き換える。

使い方: python3 run_n8_n64_no_seed_tau5000_20261214.py
出力: runs/n8_n64_no_seed_tau5000_20261214/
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
OUT = HERE / "runs" / "n8_n64_no_seed_tau5000_20261214"
SEEDED = HERE / "runs" / "n8_n64_same_form_series_tau5000_20261214"
sys.path.insert(0, str(BASE))
from readout_inner_8x8x8_factor_tri_decomposition_20261214 import read_low_cells  # noqa: E402

PREC = 512
THREADS = 10
STEPS = 5000
SAVE1 = ([0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 85, 90, 95] + list(range(100, 201, 10))
         + [225, 250, 275, 300, 325, 350, 375, 400])
SAVE2 = [400] + list(range(450, 1001, 50)) + list(range(1250, 5001, 250))
SAVE = sorted(set(SAVE1) | set(SAVE2))

RUNS = [
    {"name": "n8_no_seed", "N": 8, "init": "O8", "form": "O8 table only, no seed",
     "seeded_ref": "n8_form_of_n512_eps_1over640000"},
    {"name": "n64_no_seed", "N": 64, "init": "O8xO8", "form": "O8 (x) O8 table only, no seed",
     "seeded_ref": "n64_form_of_n512_eps_1over640000"},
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


def check_tau0(d, r):
    """種ありの走行の τ = 0 から種のマスを除いたものと一致するか。値は m·2^e を整数どうしで厳密に比べる。"""
    ref_dir = SEEDED / r["seeded_ref"]
    seeds = {(s["i"], s["j"], s["k"]) for s in json.loads((ref_dir / "run_meta.json").read_text())["seeds"]}
    ref = read_low_cells(str(ref_dir / "states" / "state_tau_000000.tri2"), r["N"])
    got = read_low_cells(str(d / "states" / "state_tau_000000.tri2"), r["N"])
    want_cells = set(ref) - seeds

    def same(a, b):                         # m1·2^e1 == m2·2^e2
        (m1, e1), (m2, e2) = a, b
        lo = min(e1, e2)
        return m1 << (e1 - lo) == m2 << (e2 - lo)

    same_cells = set(got) == want_cells
    values_equal = same_cells and all(same(got[k], ref[k]) for k in got)
    return {"seeded_reference": r["seeded_ref"], "seed_cells_in_reference": len(seeds),
            "cells_in_reference_without_seeds": len(want_cells), "cells_in_tau0_state": len(got),
            "same_cell_set": same_cells, "values_exactly_equal": values_equal, "match": same_cells and values_equal}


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
           "prec": PREC, "threads": THREADS, "steps": STEPS, "save_steps": SAVE, "runs": []}
    note(f"start: engine sha256={res['engine_sha256']}, save steps={len(SAVE)}")
    for r in RUNS:
        d = OUT / r["name"]
        d.mkdir(parents=True, exist_ok=True)
        args = [str(ENGINE), "--init", r["init"], "--prec", str(PREC), "--steps", str(STEPS), "--threads", str(THREADS),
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
        item = {"name": r["name"], "N": r["N"], "form": r["form"], "init_builtin": r["init"], "n_seeds": 0,
                "elapsed_sec": el,
                "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
                "trajectory_rows": sum(1 for _ in open(d / "trajectory.tsv")) - 1,
                "run_meta_path_replaced": sanitize_meta(d),
                "tau0_vs_seeded_run_without_seed_cells": check_tau0(d, r)}
        note(f"{r['name']}: tau0 check: {item['tau0_vs_seeded_run_without_seed_cells']}")
        res["runs"].append(item)
        (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    note("all done")


if __name__ == "__main__":
    main()
