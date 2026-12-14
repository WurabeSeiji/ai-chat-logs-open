#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8 と N = 64 を、N = 512・N = 64 の既存の走行と同じ形の種で τ = 5000 まで走らせる（2026-12-14）。

木原さんの指示（12/14）:
  「N=64 を N=512 とおなじ形にした走行と、N=8 を N=64 とおなじ形と N=512 とおなじ形にした走行を、
    τ=5000 まで、他と同じデータ取得条件で実行して、保存」

既存の 2 本は種の入り方が違う:
  N = 512（12/12〜14）: O8 (x) O8 (x) (O8 + eps*E(0,1,0))、eps = 1/640000。8×8×8 の区画ごとに種 1 個（4,096 個、均一）。
  N = 64 （12/12）    : O8 (x) O8 に、種を (0,1,0) の 1 か所だけ、1/10000。
このため、N = 64 と N = 512 の違いが「N の違い」なのか「種の入り方の違い」なのかを分けられない。
ここで走らせる 3 本:
  A  n64_form_of_n512_eps_1over640000 : N = 64、O8 (x) (O8 + eps*E(0,1,0))、eps = 1/640000。
       外側の表 O8(A,B,C) が 0 でない 64 区画すべてに、(8A+0, 8B+1, 8C+0) へ O8(A,B,C)*eps（種 64 個）。
       12/10 の run_n64_uniform_thin_seed_20261210.py と同じ組み方（そちらは τ = 500 まで、エンジン v0_2）。
  B  n8_form_of_n512_eps_1over640000  : N = 8、O8 + eps*E(0,1,0)、eps = 1/640000（種 1 個）。
       N = 512 の内側の因子そのもの。
  C  n8_form_of_n64_eps_1over10000    : N = 8、O8 に種を (0,1,0) の 1 か所、1/10000。N = 64 の既存の走行と同じ入れ方。
初期値はエンジンの組み込みの表（--init）と有理数の種（--seed）で厳密に置く。乱数なし・正規化なし・エンジンは変えない。

データ取得条件（N = 512 の τ = 5000 の走行と同じ）:
  エンジン bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine、512 ビット、10 スレッド。
  保存する歩は N = 512 の段 1（61 個）と段 2（29 個、τ = 400 は共通）を合わせた 89 個。軌跡は毎歩。
  N = 512 は段 1（τ = 0→400）と段 2（τ = 400→5000）に分けて走らせたが、この版のエンジンは再開が通しの走行と
  ビット単位で一致する（verify_resume_exact_n64_tau5000_20261212.py）ので、ここでは 1 本で τ = 5000 まで走らせる。

走行のあとの確認（このスクリプトの中で行う）:
  (1) A の τ = 0 の状態が、N = 512 の初期値ファイルの i, j, k < 64 の部分と一致するか。
  (2) B の τ = 0 の状態が、N = 512 の初期値ファイルの i, j, k < 8 の部分と一致するか。
  一致は「512 ビットに丸めた値どうしの相対差が 2^-500 未満、マスの集合が同じ」で判定する。

エンジンが書く run_meta.json にこのマシンの絶対パスが入っていたら、リポジトリの位置を <repo>/ に置き換える
（公開するリポジトリにホームのパスを入れないため。12/14 の N = 512 の記録と同じ扱い）。

使い方: python3 run_n8_n64_same_form_series_tau5000_20261214.py
出力: runs/n8_n64_same_form_series_tau5000_20261214/
  <走行名>/（エンジンの出力。states/ は Git に入れない）、progress.txt、summary.json
"""
import hashlib
import json
import pathlib
import subprocess
import sys
import time
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
BASE = HERE.parent.parent                       # 四元数と八元数の…_20261204
REPO = BASE.parent.parent
ENGINE = HERE / "tri_bigexp_sparse_fullsave_engine"
OUT = HERE / "runs" / "n8_n64_same_form_series_tau5000_20261214"
N512_INIT = HERE.parent / "bigexp_v0_2_sparse" / "runs" / "n512_uniform_thin_seed_tau400_20261210" / "init_uniform_seed.tri2"
sys.path.insert(0, str(BASE.parent / "三次元正方配列の積と自己無撞着_20261127"))
sys.path.insert(0, str(BASE))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
from readout_inner_8x8x8_factor_tri_decomposition_20261214 import read_low_cells  # noqa: E402

PREC = 512
THREADS = 10
STEPS = 5000
SAVE1 = ([0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 85, 90, 95] + list(range(100, 201, 10))
         + [225, 250, 275, 300, 325, 350, 375, 400])
SAVE2 = [400] + list(range(450, 1001, 50)) + list(range(1250, 5001, 250))
SAVE = sorted(set(SAVE1) | set(SAVE2))


def seeds_uniform_n64(den):
    """O8 (x) (O8 + eps*E(0,1,0)) の種。外側の表が 0 でない区画ごとに 1 個、外側の符号つき。"""
    O8 = make_mult_table(8)
    out = []
    for A in range(8):
        for B in range(8):
            for C in range(8):
                s = O8[A][B][C]
                if s == 0:
                    continue
                out.append(f"{8 * A},{8 * B + 1},{8 * C},{'1' if s > 0 else '-1'}/{den}")
    return out


RUNS = [
    {"name": "n64_form_of_n512_eps_1over640000", "N": 64, "init": "O8xO8", "seeds": seeds_uniform_n64(640000),
     "form": "O8 (x) (O8 + eps*E(0,1,0)), eps = 1/640000, one seed in each of the 64 nonzero outer pieces",
     "check_against_n512_init_below": 64},
    {"name": "n8_form_of_n512_eps_1over640000", "N": 8, "init": "O8", "seeds": ["0,1,0,1/640000"],
     "form": "O8 + eps*E(0,1,0), eps = 1/640000 (the inner factor of the N = 512 run)",
     "check_against_n512_init_below": 8},
    {"name": "n8_form_of_n64_eps_1over10000", "N": 8, "init": "O8", "seeds": ["0,1,0,1/10000"],
     "form": "O8 plus one seed at (0,1,0) of 1/10000 (same placement and size as the N = 64 run of 2026-12-12)",
     "check_against_n512_init_below": None},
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


def n512_init_low(lim):
    """N = 512 の初期値ファイル（DEC 形式、有理数）の i, j, k < lim の部分。ファイルは i の昇順。"""
    got = {}
    with open(N512_INIT, encoding="ascii") as f:
        for line in f:
            if not line[0].isdigit():
                continue
            i, j, k, v = line.split()
            if int(i) >= lim:
                break
            if int(j) < lim and int(k) < lim:
                got[(int(i), int(j), int(k))] = Fraction(v)
    return got


def check_tau0(d, lim):
    want = n512_init_low(lim)
    got = {key: Fraction(m) * Fraction(2) ** e for key, (m, e) in
           read_low_cells(str(d / "states" / "state_tau_000000.tri2"), lim).items()}
    same_cells = set(want) == set(got)
    worst = max((abs(got[key] - want[key]) / abs(want[key]) for key in want if key in got), default=None)
    ok = same_cells and worst is not None and worst < Fraction(1, 2 ** 500)
    return {"cells_in_n512_init_part": len(want), "cells_in_tau0_state": len(got), "same_cell_set": same_cells,
            "max_relative_difference_below_2^-500": bool(worst is not None and worst < Fraction(1, 2 ** 500)),
            "match": ok}


def sanitize_meta(d):
    p = d / "run_meta.json"
    if not p.exists():
        return False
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
        args = [str(ENGINE), "--init", r["init"]]
        for s in r["seeds"]:
            args += ["--seed", s]
        args += ["--prec", str(PREC), "--steps", str(STEPS), "--threads", str(THREADS),
                 "--save-steps", ",".join(map(str, SAVE)), "--out-dir", str(d)]
        (d / "run_args.json").write_text(json.dumps([a.replace(str(HERE.parent), "<unified_engine_v2>") for a in args],
                                                    ensure_ascii=False, indent=1), encoding="utf-8")
        t0 = time.time()
        with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
            rc = subprocess.run(args, stdout=so, stderr=se).returncode
        el = round(time.time() - t0, 1)
        note(f"{r['name']}: rc={rc} elapsed={el}s seeds={len(r['seeds'])}")
        if rc != 0:
            raise SystemExit(f"engine failed for {r['name']}")
        n_states = len(list((d / "states").glob("state_tau_*.tri2")))
        n_traj = sum(1 for _ in open(d / "trajectory.tsv")) - 1
        item = {"name": r["name"], "N": r["N"], "form": r["form"], "init_builtin": r["init"], "n_seeds": len(r["seeds"]),
                "elapsed_sec": el, "states_saved": n_states, "trajectory_rows": n_traj,
                "run_meta_path_replaced": sanitize_meta(d)}
        if r["check_against_n512_init_below"]:
            item["tau0_vs_n512_init"] = check_tau0(d, r["check_against_n512_init_below"])
            note(f"{r['name']}: tau0 vs N=512 init (i,j,k<{r['check_against_n512_init_below']}): {item['tau0_vs_n512_init']}")
        res["runs"].append(item)
        (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    note("all done")


if __name__ == "__main__":
    main()
