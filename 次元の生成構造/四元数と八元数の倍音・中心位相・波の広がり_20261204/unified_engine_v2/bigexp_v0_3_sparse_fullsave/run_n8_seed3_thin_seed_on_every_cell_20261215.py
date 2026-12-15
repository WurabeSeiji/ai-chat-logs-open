#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：種 3 ＝ 8×8×8 の全マスにごく薄い種を入れる。τ = 0 の表に入れる場合と、τ = 5000 の状態に入れる場合。2026-12-15

木原さんの問い（12/15）: 「種３という可能性があるのでは、8x8x8 の区画すべてに、ごく薄く種を入れるとどうなるんですかね？」
N = 8 では種 1 と種 2 はどちらも (0,1,0) の 1 か所で、違いは大きさだけだった。ここでは場所の取り方を変える。

種 3 の取り方（ここで決めたもの。乱数は使わない。値はどのマスも同じ、符号は ＋）:
  all512  : 512 マス全部に同じ値 ε を足す（表のマス 64 個は ±1 + ε、表に無いマス 448 個は ε）。
  empty448: 表に無い 448 マスだけに同じ値 ε を足す（表の 64 個はそのまま。τ = 0 の走行だけ）。
A. τ = 0 の表（エンジンの組み込みの O8）に入れて 5000 歩:  形 2 × ε 3（1/10000, 1/640000, 1/40960000）= 6 本
B. τ = 5000 の状態に入れてさらに 5000 歩:  背景 3（12/14 の N = 8 種なし・種 1・種 2）× 比 4 = 12 本。形は all512。
   値 = 比 × （いちばん大きいマスの絶対値）、比 = 1/640000, 1/10000, 1/100, 1。
   申告: 種の値を作るときに背景の値との掛け算を 1 回入れる（状態は割らない・正規化しない）。
エンジンへの渡し方: --seed i,j,k,値 を 512 個（または 448 個）。エンジン・Tri は変えない。
データ取得条件は 12/14 と同じ（512 ビット、10 スレッド、5000 歩、保存 89 歩、軌跡は毎歩）。

使い方: python3 run_n8_seed3_thin_seed_on_every_cell_20261215.py
出力: runs/n8_seed3_thin_seed_on_every_cell_20261215/<走行名>/（states/ は Git に入れない）、progress.txt、summary.json
"""
import json
import subprocess
import sys
import time
from fractions import Fraction

sys.dont_write_bytecode = True
import run_n8_add_seed_again_at_tau5000_all_combinations_20261215 as A  # noqa: E402
sys.path.insert(0, str(A.BASE))
from readout_inner_8x8x8_factor_tri_decomposition_20261214 import read_low_cells  # noqa: E402

OUT = A.HERE / "runs" / "n8_seed3_thin_seed_on_every_cell_20261215"
A.OUT = OUT
SAVE0 = sorted(set(A.SAVE1) | set(A.SAVE2))
EPS0 = {"1over10000": Fraction(1, 10000), "1over640000": Fraction(1, 640000), "1over40960000": Fraction(1, 40960000)}
RATIOS = {"1over640000": Fraction(1, 640000), "1over10000": Fraction(1, 10000), "1over100": Fraction(1, 100), "1": Fraction(1)}
ALL = [(i, j, k) for i in range(8) for j in range(8) for k in range(8)]


def run(name, init_args, cells, val, save, meta, res):
    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    vs = f"{val.numerator}/{val.denominator}"
    args = [str(A.ENGINE)] + init_args
    for (i, j, k) in cells:
        args += ["--seed", f"{i},{j},{k},{vs}"]
    args += ["--prec", str(A.PREC), "--steps", str(A.STEPS), "--threads", str(A.THREADS),
             "--save-steps", ",".join(map(str, save)), "--out-dir", str(d)]
    (d / "run_args.json").write_text(json.dumps([a.replace(str(A.HERE.parent), "<unified_engine_v2>") for a in args],
                                                ensure_ascii=False), encoding="utf-8")
    t0 = time.time()
    with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
        rc = subprocess.run(args, stdout=so, stderr=se).returncode
    el = round(time.time() - t0, 1)
    if rc != 0:
        A.note(f"{name}: rc={rc}")
        raise SystemExit(f"engine failed for {name}")
    meta.update({"name": name, "seed_cells": len(cells), "seed_value_rational": vs, "seed_value_float": float(val),
                 "elapsed_sec": el, "states_saved": len(list((d / "states").glob("state_tau_*.tri2"))),
                 "trajectory_rows": sum(1 for _ in open(d / "trajectory.tsv")) - 1,
                 "run_meta_path_replaced": A.sanitize_meta(d)})
    res["runs"].append(meta)
    A.note(f"{name}: rc=0 elapsed={el}s seeds={len(cells)}")
    (OUT / "summary.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": A.sha256(A.ENGINE),
           "prec": A.PREC, "threads": A.THREADS, "steps": A.STEPS, "runs": []}
    A.note(f"start: engine sha256={res['engine_sha256']}")
    # 表のマス（τ = 0 の種なしの状態から読む）
    table = set(read_low_cells(str(A.BACKGROUNDS["noseed"] / "states" / "state_tau_000000.tri2"), 8))
    assert len(table) == 64
    empty = [c for c in ALL if c not in table]
    for form, cells in (("all512", ALL), ("empty448", empty)):
        for en, eps in EPS0.items():
            run(f"tau0__{form}__eps_{en}", ["--init", "O8"], cells, eps, SAVE0,
                {"start": "tau0 table", "form": form, "eps": en}, res)
    for bg in ("noseed", "seed1", "seed2"):
        src = A.BACKGROUNDS[bg] / "states" / f"state_tau_{A.TAU0:06d}.tri2"
        sc = A.background_scales(src)
        for rn, ratio in RATIOS.items():
            run(f"tau5000_bg_{bg}__all512__ratio_{rn}", ["--init-file", str(src)], ALL, ratio * sc["largest_abs"], A.SAVE,
                {"start": f"tau5000 state of {bg}", "form": "all512", "ratio_to_largest_cell": rn,
                 "background_sha256": A.sha256(src)}, res)
    A.note(f"all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
