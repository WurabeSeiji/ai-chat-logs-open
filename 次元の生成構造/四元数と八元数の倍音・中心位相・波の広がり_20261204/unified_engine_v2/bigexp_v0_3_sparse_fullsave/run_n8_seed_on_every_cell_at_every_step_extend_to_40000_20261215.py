#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：全部のマスに毎歩同じ種を足し続ける走行を、s = 5000 から s = 40000 まで延ばす。2026-12-15

木原さんの指示（12/15）: 「N なら走行 τ をさらに延長できますよね？ τ 40000 程度まで走行させてみてはどうですか？」
もとの走行: run_n8_seed_on_every_cell_at_every_step_20261215.py の 9 本（出発点 3 × ε 3）。
続け方: もとの走行が s = 5000 で保存した「種を足す前の状態」を読み込み、同じ 1 歩（全 512 マスに ε·2^E を足す → Tri 1 回）を
  さらに 35000 回。もとの走行の関数 run() をそのまま使う（手順・エンジン・精度 512 ビット・10 スレッドは同じ）。
  1 歩ずつ起動し直す方法が連続走行と一致することは、もとの走行の対照で確かめてある（5000/5000 歩一致）。
  s は種を足し始めてからの歩数。出発点が τ = 5000 の状態の走行では τ = s + 5000。
保存する状態: 種を足す前の状態を 500 歩ごと（s = 5000, 5500, …, 40000）。毎歩の量は per_step.tsv。
  per_step.tsv の最初の行（s = 5000）は種を足したあとの量だけ。種を足す前の量はもとの走行の最後の行にある。

使い方: python3 run_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.py <出発点>
  出発点 = tau0_table | tau5000_bg_seed1 | tau5000_bg_seed2 （3 つを別々のプロセスで同時に走らせてよい）
出力: runs/n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215/<走行名>/、progress.txt、summary_<出発点>.json
"""
import json
import sys

sys.dont_write_bytecode = True
import run_n8_seed_on_every_cell_at_every_step_20261215 as M  # noqa: E402

A = M.A
PREV = M.OUT
S_FROM = 5000
S_TO = 40000
OUT = A.HERE / "runs" / "n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215"


def main():
    sn = sys.argv[1]
    _, tau_origin = M.STARTS[sn]
    M.OUT = OUT
    A.OUT = OUT
    A.STEPS = S_TO - S_FROM
    M.SAVE_REL = list(range(0, S_TO - S_FROM + 1, 500))
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"engine": "bigexp_v0_3_sparse_fullsave/tri_bigexp_sparse_fullsave_engine", "engine_sha256": A.sha256(A.ENGINE),
           "prec": A.PREC, "threads": A.THREADS, "s_from": S_FROM, "s_to": S_TO, "start": sn, "runs": []}
    A.note(f"start {sn}: engine sha256={res['engine_sha256']}")
    for en, eps in M.EPS.items():
        name = f"{sn}__all512_every_step__eps_{en}"
        src = PREV / name / "states" / f"state_tau_{tau_origin + S_FROM:06d}.tri2"
        M.run(name, src, tau_origin + S_FROM, eps, res)
        (OUT / f"summary_{sn}.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    A.note(f"{sn}: all done: {len(res['runs'])} runs")


if __name__ == "__main__":
    main()
