#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""対照：エンジン v0_4 の「毎歩 −ε」の経路が、v0_3 を 1 歩ずつ起動し直した走行と一致するか。N = 8、512 ビット、40000 歩。2026-12-17

経緯: 12/15 の照合（check_n8_v0_4_vs_v0_3_stepwise_runs_20261215.py）は ＋ε と交互の 18 本と引数なし 1 本で行い、
  −ε の 9 本は照合していなかった（論文『毎歩シード』2.7 節・11 節に未実施と書いた）。XSci の AI 査読（12/17）もこの点を指摘した。
方法: 12/15 の照合スクリプトの関数をそのまま使い、符号を minus だけにして、出力先を別のフォルダにする
  （12/15 の summary.json・summary.txt を上書きしないため）。比べる量と判定は 12/15 と同じ
  （毎歩の k_tri・E_bitlen・nz・norm_log2 の文字列の一致、保存した状態ファイルのバイト単位の一致）。
比べる相手: ../bigexp_v0_3_sparse_fullsave/runs/n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215 の minus の 9 本。
使い方: python3 check_n8_v0_4_vs_v0_3_stepwise_runs_minus_sign_20261217.py [歩数=40000] [同時に走らせる数=5]
出力: runs/check_n8_v0_4_vs_v0_3_stepwise_runs_minus_sign_20261217/（progress.txt、summary.json、summary.txt、走行ごとのフォルダ）
"""
import sys

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C

C.OUT = C.HERE / "runs" / "check_n8_v0_4_vs_v0_3_stepwise_runs_minus_sign_20261217"
if __name__ == "__main__":
    steps = sys.argv[1] if len(sys.argv) > 1 else "40000"
    workers = sys.argv[2] if len(sys.argv) > 2 else "5"
    sys.argv = [sys.argv[0], steps, workers, "minus"]
    C.main()
