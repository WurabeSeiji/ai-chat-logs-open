#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 2 つ（同じ 2 つの位置、板 0..3 と 4..7、強さ同じ）の、位相の差が 0 の場合。正規化なし、乱れ 2^-14、6,000 歩、12,288 ビット。2026-12-23
run_3_controls_…py の two_pairs との違いは 1 点だけ：2 つ目の粒の位相も 3/5 + 4/5 R にする（差 14.25° → 0）。乱れ・精度・歩数・保存する歩・確認は同じプログラムをそのまま使う。
走らせる前の予想: 粒の外の値の倍率は 1/cos(位相の差) = 1 なので、外の割合は育ち続けず、2 つとも位相が動き続ける。250 歩ほどで止まれば、この読みは足りない。
注意: 位相が同じなら、2 つの粒の板の組を回す（板 p と p+4 の和と差をとる）と、強さ √2 倍の粒 1 つと同じ状態になる。粒 1 つの走行と違うのは、乱れの入り方だけである。
出力: runs/one_pair_3_controls_6000_steps_20261223/none__two_pairs_same_phase/、init_two_pairs_same_phase.tri2、summary.tsv（1 行増える）
"""
import importlib
R3 = importlib.import_module("run_3_controls_of_the_one_pair_phase_zero_all_units_one_two_pairs_on_other_plates_none_2p14_6000_steps_12288_bit_20261223")
R3.CASES["two_pairs_same_phase"] = [((0, 1, 2, 3), R3.A), ((0, 1, 2, 3), R3.A)]

if __name__ == "__main__":
    R3.main()
