#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ、塊の中と外の両方に乱れ 2^-12 と 2^-11。正規化なし、6,000 歩、12,288 ビット。2026-12-24
run_2_one_pair_none_disturbance_inside_and_outside_2p14_2p10_…py との違いは乱れの強さだけ（式・粒・精度・歩数・保存する歩・確認は同じプログラムをそのまま使う）。
問い: 2^-10 は 5,640 歩までに壊れ、2^-14 は 6,000 歩まで残った。間の強さではどうなるか。戻れる山の高さはどこまでか。
走らせる前の予想（2 次のゆっくりした式から）: 山の時期は乱れの強さに反比例する。最初の大きい山は、2^-14 で 5,240 歩なので、2^-12 で約 1,310 歩、2^-11 で約 655 歩。
外の席の初期値の確認には、同じ強さで外だけに乱れを入れた初期値を run_6_…py の式で作って使う（走らせない）。
出力: runs/one_pair_inside_and_outside_2p12_2p11_6000_steps_20261224/
"""
import importlib
import mpmath as mp
R = importlib.import_module("run_2_one_pair_none_disturbance_inside_and_outside_2p14_2p10_6000_steps_12288_bit_20261224")
R.DIST = {"2p12": -12, "2p11": -11}; R.OUT = R.H / "runs/one_pair_inside_and_outside_2p12_2p11_6000_steps_20261224"; R.PAST = R.OUT / "init_outside_only_for_the_check"

if __name__ == "__main__":
    R.PAST.mkdir(parents=True, exist_ok=True); R.R6.OUT, R.R6.PREC = R.PAST, R.PREC; mp.mp.prec = R.PREC + 128
    for nm, e in R.DIST.items():
        R.R6.init(nm, e)
    R.main()
