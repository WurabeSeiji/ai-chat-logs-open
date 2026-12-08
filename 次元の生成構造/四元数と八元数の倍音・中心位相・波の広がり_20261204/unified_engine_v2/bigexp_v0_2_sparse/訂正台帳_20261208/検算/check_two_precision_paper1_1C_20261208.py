#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""論文 1 の 7.6 節（系列 1C 基準条件の「背景の 2 辺の比の極小 τ = 274」）について、256 ビットと 512 ビットの走行が
どの歩まで一致しているかを、保存済みの走行記録と状態で確かめる（2026-12-08、訂正台帳の検算 3）。

方法は check_two_precision_part9_part10_20261208.py と同じ（走行記録の norm_log2 の差、保存状態を自分の最大で割った比べ）。
対象（読むだけ）：bigexp_v0_1/runs/paper1_s3_precision_v2/series_1C_asym_matrix/
  amp_base_2to1_p90_check_p256 と amp_base_2to1_p90_1step_p512（τ = 0〜400、論文 1 の表 7-2「基準」）
  amp_base_2to1_p90_long4000_p256 と amp_base_2to1_p90_long4000_p512（τ = 0〜4000）
  比べのために phi_60deg_long4000、amp_strong_2to1_p90_long4000、amp_weak_2to1_p90_long4000 も見る。
背景の 2 辺の比 bg_011_over_022 そのものは 256 ビットの走行では各歩の値が保存されていないので、ここでは比べられない。
出力：check_two_precision_paper1_1C_20261208_output.txt、check_two_precision_paper1_1C_20261208.json
"""
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check_two_precision_part9_part10_20261208 import traj_compare, state_compare, show  # noqa: E402

S1C = HERE.parents[2] / "bigexp_v0_1" / "runs" / "paper1_s3_precision_v2" / "series_1C_asym_matrix"


def main():
    res = {}
    pairs = [
        ("基準 τ≤400", "amp_base_2to1_p90_check_p256", "amp_base_2to1_p90_1step_p512"),
        ("基準 τ≤4000", "amp_base_2to1_p90_long4000_p256", "amp_base_2to1_p90_long4000_p512"),
        ("φ0=60° τ≤4000", "phi_60deg_long4000_p256", "phi_60deg_long4000_p512"),
        ("強い振幅 τ≤4000", "amp_strong_2to1_p90_long4000_p256", "amp_strong_2to1_p90_long4000_p512"),
        ("弱い振幅 τ≤4000", "amp_weak_2to1_p90_long4000_p256", "amp_weak_2to1_p90_long4000_p512"),
    ]
    print("■ 論文 1 系列 1C（H ＋ 非対称な虚部の追加状態）：256 と 512 ビットの一致の範囲")
    for label, a, b in pairs:
        da, db = S1C / a, S1C / b
        tr, sc = traj_compare(da, db), state_compare(da, db)
        show(label, tr, sc)
        res[label] = {"dirs": [a, b], "traj": tr, "states": sc}
    out = HERE / "check_two_precision_paper1_1C_20261208.json"
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print()
    print("保存：", out.name)


if __name__ == "__main__":
    main()
