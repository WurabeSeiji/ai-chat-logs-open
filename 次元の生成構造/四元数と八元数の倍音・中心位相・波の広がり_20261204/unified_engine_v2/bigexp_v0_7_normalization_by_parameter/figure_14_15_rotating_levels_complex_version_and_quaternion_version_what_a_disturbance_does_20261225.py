#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""図 14・15：乱れを入れたときに何が起きるか。複素数版（回転の段 1〜4 つ）と四元数版（向きを 3 つに配る）。2026-12-25
もとのデータ（走行の読出し、第 2 版。このプログラムは読むだけで、計算はしない）:
  図 14  runs/packed_rotating_levels_20261225/<RA|RA2|RA3|RA4>__n32__c14__1024bit/readout.tsv の列 log2_share_outside_the_product
  図 15  runs/quaternion_level_20261225/<HE|HS|HL>__n16__<none|c14>__1024bit/readout.tsv の列 x1（最大の固有値の割合）と log2_off_left_multiplication
出力: figures/figure_14_complex_version_share_outside_the_product_of_levels_20261225.png、figures/figure_15_quaternion_version_largest_share_and_left_multiplication_form_20261225.png（英語は _en）
      図に使った数値は runs/…/tables/figure_14_lines.tsv、runs/quaternion_level_20261225/tables/figure_15_lines.tsv
"""
import csv, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parent; RP = H / "runs" / "packed_rotating_levels_20261225"; RQ = H / "runs" / "quaternion_level_20261225"; FIG = H / "figures"
INK, SUB, GRID = "#222222", "#666666", "#e8e8e8"; COL = {"1": "#0072B2", "2": "#E69F00", "3": "#009E73", "4": "#D55E00", "HE": "#0072B2", "HS": "#D55E00", "HL": "#009E73"}


def col(path, name):
    R = list(csv.DictReader(open(path), delimiter="\t")); return [int(r["tau"]) for r in R], [float("nan") if r[name] in ("none", "-inf") else float(r[name]) for r in R]


def style(x, en):
    x.grid(color=GRID, lw=.7); x.tick_params(labelsize=9, colors=SUB); [x.spines[z].set_visible(False) for z in ("top", "right")]; [x.spines[z].set_color("#bbbbbb") for z in ("left", "bottom")]; x.set_xlabel("step" if en else "歩数", fontsize=10, color=SUB)


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True); plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; (RP / "tables").mkdir(exist_ok=True); (RQ / "tables").mkdir(exist_ok=True)
    A = {k: col(RP / f"{'RA' if k == '1' else 'RA' + k}__n32__c14__1024bit" / "readout.tsv", "log2_share_outside_the_product") for k in "1234"}
    (RP / "tables" / "figure_14_lines.tsv").write_text("rotating_levels\ttau\tlog2_share_outside_the_product\n" + "\n".join(f"{k}\t{t}\t{v:.6g}" for k in "1234" for t, v in zip(*A[k])) + "\n")
    B = {(s, d): (col(RQ / f"{s}__n16__{d}__1024bit" / "readout.tsv", "x1"), col(RQ / f"{s}__n16__{d}__1024bit" / "readout.tsv", "log2_off_left_multiplication")) for s in ("HE", "HS", "HL") for d in ("none", "c14")}
    (RQ / "tables" / "figure_15_lines.tsv").write_text("state\tdisturbance\ttau\tx1\tlog2_off_left_multiplication\n" + "\n".join(f"{s}\t{d}\t{t}\t{a:.8g}\t{b:.6g}" for (s, d), ((T, X), (_, O)) in B.items() for t, a, b in zip(T, X, O)) + "\n")
    for en in (False, True):
        fig, x = plt.subplots(figsize=(9, 4.8))
        for k in "1234":
            T, V = A[k]; x.plot(T, V, color=COL[k], lw=2, label=(f"{k} rotating level" + ("s" if k != "1" else "")) if en else f"回転の段 {k} つ"); x.annotate({"1": "1", "2": "2", "3": "3", "4": "4"}[k], (T[-1], V[-1]), xytext=(6, {"1": 0, "2": -9, "3": 0, "4": 7}[k]), textcoords="offset points", fontsize=10, color=INK, va="center")
        style(x, en); x.set_xlim(0, 240); x.set_ylim(-50, 3); x.set_ylabel("log2 of the share outside the product of levels" if en else "段の掛け算の外の割合（log2）", fontsize=10, color=SUB); x.legend(frameon=False, fontsize=9.5, loc="center right")
        x.set_title("Complex-number version, N = 32, disturbance 2⁻¹⁴: one rotating level keeps the form, two or more lose it in 15–17 steps" if en else "複素数版（N = 32、乱れ 2⁻¹⁴）：回転の段 1 つは形を保ち、2 つ以上は 15〜17 歩で保てなくなる", loc="left", fontsize=11.5, color=INK)
        x.text(238, -3.5, "0.5, 0.75, 0.887" if en else "0.5、0.75、0.887", fontsize=9, color=SUB, ha="right"); fig.tight_layout(); fig.savefig(FIG / f"figure_14_complex_version_share_outside_the_product_of_levels_20261225{'_en' if en else ''}.png", dpi=160); plt.close(fig)
        fig, (u, v) = plt.subplots(2, 1, figsize=(9, 7.6)); nm = {"HE": "no offset" if en else "ずらしなし", "HS": "small offset" if en else "小さいずらし", "HL": "large offset" if en else "大きいずらし"}
        for s in ("HE", "HS", "HL"):
            for d in ("none", "c14"):
                (T, X), (_, O) = B[(s, d)]; ls = "-" if d == "c14" else (0, (2, 2)); lab = f"{nm[s]}, " + (("disturbed" if d == "c14" else "not disturbed") if en else ("乱れあり" if d == "c14" else "乱れなし"))
                u.plot(T, X, color=COL[s], lw=2 if d == "c14" else 1.4, ls=ls, label=lab)
                if d == "c14":
                    v.plot(T, O, color=COL[s], lw=2, label=nm[s])
        for a in (u, v):
            style(a, en)
        u.set_xlim(0, 240); v.set_xlim(0, 60); v.set_ylim(-34, 3); v.legend(frameon=False, fontsize=9, loc="lower right"); u.set_ylim(0.4, 1.01); u.set_ylabel("largest share of the eigenvalues" if en else "最大の固有値の割合", fontsize=10, color=SUB); u.legend(frameon=False, fontsize=9, loc="lower right", ncol=2)
        v.set_ylabel("log2 of the distance from the left-multiplication form" if en else "左掛けの形からのずれ（log2）", fontsize=10, color=SUB)
        u.set_title("Quaternion version, N = 16: with a disturbance of 2⁻¹⁴ the four plates become multiples of one matrix within 20 to 40 steps" if en else "四元数版（N = 16）：乱れ 2⁻¹⁴ で、板 4 枚は 20〜40 歩で 1 枚の行列の実数倍になる", loc="left", fontsize=11.5, color=INK)
        v.set_title("Disturbed runs, first 60 steps: the distance from the form of left multiplication grows about 3 bits a step and the form is lost at steps 13 to 20" if en else "乱れありの最初の 60 歩：左掛けの形からのずれは 1 歩に約 3 ビット育ち、13〜20 歩で形が崩れる", loc="left", fontsize=10.5, color=INK)
        fig.tight_layout(); fig.savefig(FIG / f"figure_15_quaternion_version_largest_share_and_left_multiplication_form_20261225{'_en' if en else ''}.png", dpi=160); plt.close(fig)
    print("figures written")
