#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作図：切り替わり後の階数 1 の状態に同じ種（3 つの隣を 17/16 倍）を入れ直した走行で、階数 1 からの外れを歩ごとに描く。2026-12-20

入力: 読出し「readout_n8_rank_1_state_after_the_switch_as_initial_value_reference_and_same_seed_again…」の .tsv（列 rank1_residual_reference、rank1_residual_seeded）。定義はその読出しのとおり。
描くもの: τ = 0〜20。縦軸は対数。割り算・正規化はこの作図では入れていない。乱数は使わない。
出力: results/<このファイル名>.png / .svg / _portrait_for_phone.png / .svg / .txt
"""
import pathlib
import matplotlib.pyplot as plt
import paper_figures_harmonics_and_central_phase_common_style_and_saving_20261220 as C

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "results" / "readout_n8_rank_1_state_after_the_switch_as_initial_value_reference_and_same_seed_again_rank_1_residual_change_per_step_and_the_three_factors_at_every_step_to_200_20261220.tsv"
rows = [l.split("\t") for l in SRC.read_text().splitlines()[1:]]
tau = [int(r[0]) for r in rows]; ref = [float(r[1]) for r in rows]; seeded = [float(r[3]) for r in rows]
K = [i for i, t in enumerate(tau) if t <= 20]
txt = ["tau, distance from rank 1 (reference), distance from rank 1 (seeded):"] + [f"   {tau[i]:3d}  {ref[i]:.5e}  {seeded[i]:.5e}" for i in K if tau[i] <= 8]
txt += [f"largest value over tau = 7..200, seeded: {max(s for t, s in zip(tau, seeded) if t >= 7):.3e};  reference over tau = 0..200: {max(ref):.3e}"]


def draw(portrait):
    fs = 13 if portrait else 12
    fig, ax = plt.subplots(figsize=(7.5, 9) if portrait else (12, 6.8))
    ax.semilogy([tau[i] for i in K], [ref[i] for i in K], "-o", color=C.GREY, lw=1.8, ms=5)
    ax.semilogy([tau[i] for i in K], [seeded[i] for i in K], "-o", color=C.RED, lw=2.2, ms=7, mec="white", mew=1.5)
    for i in K:
        if tau[i] <= 5:
            ax.text(tau[i] + (-0.3 if tau[i] == 0 else 0.5 if tau[i] == 1 else 0.35), seeded[i] * (1e9 if tau[i] == 0 else 1e2 if tau[i] == 1 else 1), f"{seeded[i]:.1e}", fontsize=fs - 2, color=C.INK, va="center")
    ax.text(9, 3e-140 if not portrait else 3e-132, "seed put in again (three neighbours of cell 000 times 17/16)" if not portrait else "seed put in again (three neighbours\nof cell 000 times 17/16)", color=C.INK, fontsize=fs - 1, va="center"); ax.plot([8.5], [3e-140 if not portrait else 3e-132], "s", color=C.RED, ms=7)
    ax.text(9, 3e-166 if not portrait else 3e-164, "reference: the rank-1 state run on without change (floor of the 512-bit run)" if not portrait else "reference: the rank-1 state run on\nwithout change (floor of the 512-bit run)", color=C.INK, fontsize=fs - 1, va="center"); ax.plot([8.5], [3e-166 if not portrait else 3e-164], "s", color=C.GREY, ms=7)
    ax.set_xlim(-0.5, 20.5); ax.set_ylim(1e-175, 1e12); ax.set_xticks(range(0, 21, 2))
    ax.set_xlabel("step τ after the seed is put in", fontsize=fs - 1, color=C.INK2); ax.set_ylabel("distance from rank 1 (relative)", fontsize=fs - 1, color=C.INK2); C.clean(ax, fs)
    fig.suptitle("Packed 8×8×8 after the switch: the rank-1 state takes the same seed again.\nThe number of digits of the distance from rank 1 about doubles at each step; back at the floor after 6 steps" if not portrait else
                 "After the switch: the rank-1 state takes\nthe same seed again. The number of digits of the\ndistance from rank 1 about doubles at each step;\nback at the floor after 6 steps", fontsize=fs + 2, color=C.INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.90)); return fig


C.save_both(__file__, draw, txt, [SRC])
