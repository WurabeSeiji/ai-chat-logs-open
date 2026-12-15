#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：全部のマスに毎歩足す種の符号を変えた 18 本（全部マイナス／交互）の読出し。毎歩 ＋ε の 9 本と並べる。2026-12-15

走行: unified_engine_v2/bigexp_v0_3_sparse_fullsave/run_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215.py
比べる相手: 毎歩 ＋ε の走行の読出し（readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.json）
読むもの（s は種を足し始めてからの歩数。c は Tri 1 回ぶんの c_tri）:
  決まった歩での c、大きな動き（1 歩で |Δc| > 0.3）、ほぼ一定の区間（200 歩以上・幅 1e-4 以下）、最後の 5000 歩の幅、
  保存した歩で最大から 8 ビット以内のマスの数と添字の組（変わった保存歩だけ）、最後の状態のマス（16 個以下のとき）。
  最後に、符号の取り方 3 通り（＋、−、交互）を出発点・ε ごとに 1 行ずつ並べた表。
目安のしきい値は ＋ε の走行の読出しと同じ。乱数・割り算・正規化なし。

使い方: python3 readout_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215.py
出力: results/readout_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215 の
      .txt / .json / _c_per_step.tsv / _cells_per_saved_step.tsv / .svg / .png
"""
import glob
import json
import os
import sys

sys.dont_write_bytecode = True
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215 as E
Q, R, S = E.Q, E.R, E.S

RUNS = os.path.join(S.V03, "n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215")
OUT = os.path.join(R.RES, "readout_n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215")
PLUS_JSON = E.OUT + ".json"
SIGNS = ("minus", "alternating_plus_first")
SIGN_JA = {"plus": "毎歩 ＋ε", "minus": "毎歩 −ε", "alternating_plus_first": "＋ε と −ε を交互"}
SIGN_EN = {"minus": "−ε at every step", "alternating_plus_first": "+ε and −ε alternating (+ first)"}
LINES = []


def P(s=""):
    print(s)
    LINES.append(s)


def main():
    res = {}
    plus = json.load(open(PLUS_JSON, encoding="utf-8"))
    tsv = open(OUT + "_c_per_step.tsv", "w", encoding="utf-8")
    tsv.write("run\ts\tc_tri\tc_with_seed\tseed_change\n")
    cells_f = open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8")
    cells_f.write("run\ts\tcells_within_8bits_of_largest\tindex_sets\n")
    fig, axes = plt.subplots(3, 2, figsize=(16, 11))
    P("N = 8：全部のマスに毎歩足す種の符号を変える（512 ビット、s = 40000 まで）")
    P(f"目安: 大きな動き = 1 歩で |Δc| > {E.JUMP}。ほぼ一定 = {E.FLAT_LEN} 歩以上、幅 {E.FLAT_W} 以下。")
    P()
    for b, sg in enumerate(SIGNS):
        P(f"######## {SIGN_JA[sg]} ########")
        for a, sn in enumerate(Q.STARTS):
            P(f"=== 出発点: {Q.START_JA[sn]} ===")
            for en in Q.EPS:
                name = f"{sn}__all512_every_step__{sg}__eps_{en}"
                t0, rows = Q.load(os.path.join(RUNS, name))
                assert [r["s"] for r in rows] == list(range(1, 40001)), name
                cs = [r["c_tri"] for r in rows]
                for r in rows:
                    tsv.write(f"{name}\t{r['s']}\t{r['c_tri']!r}\t{'' if r['c_ws'] is None else repr(r['c_ws'])}\t"
                              f"{'' if r['dseed'] is None else repr(r['dseed'])}\n")
                at = {s: cs[s - 1] for s in (100, 1000, 5000, 10000, 20000, 30000, 40000)}
                ev = E.jumps(cs)
                fl = E.flats(cs)
                last = cs[-5000:]
                P(f"--- {Q.EPS_JA[en]} ---")
                P("  c: " + "  ".join(f"s={s}: {at[s]:.9f}" for s in at))
                P(f"  大きな動き: {len(ev)} 回")
                for e in ev[:12]:
                    P(f"     s={e['s_first']}〜{e['s_last']}:  {e['c_before']:.6f} → {e['c_after']:.6f}   "
                      f"（その間の最小 {e['c_min']:.6f}、最大 {e['c_max']:.6f}）")
                if len(ev) > 12:
                    P(f"     …（残り {len(ev) - 12} 回は .json に）")
                P(f"  ほぼ一定の区間: {len(fl)} 個")
                for f_ in fl[:6]:
                    P(f"     s={f_['s_first']}〜{f_['s_last']}（{f_['s_last'] - f_['s_first'] + 1} 歩）: 平均 {f_['mean']:.9f}  幅 {f_['width']:.2e}")
                if len(fl) > 6:
                    P(f"     …（残り {len(fl) - 6} 個は .json に。最後は s={fl[-1]['s_first']}〜{fl[-1]['s_last']} 平均 {fl[-1]['mean']:.9f}）")
                P(f"  最後の 5000 歩の c: 最小 {min(last):.12f}  最大 {max(last):.12f}  幅 {max(last) - min(last):.3e}")
                per = []
                for path in sorted(glob.glob(os.path.join(RUNS, name, "states", "state_tau_*.tri2"))):
                    s = int(os.path.basename(path)[10:16]) - t0
                    tc = R.top_cells(path, 8)
                    per.append((s, len(tc), R.index_sets(tc), tc))
                    cells_f.write(f"{name}\t{s}\t{len(tc)}\t{R.index_sets(tc)}\n")
                ch = []
                prev = None
                for s, n, ix, _ in per:
                    if (n, ix) != prev:
                        ch.append(f"s={s}: {n} 個 {ix}")
                        prev = (n, ix)
                P(f"  8 ビット以内のマスの数（変わった保存歩 {len(ch)} か所）:")
                for line in ch[:10]:
                    P("     " + line)
                if len(ch) > 10:
                    P(f"     …  最後は {ch[-1]}")
                s, n, ix, tc = per[-1]
                if n <= 16:
                    P(f"  最後の状態（s={s}、種を足す前）のマス:")
                    for dd, sgn, key in tc:
                        P(f"     {key}  符号 {'+' if sgn > 0 else '-'}  最大より {dd:.6f} ビット下")
                res[name] = {"c_at": at, "jumps": ev, "flats": fl, "last5000_min": min(last), "last5000_max": max(last),
                             "final_cells_within_8bits": n, "final_index_sets": ix}
                axes[a][b].plot(range(1, 40001), cs, color=Q.COL[en], lw=1.3, label=Q.EPS_EN[en])
            ax = axes[a][b]
            ax.set_title(f"{SIGN_EN[sg]}   |   {Q.START_EN[sn]}", loc="left", fontsize=10.5)
            ax.set_xlabel("steps since the seed started entering,  s")
            ax.set_ylabel("c of one Tri step")
            ax.grid(True, color="#dddddd", lw=0.6)
            ax.legend(fontsize=9, frameon=False, loc="lower right")
            P()
    P("######## 符号の取り方 3 通りの並び（c は s=5000 / s=40000、動 = 大きな動きの回数、個 = 最後に 8 ビット以内のマス） ########")
    for sn in Q.STARTS:
        for en in Q.EPS:
            P(f"{Q.START_JA[sn]}  {Q.EPS_JA[en]}")
            for sg in ("plus",) + SIGNS:
                d = plus[f"{sn}__all512_every_step__eps_{en}"] if sg == "plus" else res[f"{sn}__all512_every_step__{sg}__eps_{en}"]
                c5 = d["c_at"]["5000"] if sg == "plus" else d["c_at"][5000]
                c4 = d["c_at"]["40000"] if sg == "plus" else d["c_at"][40000]
                P(f"   {SIGN_JA[sg]:<14}  c = {c5:.9f} / {c4:.9f}   動 {len(d['jumps'])}   個 {d['final_cells_within_8bits']}")
    tsv.close()
    cells_f.close()
    plt.rcParams["svg.fonttype"] = "none"
    fig.suptitle("N = 8: sign of the seed that enters every cell at every step, up to s = 40000.  c of one Tri step",
                 x=0.012, ha="left", fontsize=13)
    fig.tight_layout()
    fig.savefig(OUT + ".svg")
    fig.savefig(OUT + ".png", dpi=120)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(LINES) + "\n")
    json.dump(res, open(OUT + ".json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
