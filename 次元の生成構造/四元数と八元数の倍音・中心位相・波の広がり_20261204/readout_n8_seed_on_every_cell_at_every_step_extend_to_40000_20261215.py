#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：全部のマスに毎歩同じ種を足し続けた 9 本を s = 40000 まで延ばした走行の読出し。2026-12-15

走行: unified_engine_v2/bigexp_v0_3_sparse_fullsave/
  run_n8_seed_on_every_cell_at_every_step_20261215.py（s = 0〜5000）
  run_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.py（s = 5000〜40000）
読むもの（s は種を足し始めてからの歩数。c は Tri 1 回ぶんの c_tri）:
  1. 決まった歩での c。
  2. c が大きく動いた歩（1 歩で |Δc| > 0.3）。続けて起きたものは 1 つにまとめ、始まりと終わりと最小・最大を書く。
  3. c がほぼ一定の区間（200 歩以上、区間の中の幅が 1e-4 以下）。始まり・終わり・平均・幅。
  4. 最後の 5000 歩の c の最小・最大。
  5. 保存した歩（〜5000 は 89 歩、以後 500 歩ごと）で、最大から 8 ビット以内のマスの数と添字の組。変わった歩だけ書く。
しきい値 0.3、1e-4、200 歩は読むための目安で、ここで決めたもの。乱数・割り算・正規化なし。

使い方: python3 readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.py
出力: results/readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215 の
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

import readout_n8_seed_on_every_cell_at_every_step_20261215 as Q
R, S = Q.R, Q.S

RUNS1 = Q.RUNS
RUNS2 = os.path.join(S.V03, "n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215")
OUT = os.path.join(R.RES, "readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215")
JUMP = 0.3
FLAT_W = 1e-4
FLAT_LEN = 200
LINES = []


def P(s=""):
    print(s)
    LINES.append(s)


def jumps(cs):
    """cs[i] = c(s = i + 1)。|Δc| > JUMP の歩を、間が 20 歩以内なら 1 つの出来事にまとめる。"""
    idx = [i for i in range(1, len(cs)) if abs(cs[i] - cs[i - 1]) > JUMP]
    ev = []
    for i in idx:
        if ev and i - ev[-1][1] <= 20:
            ev[-1][1] = i
        else:
            ev.append([i, i])
    return [{"s_first": a + 1, "s_last": b + 1, "c_before": cs[a - 1], "c_after": cs[min(b + 1, len(cs) - 1)],
             "c_min": min(cs[a - 1:b + 2]), "c_max": max(cs[a - 1:b + 2])} for a, b in ev]


def flats(cs):
    out = []
    i = 0
    n = len(cs)
    while i < n:
        lo = hi = cs[i]
        j = i + 1
        while j < n and max(hi, cs[j]) - min(lo, cs[j]) <= FLAT_W:
            lo, hi = min(lo, cs[j]), max(hi, cs[j])
            j += 1
        if j - i >= FLAT_LEN:
            seg = cs[i:j]
            out.append({"s_first": i + 1, "s_last": j, "mean": sum(seg) / len(seg), "width": hi - lo})
            i = j
        else:
            i += 1
    return out


def main():
    res = {}
    tsv = open(OUT + "_c_per_step.tsv", "w", encoding="utf-8")
    tsv.write("run\ts\tc_tri\tc_with_seed\tseed_change\n")
    cells_f = open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8")
    cells_f.write("run\ts\tcells_within_8bits_of_largest\tindex_sets\n")
    fig, axes = plt.subplots(3, 1, figsize=(13, 11))
    P("N = 8：全部のマスに毎歩同じ種を足し続ける（512 ビット、s = 40000 まで）")
    P(f"目安: 大きな動き = 1 歩で |Δc| > {JUMP}。ほぼ一定 = {FLAT_LEN} 歩以上、幅 {FLAT_W} 以下。")
    P()
    for a, sn in enumerate(Q.STARTS):
        P(f"=== 出発点: {Q.START_JA[sn]} ===")
        for en in Q.EPS:
            name = f"{sn}__all512_every_step__eps_{en}"
            t0, r1 = Q.load(os.path.join(RUNS1, name))
            _, r2 = Q.load(os.path.join(RUNS2, name))
            rows = r1 + [dict(r, s=r["s"] + 5000) for r in r2]
            assert [r["s"] for r in rows] == list(range(1, 40001)), name
            cs = [r["c_tri"] for r in rows]
            for r in rows:
                tsv.write(f"{name}\t{r['s']}\t{r['c_tri']!r}\t{'' if r['c_ws'] is None else repr(r['c_ws'])}\t"
                          f"{'' if r['dseed'] is None else repr(r['dseed'])}\n")
            at = {s: cs[s - 1] for s in (100, 1000, 5000, 10000, 20000, 30000, 40000)}
            ev = jumps(cs)
            fl = flats(cs)
            last = cs[-5000:]
            P(f"--- {Q.EPS_JA[en]} ---")
            P("  c: " + "  ".join(f"s={s}: {at[s]:.9f}" for s in at))
            P(f"  大きな動き: {len(ev)} 回")
            for e in ev[:30]:
                P(f"     s={e['s_first']}〜{e['s_last']}:  {e['c_before']:.6f} → {e['c_after']:.6f}   "
                  f"（その間の最小 {e['c_min']:.6f}、最大 {e['c_max']:.6f}）")
            if len(ev) > 30:
                P(f"     …（残り {len(ev) - 30} 回は .json に）")
            P(f"  ほぼ一定の区間: {len(fl)} 個")
            for f_ in fl[:30]:
                P(f"     s={f_['s_first']}〜{f_['s_last']}（{f_['s_last'] - f_['s_first'] + 1} 歩）: 平均 {f_['mean']:.9f}  幅 {f_['width']:.2e}")
            if len(fl) > 30:
                P(f"     …（残り {len(fl) - 30} 個は .json に）")
            P(f"  最後の 5000 歩の c: 最小 {min(last):.12f}  最大 {max(last):.12f}  幅 {max(last) - min(last):.3e}")
            per = []
            for runs, off in ((RUNS1, 0), (RUNS2, 0)):
                for path in sorted(glob.glob(os.path.join(runs, name, "states", "state_tau_*.tri2"))):
                    s = int(os.path.basename(path)[10:16]) - t0
                    if runs == RUNS2 and s == 5000:
                        continue
                    tc = R.top_cells(path, 8)
                    per.append((s, len(tc), R.index_sets(tc), tc))
                    cells_f.write(f"{name}\t{s}\t{len(tc)}\t{R.index_sets(tc)}\n")
            per.sort(key=lambda x: x[0])
            P("  8 ビット以内のマスの数（変わった保存歩だけ。s: 個 添字の組）:")
            prev = None
            for s, n, ix, _ in per:
                if (n, ix) != prev:
                    P(f"     s={s}: {n} 個  {ix}")
                    prev = (n, ix)
            s, n, ix, tc = per[-1]
            if n <= 32:
                P(f"  最後の状態（s={s}、種を足す前）のマス:")
                for dd, sg, key in tc:
                    P(f"     {key}  符号 {'+' if sg > 0 else '-'}  最大より {dd:.6f} ビット下")
            res[name] = {"c_at": at, "jumps": ev, "flats": fl, "last5000_min": min(last), "last5000_max": max(last),
                         "final_cells_within_8bits": n, "final_index_sets": ix}
            axes[a].plot(range(1, 40001), cs, color=Q.COL[en], lw=1.4, label=Q.EPS_EN[en])
        ax = axes[a]
        ax.set_title(Q.START_EN[sn], loc="left", fontsize=11)
        ax.set_xlabel("steps since the seed started entering,  s")
        ax.set_ylabel("c of one Tri step")
        ax.grid(True, color="#dddddd", lw=0.6)
        ax.legend(fontsize=9, frameon=False, loc="lower right")
        P()
    tsv.close()
    cells_f.close()
    plt.rcParams["svg.fonttype"] = "none"
    fig.suptitle("N = 8: the same thin seed enters every cell at every step, up to s = 40000.  c of one Tri step",
                 x=0.012, ha="left", fontsize=13)
    fig.tight_layout()
    fig.savefig(OUT + ".svg")
    fig.savefig(OUT + ".png", dpi=130)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(LINES) + "\n")
    json.dump(res, open(OUT + ".json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
