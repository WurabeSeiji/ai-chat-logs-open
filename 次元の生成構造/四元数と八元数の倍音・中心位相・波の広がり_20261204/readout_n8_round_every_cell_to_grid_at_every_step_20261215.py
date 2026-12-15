#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：毎歩、全部のマスを刻み ε·2^E に丸めた 9 本（s = 40000 まで）の読出し。種を足し続けた 9 本と並べる。2026-12-15

走行: unified_engine_v2/bigexp_v0_3_sparse_fullsave/run_n8_round_every_cell_to_grid_at_every_step_20261215.py
比べる相手: 種を足し続けた走行の読出し（readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.json）
読むもの（s は規則を入れ始めてからの歩数。c は Tri 1 回ぶんの c_tri）:
  1. 対照（丸めずに書き直すだけ）が 12/14 の連続走行と一致したか。
  2. 決まった歩での c、大きな動き（1 歩で |Δc| > 0.3）、ほぼ一定の区間（200 歩以上・幅 1e-4 以下）、最後の 5000 歩の幅。
  3. 丸めによる大きさの変化 2·(norm_after − norm_before) の全歩での最小・最大。
  4. 非零のマスの数（丸める前・丸めたあと）の最小・最大と、変わった歩。
  5. 保存した歩で、最大から 8 ビット以内のマスの数と添字の組（変わった保存歩だけ）。最後の状態のマス。
  6. 種を足し続けた走行の同じ出発点・同じ ε の値との並び。
目安のしきい値は種の走行の読出しと同じ。乱数・割り算・正規化なし。

使い方: python3 readout_n8_round_every_cell_to_grid_at_every_step_20261215.py
出力: results/readout_n8_round_every_cell_to_grid_at_every_step_20261215 の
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

RUNS = os.path.join(S.V03, "n8_round_every_cell_to_grid_at_every_step_20261215")
OUT = os.path.join(R.RES, "readout_n8_round_every_cell_to_grid_at_every_step_20261215")
SEED_JSON = E.OUT + ".json"
LINES = []


def P(s=""):
    print(s)
    LINES.append(s)


def load(d):
    rows = []
    with open(os.path.join(d, "per_step.tsv"), encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        raw = [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in f]
    t0 = int(raw[0]["tau"])
    for p in raw[1:]:
        nb = float(p["norm_log2_before_round"])
        na = float(p["norm_log2_after_round"]) if p["norm_log2_after_round"] else None
        rows.append({"s": int(p["tau"]) - t0, "c_tri": float(p["c_tri"]),
                     "c_wr": float(p["c_with_round"]) if p["c_with_round"] else None,
                     "dround": 2.0 * (na - nb) if na is not None else None,
                     "nzb": int(p["nz_before_round"]), "nza": int(p["nz_after_round"]) if p["nz_after_round"] else None})
    return t0, rows


def main():
    res = {}
    seed = json.load(open(SEED_JSON, encoding="utf-8"))
    ctl = json.load(open(os.path.join(RUNS, "summary_control.json"), encoding="utf-8"))["control"]
    res["control"] = ctl
    tsv = open(OUT + "_c_per_step.tsv", "w", encoding="utf-8")
    tsv.write("run\ts\tc_tri\tc_with_round\tround_change\tnz_before_round\tnz_after_round\n")
    cells_f = open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8")
    cells_f.write("run\ts\tcells_within_8bits_of_largest\tindex_sets\n")
    fig, axes = plt.subplots(3, 1, figsize=(13, 11))
    P("N = 8：毎歩、全部のマスを刻み ε·2^E に丸める（512 ビット、s = 40000 まで）")
    P(f"対照（丸めずに書き直すだけ）: {ctl['identical_steps']}/{ctl['compared_steps']} 歩が 12/14 の連続走行と文字列で一致、"
      f"最初に違う歩 = {ctl['first_differing_tau']}")
    P(f"目安: 大きな動き = 1 歩で |Δc| > {E.JUMP}。ほぼ一定 = {E.FLAT_LEN} 歩以上、幅 {E.FLAT_W} 以下。")
    P()
    for a, sn in enumerate(Q.STARTS):
        P(f"=== 出発点: {Q.START_JA[sn]} ===")
        for en in Q.EPS:
            name = f"{sn}__round_all_cells_every_step__grid_{en}"
            t0, rows = load(os.path.join(RUNS, name))
            assert [r["s"] for r in rows] == list(range(1, 40001)), name
            cs = [r["c_tri"] for r in rows]
            for r in rows:
                tsv.write(f"{name}\t{r['s']}\t{r['c_tri']!r}\t{'' if r['c_wr'] is None else repr(r['c_wr'])}\t"
                          f"{'' if r['dround'] is None else repr(r['dround'])}\t{r['nzb']}\t{'' if r['nza'] is None else r['nza']}\n")
            at = {s: cs[s - 1] for s in (100, 1000, 5000, 10000, 20000, 30000, 40000)}
            ev = E.jumps(cs)
            fl = E.flats(cs)
            last = cs[-5000:]
            dr = [r["dround"] for r in rows if r["dround"] is not None]
            nzb = [r["nzb"] for r in rows]
            nza = [r["nza"] for r in rows if r["nza"] is not None]
            P(f"--- 刻み {Q.EPS_JA[en]} ---")
            P("  c: " + "  ".join(f"s={s}: {at[s]:.9f}" for s in at))
            P(f"  全歩の c: 最小 {min(cs):.12f}（s={cs.index(min(cs)) + 1}）  最大 {max(cs):.12f}（s={cs.index(max(cs)) + 1}）")
            P(f"  大きな動き: {len(ev)} 回")
            for e in ev[:30]:
                P(f"     s={e['s_first']}〜{e['s_last']}:  {e['c_before']:.6f} → {e['c_after']:.6f}   "
                  f"（その間の最小 {e['c_min']:.6f}、最大 {e['c_max']:.6f}）")
            P(f"  ほぼ一定の区間: {len(fl)} 個")
            for f_ in fl[:12]:
                P(f"     s={f_['s_first']}〜{f_['s_last']}（{f_['s_last'] - f_['s_first'] + 1} 歩）: 平均 {f_['mean']:.9f}  幅 {f_['width']:.2e}")
            if len(fl) > 12:
                P(f"     …（残り {len(fl) - 12} 個は .json に）")
            P(f"  最後の 5000 歩の c: 最小 {min(last):.12f}  最大 {max(last):.12f}  幅 {max(last) - min(last):.3e}")
            P(f"  丸めによる変化 2(norm_after−norm_before): 最小 {min(dr):.3e}  最大 {max(dr):.3e}")
            P(f"  非零のマスの数: 丸める前 {min(nzb)}〜{max(nzb)}、丸めたあと {min(nza)}〜{max(nza)}")
            ch = [(r["s"], r["nzb"], r["nza"]) for i, r in enumerate(rows)
                  if r["nza"] is not None and (i == 0 or (r["nzb"], r["nza"]) != (rows[i - 1]["nzb"], rows[i - 1]["nza"]))]
            P(f"  非零のマスの数が変わった歩: {len(ch)} か所  " +
              "  ".join(f"s={s}:{b}→{c}" for s, b, c in ch[:12]) + ("  …" if len(ch) > 12 else ""))
            per = []
            for path in sorted(glob.glob(os.path.join(RUNS, name, "states", "state_tau_*.tri2"))):
                s = int(os.path.basename(path)[10:16]) - t0
                tc = R.top_cells(path, 8)
                per.append((s, len(tc), R.index_sets(tc), tc))
                cells_f.write(f"{name}\t{s}\t{len(tc)}\t{R.index_sets(tc)}\n")
            P("  8 ビット以内のマスの数（変わった保存歩だけ）:")
            prev = None
            for s, n, ix, _ in per:
                if (n, ix) != prev:
                    P(f"     s={s}: {n} 個  {ix}")
                    prev = (n, ix)
            s, n, ix, tc = per[-1]
            if n <= 16:
                P(f"  最後の状態（s={s}、丸める前）のマス:")
                for dd, sg, key in tc:
                    P(f"     {key}  符号 {'+' if sg > 0 else '-'}  最大より {dd:.6f} ビット下")
            sd = seed[f"{sn}__all512_every_step__eps_{en}"]
            P(f"  種を足し続けた走行（同じ出発点・同じ ε）: s=5000 で c={sd['c_at']['5000']:.9f}、s=40000 で c={sd['c_at']['40000']:.9f}、"
              f"大きな動き {len(sd['jumps'])} 回、最後に 8 ビット以内 {sd['final_cells_within_8bits']} 個")
            res[name] = {"c_at": at, "c_min": min(cs), "c_max": max(cs), "jumps": ev, "flats": fl,
                         "last5000_min": min(last), "last5000_max": max(last), "round_change_min": min(dr),
                         "round_change_max": max(dr), "nz_before_min": min(nzb), "nz_before_max": max(nzb),
                         "nz_after_min": min(nza), "nz_after_max": max(nza),
                         "final_cells_within_8bits": n, "final_index_sets": ix}
            axes[a].plot(range(1, 40001), cs, color=Q.COL[en], lw=1.4, label="grid " + Q.EPS_EN[en])
        ax = axes[a]
        ax.set_title(Q.START_EN[sn], loc="left", fontsize=11)
        ax.set_xlabel("steps since the rule started,  s")
        ax.set_ylabel("c of one Tri step")
        ax.ticklabel_format(useOffset=False, style="plain", axis="y")
        ax.grid(True, color="#dddddd", lw=0.6)
        ax.legend(fontsize=9, frameon=False, loc="lower right")
        P()
    tsv.close()
    cells_f.close()
    plt.rcParams["svg.fonttype"] = "none"
    fig.suptitle("N = 8: every cell is rounded to a grid ε·2^E at every step, up to s = 40000.  c of one Tri step",
                 x=0.012, ha="left", fontsize=13)
    fig.tight_layout()
    fig.savefig(OUT + ".svg")
    fig.savefig(OUT + ".png", dpi=130)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(LINES) + "\n")
    json.dump(res, open(OUT + ".json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
