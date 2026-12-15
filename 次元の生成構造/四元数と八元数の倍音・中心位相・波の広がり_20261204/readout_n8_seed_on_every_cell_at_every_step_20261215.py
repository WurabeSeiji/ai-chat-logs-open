#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8：全部のマスに毎歩同じ薄い種を足し続けた 9 本＋対照 1 本の読出し。2026-12-15

走行: unified_engine_v2/bigexp_v0_3_sparse_fullsave/run_n8_seed_on_every_cell_at_every_step_20261215.py
読むもの:
  1. 対照（種を足さずに 1 歩ずつ起動し直す）が 12/14 の連続走行と一致したか（summary.json）。
  2. 毎歩の c_tri（Tri 1 回ぶん）と c_with_seed（種を足したあとどうし）。谷、決まった歩での値、最後の 1000 歩の幅。
  3. 保存した歩ごとに、いちばん大きいマスから 8 ビット以内のマスの数と、その添字の組。
  4. 種が入った直後の大きさの変化 2·(norm_after − norm_before) の最後の 1000 歩の幅（種がどれだけ効いているか）。
乱数・割り算・正規化なし。数値は全部 per_step.tsv と保存した状態ファイルから読む。

使い方: python3 readout_n8_seed_on_every_cell_at_every_step_20261215.py
出力: results/readout_n8_seed_on_every_cell_at_every_step_20261215 の .txt / .json / _cells_per_saved_step.tsv / .svg / .png
"""
import glob
import json
import os
import sys

sys.dont_write_bytecode = True
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import readout_n8_add_seed_again_at_tau5000_all_combinations_20261215 as R
S = R.S

RUNS = os.path.join(S.V03, "n8_seed_on_every_cell_at_every_step_20261215")
OUT = os.path.join(R.RES, "readout_n8_seed_on_every_cell_at_every_step_20261215")
STARTS = ("tau0_table", "tau5000_bg_seed1", "tau5000_bg_seed2")
START_JA = {"tau0_table": "τ=0 の表から", "tau5000_bg_seed1": "種 1 の τ=5000（8 個の状態）から",
            "tau5000_bg_seed2": "種 2 の τ=5000（8 個の状態）から"}
EPS = ("1over10000", "1over640000", "1over40960000")
EPS_JA = {"1over10000": "ε=1/10000", "1over640000": "ε=1/640000", "1over40960000": "ε=1/40960000"}
START_EN = {"tau0_table": "start: table at τ = 0", "tau5000_bg_seed1": "start: seed-1 state at τ = 5000 (8 cells)",
            "tau5000_bg_seed2": "start: seed-2 state at τ = 5000 (8 cells)"}
EPS_EN = {"1over10000": "ε = 1/10000", "1over640000": "ε = 1/640000", "1over40960000": "ε = 1/40960000"}
COL = {"1over10000": "#D55E00", "1over640000": "#0072B2", "1over40960000": "#009E73"}
LINES = []


def P(s=""):
    print(s)
    LINES.append(s)


def load(d):
    rows = []
    with open(os.path.join(d, "per_step.tsv"), encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            p = dict(zip(head, ln.rstrip("\n").split("\t")))
            rows.append(p)
    t0 = int(rows[0]["tau"])
    out = []
    for p in rows[1:]:
        nb = float(p["norm_log2_before_seed"])
        na = float(p["norm_log2_after_seed"]) if p["norm_log2_after_seed"] else None
        out.append({"s": int(p["tau"]) - t0, "c_tri": float(p["c_tri"]),
                    "c_ws": float(p["c_with_seed"]) if p["c_with_seed"] else None,
                    "dseed": 2.0 * (na - nb) if na is not None else None, "nz": int(p["nz_before_seed"])})
    return t0, out


def main():
    res = {"runs": {}}
    summ = json.load(open(os.path.join(RUNS, "summary.json"), encoding="utf-8"))
    res["control"] = summ["control"]
    P("N = 8：全部のマスに毎歩同じ種を足し続ける（512 ビット、5000 歩）")
    P(f"エンジン sha256 = {summ['engine_sha256']}")
    c = summ["control"]
    P(f"対照（種なしで 1 歩ずつ起動し直す）: {c['identical_steps']}/{c['compared_steps']} 歩が 12/14 の連続走行と文字列で一致、"
      f"最初に違う歩 = {c['first_differing_tau']}")
    P()
    cells_rows = []
    fig, axes = plt.subplots(3, 2, figsize=(13, 10.5))
    for a, sn in enumerate(STARTS):
        P(f"=== 出発点: {START_JA[sn]} ===")
        for en in EPS:
            name = f"{sn}__all512_every_step__eps_{en}"
            d = os.path.join(RUNS, name)
            t0, rows = load(d)
            first = rows[:400]
            v = min(first, key=lambda r: r["c_tri"])
            last = rows[-1000:]
            cl = [r["c_tri"] for r in last]
            dl = [r["dseed"] for r in last if r["dseed"] is not None]
            at = {s: next(r["c_tri"] for r in rows if r["s"] == s) for s in (1, 2, 10, 100, 1000, 5000)}
            P(f"--- {EPS_JA[en]} ---")
            P("  c_tri: " + "  ".join(f"s={s}: {at[s]:.9f}" for s in at))
            P(f"  最初の 400 歩の谷: s={v['s']}  c_tri={v['c_tri']:.9f}")
            P(f"  最後の 1000 歩の c_tri: 最小 {min(cl):.12f}  最大 {max(cl):.12f}  幅 {max(cl) - min(cl):.3e}")
            P(f"  最後の 1000 歩の 種による変化 2(norm_after−norm_before): 最小 {min(dl):.3e}  最大 {max(dl):.3e}")
            P(f"  非零のマスの数（最後の歩、種を足す前）: {rows[-1]['nz']}")
            per = []
            for path in sorted(glob.glob(os.path.join(d, "states", "state_tau_*.tri2"))):
                tau = int(os.path.basename(path)[10:16])
                tc = R.top_cells(path, 8)
                per.append((tau - t0, len(tc)))
                cells_rows.append((name, tau - t0, len(tc), str(R.index_sets(tc))))
            fin = os.path.join(d, "states", f"state_tau_{t0 + 5000:06d}.tri2")
            tc = R.top_cells(fin, 8)
            P(f"  最後の状態（種を足す前）で最大から 8 ビット以内のマス: {len(tc)} 個  添字の組 {R.index_sets(tc)}")
            if len(tc) <= 16:
                for dd, sg, key in tc:
                    P(f"     {key}  符号 {'+' if sg > 0 else '-'}  最大より {dd:.6f} ビット下")
            P("  8 ビット以内のマスの数の推移（s: 個）: " + "  ".join(f"{s}:{n}" for s, n in per if s in
                                                                    (0, 1, 2, 10, 20, 30, 40, 50, 60, 100, 200, 400, 1000, 2500, 5000)))
            res["runs"][name] = {"c_tri_at": at, "valley_first400": v, "last1000_c_tri_min": min(cl),
                                 "last1000_c_tri_max": max(cl), "last1000_seed_change_min": min(dl),
                                 "last1000_seed_change_max": max(dl), "final_top_cells_within_8bits": len(tc),
                                 "final_index_sets": R.index_sets(tc), "final_nz": rows[-1]["nz"]}
            for b, hi in enumerate((400, 5000)):
                ax = axes[a][b]
                xs = [r["s"] for r in rows if r["s"] <= hi]
                ys = [r["c_tri"] for r in rows if r["s"] <= hi]
                ax.plot(xs, ys, color=COL[en], lw=1.6, label=EPS_EN[en])
        for b, hi in enumerate((400, 5000)):
            ax = axes[a][b]
            ax.set_title(f"{START_EN[sn]}   (s ≤ {hi})", loc="left", fontsize=11)
            ax.set_xlabel("steps since the seed started entering,  s")
            ax.set_ylabel("c of one Tri step")
            ax.grid(True, color="#dddddd", lw=0.6)
            ax.legend(fontsize=9, frameon=False)
        P()
    plt.rcParams["svg.fonttype"] = "none"
    fig.suptitle("N = 8: the same thin seed enters every cell at every step.  c of one Tri step", x=0.012, ha="left", fontsize=13)
    fig.tight_layout()
    fig.savefig(OUT + ".svg")
    fig.savefig(OUT + ".png", dpi=130)
    with open(OUT + "_cells_per_saved_step.tsv", "w", encoding="utf-8") as f:
        f.write("run\ts\tcells_within_8bits_of_largest\tindex_sets\n")
        for r in cells_rows:
            f.write("\t".join(map(str, r)) + "\n")
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(LINES) + "\n")
    json.dump(res, open(OUT + ".json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
