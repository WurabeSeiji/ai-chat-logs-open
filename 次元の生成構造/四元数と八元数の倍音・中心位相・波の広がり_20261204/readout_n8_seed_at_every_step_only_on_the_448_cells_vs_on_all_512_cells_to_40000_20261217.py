#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：八元数の表（N = 8）で、種を毎歩「表で 0 の 448 マスだけ」に足した走行と、「全 512 マス」に足した走行を、同じ量で並べる。2026-12-17

対象（どれも表から、512 ビット、40000 歩、符号 3 × ε 3 = 9 本ずつ）:
  448 マスだけ  unified_engine_v2/bigexp_v0_5_sparse_seed_every_step_on_chosen_cells/runs/n8_seed_at_every_step_only_on_the_448_cells_…_20261217/
  全 512 マス   ＋ε・交互: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/runs/check_n8_v0_4_vs_v0_3_stepwise_runs_20261215/
               −ε: 同 runs/check_n8_v0_4_vs_v0_3_stepwise_runs_minus_sign_20261217/（v0_3 の 1 歩ずつの走行と全歩一致を確かめたもの）
読む量（2 通りの走行に同じ式を当てる。式は論文『毎歩シード』2.5 節の 2 通りの c）:
  n(s)  = trajectory.tsv の norm_log2（種を足す前の状態 x(s)）、n'(s) = seed_every_step.tsv の norm_log2_after_seed（種を足した後 x'(s)）
  Tri 1 回ぶんの c(s) = 2·(k_tri(s) + n(s) − 3·n'(s−1))
  1 歩ぶんの c(s)     = 2·(k_tri(s) + n(s) − 3·n(s−1))
  最初の 60 歩の、1 歩ぶんの c の最小とその歩（最初の谷）。60 歩にしたのは、全 512 マス・−ε・1/10000 の走行が
    90 歩目から 2 回目の深い谷に入るため（100 歩で切ると 2 回目の谷を拾う。12/17 に確かめて直した）。s = 5000 と s = 40000 の Tri 1 回ぶんの c。
  大きな動きの回数（Tri 1 回ぶんの c で |Δc| > 0.3 の歩を、間が 20 歩以内なら 1 つにまとめて数える。
    論文の表 4-1 と同じ関数 jumps を readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215.py から使う）。
  s = 40000 の「いちばん大きいマスから 8 ビット以内のマスの数」（既存の読出しの関数 top_cells をそのまま使う）。
  表の 64 マスの外にある二乗和の割合（s = 40000。保存した桁から。割り算は読出しの中だけ）。
割り算・正規化・乱数は走行にも読出しにも入れていない（log2 と、上の割合を除く）。
出力: results/readout_n8_seed_at_every_step_only_on_the_448_cells_vs_on_all_512_cells_to_40000_20261217.{txt,tsv}
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.set_int_max_str_digits(0)
HERE = pathlib.Path(__file__).resolve().parent
import readout_n8_no_seed_controls_vs_seed_every_step_to_40000_20261215 as R  # noqa: E402  (read_traj, top_cells, cell_log2)
import readout_n8_seed_on_every_cell_at_every_step_extend_to_40000_20261215 as E  # noqa: E402  (jumps)

V04 = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
V05 = HERE / "unified_engine_v2" / "bigexp_v0_5_sparse_seed_every_step_on_chosen_cells" / "runs"
D448 = V05 / "n8_seed_at_every_step_only_on_the_448_cells_that_are_zero_in_the_table_to_40000_20261217"
D512 = {"plus": V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215",
        "alternating": V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215",
        "minus": V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_minus_sign_20261217"}
OUT = HERE / "results" / "readout_n8_seed_at_every_step_only_on_the_448_cells_vs_on_all_512_cells_to_40000_20261217"
EPS = ["1over10000", "1over640000", "1over40960000"]
SIGNS = [("plus", "＋ε"), ("minus", "−ε"), ("alternating", "交互")]
JUMP = 0.3


def after_seed(d):
    out = []
    with open(d / "seed_every_step.tsv", encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for ln in f:
            r = dict(zip(head, ln.rstrip("\n").split("\t")))
            out.append(float(r["norm_log2_after_seed"]))
    return out


def share_outside_table(path, table_cells):
    """表の 64 マスの外にある二乗和の割合。log2 の差から（倍精度。割合の桁を見るための量）。"""
    mags = {}
    with open(path, encoding="utf-8") as f:
        for ln in f:
            if ln and ln[0].isdigit():
                i, j, k, m, e2 = ln.split()
                mags[(int(i), int(j), int(k))] = R.cell_log2(m, e2)
    e_max = max(e for e, _ in mags.values())
    sq = {idx: 2.0 ** (2 * (float(e - e_max) + fr)) if e_max - e < 500 else 0.0 for idx, (e, fr) in mags.items()}
    tot = sum(sq.values())
    return sum(v for idx, v in sq.items() if idx not in table_cells) / tot


def readout(d, table_cells):
    rows = R.read_traj(d)
    na = after_seed(d)
    n = [r[3] for r in rows]
    k = [r[1] for r in rows]
    S = len(rows) - 1
    c_tri = [None] + [2.0 * (k[s] + n[s] - 3.0 * na[s - 1]) for s in range(1, S + 1)]
    c_step = [None] + [2.0 * (k[s] + n[s] - 3.0 * n[s - 1]) for s in range(1, S + 1)]
    s_min = min(range(1, 61), key=lambda s: c_step[s])
    assert E.JUMP == JUMP
    moves = len(E.jumps(c_tri[1:]))
    tau0 = rows[0][0]
    last = d / "states" / f"state_tau_{tau0 + S:06d}.tri2"
    return {"steps": S, "valley_s": s_min, "valley_c": c_step[s_min], "c5000": c_tri[5000], "c40000": c_tri[S],
            "c_step_40000": c_step[S], "moves": moves, "top": R.top_cells(last)[0],
            "outside_table": share_outside_table(last, table_cells)}


def main():
    first = D448 / "plus__eps_1over10000" / "states" / "state_tau_000000.tri2"
    table_cells = set()
    with open(first, encoding="utf-8") as f:
        for ln in f:
            if ln and ln[0].isdigit():
                i, j, k = ln.split()[:3]
                table_cells.add((int(i), int(j), int(k)))
    assert len(table_cells) == 64
    L = ["表から、種を毎歩足す走行（N = 8、512 ビット、40000 歩）。448 = 表で 0 のマスだけに足す（v0_5）、512 = 全マスに足す（v0_4）",
         "c(5000)・c(40000) は Tri 1 回ぶんの c。最初の谷は最初の 60 歩の 1 歩ぶんの c の最小。大きいマス = いちばん大きいマスから 8 ビット以内。", ""]
    T = ["sign\teps\tcells\tvalley_s\tvalley_c\tc_tri_5000\tc_tri_40000\tc_step_40000\tlarge_moves\tlarge_cells_40000\tshare_outside_the_64_table_cells_40000"]
    for sg, sj in SIGNS:
        for e in EPS:
            for cells, d in (("448", D448 / f"{sg}__eps_{e}"), ("512", D512[sg] / f"{sg}__tau0_table__eps_{e}")):
                r = readout(d, table_cells)
                assert r["steps"] == 40000
                L.append(f"{sj:3s} {e:14s} {cells}: 最初の谷 s={r['valley_s']:3d} c={r['valley_c']:.6f}  c(5000)={r['c5000']:.9f}  "
                         f"c(40000)={r['c40000']:.9f}  大きな動き {r['moves']} 回  大きいマス {r['top']}  表の外の割合 {r['outside_table']:.6f}")
                T.append(f"{sg}\t{e}\t{cells}\t{r['valley_s']}\t{r['valley_c']:.9f}\t{r['c5000']:.9f}\t{r['c40000']:.9f}\t{r['c_step_40000']:.9f}\t"
                         f"{r['moves']}\t{r['top']}\t{r['outside_table']:.9f}")
            L.append("")
    OUT.with_suffix(".txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    OUT.with_suffix(".tsv").write_text("\n".join(T) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
