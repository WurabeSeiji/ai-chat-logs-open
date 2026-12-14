#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
種の系列の読出し（readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214.py）で
「未確認」とした 3 点の確認。2026-12-14（木原さんの指示：「確認してください」）

(A) 種なしの表が落ちる歩は精度で動くか。
    N = 8（O8）と N = 64（O8xO8）の種なしを 256 / 512 / 1024 ビットで比べる。
    平らな区間（c が一定）と、そのあいだの歩、τ = 5000 で最大から 8 ビット以内のマスを出す。
(B) 12/9・12/10 の記録の「C」「C3」と、今回の「8 個に落ちる」の対応。
    当時の判定（run_n8_seed_over64_and_over4096_20261210.py）:
      優勢なマス = 保存された指数が最大から 20 ビット以内のマス。
      C  = 優勢なマスの添字が全部 {0,1} に入る。 C3 = 1 つも入らない。
    12/10 の N = 8 の 2 本（種 1/640000、1/40960000、エンジン v0_2、τ = 500、全歩保存）の状態を読み、
    最大から 8 ビット以内のマスの添字の集合を歩ごとに出す。あわせて、1/640000 の走行の毎歩の c を
    今回の N = 8 種 2（同じ初期値、エンジン v0_3）と比べる。
(C) 残った 8 個（2×2×2 の区画）の ξ± と位相。
    区画を M_j = a_j I + b_j J と読み（12/13・12/14 と同じ）、ξ+ = (a0 − b1) + i(b0 + a1)、ξ− = (a0 + b1) + i(a1 − b0)。
    δ = ln(|ξ+| / |ξ−|) から g(δ) = −2 − 2 log2 cosh δ を出し、軌跡から読んだ平らな区間の c と比べる。
    位相の差 x = (arg ξ+ − arg ξ−) / 2π を保存した歩ごとに出す（回り続けているか）。
    対象は N = 8 の種 1 と種 2（12/14、512 ビット）。

走行はしない。乱数・正規化なし。比 |ξ+|/|ξ−| と「最大から何ビット下か」は読出し側の割り算・引き算（状態には入れない）。
出力: results/check_no_seed_precision_c_c3_labels_and_final_block_phase_20261214.txt / .json
使い方: python3 check_no_seed_precision_c_c3_labels_and_final_block_phase_20261214.py
"""
import json
import math
import os

import mpmath as mp

from readout_inner_8x8x8_factor_tri_decomposition_20261214 import read_low_cells
import readout_seed_form_series_c_plateaus_and_surviving_cells_N8_N64_N512_20261214 as S

HERE = os.path.dirname(os.path.abspath(__file__))
V03 = S.V03
V02 = os.path.join(S.ENG, "bigexp_v0_2_sparse", "runs")
PREC = os.path.join(V03, "n8_n64_no_seed_precision_check_tau5000_20261214")
OLD8 = os.path.join(V02, "n8_seed_over64_and_over4096_20261210")
OUT = os.path.join(HERE, "results", "check_no_seed_precision_c_c3_labels_and_final_block_phase_20261214")
mp.mp.prec = 1200
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def top_cells(path, n, within=8.0):
    return sorted((d, s, key) for d, s, key in S.bits_below_max(path, n) if d <= within)


def index_sets(cells):
    return (sorted({k[0] for _, _, k in cells}), sorted({k[1] for _, _, k in cells}), sorted({k[2] for _, _, k in cells}))


def block_xi(path):
    """N = 8 の状態で、最大のマスがある 2×2×2 の区画（添字の対）の ξ± を返す。
    その区画の外のマスが全部、最大から 32 ビットより下にあるときだけ返す（1 区画に落ちている歩）。
    （はじめは「最大から 8 ビット以内がちょうど 8 個」で判定したが、位相が回る途中で区画の中のマスが
      一時的に 8 ビットより小さくなる歩があり、その歩を取りこぼした。2026-12-14 に直した。）"""
    raw = read_low_cells(path, 8)
    allc = S.bits_below_max(path, 8)
    top_key = min(allc)[2]
    blk_id = (top_key[0] >> 1, top_key[1] >> 1, top_key[2] >> 1)
    outside = [d for d, _, k in allc if (k[0] >> 1, k[1] >> 1, k[2] >> 1) != blk_id]
    if outside and min(outside) <= 32:
        return None
    keys = [key for key in raw if (key[0] >> 1, key[1] >> 1, key[2] >> 1) == blk_id]
    emin = min(raw[key][1] for key in keys)
    blk = {}
    for key in keys:
        m, e = raw[key]
        blk[(key[0] & 1, key[1] & 1, key[2] & 1)] = mp.mpf(m * (1 << (e - emin)))
    g = lambda a, b, c: blk.get((a, b, c), mp.mpf(0))
    a0, b0, a1, b1 = g(0, 0, 0), g(0, 0, 1), g(0, 1, 0), g(0, 1, 1)
    resid = max(abs(g(1, 0, 0) + b0), abs(g(1, 0, 1) - a0), abs(g(1, 1, 0) + b1), abs(g(1, 1, 1) - a1))
    size = max(abs(v) for v in blk.values())
    xp, xm = mp.mpc(a0 - b1, b0 + a1), mp.mpc(a0 + b1, a1 - b0)
    return blk_id, xp, xm, resid / size


def main():
    res = {}

    # ---------------- (A)
    P("(A) 種なしの表：精度を変えたときの平らな区間と、落ちる歩")
    res["A"] = {}
    cases = [
        ("N=8 種なし", 8, [(256, os.path.join(PREC, "n8_no_seed_prec256")), (512, os.path.join(S.NOSEED, "n8_no_seed")),
                         (1024, os.path.join(PREC, "n8_no_seed_prec1024"))]),
        ("N=64 種なし", 64, [(256, os.path.join(PREC, "n64_no_seed_prec256")), (512, os.path.join(S.NOSEED, "n64_no_seed")),
                          (1024, os.path.join(PREC, "n64_no_seed_prec1024"))]),
    ]
    for label, n, runs in cases:
        P(f"  {label}")
        res["A"][label] = []
        for prec, d in runs:
            c, nz = S.load_c([d])
            pl = S.plateaus(c)
            fin = top_cells(S.state_files([d])[5000], n)
            item = {"prec": prec, "plateaus": [{"tau_from": a, "tau_to": b, "c": v} for a, b, v in pl],
                    "tau5000_cells_within_8_bits": len(fin), "tau5000_first_cells": [list(k) for _, _, k in fin[:8]]}
            txt = "、".join(f"τ = {a}–{b}: c = {v:.12f}" for a, b, v in pl)
            P(f"    {prec:5d} ビット  平らな区間: {txt}")
            if len(pl) >= 2:
                a1, b1 = pl[0][1] + 1, pl[1][0] - 1
                # c が平らな値から 1e-6 以上離れる最初の歩と、次の平らな値に 1e-6 以内まで入る最初の歩
                leave = next(t for t in range(pl[0][0], 5001) if abs(c[t] - pl[0][2]) > 1e-6)
                arrive = next(t for t in range(leave, 5001) if abs(c[t] - pl[1][2]) < 1e-6)
                item.update({"between_from": a1, "between_to": b1, "tau_leave_1e-6": leave, "tau_arrive_1e-6": arrive})
                P(f"                 区間のあいだ τ = {a1}–{b1}。c が前の値から 1e-6 離れる歩 {leave}、次の値に 1e-6 以内に入る歩 {arrive}"
                  f"（歩 ÷ ビット = {leave / prec:.4f}、{arrive / prec:.4f}）")
            P(f"                 τ = 5000 で最大から 8 ビット以内: {len(fin)} 個"
              + (f"  {[k for _, _, k in fin]}" if len(fin) <= 8 else ""))
            res["A"][label].append(item)
    P()

    # ---------------- (B)
    P("(B) 12/10 の N = 8 の走行（エンジン v0_2、512 ビット、τ = 500）と「C」「C3」")
    P("    当時の判定: 優勢 = 最大から 20 ビット以内。C = 優勢なマスの添字が全部 {0,1}、C3 = 1 つも {0,1} に入らない。")
    res["B"] = {}
    for name in ("eps_1over640000", "eps_1over40960000"):
        d = os.path.join(OLD8, name)
        sf = S.state_files([d])
        P(f"  {name}: 最大から 8 ビット以内のマスの数と添字の集合（保存 {len(sf)} 歩のうち）")
        rows = []
        for t in (0, 20, 30, 33, 39, 40, 47, 60, 100, 200, 300, 350, 360, 375, 400, 500):
            cells = top_cells(sf[t], 8)
            si, sj, sk = index_sets(cells)
            all01 = all(set(x) <= {0, 1} for x in (si, sj, sk))
            none01 = not any(all(v in (0, 1) for v in key) for _, _, key in cells)
            lab = "C" if all(all(v in (0, 1) for v in key) for _, _, key in cells) else ("C3" if none01 else "mixed")
            rows.append({"tau": t, "n": len(cells), "i": si, "j": sj, "k": sk, "label_by_old_rule_at_8_bits": lab})
            P(f"    τ = {t:3d}: {len(cells):3d} 個  i {si}  j {sj}  k {sk}  → 当時の規則なら {lab}")
        res["B"][name] = rows
    # 12/10 の 1/640000 と今回の N = 8 種 2 の c を毎歩比べる
    c_old, _ = S.load_c([os.path.join(OLD8, "eps_1over640000")])
    c_new, _ = S.load_c([os.path.join(S.SEEDED, "n8_form_of_n512_eps_1over640000")])
    P("  12/10 の 1/640000（v0_2）と今回の N = 8 種 2（v0_3）の c の差（毎歩の絶対値の、区間ごとの最大）")
    res["B"]["c_v02_vs_v03_eps_1over640000"] = []
    for a, b in ((1, 30), (31, 40), (41, 340), (341, 365), (366, 500)):
        dmax, tmax = max((abs(c_old[t] - c_new[t]), t) for t in range(a, b + 1))
        res["B"]["c_v02_vs_v03_eps_1over640000"].append({"tau_from": a, "tau_to": b, "max_abs_diff": dmax, "tau_of_max": tmax})
        P(f"    τ = {a:3d}–{b:<3d}  最大 {dmax:.3e}（τ = {tmax}）")
    P()

    # ---------------- (C)
    P("(C) N = 8 の種 1・種 2：残った 8 個の ξ± と位相")
    res["C"] = {}
    for name, d in (("n8_seed1", os.path.join(S.SEEDED, "n8_form_of_n64_eps_1over10000")),
                    ("n8_seed2", os.path.join(S.SEEDED, "n8_form_of_n512_eps_1over640000"))):
        c, _ = S.load_c([d])
        pl = S.plateaus(c)
        c_plateau = pl[-1][2]
        sf = S.state_files([d])
        P(f"  {name}:  軌跡の平らな区間 τ = {pl[-1][0]}–{pl[-1][1]}、c = {c_plateau:.12f}")
        P("     τ     区画(対)     log2(|ξ+|/|ξ−|)        g(δ)               g(δ) − c(平ら)   x = 位相の差/2π   M の形からの外れ(log2)")
        rows = []
        for t in sorted(sf):
            if t < pl[-1][0]:
                continue
            r = block_xi(sf[t])
            if r is None:
                P(f"    {t:5d}  1 区画に落ちていない（区画の外に、最大から 32 ビット以内のマスがある）")
                continue
            blk_id, xp, xm, resid = r
            lr = mp.log(abs(xp) / abs(xm), 2)
            delta = mp.log(abs(xp) / abs(xm))
            g = -2 - 2 * mp.log(mp.cosh(delta), 2)
            x = (mp.arg(xp) - mp.arg(xm)) / (2 * mp.pi)
            x = float(x - mp.floor(x))
            rl = float(mp.log(resid, 2)) if resid > 0 else float("-inf")
            rows.append({"tau": t, "block_pairs": list(blk_id), "log2_ratio": float(lr), "g": float(g),
                         "g_minus_c_plateau": float(g - c_plateau), "x": x, "mform_residual_log2": rl})
            P(f"    {t:5d}  {str(blk_id):12s}  {mp.nstr(lr, 15):>20s}  {mp.nstr(g, 15):>18s}  {float(g - c_plateau):+.3e}"
              f"       {x:.6f}        {rl:.1f}")
        res["C"][name] = {"plateau_c": c_plateau, "rows": rows}
        xs = [r["x"] for r in rows]
        if xs:
            P(f"     x の種類（6 桁に丸めて）: {len({round(v, 6) for v in xs})} 通り / {len(xs)} 歩、"
              f"log2 比の最小 {min(r['log2_ratio'] for r in rows):.12f}・最大 {max(r['log2_ratio'] for r in rows):.12f}")
    P()

    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
