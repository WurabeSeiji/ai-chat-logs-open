#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
揺れている区間（τ = 34〜356）の状態を、添字の対でまとめた 2×2×2 の区画と、その位相として読む。2026-12-14

問い（木原さん、12/14）: 近い形に何度も戻る 57 組は何にあたるか。ロックの有無は位相で読めるか。

読み方:
  内側の 8×8×8 の添字 i を (対 m = i // 2 ∈ {0,1,2,3}, ビット a = i % 2) に分ける。
  0 でないマスは k⊕i⊕j ∈ {0,1} を満たすので、対については k の対 = (i の対) XOR (j の対) で、
  状態は 16 個の 2×2×2 の区画 W^{m,n}（m = i の対、n = j の対）になる。
  各区画が M_j = a_j I + b_j J（中央の脚 j で切った 2×2、J = [[0,1],[-1,0]]）の形なら、12/13 の読出しと同じく
    ξ+ = (a0 − b1) + i(b0 + a1),  ξ− = (a0 + b1) + i(a1 − b0)
  が取れる。位相の差 x = (arg ξ+ − arg ξ−) / 2π（mod 1）を毎歩追う。
状態: run_inner_8x8x8_alone_control_and_shape_recurrence_20261214.py と同じ単独走行（1024 ビット、τ = 0..400）を
      ここで作り直す（11 秒。保存済みの N = 512 の状態との一致は、そちらのスクリプトの対照で確認済み）。
出力:
  results/readout_wobble_pair_blocks_and_phase_tripling_20261214.txt / .json / _per_step.tsv
  results/readout_wobble_pair_blocks_and_phase_tripling_20261214.svg / .png（図、英語）
使い方: python3 readout_wobble_pair_blocks_and_phase_tripling_20261214.py
"""
import json
import math
import os
from fractions import Fraction

import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import run_inner_8x8x8_alone_control_and_shape_recurrence_20261214 as R

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "readout_wobble_pair_blocks_and_phase_tripling_20261214")
L = []
BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#1f1f1f", "#5f5f5f", "#e6e6e6"


def P(s=""):
    L.append(s)
    print(s, flush=True)


def blocks(T):
    B = {}
    for (i, j, k), v in T.items():
        B.setdefault((i >> 1, j >> 1, k >> 1), {})[(i & 1, j & 1, k & 1)] = v
    return B


def xi_of(blk):
    """戻り値: (ξ+, ξ−, M の形からの外れの大きさ ÷ 区画の大きさ)。"""
    g = lambda a, b, c: blk.get((a, b, c), mp.mpf(0))
    a0, b0, a1, b1 = g(0, 0, 0), g(0, 0, 1), g(0, 1, 0), g(0, 1, 1)
    res = max(abs(g(1, 0, 0) + b0), abs(g(1, 0, 1) - a0), abs(g(1, 1, 0) + b1), abs(g(1, 1, 1) - a1))
    size = max(abs(v) for v in blk.values())
    return mp.mpc(a0 - b1, b0 + a1), mp.mpc(a0 + b1, a1 - b0), (res / size if size else mp.mpf(0))


def frac1(x):
    return float(x - mp.floor(x))


def circ(a, b):
    d = abs(a - b) % 1.0
    return min(d, 1 - d)


def main():
    init = R.exact_initial()
    st, cs = R.run(1024, init)
    mp.mp.prec = 1100
    N = R.STEPS
    P(f"stand-alone run of the inner 8x8x8 at 1024 bits, tau = 0..{N}")

    # 0. 0 でないマスの位置
    xs = sorted({i ^ j ^ k for T in st for (i, j, k) in T})
    P(f"values of i xor j xor k over all nonzero cells of all steps: {xs}  -> 16 blocks of 2x2x2 by index pairs")

    rows = []
    for t in range(N + 1):
        B = blocks(st[t])
        tot = mp.fsum(v * v for v in st[t].values())
        share = {(m, n): float(mp.fsum(v * v for v in b.values()) / tot) for (m, n, k), b in B.items()}
        cls = dict(big=[share.get((m, 0), 0.0) for m in (1, 2, 3)],
                   small=[share.get((m, n), 0.0) for m in (1, 2, 3) for n in (1, 2, 3) if m != n],
                   row0=[share.get((0, n), 0.0) for n in (0, 1, 2, 3)],
                   diag=[share.get((m, m), 0.0) for m in (1, 2, 3)])
        rec = dict(tau=t, c_C=(cs[t] if t < N else float("nan")))
        for name, v in cls.items():
            rec[name + "_sum"] = sum(v)
            rec[name + "_spread"] = (max(v) - min(v)) / (sum(v) / len(v)) if sum(v) > 0 else 0.0
        # 大きい区画 (m,0) の ξ±
        xi = {}
        for m in (1, 2, 3):
            blk = B.get((m, 0, m))
            if blk:
                xp, xm, res = xi_of(blk)
                xi[m] = (xp, xm, res)
        if xi:
            xp, xm, res = xi[1]
            if xp != 0 and xm != 0:
                rec["mform_residual_log2"] = float(mp.log(res, 2)) if res != 0 else float("-inf")
                rec["log2_ratio"] = float(mp.log(abs(xp) / abs(xm), 2))
                rec["x_diff"] = frac1((mp.arg(xp) - mp.arg(xm)) / (2 * mp.pi))
                rec["x_sum"] = frac1((mp.arg(xp) + mp.arg(xm)) / (2 * mp.pi))
                rec["x_diff_m2"] = frac1((mp.arg(xi[2][0]) - mp.arg(xi[2][1])) / (2 * mp.pi)) if 2 in xi else float("nan")
                rec["x_diff_m3"] = frac1((mp.arg(xi[3][0]) - mp.arg(xi[3][1])) / (2 * mp.pi)) if 3 in xi else float("nan")
        # 小さい区画 (1,2) の ξ±
        blk = B.get((1, 2, 3))
        if blk:
            xp, xm, res = xi_of(blk)
            if xp != 0 and xm != 0:
                rec["small_mform_residual_log2"] = float(mp.log(res, 2)) if res != 0 else float("-inf")
                rec["small_x_diff"] = frac1((mp.arg(xp) - mp.arg(xm)) / (2 * mp.pi))
                rec["small_log2_ratio"] = float(mp.log(abs(xp) / abs(xm), 2))
        rows.append(rec)

    P()
    P("== 1. shares of sum of squares by class of block (m = pair of i, n = pair of j) ==")
    P("tau   big (m,0),m=1..3: sum, spread   small (m,n),m!=n,both nonzero: sum, spread   row m=0: sum   diagonal (m,m): sum   c_C")
    for t in [0, 20, 30, 31, 32, 33, 34, 35, 36, 38, 40, 50, 60, 100, 200, 300, 340, 400]:
        r = rows[t]
        P(f"{t:>4}   {r['big_sum']:.6f}  {r['big_spread']:.1e}   {r['small_sum']:.6f}  {r['small_spread']:.1e}   "
          f"{r['row0_sum']:.3e}   {r['diag_sum']:.3e}   {r['c_C']:.6f}")
    w = [r for r in rows if 40 <= r["tau"] <= 340]
    P(f"tau = 40..340: big sum min {min(r['big_sum'] for r in w):.4f} max {max(r['big_sum'] for r in w):.4f};  "
      f"small sum min {min(r['small_sum'] for r in w):.4f} max {max(r['small_sum'] for r in w):.4f};  "
      f"max spread among the 3 big blocks {max(r['big_spread'] for r in w):.2e}")

    P()
    P("== 2. the big block (1,0): form M_j = a_j I + b_j J, and xi+ / xi- ==")
    P(f"tau = 40..340: max log2(residual of the form / size of the block) = {max(r['mform_residual_log2'] for r in w):.1f};  "
      f"small block (1,2): {max(r['small_mform_residual_log2'] for r in w):.1f}")
    P(f"log2(|xi+|/|xi-|) of the big block over tau = 40..340: min {min(r['log2_ratio'] for r in w):.6f}  max {max(r['log2_ratio'] for r in w):.6f}")
    P(f"same phase difference in the three big blocks: max circular distance of x between m=1 and m=2,3 over tau = 40..340: "
      f"{max(max(circ(r['x_diff'], r['x_diff_m2']), circ(r['x_diff'], r['x_diff_m3'])) for r in w):.3e}")

    P()
    P("== 3. x = (arg xi+ - arg xi-)/2pi of the big block: does it triple each step? ==")
    P("tau    x(tau)      3x(tau) mod 1   x(tau+1)    difference (circular)    x_sum(tau+1) - x_sum(tau) (circular)    c_C(tau)")
    trip = []
    for t in range(0, N):
        a, b = rows[t], rows[t + 1]
        if "x_diff" not in a or "x_diff" not in b:
            continue
        d = circ((3 * a["x_diff"]) % 1.0, b["x_diff"])
        ds = circ(a["x_sum"], b["x_sum"])
        trip.append((t, d, ds))
        if t in (0, 1, 2, 10, 20) or 28 <= t <= 60:
            P(f"{t:>4}   {a['x_diff']:.6f}   {(3 * a['x_diff']) % 1.0:.6f}   {b['x_diff']:.6f}   {d:.3e}   {ds:.3e}   {a['c_C']:.6f}")
    for a_, b_ in ((0, 25), (26, 39), (40, 340)):
        sel = [x for x in trip if a_ <= x[0] <= b_]
        P(f"tau {a_}..{b_}: max |x(tau+1) - 3x(tau)| = {max(x[1] for x in sel):.3e}   max change of x_sum = {max(x[2] for x in sel):.3e}")

    P()
    P("== 4. is c_C a function of x?  (tau = 40..340, 24 bins of x) ==")
    P("bin of x      steps   mean c_C    min       max")
    binrec = []
    for b in range(24):
        sel = [r["c_C"] for r in w if int(r["x_diff"] * 24) % 24 == b]
        if sel:
            P(f"{b / 24:.4f}-{(b + 1) / 24:.4f}   {len(sel):>3}   {np.mean(sel):.4f}   {min(sel):.4f}   {max(sel):.4f}")
            binrec.append(dict(bin=b, n=len(sel), mean=float(np.mean(sel)), min=min(sel), max=max(sel)))
    allc = [r["c_C"] for r in w]
    within = np.sqrt(np.mean([(r["c_C"] - next(b_["mean"] for b_ in binrec if b_["bin"] == int(r["x_diff"] * 24) % 24)) ** 2 for r in w]))
    P(f"std of c_C over all steps {np.std(allc):.4f};  std within bins {within:.4f}")

    P()
    P("== 5. near returns of the shape (|cos| >= 0.99 between unit-size states) against the distance in x ==")
    U = [R.unit_vec(T) for T in st]
    near, far = [], []
    for t in range(40, 341):
        for u in range(t + 1, min(t + 13, 341)):
            cosv = abs(U[t] @ U[u])
            dx = circ(rows[t]["x_diff"], rows[u]["x_diff"])
            (near if cosv >= 0.99 else far).append((cosv, dx, t, u))
    P(f"pairs (tau, tau+k), k = 1..12, tau = 40..340: {len(near)} near returns, {len(far)} others")
    P(f"circular distance of x in near returns: median {np.median([x[1] for x in near]):.4f}  max {max(x[1] for x in near):.4f};  "
      f"in the others: median {np.median([x[1] for x in far]):.4f}  min {min(x[1] for x in far):.4f}")
    P(f"pairs with distance of x below 0.01: {sum(1 for x in near + far if x[1] < 0.01)}, of which near returns: {sum(1 for x in near if x[1] < 0.01)}")

    P()
    P("== 6. steps where x is close to a periodic point p/q of the tripling map (q <= 16, q not divisible by 3), tau = 34..120 ==")
    def order3(q):
        n, v = 1, 3 % q
        while v != 1:
            v = (v * 3) % q
            n += 1
        return n
    for t in range(34, 121):
        x = rows[t]["x_diff"]
        best = None
        for q in range(1, 17):
            if q % 3 == 0:
                continue
            p = round(x * q)
            d = abs(x - p / q)
            if best is None or d < best[0] - 1e-12:
                best = (d, Fraction(p, q))
        if best[0] < 0.004:
            f = best[1]
            per = order3(f.denominator) if f.denominator > 1 else 1
            P(f"   tau {t:>3}: x = {x:.5f}  near {f}  (distance {best[0]:.5f}, period of that point under tripling: {per})   c_C = {rows[t]['c_C']:.4f}")

    # 出力
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("# readout_wobble_pair_blocks_and_phase_tripling_20261214.py\n" + "\n".join(L) + "\n")
    keys = ["tau", "c_C", "big_sum", "big_spread", "small_sum", "small_spread", "row0_sum", "diag_sum", "log2_ratio",
            "x_diff", "x_sum", "x_diff_m2", "x_diff_m3", "mform_residual_log2", "small_x_diff", "small_log2_ratio"]
    with open(OUT + "_per_step.tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(k, "")) for k in keys) + "\n")
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(dict(bins=binrec, tripling=[dict(tau=a, dev=b, dsum=c) for a, b, c in trip]), f, indent=1)

    # 図
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9), dpi=200)
    fig.patch.set_facecolor("white")
    xs_ = [r["x_diff"] for r in w]
    ax = axes[0]
    ax.plot(xs_[:-1], xs_[1:], ls="none", marker="o", ms=3.2, mfc=BLUE, mec="white", mew=0.4, zorder=3)
    for k in range(3):
        ax.plot([k / 3, (k + 1) / 3], [0, 1], color="#b0b0b0", lw=0.8, zorder=1)
    ax.set_xlabel("x(τ)"); ax.set_ylabel("x(τ+1)")
    ax.set_title("Return map of the phase difference\n(grey lines: 3x mod 1)", fontsize=10.5, loc="left", color=INK)
    ax = axes[1]
    ax.plot(xs_, [r["c_C"] for r in w], ls="none", marker="o", ms=3.2, mfc=BLUE, mec="white", mew=0.4, zorder=3)
    ax.set_xlabel("x(τ)"); ax.set_ylabel("c of the inner factor, step τ → τ+1")
    ax.set_title("c against the phase difference", fontsize=10.5, loc="left", color=INK)
    ax = axes[2]
    ts = list(range(34, 101))
    ax.plot(ts, [rows[t]["x_diff"] for t in ts], color=BLUE, lw=0.9, zorder=2)
    ax.plot(ts, [rows[t]["x_diff"] for t in ts], ls="none", marker="o", ms=3.6, mfc=BLUE, mec="white", mew=0.5, zorder=3)
    ax.set_xlabel("step τ"); ax.set_ylabel("x(τ)")
    ax.set_title("x(τ), τ = 34–100 (one dot = one step)", fontsize=10.5, loc="left", color=INK)
    for ax in axes:
        ax.grid(True, color=GRID, lw=0.8, zorder=0); ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color("#b0b0b0")
        ax.tick_params(colors=INK2, labelsize=9)
        ax.xaxis.label.set_color(INK); ax.yaxis.label.set_color(INK)
    fig.suptitle("Inner 8×8×8 factor, τ = 40–340:  x = (arg ξ₊ − arg ξ₋)/2π of the large 2×2×2 block",
                 fontsize=12, color=INK, x=0.012, ha="left")
    fig.text(0.012, 0.012, "Stand-alone run of the inner factor at 1024 bits (matches the saved N = 512 states).  "
             "ξ± are read from the block with index pairs (1, 0, 1).", fontsize=8.5, color=INK2, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.04, 1, 0.93))
    fig.savefig(OUT + ".svg"); fig.savefig(OUT + ".png")
    P("wrote figure")


if __name__ == "__main__":
    main()
