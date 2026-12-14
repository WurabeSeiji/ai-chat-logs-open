#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
内側の 8×8×8 の因子だけを単独で走らせ、N = 512 の保存済み状態と照合し（対照実験）、
形の再帰（何歩で同じ形に戻るか）を読む。2026-12-14

問い（木原さん、12/14）: τ = 33 の谷は m/n のロックのときによく見られる特性ではないか。
                         c という 1 つの数では位相の関係が見えないので、形そのものを読む。

走行（新規・小さい）:
  初期値 = N = 512 の τ = 0 の状態の、区画 (0,0,0) の 8×8×8（65 個）。乱数・割り算・正規化なし。
  毎歩 T ← Tri(T) をそのまま掛ける（指数は mpmath の任意の大きさの整数で持つので、規格化しない）。
  精度 512 ビットと 1024 ビットの 2 本、τ = 0..400。
対照実験:
  (1) 単独走行（512 ビット）と、N = 512 の保存済み状態の区画 (0,0,0) を、保存のある全ての歩で比べる
      （区画全体に共通の定数倍だけ合わせ、マスごとの相対差の最大を log2 で出す）。
  (2) 単独走行の c_C（毎歩）と、軌跡の実測 c(τ+1) + 2a を毎歩比べる。
  (3) 単独走行の 512 ビットと 1024 ビットを毎歩比べる（丸めの違いがいつ形に出るか）。
読出し:
  (4) 表のまわりの線形化（2 歩の周期）の 4 つの固有空間（倍率 3、5/3、1、1/3）への射影の大きさを毎歩出す。
  (5) 形の再帰：大きさを 1 にそろえた状態 Ĉ(τ) と Ĉ(τ+k) の |cos|（k = 1..12）。
      あわせて、番号によらない量として、|値| を大きい順に並べた列どうしの |cos| も出す。
入力: N = 512 の保存済み状態（τ = 0..400 の保存点）、軌跡からの c の TSV
出力: results/run_inner_8x8x8_alone_control_and_shape_recurrence_20261214.txt / .json
      results/run_inner_8x8x8_alone_per_step_20261214.tsv（毎歩の c_C、射影、再帰）
使い方: python3 run_inner_8x8x8_alone_control_and_shape_recurrence_20261214.py
"""
import csv
import json
import math
import os
import time

import mpmath as mp
import numpy as np

import readout_inner_8x8x8_factor_tri_decomposition_20261214 as inner

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(RES, "run_inner_8x8x8_alone_control_and_shape_recurrence_20261214")
STEPS = 400
A_CONST = 12 - 2 * math.log2(6)
LAGS = list(range(1, 13))
L = []


def P(s=""):
    L.append(s)
    print(s, flush=True)


def exact_initial():
    raw = inner.read_low_cells(inner.state_path(0), 8)
    emin = min(e for m, e in raw.values())
    return {k: m * (1 << (e - emin)) for k, (m, e) in raw.items()}      # 整数（共通の 2 の冪を除いた厳密値）


def run(prec, init_int):
    """戻り値: 各歩の状態（mpf の辞書）のリストと、毎歩の c_C。"""
    mp.mp.prec = prec
    T = {k: mp.mpf(v) for k, v in init_int.items()}
    states, cs = [T], []
    for _ in range(STEPS):
        n2 = mp.fsum(v * v for v in T.values())
        Tn = inner.tri3(T, T, T)
        Tn = {k: v for k, v in Tn.items() if v != 0}
        # c_C = log2( ΣTri(T)² ÷ (ΣT²)³ )。対数どうしの引き算は 3^τ 桁の数の差になって桁落ちするので、
        # 読出しの側で比を取ってから対数にする（状態には触らない。2026-12-14 に直した）。
        cs.append(float(mp.log(mp.fsum(v * v for v in Tn.values()) / n2 ** 3, 2)))
        T = Tn
        states.append(T)
    return states, cs


def unit_vec(T):
    vmax = max(abs(v) for v in T.values())
    x = np.zeros(512)
    for (i, j, k), v in T.items():
        x[(i * 8 + j) * 8 + k] = float(v / vmax)
    return x / np.linalg.norm(x)


def rel_dev_log2(Aa, Bb):
    """共通の定数倍を合わせたあとの差を、最大のマスの大きさで割ったものの最大（log2）。
    片方にしかないマスは、もう片方を 0 として数える。
    （はじめはマスごとの相対差で比べたが、丸めの残りかすだけの小さなマスに引きずられて意味のない値になった。）"""
    ref = max(Aa, key=lambda k: abs(Aa[k]))
    if ref not in Bb:
        return None
    s = Bb[ref] / Aa[ref]
    big = abs(Bb[ref])
    dev = max(abs(Bb.get(k, 0) - s * Aa.get(k, 0)) for k in set(Aa) | set(Bb)) / big
    return float(mp.log(dev, 2)) if dev != 0 else float("-inf")


def projectors():
    """表 P0（τ = 0 の 64 個の符号）と P1 = Tri(P0)/6 のまわりの、2 歩の線形化の固有空間への射影。"""
    raw = inner.read_low_cells(inner.state_path(0), 8)
    C = {k: m * 2.0 ** 0 * (1 if m > 0 else 1) for k, (m, e) in raw.items()}
    big = max(abs(m).bit_length() + e for m, e in raw.values())
    P0 = {k: (1.0 if m > 0 else -1.0) for k, (m, e) in raw.items() if abs(m).bit_length() + e >= big - 1}
    T1 = inner.tri3(P0, P0, P0)
    P1 = {k: float(round(v / 6.0)) for k, v in T1.items() if abs(v) > 1e-9}
    idx = lambda i, j, k: (i * 8 + j) * 8 + k

    def jac(Q):
        J = np.zeros((512, 512))
        for i in range(8):
            for j in range(8):
                for k in range(8):
                    d = {(i, j, k): 1.0}
                    col = inner.add(inner.tri3(d, Q, Q), inner.tri3(Q, d, Q), inner.tri3(Q, Q, d))
                    for (a_, b_, c_), v in col.items():
                        J[idx(a_, b_, c_), idx(i, j, k)] = v
        return J / 6.0

    J0, J1 = jac(P0), jac(P1)
    vals = [9.0, 25.0 / 9.0, 1.0, 1.0 / 9.0]           # 2 歩あたりの倍率（1 歩あたり 3、5/3、1、1/3）
    out = []
    for M in (J1 @ J0, J0 @ J1):                       # 偶数の歩（P0 の符号）用、奇数の歩（P1 の符号）用
        prs = []
        for lam in vals:
            Pr = np.eye(512)
            for mu in vals:
                if mu != lam:
                    Pr = Pr @ (M - mu * np.eye(512)) / (lam - mu)
            prs.append(Pr)
        out.append(prs)
    resid = max(np.max(np.abs(sum(prs) - np.eye(512))) for prs in out)
    return out, len(P0), resid


def main():
    t0 = time.time()
    init = exact_initial()
    P(f"initial state: inner 8x8x8 of outer block (0,0,0) of the N=512 state at tau=0, {len(init)} cells, exact integers")
    st512, c512 = run(512, init)
    P(f"run at 512 bits done ({time.time() - t0:.0f}s);  cells at tau=400: {len(st512[-1])}")
    st1024, c1024 = run(1024, init)
    P(f"run at 1024 bits done ({time.time() - t0:.0f}s);  cells at tau=400: {len(st1024[-1])}")
    mp.mp.prec = 1100

    # (1) 保存済み状態との照合
    P()
    P("== (1) control: stand-alone run (512 bits) vs the saved N=512 states, inner 8x8x8 of outer block (0,0,0) ==")
    P("tau   cells(saved)  cells(alone)   log2 of (max difference after matching one common factor / largest cell)   (same with the 1024-bit run)")
    ctrl = []
    for tau in inner.TAUS:
        pth = inner.state_path(tau)
        if pth is None or tau > STEPS:
            continue
        E = inner.to_mpf(inner.read_low_cells(pth, 8))
        d5 = rel_dev_log2(E, st512[tau])
        d10 = rel_dev_log2(E, st1024[tau])
        P(f"{tau:>4}   {len(E):>5}  {len(st512[tau]):>5}   {('%.2f' % d5) if d5 is not None else 'None':>10}   {('%.2f' % d10) if d10 is not None else 'None':>10}")
        ctrl.append(dict(tau=tau, saved_cells=len(E), alone_cells=len(st512[tau]), dev512_log2=d5, dev1024_log2=d10))

    # (2) 実測の c との照合（毎歩）
    meas = {}
    with open(os.path.join(RES, "readout_sum_of_squares_step_increment_from_trajectory_20261214_N512.tsv"), encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            meas[int(row["tau"])] = float(row["c"]) + 2 * A_CONST
    P()
    P("== (2) control: c_C of the stand-alone run (step tau -> tau+1) vs measured c(tau+1) + 2a of the N=512 run, every step ==")
    d5 = [c512[t] - meas[t + 1] for t in range(STEPS)]
    d10 = [c1024[t] - meas[t + 1] for t in range(STEPS)]
    for name, d in (("512-bit run", d5), ("1024-bit run", d10)):
        first = next((t for t, v in enumerate(d) if abs(v) > 1e-9), None)
        P(f"{name}: first step tau with |difference| > 1e-9: {first};  max |difference| over tau < that step: "
          f"{max(abs(v) for v in d[:first if first is not None else STEPS]):.3e};  max |difference| overall: {max(abs(v) for v in d):.4f}")
    # (3) 512 と 1024
    P()
    P("== (3) stand-alone 512-bit run vs stand-alone 1024-bit run ==")
    dd = [rel_dev_log2(st1024[t], st512[t]) for t in range(STEPS + 1)]
    marks = [0, 10, 20, 30, 33, 40, 50, 60, 80, 100, 150, 200, 250, 300, 320, 340, 350, 360, 370, 380, 400]
    P("tau : log2 of (max difference / largest cell)")
    P("   " + "   ".join(f"{t}: {('%.1f' % dd[t]) if dd[t] not in (None,) else 'None'}" for t in marks))
    firstc = next((t for t in range(STEPS) if abs(c512[t] - c1024[t]) > 1e-9), None)
    P(f"first step where c_C of the two runs differ by more than 1e-9: {firstc}")
    for name, cs in (("512-bit", c512), ("1024-bit", c1024)):
        flat = next((t for t in range(40, STEPS) if abs(cs[t] - (-2.0)) < 1e-3), None)
        P(f"{name} run: first step tau >= 40 with c_C within 1e-3 of -2 (the 8-cell form): {flat};  c_C at tau=399: {cs[STEPS - 1]:.9f};  "
          f"cells within 1 bit / 8 bits / 64 bits of the max at tau=400: "
          + "/".join(str(sum(1 for v in (st512 if name == '512-bit' else st1024)[STEPS].values()
                                 if abs(v) * 2 ** b >= max(abs(w) for w in (st512 if name == '512-bit' else st1024)[STEPS].values())))
                     for b in (1, 8, 64)))

    # (4) 固有空間への射影、(5) 再帰
    prs, n_table, resid = projectors()
    P()
    P("== (4) size of the projections onto the 4 eigenspaces of the linearization (per-step factors 3, 5/3, 1, 1/3) ==")
    P(f"cells of the table: {n_table};  max |sum of projectors - identity|: {resid:.2e}")
    rows = []
    for name, sts, cs in (("512", st512, c512), ("1024", st1024, c1024)):
        U = [unit_vec(T) for T in sts]
        S = [np.sort(np.abs(u))[::-1] for u in U]
        for t in range(STEPS + 1):
            pr = prs[t % 2]
            proj = [float(np.linalg.norm(p @ U[t]) ** 2) for p in pr]
            rec = [float(abs(U[t] @ U[t + k])) if t + k <= STEPS else float("nan") for k in LAGS]
            recs = [float(S[t] @ S[t + k]) if t + k <= STEPS else float("nan") for k in LAGS]
            rows.append(dict(run=name, tau=t, c_C=(cs[t] if t < STEPS else float("nan")), proj=proj, rec=rec, rec_sorted=recs))
    r5 = [r for r in rows if r["run"] == "512"]
    P("tau    |proj|^2 on: table(3)   5/3        1          1/3        (512-bit run)")
    for t in list(range(0, 3)) + [10, 20] + list(range(26, 46)) + [50, 60, 100, 200, 300, 350, 360, 400]:
        p = r5[t]["proj"]
        P(f"{t:>4}   " + "   ".join(f"{v:.3e}" for v in p))
    P()
    P("== (5) recurrence of the shape: |cos| between the unit-size state at tau and at tau+k (512-bit run) ==")
    P("tau   " + "  ".join(f"k={k:<3}" for k in LAGS))
    for t in [0, 10, 20, 26, 28] + list(range(30, 61)):
        P(f"{t:>4}  " + "  ".join(f"{v:.3f}" for v in r5[t]["rec"]))
    P()
    P("mean of |cos| by lag k over windows (512-bit run / 1024-bit run), and the same for the sorted-|value| profile (index-free)")
    summ = {}
    for name in ("512", "1024"):
        rr = [r for r in rows if r["run"] == name]
        for a, b in ((0, 20), (40, 140), (140, 250), (250, 340), (365, 388)):
            m1 = [float(np.nanmean([rr[t]["rec"][i] for t in range(a, b + 1)])) for i in range(len(LAGS))]
            m2 = [float(np.nanmean([rr[t]["rec_sorted"][i] for t in range(a, b + 1)])) for i in range(len(LAGS))]
            P(f"run {name:>4} tau {a:>3}..{b:<3} |cos| state : " + "  ".join(f"{v:.3f}" for v in m1))
            P(f"run {name:>4} tau {a:>3}..{b:<3} sorted prof.: " + "  ".join(f"{v:.3f}" for v in m2))
            summ[f"{name}:{a}-{b}"] = dict(state=m1, sorted_profile=m2)
    P()
    P("== (6) near returns: grouping of the unit-size states by |cos| >= threshold (greedy, in order of tau), tau = 34..340 ==")
    clus = {}
    for name in ("512", "1024"):
        sts = st512 if name == "512" else st1024
        U = [unit_vec(T) for T in sts]
        for thr in (0.99, 0.999):
            reps, labels = [], []
            for t in range(34, 341):
                hit = next((i for i, r in enumerate(reps) if abs(U[t] @ U[r]) >= thr), None)
                if hit is None:
                    reps.append(t)
                    hit = len(reps) - 1
                labels.append(hit)
            sizes = sorted((labels.count(i) for i in range(len(reps))), reverse=True)
            P(f"run {name:>4}  threshold {thr}: {len(reps)} groups for {len(labels)} steps;  sizes of the 12 largest: {sizes[:12]};  "
              f"steps in groups of size 1: {sizes.count(1)}")
            if thr == 0.99:
                P("      group label by step, tau = 34..113: " + " ".join(str(v) for v in labels[:80]))
            clus[f"{name}:{thr}"] = dict(groups=len(reps), sizes=sizes, labels=labels, first_tau=reps)
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("# run_inner_8x8x8_alone_control_and_shape_recurrence_20261214.py\n" + "\n".join(L) + "\n")
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(dict(control_saved_states=ctrl, recurrence_means=summ, near_return_groups=clus,
                       c_diff_512=d5, c_diff_1024=d10), f, indent=1, ensure_ascii=False)
    with open(os.path.join(RES, "run_inner_8x8x8_alone_per_step_20261214.tsv"), "w", encoding="utf-8") as f:
        f.write("run_bits\ttau\tc_C\tproj_table\tproj_5over3\tproj_1\tproj_1over3\t" + "\t".join(f"rec_k{k}" for k in LAGS)
                + "\t" + "\t".join(f"recsorted_k{k}" for k in LAGS) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in [r["run"], r["tau"], r["c_C"]] + r["proj"] + r["rec"] + r["rec_sorted"]) + "\n")
    P(f"done ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
