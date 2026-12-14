#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
τ = 33 の谷の手前の「育つ比」と、谷のあとの揺れている区間（τ = 34〜356）の周期を読む。2026-12-14

問い（木原さん、12/14）: τ = 33 の深い谷は m/n のロックのときによく見られる特性ではないか。
                         31, 32, 33 あたりに特異な値があるのではないか。

A 部  表の状態 P（τ = 0 の区画 (0,0,0) の 64 個、±1）のまわりで Tri を線形化する（走行ではなく、写像そのものの計算）。
        J[δ] = M(δ,P,P) + M(P,δ,P) + M(P,P,δ),  Tri(P) = λ P
      J の固有値 μ を全部出し、μ/λ（1 歩あたりの、表に対する相対的な育ち方）を一覧にする。
      複素数の固有値は、大きさと偏角（2π に対する割合）を出す。
B 部  実測の c（軌跡、毎歩）から、表の値 −k·a からのずれ d(τ) を出し、d(τ+1)/d(τ) を毎歩並べる。
      N = 512 は k = 3、N = 64 は k = 2。あわせて、保存済みの読出しにある Q の割合の区間ごとの倍率も出す。
C 部  揺れている区間の c（N = 512 は c + 2a、N = 64 は c + a。どちらも内側の因子 1 個の分）について、
      自己相関（ずらし 1〜12）とパワースペクトルの上位の周波数を、全体と 3 つの窓で出す。
      平均は引くが、ほかの整形（窓関数・平滑化）はしない。

入力:
  状態ファイル τ = 0（P を取るため）
  results/readout_sum_of_squares_step_increment_from_trajectory_20261214_N64.tsv / _N512.tsv
  results/readout_inner_8x8x8_factor_tri_decomposition_20261214.json
出力:
  results/readout_growth_ratio_linearization_and_wobble_spectrum_20261214.txt / .json
使い方: python3 readout_growth_ratio_linearization_and_wobble_spectrum_20261214.py
"""
import csv
import json
import math
import os
from fractions import Fraction

import numpy as np

import readout_inner_8x8x8_factor_tri_decomposition_20261214 as inner

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(RES, "readout_growth_ratio_linearization_and_wobble_spectrum_20261214")
A_CONST = 12 - 2 * math.log2(6)
L = []


def P(s=""):
    L.append(s)
    print(s, flush=True)


def frac(x, den=64, tol=2e-5):
    f = Fraction(x).limit_denominator(den)
    return f"{f.numerator}/{f.denominator}" if abs(float(f) - x) < tol else "-"


def part_A():
    P("== A: linearization of Tri at the table state P (inner 8x8x8, 64 cells of +-1) ==")
    raw = inner.read_low_cells(inner.state_path(0), 8)
    C = inner.to_mpf(raw)
    vmax = max(abs(v) for v in C.values())
    Pd = {k: (1.0 if v > 0 else -1.0) for k, v in C.items() if abs(v) > vmax / 2}
    eq = all(abs(v) == vmax for k, v in C.items() if k in Pd)
    P(f"cells of P: {len(Pd)}   all the same magnitude: {eq}   other cells at tau=0: {len(C) - len(Pd)} (the seed)")
    T = inner.tri3(Pd, Pd, Pd)
    lam = {round(T[k] / Pd[k], 9) for k in Pd}
    off = [k for k in T if k not in Pd and abs(T[k]) > 1e-9]
    P(f"Tri(P) = lambda P with lambda in {sorted(lam)}   cells of Tri(P) outside P: {len(off)}")
    # Tri(P) はマスごとに ±6 倍になりうる（符号の並びが変わる）。P0 = P, P_{n+1} = Tri(P_n)/6 をたどり、
    # 符号の並びが元に戻る（全体の符号を除いて）までの歩数 = 周期を出す。
    orbit = [Pd]
    period = None
    for n in range(1, 25):
        Tn = inner.tri3(orbit[-1], orbit[-1], orbit[-1])
        nxt = {k: round(v / 6.0) for k, v in Tn.items() if abs(v) > 1e-9}
        assert set(nxt) == set(Pd) and all(abs(v) == 1 for v in nxt.values()), "Tri(P_n) is not +-6 on the same 64 cells"
        nxt = {k: float(v) for k, v in nxt.items()}
        flips = sum(1 for k in Pd if nxt[k] != orbit[-1][k])
        same0 = all(nxt[k] == Pd[k] for k in Pd)
        neg0 = all(nxt[k] == -Pd[k] for k in Pd)
        P(f"   step {n}: cells whose sign differs from the previous step: {flips}   equal to P0: {same0}   equal to -P0: {neg0}")
        if same0 or neg0:
            period = n
            break
        orbit.append(nxt)
    P(f"period of the sign pattern (up to an overall sign): {period}")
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
        return J

    Mono = np.eye(512)
    for Q in orbit[:period]:
        Mono = (jac(Q) / 6.0) @ Mono          # 1 歩ごとに表の倍率 6 で割る（表に対する相対的な育ち方）
    ev = np.linalg.eigvals(Mono)
    P(f"monodromy over {period} step(s), divided by 6 per step: 512 x 512.  max |imag| of eigenvalues: {np.max(np.abs(ev.imag)):.3e}")
    groups = {}
    for z in ev:
        mag = abs(z) ** (1.0 / period)        # 1 歩あたりの大きさ
        arg = abs(math.atan2(z.imag, z.real)) / (2 * math.pi) / period
        key = (round(mag, 5), round(arg, 5))
        groups[key] = groups.get(key, 0) + 1
    P("per-step growth relative to the table:  magnitude   as a fraction   (argument over the period)/(2 pi)/period   multiplicity")
    recs = []
    for (mag, arg), n in sorted(groups.items(), key=lambda kv: (-kv[0][0], kv[0][1])):
        P(f"   {mag:>10.5f}   {frac(mag):>7}   {arg:>9.5f}   {n}")
        recs.append(dict(abs=mag, abs_fraction=frac(mag), arg_over_2pi_per_step=arg, multiplicity=n))
    lam = 6.0
    P("(the value 3 is the change of overall size along the table itself, not a change of shape.)")
    P()
    return dict(lam=lam, period=period, spectrum=recs)


def load_c(n):
    d = {}
    with open(os.path.join(RES, f"readout_sum_of_squares_step_increment_from_trajectory_20261214_N{n}.tsv"), encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            d[int(row["tau"])] = float(row["c"])
    return d


def part_B(cs):
    P("== B: growth of the deviation from the table value, per step (measured c from the trajectory) ==")
    P("d(tau) = c(tau) + k a  (k = 3 for N=512, 2 for N=64).  c(tau) is the step tau-1 -> tau.  25/9 = %.9f" % (25 / 9))
    P("tau    N=512: d(tau)      d(tau)/d(tau-1)      N=64: d(tau)      d(tau)/d(tau-1)")
    rec = []
    for t in range(8, 36):
        row = [t]
        s = f"{t:>3}"
        for n, k in ((512, 3), (64, 2)):
            d1 = cs[n][t] + k * A_CONST
            d0 = cs[n][t - 1] + k * A_CONST
            ratio = d1 / d0 if abs(d0) > 2e-11 else float("nan")
            s += f"   {d1:+.6e}   {ratio:>12.6f}   "
            row += [d1, ratio]
        P(s)
        rec.append(row)
    q = {r["tau"]: r["Q_fraction"] for r in json.load(open(os.path.join(RES, "readout_inner_8x8x8_factor_tri_decomposition_20261214.json"), encoding="utf-8"))["rows"]}
    P()
    P("Share of Q in sum C^2 (saved readout of the inner factor), factor per step over each interval:")
    qrec = []
    for a, b in ((0, 1), (1, 2), (2, 10), (10, 20), (20, 30), (30, 31), (31, 32), (32, 33), (33, 34)):
        f = (q[b] / q[a]) ** (1 / (b - a))
        P(f"   tau {a:>2} -> {b:>2}:  {q[a]:.9e} -> {q[b]:.9e}   factor per step {f:.9f}   {frac(f, 200, 1e-9)}")
        qrec.append(dict(tau_from=a, tau_to=b, factor=f, fraction=frac(f, 200, 1e-9)))
    P()
    return dict(per_step=rec, q_share=qrec)


def spectrum(x):
    x = np.asarray(x) - np.mean(x)
    n = len(x)
    pw = np.abs(np.fft.rfft(x)) ** 2
    fr = np.fft.rfftfreq(n)
    order = np.argsort(pw[1:])[::-1][:6] + 1
    tot = pw[1:].sum()
    return [(float(fr[i]), float(pw[i] / tot)) for i in order]


def part_C(cs):
    P("== C: the wobbling interval (tau = 40..356): autocorrelation and power spectrum of the inner-factor c ==")
    out = {}
    for n, k in ((512, 2), (64, 1)):
        ser = {t: cs[n][t] + k * A_CONST for t in range(34, 357)}
        x = np.array([ser[t] for t in range(40, 357)])
        P(f"-- N={n}: c + {k}a,  tau = 40..356 ({len(x)} steps)   mean {x.mean():.6f}   min {x.min():.6f}   max {x.max():.6f}   std {x.std():.6f}")
        xc = x - x.mean()
        ac = [float(np.dot(xc[:-lag], xc[lag:]) / np.dot(xc, xc)) for lag in range(1, 13)]
        P("   autocorrelation at lag 1..12: " + "  ".join(f"{v:+.3f}" for v in ac))
        rec = dict(mean=float(x.mean()), std=float(x.std()), autocorr=ac, windows=[])
        for a, b in ((40, 356), (40, 140), (140, 250), (250, 356)):
            xs = np.array([ser[t] for t in range(a, b + 1)])
            sp = spectrum(xs)
            P(f"   tau {a}..{b}: top frequencies (cycles per step : share of power : period in steps : nearby fraction)")
            for f, p in sp:
                P(f"        {f:.5f} : {p:.3f} : {1 / f:.3f} : {Fraction(f).limit_denominator(40)}")
            rec["windows"].append(dict(tau_from=a, tau_to=b, peaks=sp))
        out[f"N={n}"] = rec
    # 2 つの系の比較
    d = [(cs[512][t] + 2 * A_CONST) - (cs[64][t] + A_CONST) for t in range(1, 357)]
    first = next((t for t, v in zip(range(1, 357), d) if abs(v) > 1e-6), None)
    P(f"-- difference (N=512 inner c) - (N=64 inner c): first step with |difference| > 1e-6 is tau = {first}; "
      f"max |difference| over tau = 40..356 is {max(abs(v) for v in d[39:]):.4f}")
    out["first_step_differ"] = first
    P()
    return out


def main():
    cs = {n: load_c(n) for n in (64, 512)}
    res = dict(A=part_A(), B=part_B(cs), C=part_C(cs))
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("# readout_growth_ratio_linearization_and_wobble_spectrum_20261214.py\n" + "\n".join(L) + "\n")
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
