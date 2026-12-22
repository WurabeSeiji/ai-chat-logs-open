#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：粒 1 つを、大きさをそろえ直さずに走らせる。R = |T| を毎歩残す。200 桁。2026-12-22
T → Tri(T) だけを使う（割り算・そろえ直しなし。mpmath の数は指数に上限が無いので、桁あふれしない）。R' = g R³、g = |Tri(T)|/|T|³ は読出しの中だけで計算する。
粒: 位置 2 つ＋空の位置 1 つ、板 4 枚＋空の板 1 枚（同日の 2 万歩の走行と同じ。乱れも同じ式 cos(√2 n)）。
初期値:
  a  R² = 8、位相 0、乱れなし（対照。位相は止まって見える）
  b  R² = 8、帰りの塊に位相（cos = 3/5, sin = 4/5。角は 360° の有理数倍でない）、乱れなし
  c  R² = 8、位相 0、乱れ 2^-8（同日の走行では 96 歩で止まった）
  c+ c の R² を (1 + 2^-20) 倍、c− は (1 − 2^-20) 倍
  d  c と同じ形で、R が最後まで有限に留まるただ 1 つの大きさ： ln R_0 = −Σ_s ln g_s / 3^(s+1)（g_s は形だけで決まるので、形の走行から先に求める）
  R の対数は ln R' = 3 ln R + ln g なので、d 以外は、つり合いからのずれが毎歩 3 倍になる。
読出し: R²、g、Ω（行きと帰りをつないだ回転の角）、粒の外の割合。乱数なし。
出力: results/<このファイル名>.txt、.tsv
"""
import pathlib
import mpmath as mp
import numpy as np

mp.mp.dps = 200
HERE = pathlib.Path(__file__).resolve().parent
STEPS, PL, NS = 150, 5, 3
TXT, ROWS = [], ["run\ttau\tlog10_R2\tR2\tg\tOmega_deg\toutside"]


def say(s):
    TXT.append(s); print(s, flush=True)


def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return [a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0]


U = [[int(i == j) for j in range(4)] for i in range(4)]
E = [np.array([qmul(U[n], U[c]) for c in range(4)], dtype=object).T for n in range(4)]
RI = np.array([qmul(U[c], U[1]) for c in range(4)], dtype=object).T
n2 = lambda M: sum((x * x for x in M.ravel()), mp.mpf(0))


def tri(M):
    out = []
    act = [p for p in range(PL) if any(x != 0 for x in M[p].ravel())]
    for b in range(PL):
        s = np.full((4 * NS, 4 * NS), mp.mpf(0), dtype=object)
        if b in act:
            for p in act:
                s = s + M[p].dot(M[b]).dot(M[p])
        out.append(s)
    return np.array(out, dtype=object)


def start(cos=1, sin=0, e=None, R2=mp.mpf(8)):
    M = np.full((PL, 4 * NS, 4 * NS), mp.mpf(0), dtype=object)
    ph = np.array(U, dtype=object) * cos + RI * sin
    for p in (0, 1):
        M[p][0:4, 4:8] = E[p] * mp.mpf(1)
    for p in (2, 3):
        M[p][4:8, 0:4] = E[p].dot(ph) * mp.mpf(1)
    M = M / mp.sqrt(n2(M))
    if e is not None:
        d = np.array([mp.cos(mp.sqrt(2) * n) for n in range(M.size)], dtype=object).reshape(M.shape)
        M = M + e * d
    return M * mp.sqrt(R2 / n2(M))


def omega(M):
    A, B = M[0][0:4, 4:8].dot(M[2][4:8, 0:4]), M[2][0:4, 4:8].dot(M[0][4:8, 0:4])
    A = A if n2(A) > n2(B) else B
    A = A.dot(E[2].T)
    return float(mp.degrees(mp.acos(max(-1, min(1, sum(A[i, i] for i in range(4)) / (2 * mp.sqrt(n2(A))))))))


def run(name, M, marks):
    r2 = n2(M); lg, line, om, hist = [], [], [], []
    for t in range(STEPS + 1):
        N = tri(M); s2 = n2(N)
        g = mp.sqrt(s2 / r2 ** 3); lg.append(mp.log(g))
        inside = sum(n2(M[p][0:4, 4:8]) + n2(M[p][4:8, 0:4]) for p in range(4))
        o, w = float(1 - inside / r2), omega(M)
        om.append(w); hist.append(r2)
        ROWS.append(f"{name}\t{t}\t{mp.nstr(mp.log10(r2), 12)}\t{mp.nstr(r2, 12)}\t{mp.nstr(g, 12)}\t{w:.6f}\t{o:.3e}")
        if t in marks:
            line.append(f"   {t:3d}: R^2 = {mp.nstr(r2, 9) if mp.mpf('1e-6') < r2 < 10**7 else '10^(' + mp.nstr(mp.log10(r2), 5) + ')'}, g = {mp.nstr(g, 8)}, Omega = {w:.3f}, outside {o:.1e}")
        M, r2 = N, s2
    say(name); [say(x) for x in line]
    return lg, om, hist


def main():
    mk = (0, 1, 2, 5, 10, 20, 40, 60, 70, 80, 85, 90, 95, 100, 120, 150)
    _, _, h = run("a: R^2 = 8, phase 0, no disturbance", start(), (0, 1, 2, 150))
    say(f"   largest |R^2 - 8| over the steps: {mp.nstr(max(abs(x - 8) for x in h), 3)}")
    _, om, h = run("b: R^2 = 8, phase with cos 3/5, no disturbance", start(mp.mpf(3) / 5, mp.mpf(4) / 5), (0, 1, 2, 3, 4, 5, 10, 50, 100, 149, 150))
    say(f"   largest |R^2 - 8| over the steps: {mp.nstr(max(abs(x - 8) for x in h), 3)}; Omega ranges over {min(om):.2f}..{max(om):.2f} deg")
    e = mp.mpf(2) ** -8
    lg, _, _ = run("c: R^2 = 8, disturbance 2^-8", start(e=e), (0, 1, 2, 3, 4, 5, 6, 8, 10, 20, 150))
    run("c+: R^2 = 8(1 + 2^-20), disturbance 2^-8", start(e=e, R2=8 * (1 + mp.mpf(2) ** -20)), (0, 1, 2, 3, 5, 10))
    run("c-: R^2 = 8(1 - 2^-20), disturbance 2^-8", start(e=e, R2=8 * (1 - mp.mpf(2) ** -20)), (0, 1, 2, 3, 5, 10))
    l0 = -sum(x / mp.mpf(3) ** (s + 1) for s, x in enumerate(lg)) - lg[-1] / (2 * mp.mpf(3) ** len(lg))
    say(f"   the only size that stays finite for the shape of c: R^2 = {mp.nstr(mp.exp(2 * l0), 15)}; g at the last two steps {mp.nstr(mp.exp(lg[-2]), 12)}, {mp.nstr(mp.exp(lg[-1]), 12)}")
    run("d: the same shape with that size", start(e=e, R2=mp.exp(2 * l0)), mk)


main()
base = HERE / "results" / pathlib.Path(__file__).stem
pathlib.Path(str(base) + ".txt").write_text("\n".join(TXT) + "\n", encoding="utf-8")
pathlib.Path(str(base) + ".tsv").write_text("\n".join(ROWS) + "\n", encoding="utf-8")
