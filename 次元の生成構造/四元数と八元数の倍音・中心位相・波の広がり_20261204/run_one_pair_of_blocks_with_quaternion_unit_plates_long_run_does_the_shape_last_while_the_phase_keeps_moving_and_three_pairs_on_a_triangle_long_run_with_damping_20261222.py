#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：粒（向かい合う 1 組の塊）1 つは、乱れを入れても形を保ったまま位相が動き続けるか。三角形の 3 つの粒は、減衰つきで動き続けるか。長い走行。2026-12-22
同日の run_three_pairs_… の make, F, readout などを読み込んで使う。乱数なし（乱れは cos(√2 n) など、成分の番号 n の決まった式）。
A. 粒 1 つ、減衰なし、20,000 歩。乱れの大きさ 2^-40, 2^-30, 2^-20, 2^-14, 2^-10, 2^-8, 2^-7 と 0、乱れの形 3 通り（cos(√2 n), cos(√3 n), cos(√5 n)）。位置は粒の 2 つ＋空の 1 つ、板は 4 枚＋空の 1 枚。
   読む量: 粒の外の割合（最大）、塊 1 つずつの 4×4 が「回転の定数倍」からどれだけ外れるか、4 枚の強さの割合（最小と最大）、
           行きと帰りをつないだ積 X_0 Y_2（位置の読み方の取り替えで、共役だけ変わる）の回転角 Ω（0..180°。角の余弦 = tr/(4|·|)）の、2 歩ごとの変化。
B. 三角形の 3 つの粒、減衰つき（κ = 1/2, 1/4, 1/8）、乱れなしと、右掛け R と可換な乱れ（2^-20）と、一般の乱れ（2^-20）。20,000 歩。動きが止まった歩（1 歩の変化が 10^-9 を下回った最初の歩）。
出力: results/<このファイル名>.txt
"""
import importlib.util, pathlib, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("t", HERE / "run_three_pairs_of_blocks_with_quaternion_unit_plates_on_a_triangle_a_chain_or_apart_two_body_and_three_body_phases_with_and_without_damping_20261222.py")
R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def omega(M):
    A = M[0, 0:4, 4:8] @ M[2, 4:8, 0:4]
    B = M[2, 0:4, 4:8] @ M[0, 4:8, 0:4]
    A = A if np.linalg.norm(A) > np.linalg.norm(B) else B
    A = A @ (R.E[2].T)                                  # 1·j の因子を外す
    return np.degrees(np.arccos(np.clip(np.trace(A) / (2 * np.linalg.norm(A)), -1, 1)))


def part_a(steps=20000):
    say(f"A. one pair, no damping, {steps} steps")
    for irr in (2, 3, 5):
        for e in (0, -40, -30, -20, -14, -10, -8, -7):
            if e == 0 and irr != 2:
                continue
            M = R.make([(0, 1)], [0], [0], 3, 5)
            if e:
                M = M + 2.0 ** e * np.cos(np.sqrt(irr) * np.arange(M.size)).reshape(M.shape)
            M /= np.linalg.norm(M)
            out, bad, shr, om, stop = 0.0, 0.0, [1.0, 0.0], [], None
            late = {}
            for t in range(steps + 1):
                b = np.stack([M[:4, 0:4, 4:8], M[:4, 4:8, 0:4]])
                o = 1 - (b ** 2).sum()
                n = (b ** 2).sum(axis=(2, 3)); big = n > 1e-6
                w = max(np.abs(b[q] @ b[q].T / n[q] - np.eye(4) / 4).max() for q in zip(*np.nonzero(big)))
                pl = n.sum(axis=0)
                if t >= 10:
                    out, bad, shr = max(out, o), max(bad, w), [min(shr[0], pl.min()), max(shr[1], pl.max())]
                om.append(omega(M))
                x = R.F(M)
                if stop is None and R.dist(x, M) < 1e-9:
                    stop = t
                M = x
            om = np.array(om); d = np.abs(np.diff(om[-2001::2]))
            say(f"   disturbance cos(sqrt{irr} n) x {'0' if not e else f'2^{e}'}: outside the pair, largest after step 10: {out:.1e}; blocks off a multiple of a rotation: {bad:.1e}; share of a plate {shr[0]:.4f}..{shr[1]:.4f}; angle Omega at 0,10,20,100,1000,20000: "
                + ", ".join(f"{om[t]:.2f}" for t in (0, 10, 20, 100, 1000, steps)) + f"; last 2000 steps: Omega from {om[-2001:].min():.2f} to {om[-2001:].max():.2f}, mean change in 2 steps {d.mean():.2f}; stops at step {stop}")


def part_b(steps=20000):
    say(f"\nB. three pairs on a triangle with damping, {steps} steps")
    pairs = R.LAY["ring"]
    big = np.kron(np.eye(3), R.RI)
    for name, fw, psi in (("Phi 50", (50, 0, 0), (0, 0, 0)), ("psi 10,20,-30 Phi 50", (50, 0, 0), (10, 20, -30))):
        f = np.radians(fw); b = np.radians(psi) - f
        for kind in ("none", "commuting with R", "general"):
            for k in (.5, .25, .125):
                M = R.make(pairs, f, b, 3); X = R.noise(M.shape)
                if kind == "commuting with R":
                    X = (X - big @ X @ big) / 2
                if kind != "none":
                    M = M + 2.0 ** -20 * X
                M /= np.linalg.norm(M)
                stop, mv, st = None, [], []
                for t in range(steps):
                    x = (1 - k) * M + k * R.F(M); x /= np.linalg.norm(x)
                    q = R.dist(x, M)
                    if q < 1e-9 and stop is None:
                        stop = t
                    if t >= steps - 1000:
                        mv.append(q); st.append(R.readout(x, pairs, True)[0])
                    M = x
                st = np.array(st); off = np.abs(M @ big - big @ M).max()
                say(f"   {name}, disturbance {kind}, kappa {k:g}: stops at step {stop}; last 1000 steps: change per step {min(mv):.1e}..{max(mv):.1e}, strengths of the pairs " + ", ".join(f"{a:.2f}..{c:.2f}" for a, c in zip(st.min(axis=0), st.max(axis=0))) + f"; part not commuting with R {off:.1e}")


part_a(); part_b()
(HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text("\n".join(TXT) + "\n", encoding="utf-8")
