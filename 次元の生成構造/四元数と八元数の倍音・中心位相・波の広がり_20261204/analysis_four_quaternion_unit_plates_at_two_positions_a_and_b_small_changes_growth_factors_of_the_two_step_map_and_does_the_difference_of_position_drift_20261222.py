#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：四元数の 4 枚の板（1, i は位置 a、j, k は位置 b）に小さな変化を加えたとき、差 d = b − a はゆっくり進むか、形が先に崩れるか。2026-12-22
状態: M_0 = S^a ⊗ 1、M_1 = S^a ⊗ i、M_2 = S^b ⊗ j、M_3 = S^b ⊗ k（S は長さ L の 1 ずらし）。a = −m、b = +m（d = 2m。和が 0 なので全体の位置は動かない）。変化がなければ d → −d → d。
手の展開（波の角 θ、z_b = もとの値 × e^(u_b)）: s = u0+u1、t = u2+u3、p = u0−u1、q = u2−u3 として
   s' = s+2t、t' = t+2s（s+t は 3 倍 ＝ 全体の大きさと位置の和、s−t は −1 倍 ＝ 差 d）、p の 2 歩の倍率は 5 − 4cos(2dθ)、q も同じ。
   u0 = u1、u2 = u3 の範囲では、z0/z2 の比は毎歩ちょうど逆数になる（厳密）。この範囲では d は 2 歩ごとに見て決して動かない。
A. 2 歩の写像の 1 次の倍率を、板 4 枚の全成分（4L × 4 × 4L）と空の板 1 枚（4L × 4L）で数値で出す。全体の大きさの 9 倍（2 歩）と比べる。L = 5, 7、d = 2。
   倍率は、全体の大きさで割った比に対するもの（全体の大きさの方向だけが 9、比としては動かない）。
B. 小さな変化 ε = 2^-20, 2^-21 を入れた走行（倍精度、もとの Tri、L = 16、d = 2 と 4）。偶数歩で、各波の z_b の比から d を読み（位相の傾き、単位はマス）、形のそろい方（各板の波の強さの最小÷最大）を書く。
   入れ方: one = 板 0 の本体の塊 1 つを (1+ε) 倍、near1 = 板 0 の隣の位置の塊 1 つに ε、near = 板 0 の隣の位置の全部の行に ε、both = 板 0 と板 1 の両方に near、mix = 板 0 の本体の全部の行に単位 j を ε。
C. one の行き着いた先：τ = 40 の 0 でない塊（行の位置 → 列の位置、板ごと）と、2 歩後との一致。
乱数なし。出力: results/<このファイル名>.txt
"""
import collections, importlib.util, pathlib, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("q", HERE / "analysis_cycles_times_quaternion_units_noncommuting_plates_does_the_ratio_of_two_waves_move_and_does_the_shape_survive_lengths_5_7_16_20261222.py")
src = pathlib.Path(sp.origin).read_text(encoding="utf-8").rsplit("\nmain()", 1)[0]
Q = {"__name__": "q", "__file__": sp.origin}
exec(compile(src, sp.origin, "exec"), Q)
E = [e.astype(float) for e in Q["E"]]
TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def tri(M):
    return sum(m @ M @ m for m in M)


def base(L, m):
    P = lambda n: np.roll(np.eye(L), n % L, axis=1)
    return np.array([np.kron(P(-m), E[0]), np.kron(P(-m), E[1]), np.kron(P(m), E[2]), np.kron(P(m), E[3])])


def dtri(M, X):
    """板 4 枚の変化 X に対する 1 次の変化"""
    M2 = [m for m in M]
    out = np.array([sum(X[p] @ M[b] @ M[p] + M[p] @ X[b] @ M[p] + M[p] @ M[b] @ X[p] for p in range(4)) for b in range(4)])
    return out


def group(ev):
    c = collections.Counter(round(float(a), 3) for a in np.abs(ev))
    return ", ".join(f"{k:g} x{v}" for k, v in sorted(c.items(), key=lambda t: -t[0]))


def part_a():
    for L in (5, 7):
        M0 = base(L, 1); M1 = tri(M0); g1 = np.abs(M1).max(); M1 = M1 / g1
        M2 = tri(M1); g2 = np.abs(M2).max()
        n = 4 * L
        assert np.allclose(M2 / g2, M0) or np.allclose(M2 / g2, M0 * np.sign((M2 * M0).sum(axis=(1, 2)))[:, None, None])
        sg = np.sign((M2 * M0).sum(axis=(1, 2)))
        # 状態は波の成分（巡回の行のずらしで不変）ごとに分かれる：X = Σ_r e^(i m r) … を使わず、そのまま全部で計算する
        D = 4 * n * n
        J = np.zeros((D, D))
        for col in range(D):
            X = np.zeros(D); X[col] = 1; X = X.reshape(4, n, n)
            Y = dtri(M1, dtri(M0, X) / g1) / g2
            J[:, col] = (Y * sg[:, None, None]).ravel()
        ev = np.linalg.eigvals(J)
        say(f"A. L = {L}, d = 2: two-step growth factors |.| on the 4 plates ({D} directions): {group(ev)}")
        th = 2 * np.pi * np.arange(L) / L
        say("     by hand, 5 - 4cos(2 d theta) for the waves (x2 each, p and q): " + ", ".join(f"{v:.3f}" for v in sorted(set(np.round(5 - 4 * np.cos(2 * 2 * th), 3)), reverse=True)))
        K = np.zeros((n * n, n * n))
        for col in range(n * n):
            X = np.zeros(n * n); X[col] = 1; X = X.reshape(n, n)
            Y = sum(m @ X @ m for m in M0) / g1
            K[:, col] = (sum(m @ Y @ m for m in M1) / g2).ravel()
        say(f"     on one empty plate ({n*n} directions): {group(np.linalg.eigvals(K))}")


def read(M, L, sg):
    k = np.arange(L); V = np.exp(2j * np.pi * np.outer(k, k) / L) / np.sqrt(L)
    z = []
    for b in range(4):
        X = np.einsum("aicj,ij->ac", M[b].reshape(L, 4, L, 4), E[b]) / 4 * sg[b]
        z.append(np.einsum("ak,ac,ck->k", V.conj(), X, V))
    return np.array(z)


def part_b():
    L = 16
    for d in (2, 4):
        m = d // 2; M0 = base(L, m); s2 = np.sign((tri(tri(M0)) * M0).sum(axis=(1, 2)))
        say(f"\nB. L = {L}, d = {d}.  difference of position read every 2 steps minus d, in cells (plate 2 against plate 0 ; plate 3 against plate 1) and evenness of the strengths of the waves")
        z0 = read(M0, L, np.ones(4))
        kk = np.arange(L); kc = np.where(kk > L // 2, kk - L, kk).astype(float); kc[L // 2] = 0
        for kind in ("one", "near1", "near", "both", "mix"):
            for eps in (2.0 ** -20, 2.0 ** -21):
                M = M0.copy(); P1 = np.roll(np.eye(L), -m + 1, axis=1); PM = np.roll(np.eye(L), -m, axis=1)
                one = np.zeros((L, L))
                if kind == "one":
                    one[0, -m % L] = 1; M[0] += eps * np.kron(one, E[0])
                if kind == "near1":
                    one[0, (1 - m) % L] = 1; M[0] += eps * np.kron(one, E[0])
                if kind in ("near", "both"):
                    M[0] += eps * np.kron(P1, E[0])
                if kind == "both":
                    M[1] += eps * np.kron(P1, E[1])
                if kind == "mix":
                    M[0] += eps * np.kron(PM, E[2])
                out, sg, first = [], np.ones(4), None
                for tau in range(0, 41):
                    if tau % 2 == 0:
                        z = read(M, L, sg)
                        ev = min(np.abs(z[b]).min() / np.abs(z[b]).max() for b in range(4))
                        dr = [float((np.angle(z[x] / z[y] / (z0[x] / z0[y])) * kc).sum() / (kc ** 2).sum() * L / (2 * np.pi)) for x, y in ((2, 0), (3, 1))]
                        if first is None and ev < .9:
                            first = tau
                        if tau in (0, 2, 4, 8, 12, 16, 20, 24):
                            out.append(f"{tau}: ({dr[0]:+.1e};{dr[1]:+.1e}) {ev:.4f}")
                        sg = sg * s2
                    M = tri(M); M = np.ldexp(M, -int(np.frexp(np.abs(M).max())[1]))
                say(f"   {kind:5s} eps 2^{int(np.log2(eps))}: " + "  ".join(out) + f"  | evenness below 0.9 from step {first}")



def part_c():
    L = 16
    for d in (2, 4):
        M = base(L, d // 2); M[0] += 2.0 ** -20 * np.kron(np.outer(np.eye(L)[0], np.eye(L)[(-(d // 2)) % L]), E[0])
        H = [M]
        for _ in range(44):
            x = tri(H[-1]); H.append(np.ldexp(x, -int(np.frexp(np.abs(x).max())[1])))
        for t in (0, 40, 41, 42):
            b = np.abs(H[t].reshape(4, L, 4, L, 4)).max(axis=(2, 4)); big = b > 1e-6 * b.max()
            say(f"C. d = {d}, tau {t}: blocks left per plate {[int(x.sum()) for x in big]}, sizes {b[big].min():.4f}..{b[big].max():.4f}" + (": " + str([[(int(i), int(j)) for i, j in zip(*np.nonzero(x))] for x in big]) if big.sum() <= 32 else ""))
        c = lambda a, b: abs((a * b).sum()) / np.sqrt((a * a).sum() * (b * b).sum())
        say(f"   1 - |cos| between tau 40 and 42: {1 - c(H[40], H[42]):.1e}, 40 and 44: {1 - c(H[40], H[44]):.1e}")


part_a(); part_b(); part_c()
(HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text("\n".join(TXT) + "\n", encoding="utf-8")
