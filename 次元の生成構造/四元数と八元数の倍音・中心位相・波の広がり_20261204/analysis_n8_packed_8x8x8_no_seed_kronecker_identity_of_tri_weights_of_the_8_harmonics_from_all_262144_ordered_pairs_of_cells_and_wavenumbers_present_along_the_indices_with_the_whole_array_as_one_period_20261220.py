#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：種なしのギチギチ 8×8×8（配列 1 の 2×2×2 を 64 個詰めた状態）で 3 点を確かめる。2026-12-20

状態: T[i,j,k] = 配列 1 の (i mod 2, j mod 2, k mod 2) のマス（±1、整数のまま）。式: Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk。
  1. クロネッカー積の恒等式: Tri(J⊗A) = Tri(J)⊗Tri(A)（J = 全部 1 の 4×4×4、A = 2×2×2 の配列 1）。8×8×8 を直接計算した Tri と、
     64 × （2×2×2 の Tri を同じ並べ方で詰めたもの）が全マスで一致するか。2 回目の Tri も確かめる。
  2. 512 マスの向きつきの対（自分自身との対も含む 262144 通り）を a + i b と (a+b) + i(b−a) で読んだときの、位相 45°×k（k = 0〜7）ごとの対の数。
     線形和 Σ_k w_k cos(k x) の 8 格子点 x = 45°×j での値（描くための変数 x。Tri の演算ではない）。
  3. 配列全体を 1 周期とする波があるか: 3 本の添字それぞれを長さ 8 の周期として離散フーリエ変換し（波数 0〜7）、
     ゼロでない成分を持つ波数の組 (ki, kj, kk) を数える。フーリエ変換は読出しの中だけで使う（係数は複素数の浮動小数、|値| < 1e-9 をゼロと数える）。
     比べるために、マス (0,0,0) だけを 17/16 倍した状態でも同じ数を出す（種の例。走行はしない、初期の状態だけ）。
乱数は使わない。状態には割り算も正規化も入れない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import itertools, pathlib
from fractions import Fraction
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
N = 8


def tri(T):
    K = np.tensordot(T, T, axes=([1], [1]))          # K[i,q,r,k] = Σ_p T[i,p,q] T[r,p,k]
    return np.einsum("iqrk,qjr->ijk", K, T)          # Σ_qr K[i,q,r,k] T[q,j,r]


def packed(A):
    return np.array([[[A[i % 2][j % 2][k % 2] for k in range(N)] for j in range(N)] for i in range(N)], dtype=object)


def main():
    A = np.array(ARRAY1, dtype=object).reshape(2, 2, 2)
    T0 = packed(A); T1 = tri(T0); T2 = tri(T1)
    A1 = tri(A); A2 = tri(A1)
    txt = ["1. Kronecker identity on the packed state without seed",
           "   Tri of the all-ones 4x4x4: every cell = " + str(sorted({int(v) for v in tri(np.ones((4, 4, 4), dtype=object)).ravel()})),
           "   Tri(packed) == 64 * packed(Tri(A)) at all 512 cells: " + str(bool((T1 == 64 * packed(A1)).all())),
           "   Tri(Tri(packed)) == 64**3 * 64 * packed(Tri(Tri(A))) at all 512 cells: " + str(bool((T2 == 64 ** 4 * packed(A2)).all())),
           "   values of Tri(packed): " + str(sorted({int(v) for v in T1.ravel()})) + "   values of Tri(Tri(packed)) / packed: " + str(sorted({int(a) // int(b) for a, b in zip(T2.ravel(), T0.ravel())})), ""]
    v = [int(x) for x in T0.ravel()]
    plus, minus = sum(1 for x in v if x > 0), sum(1 for x in v if x < 0)
    cnt = {"++": plus * plus, "-+": minus * plus, "--": minus * minus, "+-": plus * minus}     # （実部の符号, 虚部の符号）ごとの対の数
    brute = {"++": 0, "-+": 0, "--": 0, "+-": 0}
    for a in v:
        for b in v:
            brute[("+" if a > 0 else "-") + ("+" if b > 0 else "-")] += 1
    assert brute == cnt
    w = {1: cnt["++"], 3: cnt["-+"], 5: cnt["--"], 7: cnt["+-"]}; w.update({m - 1: c for m, c in list(w.items())})
    c45 = [Fraction(1), None, Fraction(0), None, Fraction(-1), None, Fraction(0), None]
    def S(j):      # Σ_k w_k cos(45°·k·j)。√2/2 の係数と有理数の部分を分けて持つ
        rat, irr = Fraction(0), Fraction(0)
        for k, c in w.items():
            q = (k * j) % 8
            if c45[q] is not None: rat += c * c45[q]
            else: irr += c * (1 if q in (1, 7) else -1)
        return rat, irr
    txt += ["2. all ordered pairs of the 512 cells, each cell with itself included: " + str(len(v) ** 2) + " pairs   (+ cells " + str(plus) + ", - cells " + str(minus) + ")",
            "   weights w_k, k = 0..7: " + str(dict(sorted(w.items()))) + "   all equal: " + str(len(set(w.values())) == 1),
            "   linear sum at x = 45 degrees * j (rational part, coefficient of sqrt(2)/2): " + "  ".join(f"j={j}: ({S(j)[0]}, {S(j)[1]})" for j in range(8)),
            "   number of lattice points where the sum is not 0: " + str(sum(1 for j in range(8) if S(j) != (0, 0))), ""]
    txt.append("3. wavenumbers present when each index is one period of length 8 (discrete Fourier transform along i, j, k; readout only)")
    for label, T in (("no seed", T0), ("cell (0,0,0) times 17/16 (initial state only)", None)):
        X = np.array(T0, dtype=float)
        if T is None: X[0, 0, 0] *= 17 / 16
        Fq = np.fft.fftn(X)
        nz = [(a, b, c) for a, b, c in itertools.product(range(N), repeat=3) if abs(Fq[a, b, c]) > 1e-9]
        per = [sorted({t[d] for t in nz}) for d in range(3)]
        txt += [f"   {label}: nonzero components at {len(nz)} of 512 wavenumber triples",
                f"      wavenumbers present along i: {per[0]}   along j: {per[1]}   along k: {per[2]}",
                "      wavenumber 1 (one wave over the whole array) present along some index: " + str(any(1 in p for p in per))]
        if len(nz) <= 8:
            txt.append("      the triples and their values: " + "  ".join(f"{t}: {Fq[t].real:+.0f}" for t in nz))
    OUT.write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
