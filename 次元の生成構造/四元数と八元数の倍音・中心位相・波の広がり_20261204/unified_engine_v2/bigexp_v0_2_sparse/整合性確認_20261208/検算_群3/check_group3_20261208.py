#!/usr/bin/env python3
"""整合性確認 群3（No.67-77）で本文に書いた短い検算をまとめて再現する。

乱数は使わない。入力は解析的に与えた値だけ。実行：
  python3 check_group3_20261208.py > check_group3_20261208_output.txt

検算の項目
 1. S(T)_{ijk} = s_j T_{kji} が Tri と可換であること（任意の符号ベクトル s、決定論的テンソル）
 2. Cayley-Dickson で作った八元数の積表 M で e_i e_j = ±e_{i xor j}、M が S で不変か
 3. 外側 G2 不変テンソル A, B1, B2, B3 への S の作用（S(B1) = -B3 など）と、
    積表 = A + B1 + B2 - B3 + Phi の分解の確認
 4. 積表で e0 を含むマスの数（22/64）
 5. e_(1,2,4) の d = 1 xor 2 xor 4
 6. 本文の概算：ln(1e4)/ln(5/3)、log2(3)、36 + 53/1.5、sqrt(1/9)
"""
import math
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
# エンジンと論文 1 と同じ積表（bm_product_algebra_tables_v0.make_mult_table(8)）と照合するため（2026-12-08 追加）
_REF = pathlib.Path(__file__).resolve().parents[5] / "三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, str(_REF))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402


def engine_table():
    T = make_mult_table(8)
    return np.array([[[float(T[i][j][k]) for k in range(8)] for j in range(8)] for i in range(8)])


def tri(T):
    # Tri(T)_{ijk} = sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}
    return np.einsum('ipq,qjr,rpk->ijk', T, T, T, optimize=True)


def S_op(T, s):
    # S(T)_{ijk} = s_j T_{kji}
    return np.einsum('j,kji->ijk', s, T)


def cd_mult(i, j, n):
    """Cayley-Dickson 基底の積 e_i e_j = sign * e_{i xor j}（次元 n = 2^m）。"""
    if n == 1:
        return 1
    h = n // 2
    a_hi, b_hi = i >= h, j >= h
    i0, j0 = i % h, j % h
    # (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c))
    def conj_sign(k, m):
        return 1 if k == 0 else -1
    if not a_hi and not b_hi:
        return cd_mult(i0, j0, h)
    if not a_hi and b_hi:   # (a,0)(0,d) = (0, d a)
        return cd_mult(j0, i0, h)
    if a_hi and not b_hi:   # (0,b)(c,0) = (0, b conj(c))
        return cd_mult(i0, j0, h) * conj_sign(j0, h)
    # (0,b)(0,d) = (-conj(d) b, 0)
    return -conj_sign(j0, h) * cd_mult(j0, i0, h)


def octonion_table():
    N = 8
    M = np.zeros((N, N, N))
    for i in range(N):
        for j in range(N):
            M[i, j, i ^ j] = cd_mult(i, j, N)
    return M


def main():
    N = 8
    idx = np.indices((N, N, N))
    T = np.sin(1 + idx[0] + 2 * idx[1] + 3 * idx[2])  # 決定論的テンソル
    print("== 1. S と Tri の可換性 ==")
    for name, s in [("s=(1,-1,...,-1)", np.array([1] + [-1] * 7, float)),
                    ("s=(1,...,1)", np.ones(N)),
                    ("s=(1,-1,1,-1,...)", np.array([(-1) ** k for k in range(N)], float))]:
        lhs = tri(S_op(T, s))
        rhs = S_op(tri(T), s)
        print(f"{name}: max|Tri(S T) - S Tri(T)| = {np.abs(lhs - rhs).max():.3e}"
              f"  (|Tri T| max = {np.abs(tri(T)).max():.3e})")
    # 脚の反転だけ（s=1）が GL x O の元ではないことの確認：反転は脚 1 と 3 を入れ替える
    R = np.einsum('kji->ijk', T)
    print("反転 T_{kji} と T の差（脚を入れ替える操作であること） max =",
          f"{np.abs(R - T).max():.3e}")

    print("\n== 2. 八元数の積表（Cayley-Dickson）==")
    M_cd = octonion_table()
    M = engine_table()
    print("自作の Cayley-Dickson 表とエンジンの積表（make_mult_table(8)）の一致：",
          bool(np.array_equal(M_cd, M)), " 違うマスの数 =", int(np.sum(M_cd != M)))
    print("以下の 2〜4 はエンジンの積表で計算する。")
    nz = np.argwhere(M != 0)
    ok_xor = all(k == (i ^ j) for i, j, k in nz)
    print("非零マス数 =", len(nz), " 全て k = i xor j :", ok_xor)
    sconj = np.array([1] + [-1] * 7, float)
    SM = S_op(M, sconj)
    print("max|S(M) - M| =", np.abs(SM - M).max(),
          " max|S(M) + M| =", np.abs(SM + M).max())
    TM = tri(M)
    TM2 = tri(TM)
    c = np.sum(TM2 * M) / np.sum(M * M)
    print("周期 2 の確認：Tri(Tri(M)) = c M, c =", c,
          " 残差 =", np.abs(TM2 - c * M).max())

    print("\n== 3. G2 不変テンソル A, B1, B2, B3, Phi と S ==")
    e = np.eye(N)
    A = np.einsum('i,j,k->ijk', e[0], e[0], e[0])
    B1 = sum(np.einsum('i,j,k->ijk', e[0], e[a], e[a]) for a in range(1, N))
    B2 = sum(np.einsum('i,j,k->ijk', e[a], e[0], e[a]) for a in range(1, N))
    B3 = sum(np.einsum('i,j,k->ijk', e[a], e[a], e[0]) for a in range(1, N))
    Phi = M.copy()
    Phi[0, :, :] = 0
    Phi[:, 0, :] = 0
    Phi[:, :, 0] = 0
    print("max|M - (A + B1 + B2 - B3 + Phi)| =",
          np.abs(M - (A + B1 + B2 - B3 + Phi)).max())
    for name, X in [("A", A), ("B2", B2), ("Phi", Phi)]:
        print(f"max|S({name}) - {name}| =", np.abs(S_op(X, sconj) - X).max())
    print("max|S(B1) + B3| =", np.abs(S_op(B1, sconj) + B3).max())
    print("max|S(B3) + B1| =", np.abs(S_op(B3, sconj) + B1).max())
    print("max|S(B1+B3) + (B1+B3)| =",
          np.abs(S_op(B1 + B3, sconj) + (B1 + B3)).max(), "（B1+B3 は S 奇）")
    print("Phi は完全反対称か：max|Phi + Phi^{(132)}| =",
          np.abs(Phi + np.einsum('ikj->ijk', Phi)).max())

    print("\n== 4. 積表で e0 を含むマス ==")
    n_e0 = sum(1 for i, j, k in nz if 0 in (i, j, k))
    print(f"e0 を含む非零マス = {n_e0} / {len(nz)} = {n_e0 / len(nz):.6f}")

    print("\n== 5. d の値 ==")
    print("seed (0,1,0): d =", 0 ^ 1 ^ 0, "  e_(1,2,4): d =", 1 ^ 2 ^ 4,
          "  閉じ込め先 {0, d} の上限マス数 2N^2 (N=8) =", 2 * N * N)

    print("\n== 6. 本文の概算 ==")
    print("ln(1e4)/ln(5/3) =", math.log(1e4) / math.log(5 / 3))
    print("log2(3) =", math.log2(3))
    print("36 + 53/1.5 =", 36 + 53 / 1.5)
    print("sqrt(1/9) =", math.sqrt(1 / 9))


if __name__ == "__main__":
    main()
