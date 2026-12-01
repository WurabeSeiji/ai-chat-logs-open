#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 F 補助検証：フィボナッチ平坦族第 2 項 SU(5) + 3*(5+5bar) (54 次元) の実テンソル直接検算
（乱数なし・完全決定論）

検証内容：
  平坦グラム条件 C_2(V) = I_V(I_V + h^v)/(2 h^v) のフィボナッチ対 (N, k) = (5, 3) に対応する
  54 次元完全反対称 3 形式 T = (-3/5) f_{su(5)} + 1 * T_{su(5)∧3(5+5bar)} を
  54×54×54 の実テンソルとして陽に構成し、
    (1) 完全反対称性 (antisym_err = 0)
    (2) Tri(U) = +(1/162) U の残差 (~1e-18)
    (3) グラム行列 G_{ab} = Σ_{cd} U_{acd} U_{bcd} が 54 重に完全平坦 (= (1/54) I_54) であること
  を直接確認する。
"""
import time
from pathlib import Path
import numpy as np

from cmp_ops_common_v0 import op_tri

OUT_PATH = Path(__file__).resolve().parent / "results" / "tri_loop_part14_su5_flat_54d_check_v0.txt"


def build_su5_generators():
    gens = []
    for i in range(5):
        for j in range(i + 1, 5):
            A = np.zeros((5, 5), dtype=complex)
            A[i, j] = 0.5
            A[j, i] = -0.5
            gens.append(A)
            B = np.zeros((5, 5), dtype=complex)
            B[i, j] = 0.5j
            B[j, i] = 0.5j
            gens.append(B)
    for k in range(1, 5):
        D = np.zeros((5, 5), dtype=complex)
        val = 1.0 / np.sqrt(2.0 * k * (k + 1))
        for i in range(k):
            D[i, i] = 1j * val
        D[k, k] = -1j * k * val
        gens.append(D)
    return gens


def to_real_10(M):
    R = np.zeros((10, 10), dtype=np.float64)
    R[:5, :5] = M.real
    R[:5, 5:] = -M.imag
    R[5:, :5] = M.imag
    R[5:, 5:] = M.real
    return R


def main():
    t0 = time.time()
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 92)
    log("Direct 54D tensor verification: Fibonacci flat crystal SU(5) + 3*(5+5bar)")
    log("=" * 92)

    gens = build_su5_generators()
    Gmat = np.array([[np.real(np.trace(a @ b)) for b in gens] for a in gens])
    assert np.max(np.abs(Gmat + 0.5 * np.eye(24))) < 1e-14

    f = np.zeros((24, 24, 24), dtype=np.float64)
    for a in range(24):
        for b in range(24):
            comm = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(24):
                f[a, b, c] = -2.0 * np.real(np.trace(comm @ gens[c]))
    K = np.einsum("abc,dbc->ad", f, f)
    assert np.max(np.abs(K - 5.0 * np.eye(24))) < 1e-13

    R10 = [to_real_10(g) for g in gens]
    assert np.max(np.abs((R10[0] @ R10[1] - R10[1] @ R10[0]) - sum(f[0, 1, c] * R10[c] for c in range(24)))) < 1e-14
    assert abs(np.trace(R10[0] @ R10[0]) + 1.0) < 1e-14

    N = 54
    T = np.zeros((N, N, N), dtype=np.float64)
    x, y = -0.6, 1.0  # r = -I_V / h^v = -3 / 5
    T[:24, :24, :24] = x * f
    for copy in range(3):
        off = 24 + 10 * copy
        for a in range(24):
            M = -y * R10[a]  # f_{apq} = -(T_a)_{pq}
            T[a, off:off + 10, off:off + 10] = M
            T[off:off + 10, off:off + 10, a] = M
            T[off:off + 10, a, off:off + 10] = -M

    a_err = float(np.max(np.abs(T + T.transpose(1, 0, 2))) + np.max(np.abs(T - T.transpose(1, 2, 0))))
    norm2 = float(np.sum(T * T))
    U = T / np.sqrt(norm2)
    P = op_tri(U)
    lam = float(np.sum(P * U))
    res = float(np.linalg.norm(P - lam * U))
    G = np.einsum("acd,bcd->ab", U, U)
    ev = np.linalg.eigvalsh(G)
    g_err = float(np.max(np.abs(G - (1.0 / 54.0) * np.eye(54))))

    log(f"  N = {N} (d_h = 24, d_v = 30), r = x/y = -3/5 = {x/y:+.6f}")
    log(f"  ||T||^2 = {norm2:.6f} (theory: 24*5*(9/25) + 3*24*3 = {24*5*9/25 + 3*24*3:.6f})")
    log(f"  antisym_err = {a_err:.2e}")
    log(f"  Tri(U) = lam * U: lam = {lam:+.12f} (1/162 = {1/162:+.12f}), |lam - 1/162| = {abs(lam - 1/162):.2e}")
    log(f"  eigenvalue residual ||Tri(U) - lam*U|| = {res:.2e}")
    log(f"  Gram matrix G = (1/54) I_54: min={ev[0]:.12f}, max={ev[-1]:.12f}, flatness={ev[-1]/ev[0]:.12f}, max_err={g_err:.2e}")
    log(f"  Elapsed: {time.time() - t0:.2f} s")

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved -> {OUT_PATH}")


if __name__ == "__main__":
    main()
