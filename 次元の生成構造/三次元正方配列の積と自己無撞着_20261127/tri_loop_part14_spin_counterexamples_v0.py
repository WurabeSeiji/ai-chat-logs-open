#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 F 補助検証：su(2) の実表現（スピン j = 1/2, 3/2, 5/2）による定理 1 と条件 (12b) の直接検算
（乱数なし・完全決定論）

目的：
  半整数スピン j = 1/2 (実 4D = G_2 3-form), j = 3/2 (実 8D), j = 5/2 (実 12D) の
  実表現行列 T_a（[T_a, T_b] = ε_{abc} T_c, T_a^T = -T_a）を陽に構成し、
  完全反対称 3 階テンソル T(x, y) = x f_{su(2)} + y T_{h∧V∧V} に対して
    (1) Tri(T) の直接計算による固有値 λ と残差 ||Tri(U) - λ U||
    (2) 条件 (12b) h^v r_0^3 + I_V > 0 の符号（j=1/2 は正で λ>0、j=3/2, 5/2 は負で λ<0）
  を実テンソルで直接確認・保存する。
"""
import time
from pathlib import Path
import numpy as np

from cmp_ops_common_v0 import op_tri, su2_f

OUT_PATH = Path(__file__).resolve().parent / "results" / "tri_loop_part14_spin_counterexamples_v0.txt"


def su2_spin_j_real_rep(two_j: int):
    """
    半整数スピン j = two_j / 2 の複素 (2j+1) 次元表現を実 2(2j+1) 次元表現へ変換する。
    規約：[T_a, T_b] = ε_{abc} T_c、T_a^T = -T_a（a = 0, 1, 2）。
    複素表現で [J_a, J_b] = i ε_{abc} J_c（エルミート）のとき、A_a = -i J_a は反エルミートで
    [A_a, A_b] = ε_{abc} A_c を満たす。これを実 2(2j+1)×2(2j+1) 表現へ写す。
    """
    j = two_j / 2.0
    m_vals = np.array([j - k for k in range(two_j + 1)], dtype=np.float64)
    dim_c = two_j + 1
    Jp = np.zeros((dim_c, dim_c), dtype=complex)
    for k in range(dim_c - 1):
        m = m_vals[k + 1]
        Jp[k, k + 1] = np.sqrt(j * (j + 1) - m * (m + 1))
    Jm = Jp.T.conj()
    Jx = 0.5 * (Jp + Jm)
    Jy = -0.5j * (Jp - Jm)
    Jz = np.diag(m_vals).astype(complex)
    As = [-1j * Jx, -1j * Jy, -1j * Jz]

    def to_real(M):
        n = M.shape[0]
        R = np.zeros((2 * n, 2 * n), dtype=np.float64)
        R[:n, :n] = M.real
        R[:n, n:] = -M.imag
        R[n:, :n] = M.imag
        R[n:, n:] = M.real
        return R

    return [to_real(A) for A in As]


def main():
    t0 = time.time()
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 96)
    log("Direct tensor check of Theorem 1 & Eq. (12b) on su(2) real representations (j = 1/2, 3/2, 5/2)")
    log("=" * 96)

    f_su2 = su2_f()  # h^v = 2, ||f||^2 = 6
    d_h, h_v = 3, 2

    for two_j in (1, 3, 5):
        j = two_j / 2.0
        Ts = su2_spin_j_real_rep(two_j)
        d_v = Ts[0].shape[0]
        # Verify Lie algebra relations [T_0, T_1] = T_2
        comm_err = float(np.max(np.abs((Ts[0] @ Ts[1] - Ts[1] @ Ts[0]) - Ts[2])))
        assert comm_err < 1e-14, comm_err
        I_V = -float(np.trace(Ts[0] @ Ts[0]))
        C2_V = d_h * I_V / d_v
        r0 = 1.0 - 2.0 * C2_V / h_v
        crit = h_v * (r0 ** 3) + I_V

        # Solve cubic (h_v/2) r^3 - (h_v/2) r^2 + (h_v/2 - C2_V) r + I_V/2 = 0
        rts = np.roots([h_v / 2.0, -h_v / 2.0, h_v / 2.0 - C2_V, I_V / 2.0])
        real_rts = sorted([x.real for x in rts if abs(x.imag) < 1e-10])
        r = real_rts[0]
        n0, n1 = d_h * h_v, 3.0 * d_h * I_V
        lam_th = (-(h_v / 2.0) * r + (h_v / 2.0 - C2_V)) / (n0 * r * r + n1)

        # Build actual (3 + d_v)^3 tensor and run op_tri directly
        N = 3 + d_v
        T = np.zeros((N, N, N), dtype=np.float64)
        T[:3, :3, :3] = r * f_su2
        for a in range(3):
            M = -Ts[a]  # f_{apq} = -(T_a)_{pq}
            T[a, 3:, 3:] = M
            T[3:, 3:, a] = M
            T[3:, a, 3:] = -M
        a_err = float(np.max(np.abs(T + T.transpose(1, 0, 2))) + np.max(np.abs(T - T.transpose(1, 2, 0))))
        U = T / float(np.linalg.norm(T))
        P = op_tri(U)
        lam_num = float(np.sum(P * U))
        res = float(np.linalg.norm(P - lam_num * U))
        log(
            f"  j={two_j}/2 (d_v={d_v:2d}, N={N:2d}): I_V={I_V:5.1f}, C_2={C2_V:6.4f}, "
            f"r0={r0:+7.4f}, h^v*r0^3+I_V={crit:+10.4f} | "
            f"r={r:+.8f}, lam_num={lam_num:+.8f}, lam_th={lam_th:+.8f}, res={res:.2e}, a_err={a_err:.1e}"
        )

    log(f"  Elapsed: {time.time() - t0:.2f} s")
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved -> {OUT_PATH}")


if __name__ == "__main__":
    main()
