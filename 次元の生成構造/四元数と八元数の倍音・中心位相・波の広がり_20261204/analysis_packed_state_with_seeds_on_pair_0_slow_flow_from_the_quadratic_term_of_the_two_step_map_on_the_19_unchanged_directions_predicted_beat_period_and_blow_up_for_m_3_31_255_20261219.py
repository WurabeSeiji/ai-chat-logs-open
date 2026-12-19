#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：びっちり詰めた状態（64 変数の縮約）の 2 歩の写像を 2 次まで展開し、1 次の部分で変わらない 19 方向の上の遅い流れから、うなりの周期と発散の歩を出す。2026-12-19

前段: analysis_packed_state_with_seeds_on_pair_0_reduced_to_64_variables_with_weights_1_1_m_m_check_against_the_n8_runs_and_linear_part_of_the_two_step_map_20261219.py
  （64 変数の写像 tri、変位 u の 2 歩の写像 two_step_u を、そのまま読み込んで使う。ヤコビ行列 J の固有値は 1 が 19 個、0 が 44 個）
式:
  2 歩の写像 u → J u + Q(u) + (3 次以上)、Q(u) = (1/2) D²F[u, u]。
  J が射影（J² = J）なら、J の像（19 次元）の上の成分 a は、2 歩ごとに a → a + J Q(a) + (3 次以上) で進む。
  a = ε A、s = ε ×（2 歩を 1 と数えた回数）と置くと  dA/ds = J Q(A)  （ε によらない。2 次の同次式）。
  歩 τ で言えば τ = 2 s / ε。
計算:
  1. J（中心差分、刻み 1e-30、80 桁）と J² − J の最大成分。J の像の正規直交基底 e_1..e_19（特異値分解）。
  2. Q(e_i + e_j) を 2 階の中心差分（刻み 1e-20、80 桁）で取り、双 1 次の係数 B[k][i][j]（J Q の、基底での成分）を作る。
  3. 初期値 A(0) = J v、v は種の向き：マスの類 (1,0,0)・(0,1,0)・(0,0,1) に (1,1,1)（同じ種）または (1, 1/2, 1/4)（本番の比、ε = 1/16 を単位）。
     dA/ds = B(A, A) を scipy の solve_ivp（DOP853、rtol 1e-11）で解く。マス (2,3,4) の類 (2,3,2) の成分について
     山の s、0 に戻る s（= s_T）、発散の s（|A| の最大が 1e6 を超える s）を読む。歩に直すと T = 2 s_T / ε。
  4. m = 3, 31, 255（N = 8, 64, 512）で同じ計算。
  割り算は 1/ε の換算と比だけ。乱数は使わない。
比べる相手（走行の読み、20 歩おき）: 同じ種 T ε = 120.0, 120.6, 120.3、発散の歩 × ε = 241.3, 240.6, 240.9。本番（ε = 1/16 を単位）T = 4880、状態が変わる歩 8260。
出力: results/<このファイル名>.txt、_flow_m<m>_<向き>.tsv（s と 19 成分を元の 63 変数に戻した A のうち、いくつかの類）
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
import mpmath
import numpy as np
from scipy.integrate import solve_ivp

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("reduced", HERE / "analysis_packed_state_with_seeds_on_pair_0_reduced_to_64_variables_with_weights_1_1_m_m_check_against_the_n8_runs_and_linear_part_of_the_two_step_map_20261219.py")
A0 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(A0)
OUT = HERE / "results" / pathlib.Path(__file__).stem
IDX, RULER = A0.IDX, A0.RULER
FREE = [k for k in IDX if k != RULER]
POS = {k: n for n, k in enumerate(FREE)}
DIRS = {"equal_1_1_1": (1.0, 1.0, 1.0), "ratio_1_half_quarter": (1.0, 0.5, 0.25)}
WATCH = [(2, 3, 2), (2, 2, 2), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (0, 2, 0), (0, 0, 2)]


def F2(vec, y0, m):
    u = {k: mpmath.mpf(0) for k in IDX}
    for k, v in zip(FREE, vec):
        u[k] = v
    f = A0.two_step_u(u, y0, m)
    return [f[k] for k in FREE]


def build(m):
    mpmath.mp.dps = 80
    y0 = A0.norm({k: mpmath.mpf(v) for k, v in A0.base().items()})
    h = mpmath.mpf(10) ** -30
    J = np.zeros((63, 63))
    for n in range(63):
        e = [mpmath.mpf(0)] * 63
        e[n] = h
        fu = F2(e, y0, m)
        e[n] = -h
        fd = F2(e, y0, m)
        J[:, n] = [float((a - b) / (2 * h)) for a, b in zip(fu, fd)]
    U, S, _ = np.linalg.svd(J)
    rank = int((S > 1e-9).sum())
    E = U[:, :rank]                       # orthonormal basis of the image of J
    h2 = mpmath.mpf(10) ** -20

    def quad(v):                          # Q(v) = (1/2) D²F[v, v]
        vm = [mpmath.mpf(float(x)) * h2 for x in v]
        fu = F2(vm, y0, m)
        fd = F2([-x for x in vm], y0, m)
        return np.array([float((a + b) / (2 * h2 * h2)) for a, b in zip(fu, fd)])

    Qd = [quad(E[:, i]) for i in range(rank)]
    B = np.zeros((rank, rank, rank))
    Bfull = np.zeros((63, rank, rank))      # Q itself (not projected), for the part outside the image
    for i in range(rank):
        for j in range(i, rank):
            q = Qd[i] if i == j else (quad(E[:, i] + E[:, j]) - Qd[i] - Qd[j]) / 2
            Bfull[:, i, j] = Bfull[:, j, i] = q
            B[:, i, j] = B[:, j, i] = E.T @ (J @ q)
    return J, E, B, rank


def flow(E, J, B, v3, s_max):
    v = np.zeros(63)
    for cell, val in zip(((1, 0, 0), (0, 1, 0), (0, 0, 1)), v3):
        v[POS[cell]] = val
    a0 = E.T @ (J @ v)
    rhs = lambda s, a: np.einsum("kij,i,j->k", B, a, a)
    big = lambda s, a: np.abs(a).max() - 1e6
    big.terminal = True
    sol = solve_ivp(rhs, (0, s_max), a0, method="DOP853", rtol=1e-11, atol=1e-16, events=big, dense_output=True, max_step=s_max / 8000)
    return sol


def main():
    txt = []
    for m in (3, 31, 255):
        J, E, B, rank = build(m)
        txt.append(f"== m = {m} (N = {2 * (m + 1)}):  rank of J = {rank},  largest |J² - J| entry = {np.abs(J @ J - J).max():.3e}")
        for name, v3 in DIRS.items():
            s_max = 2000.0 * (m / 3) ** 3          # 積分の上限。m = 3 で 2000。m が大きいと流れが遅いので広げる
            sol = flow(E, J, B, v3, s_max)
            s_end = sol.t[-1]
            ss = np.linspace(0, s_end, 40001)
            A = E @ sol.sol(ss)                      # back to the 63 displacements
            w = A[POS[(2, 3, 2)]]
            turn = [n for n in range(1, len(ss) - 1) if (w[n] - w[n - 1]) * (w[n + 1] - w[n]) < 0]
            line = f"   seed direction {name} {v3}: " + (f"blow-up (max |A| > 1e6) at s* = {s_end:.4f}" if sol.status == 1 else f"no blow-up up to s = {s_end:.1f}")
            if len(turn) >= 2:
                sp, sT = ss[turn[0]], ss[turn[1]]
                line += f";  class (2,3,2): peak at s = {sp:.4f} value {w[turn[0]]:.8f},  back at s_T = {sT:.4f} value {w[turn[1]]:.3e};  s*/s_T = {s_end / sT:.4f}"
                line += f"\n      in steps: T = 2 s_T / eps = {2 * sT:.3f} / eps,  blow-up at {2 * s_end:.3f} / eps   (eps = 1/16: T = {32 * sT:.1f}, blow-up {32 * s_end:.1f};  peak value x eps(1/16) = {w[turn[0]] / 16:.6e})"
            else:
                line += f";  class (2,3,2): turning points {[round(ss[n], 3) for n in turn]}"
            txt.append(line)
            with open(str(OUT) + f"_flow_m{m}_{name}.tsv", "w", encoding="utf-8") as f:
                f.write("s\t" + "\t".join("A" + "".join(map(str, c)) for c in WATCH) + "\tmax_abs_A\n")
                for n in range(0, len(ss), 40):
                    f.write(f"{ss[n]:.6f}\t" + "\t".join(f"{A[POS[c], n]:.10e}" for c in WATCH) + f"\t{np.abs(A[:, n]).max():.6e}\n")
        print("\n".join(txt[-3:]), flush=True)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
