#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 5：式を進めて落ち着いた先（BE・BS・BL の 240 歩目）の中身。位相 4 つの値、配列 64 マスの値、独立な部分への分かれ方と、部分どうしの角。エンジンの走行はしない。2026-12-25
状態: lr_2 と同じ（u_j′ = Σ_p s_pj u_p u_j u_p を 4,096 ビットで 240 歩、毎歩 2 のべきで割る）。240 歩目の位相 4 つを、Σ|u|² = 1 になるように割って表にする（割り算は読出しだけ）。
読むもの:
  1 位相 u_j の 4 成分（1, e1, e2, e3 の係数）、大きさ |u_j|、角（1 周に対する割合）
  2 位相どうしの内積 <u_i, u_j>（4×4）
  3 板 M_j = L(e_j) R(u_j) の 64 マス T[i, j, k]。0 でないマス（最大の大きさの 2^-200 倍より大きい）の数と位置、値
  4 板どうしが交換するか（M_i M_j − M_j M_i の成分の最大）、板が対称か（M_j − M_jᵀ の成分の最大）
  5 交換する対称な行列は同時に対角にできる。M_1 + 2 M_2 + 4 M_3 の固有ベクトル V を取り、d_j(m) = (Vᵀ M_j V)[m, m] を表にする（m = 0..3 が独立な部分）。
    対角でない成分の最大も書く。部分 m は、板の番号 j についての 4 成分の並び v_m = (d_0(m), d_1(m), d_2(m), d_3(m)) を 1 つ持つ。
    Tri は部分ごとに d_j(m) → (Σ_p d_p(m)²) d_j(m)（板の式 M_j′ = Σ_p M_p M_j M_p を対角の成分で書いたもの）。
  6 部分どうしの関係：|v_m|²、内積 <v_m, v_n>、角（度）。これは添字 i, k の直交の取り替えと板の番号 j の直交の取り替えのどちらでも変わらない
    （板の式は、板を一斉に O M Oᵀ に替えても、板を Σ_j' P_jj' M_j' と混ぜても同じ形。下で整数の配列 1 つについて厳密に確かめる。固有ベクトルの順番 m は読む側の選択）
  7 4 つの部分を 2 つずつの組に分ける 3 通り（{01|23}, {02|13}, {03|12}）ごとに、組の中の内積 2 つ
確認（厳密、整数と有理数）: T[i, j, k] = ((3 i + 5 j + 7 k + i j k) を 11 で割った余り) − 5 について、Tri(添字 i, k を O で、j を P で取り替えた配列) = 同じ取り替えをした Tri。
  O, P は整数の反対称行列からケーリー変換で作った有理数の直交行列（乱数は使わない）。
経過: 最初の版は、板が交換しない BL にも 5〜7 を印字した（対角でない成分が 0.67 残り、意味を持たない）。板が交換して対称なとき（成分の最大が 2^-200 以下）だけ 5〜7 を出すように直した。
     最初の出力は settled/first_version_parts_printed_for_BL_whose_plates_do_not_commute/ に残した。
出力: runs/left_frame_right_phase_20261225/settled/settled_<状態>.txt、summary.txt
"""
import importlib, itertools
from fractions import Fraction as Fr
import mpmath as mp
import numpy as np
import sympy as sp
LR = importlib.import_module("lr_lib_quaternion_level_left_frame_of_the_table_and_right_phase_of_each_plate_states_step_readouts_20261225"); QL = LR.QL; PK = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225")
OUT = LR.OUT / "settled"; PREC = 4096; STEPS = 240; SUM = []; f = lambda v, n=12: mp.nstr(v, n, strip_zeros=False) if abs(v) > mp.mpf(2) ** -200 else "0"


def settled(name):
    mp.mp.prec = PREC; U = LR.phases(name, PREC)
    for _ in range(STEPS):
        U = LR.step(U); m = max(abs(v) for u in U for v in u); k = int(mp.floor(mp.log(m, 2))); U = [[mp.ldexp(v, -k) for v in u] for u in U]
    n = mp.sqrt(mp.fsum(v * v for u in U for v in u)); return [[v / n for v in u] for u in U]


def covariance_check():
    def cayley(A):
        A = sp.Matrix(A); return (sp.eye(4) - A) * (sp.eye(4) + A).inv()
    O = cayley([[0, 1, 2, 3], [-1, 0, 4, 5], [-2, -4, 0, 6], [-3, -5, -6, 0]]); P = cayley([[0, 2, -1, 1], [-2, 0, 3, -2], [1, -3, 0, 1], [-1, 2, -1, 0]]); assert O * O.T == sp.eye(4) and P * P.T == sp.eye(4) and O != P
    T = np.empty((4, 4, 4), dtype=object)
    for i, j, k in itertools.product(range(4), repeat=3):
        T[i, j, k] = Fr((3 * i + 5 * j + 7 * k + i * j * k) % 11 - 5)
    o = np.array([[Fr(int(x.p), int(x.q)) for x in O.row(r)] for r in range(4)], dtype=object); p = np.array([[Fr(int(x.p), int(x.q)) for x in P.row(r)] for r in range(4)], dtype=object)
    change = lambda X: np.einsum("ia,jb,kc,abc->ijk", o, p, o, X); A = PK.tri(change(T)); B = change(PK.tri(T)); return bool((A == B).all()), bool((PK.tri(T) != 0).any())


def study(name):
    mp.mp.prec = PREC; U = settled(name); L = [f"{name}: the four phases at step {STEPS} ({PREC} bit), divided so that the sum of |u|^2 is 1"]; M = [mp.matrix(LR.plate(j, U[j])) for j in range(4)]
    L.append("1  phase   coefficient_of_1   of_e1   of_e2   of_e3   |u|   turn")
    for j, u in enumerate(U):
        n = mp.sqrt(mp.fsum(v * v for v in u)); L.append(f"   u_{j}\t" + "\t".join(f(v) for v in u) + f"\t{f(n)}\t{f(mp.acos(max(-1, min(1, u[0] / n))) / (2 * mp.pi))}")
    L.append("2  inner products <u_i, u_j>"); L += ["   " + "\t".join(f(mp.fsum(a * b for a, b in zip(U[i], U[j]))) for j in range(4)) for i in range(4)]
    big = max(abs(M[j][i, k]) for i in range(4) for j in range(4) for k in range(4)); nz = [(i, j, k) for j in range(4) for i in range(4) for k in range(4) if abs(M[j][i, k]) > big * mp.mpf(2) ** -200]
    L.append(f"3  cells T[i, j, k] that are not 0: {len(nz)} of 64; all of them have i = k: {all(i == k for i, j, k in nz)}"); L.append("   plate j: values at (i, k) = (0,0), (1,1), (2,2), (3,3)" if all(i == k for i, j, k in nz) else "   cell (i, j, k): value")
    if all(i == k for i, j, k in nz):
        L += [f"   j = {j}\t" + "\t".join(f(M[j][m, m]) for m in range(4)) for j in range(4)]
    else:
        L += [f"   ({i}, {j}, {k})\t{f(M[j][i, k])}" for i, j, k in nz]
    com = max(abs(v) for i in range(4) for j in range(i) for v in (M[i] * M[j] - M[j] * M[i])); sym = max(abs(v) for j in range(4) for v in (M[j] - M[j].T)); L.append(f"4  plates commute: largest component of M_i M_j - M_j M_i = {mp.nstr(com, 3)}; plates symmetric: largest component of M_j - M_j^T = {mp.nstr(sym, 3)}")
    if max(com, sym) > mp.mpf(2) ** -200:
        L.append("5-7  not applicable: the plates do not commute or are not symmetric, so they have no simultaneous diagonal form"); (OUT / f"settled_{name}.txt").write_text("\n".join(L) + "\n"); print("\n".join(L), flush=True)
        SUM.append(f"{name}: cells not 0: {len(nz)} of 64; |u_j| = " + ", ".join(f(mp.sqrt(mp.fsum(x * x for x in u)), 8) for u in U) + f"; plates do not commute (largest component {mp.nstr(com, 3)}); largest |<u_i, u_j>| for i != j: {mp.nstr(max(abs(mp.fsum(a * b for a, b in zip(U[i], U[j]))) for i in range(4) for j in range(i)), 3)}; real parts of u_j: " + ", ".join(f(u[0], 6) for u in U)); return
    E, V = mp.eigsy(M[1] + 2 * M[2] + 4 * M[3]); D = [V.T * M[j] * V for j in range(4)]; offd = max(abs(D[j][a, b]) for j in range(4) for a in range(4) for b in range(4) if a != b); v = [[D[j][m, m] for j in range(4)] for m in range(4)]
    L.append(f"5  independent parts m = 0..3 (simultaneous diagonal form; largest off-diagonal component {mp.nstr(offd, 3)}); v_m = (d_0(m), d_1(m), d_2(m), d_3(m))"); L += [f"   m = {m}\t" + "\t".join(f(x) for x in v[m]) for m in range(4)]
    G = [[mp.fsum(a * b for a, b in zip(v[m], v[n])) for n in range(4)] for m in range(4)]; L.append("6  inner products <v_m, v_n> (diagonal = |v_m|^2)"); L += ["   " + "\t".join(f(x) for x in r) for r in G]
    ang = {(m, n): mp.acos(G[m][n] / mp.sqrt(G[m][m] * G[n][n])) * 180 / mp.pi for m in range(4) for n in range(m + 1, 4)}; L.append("   angles between the parts (degrees): " + ", ".join(f"({m},{n}) {mp.nstr(a, 9)}" for (m, n), a in ang.items()) + f"; a regular tetrahedron has {mp.nstr(mp.acos(mp.mpf(-1) / 3) * 180 / mp.pi, 9)}")
    pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]; L.append("7  three ways to split the four parts into two pairs: inner products inside the pairs: " + "; ".join(f"{{{a[0]}{a[1]}|{b[0]}{b[1]}}} {f(G[a[0]][a[1]], 10)}, {f(G[b[0]][b[1]], 10)}" for a, b in pairs))
    (OUT / f"settled_{name}.txt").write_text("\n".join(L) + "\n"); print("\n".join(L), flush=True)
    a3 = sorted(float(ang[p[0]]) for p in pairs); SUM.append(f"{name}: cells not 0: {len(nz)} of 64; |u_j| = " + ", ".join(f(mp.sqrt(mp.fsum(x * x for x in u)), 8) for u in U) + f"; plates commute to {mp.nstr(com, 2)}; sizes |v_m|^2 = " + ", ".join(f(G[m][m], 8) for m in range(4)) + "; angles of the three splittings (degrees, sorted): " + ", ".join(f"{x:.6f}" for x in a3))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); ok, nonzero = covariance_check(); SUM.append(f"{'OK ' if ok and nonzero else 'NG '} exact check with one integer array: Tri commutes with an orthogonal change O of the indices i, k together with a different orthogonal change P of the plate number j")
    print(SUM[-1])
    for name in ("BE", "BS", "BL"):
        study(name)
    (OUT / "summary.txt").write_text("\n".join(SUM) + "\n"); print("\n".join(SUM))
