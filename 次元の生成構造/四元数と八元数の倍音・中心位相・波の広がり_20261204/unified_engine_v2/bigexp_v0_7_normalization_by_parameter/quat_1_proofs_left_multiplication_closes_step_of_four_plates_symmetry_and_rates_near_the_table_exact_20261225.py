#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""段階 0（その 1、四元数版）：文字式の証明。エンジンの走行はしない。2026-12-25
計画: 実験計画_四元数版_…_20261225.md（2.1 節・2.2 節・2.3 節の手計算を、文字式で厳密に確かめる）
確かめること（文字は全部独立な変数。sympy で展開して 0 になることを見る。数値は使わない）:
  1 四元数の恒等式  a x a = 2 <a, x̄> a − |a|² x̄                               （a, x の 8 文字）
  2 左掛けは積を保つ  L(a) L(b) = L(a b)                                         （8 文字）
  3 段の板が L(q_j) のとき、定義どおりの Tri（Σ_pqr T_ipq T_qjr T_rpk）の板は L(Σ_p q_p q_j q_p)   （16 文字。左掛けの形が閉じる）
  4 Σ_p q_p q_j q_p は、Q′ = (2 S − t) C Q の列に等しい                           （16 文字）
  5 式の対称性：R = diag(1, R3)（R3 は 3 次元の回転）と、板の番号の直交の取り替え O について、F(R Q O) = R F(Q) O
    R3 と O は、整数の反対称行列 A からケーリー変換 (1 − A)(1 + A)^-1 で作った有理数の直交行列（乱数は使わない）。Q は 16 文字
    あわせて、R が実数の向きを動かす直交行列のときは成り立たないことも見る（等方なのは虚数の 3 つだけ）
  6 特別な場合：(a) 積表 Q = 1 → Q′ = −2 C   (b) 板が全部同じ四元数の実数倍 q_j = r_j v → Q′ᵀQ′ = t² QᵀQ（板どうしの関係は変わらない）
    (c) HC：板 4 枚とも c + s e1 → 4 (cos 3θ + e1 sin 3θ)（c² + s² = 1 のもとで）   (d) 板が 1, e1, 0, 0 → Q′ = 0
  7 積表のまわり：Q = 1 + ε X（X は 16 文字）のとき、S = Q Qᵀ = 1 + ε E + …、S′ = Q′ Q′ᵀ = 4 (1 + ε E′ + …)、E′ = C E C − 2 E + (tr E) 1
    したがって、実数と虚数をまたぐ成分 E_0a は −3 倍、それ以外（対角和 0 の部分）は −1 倍
  8 2.3 節の置き方（q0 = 1、q_a = c_a + s_a e_a）の 1 歩：板 b に入るほかの向き e_a の成分は 2 c_b c_a s_a
出力: runs/quaternion_level_20261225/stage_0/proofs.txt
"""
import importlib, sys
import sympy as sp
P = importlib.import_module("quat_lib_quaternion_level_plates_as_left_multiplication_states_and_the_step_of_four_plates_20261225"); OUT = P.OUT / "stage_0"; TXT = []; BAD = []


def say(ok, s):
    TXT.append(f"{'OK ' if ok else 'NG '} {s}"); print(TXT[-1], flush=True); BAD.extend([] if ok else [s])


zero = lambda v: all(sp.expand(x) == 0 for x in v); flat = lambda M: [x for r in M for x in r]; conj = lambda q: [q[0], -q[1], -q[2], -q[3]]; dot = lambda a, b: sum(x * y for x, y in zip(a, b))
mat = lambda M: sp.Matrix(M); Cm = sp.diag(1, -1, -1, -1)


def cayley(A):
    A = sp.Matrix(A); n = A.shape[0]; return (sp.eye(n) - A) * (sp.eye(n) + A).inv()


def F(Q):
    """Q は 4×4 の sympy 行列（列が板）"""
    S = Q * Q.T; return (2 * S - S.trace() * sp.eye(4)) * Cm * Q


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    a = list(sp.symbols("a0:4")); x = list(sp.symbols("x0:4")); b = list(sp.symbols("b0:4"))
    lhs = P.qmul(P.qmul(a, x), a); rhs = [2 * dot(a, conj(x)) * a[i] - dot(a, a) * conj(x)[i] for i in range(4)]; say(zero([l - r for l, r in zip(lhs, rhs)]), "1  a x a = 2 <a, conj x> a - |a|^2 conj x  (8 letters)")
    say(zero(flat((mat(P.L(a)) * mat(P.L(b)) - mat(P.L(P.qmul(a, b)))).tolist())), "2  L(a) L(b) = L(a b)  (8 letters)")
    q = [list(sp.symbols(f"q{j}_0:4")) for j in range(4)]; M = [mat(P.L(q[j])) for j in range(4)]; T = [[[M[j][i, k] for k in range(4)] for j in range(4)] for i in range(4)]
    tri = [[[sp.expand(sum(T[i][p][qq] * T[qq][j][r] * T[r][p][k] for p in range(4) for qq in range(4) for r in range(4))) for k in range(4)] for j in range(4)] for i in range(4)]
    sand = P.step_by_sandwich(q); say(all(sp.expand(tri[i][j][k] - mat(P.L(sand[j]))[i, k]) == 0 for i in range(4) for j in range(4) for k in range(4)), "3  plates L(q_j): Tri by the definition (sum over p, q, r) has plates L(sum_p q_p q_j q_p)  (16 letters, 64 cells)")
    st = P.step(q); say(zero([st[j][c] - sand[j][c] for j in range(4) for c in range(4)]), "4  sum_p q_p q_j q_p = column j of (2 S - t) C Q  (16 letters)")
    Q = sp.Matrix(4, 4, lambda r, c: q[c][r]); R3 = cayley([[0, 1, 2], [-1, 0, 3], [-2, -3, 0]]); R = sp.diag(1, R3); O = cayley([[0, 1, 2, 3], [-1, 0, 4, 5], [-2, -4, 0, 6], [-3, -5, -6, 0]]); R4 = O
    say((R3 * R3.T == sp.eye(3)) and (O * O.T == sp.eye(4)), f"5  rational orthogonal matrices from the Cayley transform: R3 R3^T = 1, O O^T = 1 (R3[0] = {list(R3.row(0))})")
    say(zero(flat((F(R * Q * O) - R * F(Q) * O).tolist())), "5  F(R Q O) = R F(Q) O for R = diag(1, R3) and O on the plate number  (16 letters)")
    say(not zero(flat((F(R4 * Q) - R4 * F(Q)).tolist())), "5  for an orthogonal R that moves the real direction, F(R Q) = R F(Q) does NOT hold (only the three imaginary directions are isotropic)")
    say(F(sp.eye(4)) == -2 * Cm, "6a table Q = 1: Q' = -2 C (1 -> -2, e_a -> +2 e_a)")
    v = sp.Matrix(sp.symbols("v0:4")); r = sp.Matrix(sp.symbols("r0:4")); Q1 = v * r.T; t1 = (Q1 * Q1.T).trace(); say(zero(flat((F(Q1).T * F(Q1) - t1 ** 2 * Q1.T * Q1).tolist())), "6b all plates real multiples of one quaternion (q_j = r_j v): Q'^T Q' = t^2 Q^T Q (8 letters)")
    c, s = sp.symbols("c s"); Qc = sp.Matrix(4, 4, lambda rr, cc: [c, s, 0, 0][rr]); want = sp.Matrix(4, 4, lambda rr, cc: [4 * (4 * c ** 3 - 3 * c), 4 * (3 * s - 4 * s ** 3), 0, 0][rr]); red = lambda e: sp.expand(sp.rem(sp.expand(e), c ** 2 + s ** 2 - 1, c))
    say(all(red(e) == 0 for e in flat((F(Qc) - want).tolist())), "6c HC: four plates c + s e1 -> 4 (cos 3 theta + e1 sin 3 theta) modulo c^2 + s^2 = 1")
    Qd = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]); say(F(Qd) == sp.zeros(4), "6d plates 1, e1, 0, 0 (two equal eigenvalues of S, the others 0): Q' = 0")
    eps = sp.Symbol("eps"); X = sp.Matrix(4, 4, sp.symbols("X0:16")); Qe = sp.eye(4) + eps * X; E = X + X.T; S1 = (F(Qe) * F(Qe).T).applyfunc(sp.expand); lin = S1.applyfunc(lambda e: e.coeff(eps, 1)); zer = S1.applyfunc(lambda e: e.coeff(eps, 0))
    say(zer == 4 * sp.eye(4) and zero(flat((lin - 4 * (Cm * E * Cm - 2 * E + E.trace() * sp.eye(4))).tolist())), "7  near the table Q = 1 + eps X: S' = 4 (1 + eps E' + ...), E' = C E C - 2 E + (tr E) 1, E = X + X^T  (16 letters)")
    Ep = Cm * E * Cm - 2 * E + E.trace() * sp.eye(4); say(all(sp.expand(Ep[0, a_] + 3 * E[0, a_]) == 0 for a_ in (1, 2, 3)) and all(sp.expand(Ep[i, j] + E[i, j]) == 0 for i in range(1, 4) for j in range(1, 4) if i != j) and all(sp.expand((Ep[i, i] - Ep.trace() / 4) + (E[i, i] - E.trace() / 4)) == 0 for i in range(4)),
        "7  so E_0a -> -3 E_0a (three components), and every other component without trace -> -1 times itself")
    cc = sp.symbols("c1:4"); ss = sp.symbols("s1:4"); Qa = sp.Matrix(4, 4, lambda rr, col: (1 if rr == 0 else 0) if col == 0 else (cc[col - 1] if rr == 0 else (ss[col - 1] if rr == col else 0))); Fa = F(Qa).applyfunc(sp.expand)
    say(all(sp.expand(Fa[a_, b_] - 2 * cc[b_ - 1] * cc[a_ - 1] * ss[a_ - 1]) == 0 for a_ in (1, 2, 3) for b_ in (1, 2, 3) if a_ != b_), "8  q0 = 1, q_a = c_a + s_a e_a: after one step plate b has the component 2 c_b c_a s_a along another direction e_a (the form of 2.3 is not kept)")
    say(all(sp.expand(Fa[a_, 0] - 2 * cc[a_ - 1] * ss[a_ - 1]) == 0 for a_ in (1, 2, 3)), "8  and plate 0 (= 1) gets the component 2 c_a s_a along e_a")
    TXT.append("ALL PASSED" if not BAD else f"FAILED: {len(BAD)}"); print(TXT[-1]); (OUT / "proofs.txt").write_text("\n".join(TXT) + "\n"); sys.exit(1 if BAD else 0)
