#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 1（左に枠・右に位相の置き方）：文字式の証明。エンジンの走行はしない。2026-12-25
確かめること（文字は全部独立な変数。sympy で展開して 0 になることを見る。数値は使わない）:
  1 右掛けは積を逆順に保つ  R(a) R(b) = R(b a)                                   （8 文字）
  2 左掛けと右掛けは交換する  L(a) R(b) = R(b) L(a)                               （8 文字）
  3 符号の表  e_p e_j e_p = s_pj e_j。s_00 = +1、s_p0 = −1（p ≠ 0）、s_0a = +1、s_aa = −1、s_pa = +1（p ≠ 0, a）。列の和は −2（j = 0）と +2（j ≠ 0）
  4 段の板が L(e_j) R(u_j) のとき、定義どおりの Tri（Σ_pqr T_ipq T_qjr T_rpk）の板は L(e_j) R(u_j′)、u_j′ = Σ_p s_pj u_p u_j u_p   （16 文字、64 マス。形が閉じる）
  5 板どうしは、u_j が何であっても直交する：tr(M_i M_jᵀ) / 4 = δ_ij |u_j|²          （16 文字）
  6 u_j′ = Σ_p s_pj (2 <u_p, ū_j> u_p − |u_p|² ū_j)                               （16 文字。四元数の恒等式 a x a = 2 <a, x̄> a − |a|² x̄ による書き直し）
  7 特別な場合：(a) u_j が全部 1 → u_0′ = −2、u_a′ = +2（積表の既知の倍率）
               (b) u_j が全部同じ u → u_0′ = −2 u³、u_a′ = +2 u³（u の 4 文字。角は 3 倍。複素数版に枠を付けたもの）
               (c) u_j が全部 1 と e1 の張る面にある（交換する）→ u_j′ = (Σ_p s_pj u_p²) u_j   （8 文字。向きは 1 つのまま。大きさの比は動く）
  8 式の対称性：(a) 位相の虚数部分を一斉に回す R = diag(1, R3) について F(R U) = R F(U)。R3 は整数の反対称行列からケーリー変換で作った有理数の回転（乱数は使わない）
               (b) 全体を λ 倍すると λ³ 倍（16 文字と λ）
               (c) 板の番号 1, 2, 3 の巡回（e1 → e2 → e3 → e1 は四元数の自己同型）：u を (u0, u3, u1, u2) に並べ替えると、u′ も同じ並べ替えになる
  9 置き方を広げると閉じないこと：板を L(a_j) R(u_j)（a_j も文字）にすると、Tri の板は一般には L(・) R(・) の 1 項の形に書けない。
    その印として、板 0 の 4×4 の行列を、L(e_r) R(e_c) の 16 個の係数（r, c の表）に直したとき、表の階数が 1 より大きい例があることを見る
    （例は整数：a = (1, 1 + e1, e2, e3)、u = (1, e1, 1 + e2, e3)。枠と位相の両方が単位からずれると形の外に出る。
     最初の版の例は a = (1, 1 + e1, e2, e3)、u = (1, e1, e2, e3) で、階数は全部 1 だった：u が単位だけだと u_p u_j u_p = ±u_j なので右側が共通になり、形は保たれる。
     例の選び方の誤りで、その出力は logs/run_lr_1_proofs_first_version_the_example_of_check_9_was_wrong.txt に残した。その場合も確かめる項目として残す）
出力: runs/left_frame_right_phase_20261225/proofs/proofs.txt
"""
import importlib, sys
import sympy as sp
P = importlib.import_module("lr_lib_quaternion_level_left_frame_of_the_table_and_right_phase_of_each_plate_states_step_readouts_20261225"); QL = P.QL; OUT = P.OUT / "proofs"; TXT = []; BAD = []


def say(ok, s):
    TXT.append(f"{'OK ' if ok else 'NG '} {s}"); print(TXT[-1], flush=True); BAD.extend([] if ok else [s])


zero = lambda v: all(sp.expand(x) == 0 for x in v); flat = lambda M: [x for r in M for x in r]; conj = lambda q: [q[0], -q[1], -q[2], -q[3]]; dot = lambda a, b: sum(x * y for x, y in zip(a, b)); mat = lambda M: sp.Matrix(M)


def cayley(A):
    A = sp.Matrix(A); n = A.shape[0]; return (sp.eye(n) - A) * (sp.eye(n) + A).inv()


def tri_plates(M):
    """定義どおり：T[i][j][k] = M[j][i, k] として Σ_pqr T_ipq T_qjr T_rpk を板ごとの 4×4 に"""
    T = [[[M[j][i, k] for k in range(4)] for j in range(4)] for i in range(4)]
    return [sp.Matrix(4, 4, lambda i, k: sp.expand(sum(T[i][p][q] * T[q][j][r] * T[r][p][k] for p in range(4) for q in range(4) for r in range(4)))) for j in range(4)]


def lr_table(X):
    """4×4 の行列 X を Σ_rc t[r][c] L(e_r) R(e_c) と書いたときの係数の表。L(e_r) R(e_c) の 16 個は tr(AᵀB) = 4 δ で直交する（下で確かめる）"""
    B = [[mat(QL.L(P.UNIT[r])) * mat(P.R(P.UNIT[c])) for c in range(4)] for r in range(4)]
    return sp.Matrix(4, 4, lambda r, c: sp.expand((B[r][c].T * X).trace()) / 4), B


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    a = list(sp.symbols("a0:4")); b = list(sp.symbols("b0:4"))
    say(zero(flat((mat(P.R(a)) * mat(P.R(b)) - mat(P.R(QL.qmul(b, a)))).tolist())), "1  R(a) R(b) = R(b a)  (8 letters)")
    say(zero(flat((mat(QL.L(a)) * mat(P.R(b)) - mat(P.R(b)) * mat(QL.L(a))).tolist())), "2  L(a) R(b) = R(b) L(a)  (8 letters)")
    S = P.SG; want = [[1, 1, 1, 1], [-1, -1, 1, 1], [-1, 1, -1, 1], [-1, 1, 1, -1]]
    say(S == want and [sum(S[p][j] for p in range(4)) for j in range(4)] == [-2, 2, 2, 2], f"3  e_p e_j e_p = s_pj e_j, computed from the product: rows p = 0..3: {S}; column sums -2, 2, 2, 2")
    u = [list(sp.symbols(f"u{j}_0:4")) for j in range(4)]; M = [mat(P.plate(j, u[j])) for j in range(4)]; tri = tri_plates(M); un = P.step(u)
    say(all(zero(flat((tri[j] - mat(P.plate(j, un[j]))).tolist())) for j in range(4)), "4  plates L(e_j) R(u_j): Tri by the definition (sum over p, q, r) has plates L(e_j) R(u_j'), u_j' = sum_p s_pj u_p u_j u_p  (16 letters, 64 cells)")
    say(all(sp.expand((M[i] * M[j].T).trace() / 4 - (dot(u[j], u[j]) if i == j else 0)) == 0 for i in range(4) for j in range(4)), "5  tr(M_i M_j^T) / 4 = delta_ij |u_j|^2 for any u  (16 letters): the four plates stay orthogonal")
    alt = [[sum(S[p][j] * (2 * dot(u[p], conj(u[j])) * u[p][c] - dot(u[p], u[p]) * conj(u[j])[c]) for p in range(4)) for c in range(4)] for j in range(4)]
    say(zero([un[j][c] - alt[j][c] for j in range(4) for c in range(4)]), "6  u_j' = sum_p s_pj (2 <u_p, conj u_j> u_p - |u_p|^2 conj u_j)  (16 letters)")
    one = [[1, 0, 0, 0]] * 4; say(P.step(one) == [[-2, 0, 0, 0], [2, 0, 0, 0], [2, 0, 0, 0], [2, 0, 0, 0]], "7a all u_j = 1: u_0' = -2, u_a' = +2")
    v = list(sp.symbols("v0:4")); v3 = QL.qmul(QL.qmul(v, v), v); sv = P.step([v] * 4)
    say(zero([sv[0][c] + 2 * v3[c] for c in range(4)] + [sv[j][c] - 2 * v3[c] for j in (1, 2, 3) for c in range(4)]), "7b all u_j = u: u_0' = -2 u^3, u_a' = +2 u^3  (4 letters)")
    w = [[sp.Symbol(f"x{j}"), sp.Symbol(f"y{j}"), 0, 0] for j in range(4)]; sw = P.step(w); sq = [QL.qmul(x, x) for x in w]
    fac = [[sum(S[p][j] * sq[p][c] for p in range(4)) for c in range(4)] for j in range(4)]; say(zero([sw[j][c] - QL.qmul(fac[j], w[j])[c] for j in range(4) for c in range(4)]), "7c all u_j in the plane of 1 and e1: u_j' = (sum_p s_pj u_p^2) u_j  (8 letters)")
    R3 = cayley([[0, 1, 2], [-1, 0, 3], [-2, -3, 0]]); Rr = sp.diag(1, R3); rot = lambda q: list(Rr * sp.Matrix(q)); ur = [rot(x) for x in u]; sr = P.step(ur)
    say(R3 * R3.T == sp.eye(3) and R3.det() == 1, f"8a rational rotation from the Cayley transform: R3 R3^T = 1, det = 1 (first row {list(R3.row(0))})")
    say(zero([sr[j][c] - rot(un[j])[c] for j in range(4) for c in range(4)]), "8a F(R U) = R F(U) for R = diag(1, R3) acting on every phase  (16 letters)")
    lam = sp.Symbol("lam"); sl = P.step([[lam * c for c in x] for x in u]); say(zero([sl[j][c] - lam ** 3 * un[j][c] for j in range(4) for c in range(4)]), "8b F(lam U) = lam^3 F(U)")
    cyc = lambda q: [q[0], q[3], q[1], q[2]]; uc = [cyc(u[0]), cyc(u[3]), cyc(u[1]), cyc(u[2])]; sc = P.step(uc); wantc = [cyc(un[0]), cyc(un[3]), cyc(un[1]), cyc(un[2])]
    say(zero([sc[j][c] - wantc[j][c] for j in range(4) for c in range(4)]), "8c cyclic change of the plates 1, 2, 3 together with e1 -> e2 -> e3 -> e1 inside every phase commutes with the step  (16 letters)")
    tab0, B = lr_table(sp.eye(4)); orth = all(sp.expand((B[r][c].T * B[r2][c2]).trace()) == (4 if (r, c) == (r2, c2) else 0) for r in range(4) for c in range(4) for r2 in range(4) for c2 in range(4))
    say(orth, "9  the 16 matrices L(e_r) R(e_c) are orthogonal: tr(A^T B) = 4 delta")
    A9 = [[1, 0, 0, 0], [1, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]; E9 = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]; U9 = [[1, 0, 0, 0], [0, 1, 0, 0], [1, 0, 1, 0], [0, 0, 0, 1]]
    rk = lambda A, U: [lr_table(x)[0].rank() for x in tri_plates([mat(QL.L(A[j])) * mat(P.R(U[j])) for j in range(4)])]; r_both, r_frame, r_phase, r_table = rk(A9, U9), rk(A9, E9), rk(E9, U9), rk(E9, E9)
    say(max(r_both) > 1, f"9  plates L(a_j) R(u_j) with a = (1, 1 + e1, e2, e3) and u = (1, e1, 1 + e2, e3): ranks of the tables of the new plates = {r_both} (not one term L R: the wider placement does not close)")
    say(max(r_frame) <= 1 and max(r_phase) <= 1 and max(r_table) <= 1, f"9  for comparison: only the frame moved (u = units): {r_frame}; only the phase moved (frame of the table): {r_phase}; neither: {r_table}")
    TXT.append("ALL PASSED" if not BAD else f"FAILED: {len(BAD)}"); print(TXT[-1]); (OUT / "proofs.txt").write_text("\n".join(TXT) + "\n"); sys.exit(1 if BAD else 0)
