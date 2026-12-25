#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 4：自分の定数倍に戻る状態のまわりの 1 次の変換の固有値を、整数の行列で厳密に求める。エンジンの走行はしない。数値は使わない。2026-12-25
目的: lr_3（倍精度と多倍長）で、四元数の積表そのものが「形の外へ毎歩ちょうど 3 倍で育つ向き」を持つと出た。
     それが何本あり、どの置き方の中にあるのかを、整数の計算だけで確かめる。あわせて、乱れても形を保った複素数版の土台（配列 1 ⊗ 全部 1）と比べる。
対象（全部 N = 4、64 成分。成分は整数）:
  TABLE     四元数の積表（板 = L(e_j)。左掛けの置き方の HT、左に枠・右に位相の置き方の BT と同じ配列）
  K_a_b     板 0 = a・1、板 j = b・L(e_j) R(e_j)（j = 1, 2, 3）。lr_2 で BE・BS が落ち着いた形（位相 u_0 が実数、u_j が虚数単位の向き）。(a, b) = (1, 1), (1, 2), (1, 3), (2, 1)
  R0        配列 1 ⊗ 全部 1（複素数版で、乱れても形を保った土台）
  A1A1      配列 1 ⊗ 配列 1（固い段だけの掛け算）
やり方:
  Tri を m 歩施して T の定数倍 κ T に戻る最小の m（1 か 2）を見つける。m 歩ぶんの微分 D = DTri(T_{m-1}) … DTri(T_0)（64×64 の整数の行列）を作る。
  DTri(T) の列は 3 次の式の恒等式 [f(T + e) − f(T − e)] / 2 − f(e)（f は定義どおりの packed_lib の tri）。
  D / κ の固有値が、状態の大きさに対する乱れの比の m 歩ぶんの倍率。全体の大きさの向き（T 自身）は必ず 3^m。
  固有多項式を整数のまま因数分解し、根ごとに重複度を数える。|根|^(1/m) が 1 歩あたりの倍率。
  倍率が 1 歩あたり 3 の固有空間（D − 3^m κ の核）について：次元（＝重複度か）、左掛けの置き方 S_L・左に枠と右に位相の置き方 S_B・その和の中にある次元。
  （S_L と S_B は lr_3 と同じ 16 次元ずつ。R0 と A1A1 には当てはめない）
出力: runs/left_frame_right_phase_20261225/exact_spectrum/spectrum_<対象>.tsv、summary.txt
"""
import importlib, sys
import numpy as np
import sympy as sp
PK = importlib.import_module("packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_20261225"); QL = importlib.import_module("quat_lib_quaternion_level_plates_as_left_multiplication_states_and_the_step_of_four_plates_20261225")
LR = importlib.import_module("lr_lib_quaternion_level_left_frame_of_the_table_and_right_phase_of_each_plate_states_step_readouts_20261225"); OUT = LR.OUT / "exact_spectrum"; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def from_plates(M):
    T = np.empty((4, 4, 4), dtype=object)
    for j in range(4):
        for i in range(4):
            for k in range(4):
                T[i, j, k] = int(M[j][i][k])
    return T


def tangent(fam):
    """形の中の向き 16 個を列に並べた 64×16 の整数の行列"""
    cols = []
    for j in range(4):
        for c in range(4):
            X = [[0, 0, 0, 0] for _ in range(4)]; X[j][c] = 1; M = [QL.L(X[p]) if fam == "L" else LR.plate(p, X[p]) for p in range(4)]; cols.append([int(v) for v in from_plates(M).flat])
    return sp.Matrix(cols).T


def states():
    S = {"TABLE": from_plates([QL.L(LR.UNIT[j]) for j in range(4)])}
    for a, b in ((1, 1), (1, 2), (1, 3), (2, 1)):
        S[f"K_{a}_{b}"] = from_plates([LR.plate(0, [a, 0, 0, 0])] + [LR.plate(j, [b * x for x in LR.UNIT[j]]) for j in (1, 2, 3)])
    one = PK.level([1] * 8); a1 = PK.level(PK.A1); S["R0"] = PK.product([a1, one]); S["A1A1"] = PK.product([a1, a1]); return S


def dtri(T):
    n = T.size; D = sp.zeros(n, n)
    for c in range(n):
        e = np.zeros(n, dtype=object); e[c] = 1; e = e.reshape(T.shape); col = PK.tri(T + e) - PK.tri(T - e)
        f = PK.tri(e)
        for r in range(n):
            v = col.flat[r]; assert v % 2 == 0; D[r, c] = v // 2 - f.flat[r]
    return D


def study(name, T, SL, SB):
    n = T.size; D = sp.eye(n); X = T; m = 0; kappa = None
    while m < 2 and kappa is None:
        D = dtri(X) * D; X = PK.tri(X); m += 1; i0 = next(i for i in range(n) if T.flat[i] != 0); q = sp.Rational(int(X.flat[i0]), int(T.flat[i0]))
        if all(sp.Rational(int(X.flat[i])) == q * int(T.flat[i]) for i in range(n)):
            kappa = q
    if kappa is None:
        say(f"{name}: does not return to a multiple of itself within 2 steps; skipped"); return
    lam = sp.Symbol("lam"); poly = sp.Poly(D.charpoly(lam).as_expr(), lam); fac = sp.factor_list(poly.as_expr(), lam)[1]; rows = []
    for f, mult in fac:
        for r in sp.Poly(f, lam).all_roots() if sp.Poly(f, lam).degree() <= 2 else [sp.CRootOf(f, i) for i in range(sp.Poly(f, lam).degree())]:
            ratio = sp.nsimplify(r / kappa); mod = sp.Abs(ratio); per = sp.simplify(mod ** sp.Rational(1, m)); rows.append((float(per), str(ratio), str(sp.simplify(mod)), str(per), mult, str(f)))
    rows.sort(key=lambda r: -r[0]); (OUT / f"spectrum_{name}.tsv").write_text("eigenvalue_of_D_over_kappa\tmodulus\tfactor_per_step\tfactor_per_step_decimal\tmultiplicity\tfactor_of_the_characteristic_polynomial\n" + "\n".join(f"{r[1]}\t{r[2]}\t{r[3]}\t{r[0]:.9f}\t{r[4]}\t{r[5]}" for r in rows) + "\n")
    tot = sum(r[4] for r in rows); grow = sum(r[4] for r in rows if r[0] > 1 + 1e-12); three = sum(r[4] for r in rows if abs(r[0] - 3) < 1e-12); one = sum(r[4] for r in rows if abs(r[0] - 1) < 1e-12); zero = sum(r[4] for r in rows if r[0] == 0)
    groups = {}
    for r in rows:
        groups[r[3]] = groups.get(r[3], 0) + r[4]
    say(f"{name}: returns after m = {m} step(s) with kappa = {kappa}; eigenvalues counted: {tot} of {n}; factor per step > 1: {grow} (of which exactly 3: {three}); exactly 1: {one}; exactly 0: {zero}; between 0 and 1: {tot - grow - one - zero}")
    say(f"   factor per step : multiplicity = " + ", ".join(f"{k} : {v}" for k, v in sorted(groups.items(), key=lambda kv: -float(sp.N(sp.sympify(kv[0]))))))
    if SL is not None:
        E = (D - 3 ** m * kappa * sp.eye(n)).nullspace(); E = sp.Matrix.hstack(*E) if E else sp.zeros(n, 0); dE = E.shape[1]; inter = lambda S: dE + S.rank() - sp.Matrix.hstack(E, S).rank(); SLB = sp.Matrix.hstack(SL, SB)
        self_in = sp.Matrix.hstack(E, sp.Matrix([int(v) for v in T.flat])).rank() == dE
        say(f"   eigenspace of the factor 3 per step: dimension {dE} (multiplicity {three}); the state itself is in it: {self_in}; inside S_L: {inter(SL)}; inside S_B: {inter(SB)}; inside S_L + S_B (dimension {SLB.rank()}): {inter(SLB)}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); SL, SB = tangent("L"), tangent("B"); S = states(); pick = sys.argv[1:] or list(S)
    say(f"S_L: rank {SL.rank()}; S_B: rank {SB.rank()}; S_L and S_B together: rank {sp.Matrix.hstack(SL, SB).rank()} (so they share {SL.rank() + SB.rank() - sp.Matrix.hstack(SL, SB).rank()} directions)")
    for name in pick:
        q = name in ("R0", "A1A1"); study(name, S[name], None if q else SL, None if q else SB)
    (OUT / f"summary{'' if not sys.argv[1:] else '_' + '_'.join(pick)}.txt").write_text("\n".join(TXT) + "\n")
