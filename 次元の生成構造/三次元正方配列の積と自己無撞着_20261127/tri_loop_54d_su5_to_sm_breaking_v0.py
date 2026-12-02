#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 K：54 次元結晶 U* = su(5) ⊕ 3(5+5bar) の G_SM = SU(3)_C x SU(2)_L x U(1)_Y 不変
10 変数部分空間（ゲージ 5 変数: a3, a2, a3X, a2X, a1X + 物質 5 変数: y3d, y1d, y2L, y1L, yX）
における：
  (1) 54D 直接 Tri(T) の厳密閉包確認
  (2) U* における 9D 接空間ヤコビアン固有値（SU(5) -> G_SM 破れ方向の不安定モード特定）
  (3) 重ボソン X/Y を微小に弱めたとき（1 - eps）の鞍型軌道上の
      結合比 (alpha_3 : alpha_2 : alpha_1) と Weinberg 角 sin^2(theta_W) の 3/8 からの走行方向。

乱数なし・新規割り算なし。54D の直接 Tri(T) をそのまま使用。
"""
import time
import numpy as np

import hexagon_exp6_54d_kappa_v0 as m
from tri_loop_42d_sm_matrix_map_v0 import build_sm_generators, real10

OUT = "results/tri_loop_54d_su5_to_sm_breaking_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification K: 54D U* under SU(5) -> G_SM breaking (10-var exact closure, modes & sin^2 theta_W)")
    log("=" * 98)

    gens = build_sm_generators()  # 0..7: su3, 8..10: su2, 11: u1, 12..23: XY
    f24 = np.zeros((24, 24, 24))
    for a in range(24):
        for b in range(24):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(24):
                f24[a, b, c] = -2.0 * np.real(np.trace(C @ gens[c]))

    R10 = [real10(g) for g in gens]
    idx_su3 = set(range(0, 8))
    idx_su2 = set(range(8, 11))
    idx_u1 = {11}
    idx_xy = set(range(12, 24))

    idx_d = [0, 1, 2, 5, 6, 7]
    idx_L = [3, 4, 8, 9]

    # 1. ゲージ側 5 基底 (54, 54, 54)
    Bf3 = np.zeros((54, 54, 54))
    Bf2 = np.zeros((54, 54, 54))
    Bf3X = np.zeros((54, 54, 54))
    Bf2X = np.zeros((54, 54, 54))
    Bf1X = np.zeros((54, 54, 54))

    for a in range(24):
        for b in range(24):
            for c in range(24):
                val = f24[a, b, c]
                if abs(val) < 1e-14:
                    continue
                s = {a, b, c}
                if s <= idx_su3:
                    Bf3[a, b, c] = val
                elif s <= idx_su2:
                    Bf2[a, b, c] = val
                elif len(s & idx_xy) == 2:
                    if s & idx_su3:
                        Bf3X[a, b, c] = val
                    elif s & idx_su2:
                        Bf2X[a, b, c] = val
                    elif s & idx_u1:
                        Bf1X[a, b, c] = val
                    else:
                        raise RuntimeError("Unexpected gauge triple")
                else:
                    raise RuntimeError(f"Unexpected gauge triple {s}")

    # 検算: Bf3 + Bf2 + Bf3X + Bf2X + Bf1X == f24
    assert np.linalg.norm((Bf3 + Bf2 + Bf3X + Bf2X + Bf1X)[:24, :24, :24] - f24) < 1e-14

    # 2. 物質側 5 基底 (3 世代等重み: y3d, y1d, y2L, y1L, yX)
    def make_mat54(gauge_set, mask_rows, mask_cols):
        T = np.zeros((54, 54, 54))
        mask = np.zeros((10, 10))
        for i in mask_rows:
            for j in mask_cols:
                mask[i, j] = 1.0
        for cp in range(3):
            o = 24 + 10 * cp
            for a in gauge_set:
                M = -(R10[a] * mask)
                T[a, o:o+10, o:o+10] += M
                T[o:o+10, o:o+10, a] += M
                T[o:o+10, a, o:o+10] -= M
        return T

    B3d = make_mat54(idx_su3, idx_d, idx_d)
    B1d = make_mat54(idx_u1, idx_d, idx_d)
    B2L = make_mat54(idx_su2, idx_L, idx_L)
    B1L = make_mat54(idx_u1, idx_L, idx_L)
    # X/Y 物質結合: d <-> L の非対角ブロック
    BXm = make_mat54(idx_xy, idx_d, idx_L) + make_mat54(idx_xy, idx_L, idx_d)

    basis10 = [Bf3, Bf2, Bf3X, Bf2X, Bf1X, B3d, B1d, B2L, B1L, BXm]
    names10 = ["a3", "a2", "a3X", "a2X", "a1X", "y3d", "y1d", "y2L", "y1L", "yX"]
    norms10 = np.array([float(np.vdot(B, B)) for B in basis10])

    # 直交性検算
    G_orth = np.zeros((10, 10))
    for i in range(10):
        for j in range(10):
            G_orth[i, j] = float(np.vdot(basis10[i], basis10[j])) / np.sqrt(norms10[i] * norms10[j])
    assert np.max(np.abs(G_orth - np.eye(10))) < 1e-14

    def T10(v):
        T = np.zeros((54, 54, 54))
        for k in range(10):
            if v[k] != 0.0:
                T += float(v[k]) * basis10[k]
        return T

    def proj10(T):
        c = np.array([float(np.vdot(T, basis10[k])) / norms10[k] for k in range(10)])
        rec = T10(c)
        leak = float(np.linalg.norm(T - rec) / max(1e-15, np.linalg.norm(T)))
        return c, leak

    # U* の一致検算 (a_all = -0.6, y_all = 1.0)
    v_star_raw = np.array([-0.6, -0.6, -0.6, -0.6, -0.6, 1.0, 1.0, 1.0, 1.0, 1.0])
    U_star = T10(v_star_raw)
    U_star = U_star / np.linalg.norm(U_star)
    tr_u = m.tri(U_star)
    lam_u = float(np.vdot(tr_u, U_star))
    fp_err = float(np.linalg.norm(tr_u - lam_u * U_star) / np.linalg.norm(tr_u))
    log(f"   Basis norm^2: " + ", ".join(f"{nm}={nv:.1f}" for nm, nv in zip(names10, norms10)))
    log(f"   U* check: lam_u = {lam_u:.10f} (= 1/162 = {1/162:.10f}), fixed-point err = {fp_err:.2e}")

    # [1] 10 変数 G_SM 不変空間の厳密閉包検算
    v_test = np.array([-0.7, -0.5, -0.4, -0.3, -0.2, 1.1, 0.8, 0.9, 0.6, 0.5])
    _, leak_test = proj10(m.tri(T10(v_test)))
    log(f"\n[1] Exact closure check of 10-var G_SM-invariant subspace inside 54D:")
    log(f"    relative leak outside 10D subspace = {leak_test:.3e}")

    # [2] U* における 9D 接空間ヤコビアン（SU(5) -> G_SM 破れ方向の全 9 固有値と固有ベクトル）
    B_u = [basis10[k] / np.sqrt(norms10[k]) for k in range(10)]
    u_z = np.array([float(np.vdot(U_star, B_u[k])) for k in range(10)])
    U_s, _, _ = np.linalg.svd(u_z.reshape(-1, 1), full_matrices=True)
    B9 = U_s[:, 1:]  # (10, 9)
    J9 = np.zeros((9, 9))
    for k in range(9):
        V = sum(B9[j, k] * B_u[j] for j in range(10))
        W = m.dtri(U_star, V) / lam_u
        W = W - np.vdot(W, U_star) * U_star
        w_z = np.array([float(np.vdot(W, B_u[j])) for j in range(10)])
        J9[:, k] = B9.T @ w_z
    evals, evecs = np.linalg.eigh(J9)

    log("\n[2] Exact 9D tangent spectrum at U* in the G_SM-invariant 10D subspace:")
    log(f"   {'#':>2s} | {'mu':>10s} | {'type':>10s} | dominant components in (a3,a2,a3X,a2X,a1X | y3d,y1d,y2L,y1L,yX) [raw coeff delta/base]")
    log("   " + "-" * 96)
    for idx in range(9):
        mu = evals[idx]
        # 元の座標系 v (ratio delta_v / v_star) に戻して見やすくする
        vec_z = B9 @ evecs[:, idx]
        vec_v = vec_z / np.sqrt(norms10)
        # 相対変化 delta_v / |v_star_raw| で規格化
        rel = vec_v / np.abs(v_star_raw)
        rel = rel / np.max(np.abs(rel))
        tag = "UNSTABLE" if mu > 1.0 + 1e-6 else ("GOLDSTONE" if abs(mu - 1.0) < 1e-5 else "STABLE")
        # 全 10 成分の相対変化を表示
        comp_g = " ".join(f"{names10[k]}:{rel[k]:+.2f}" for k in range(5))
        comp_m = " ".join(f"{names10[k]}:{rel[k]:+.2f}" for k in range(5, 10))
        log(f"   {idx+1:2d} | {mu:+10.6f} | {tag:>10s} | [{comp_g} | {comp_m}]")

    # [3] 重ボソン X/Y を微小に弱めた (1 - eps) 初期値からの 54D 直接 G_kappa 軌道追跡！
    #     （eps = 1e-3, kappa = 0.25 および kappa = 0.4832）
    #     Weinberg 角の読出し（GUT 正規化 Y_GUT = sqrt(3/5) Y_SM なので y1 = y2 で sin^2(theta_W) = 3/8 = 0.375）:
    #       sin^2(theta_W)_L = (3/5 * y1L^2) / (y2L^2 + 3/5 * y1L^2)
    #       sin^2(theta_W)_X = (3/5 * a1X^2) / (a2X^2 + 3/5 * a1X^2)
    #       alpha3 / alpha2 (matter) = (y3d / y2L)^2,  (gauge) = (a3 / a2)^2
    log("\n[3] Direct 54D G_kappa trajectory from U* with heavy X/Y suppressed by (1 - 1e-3):")
    eps = 1e-3
    for kap in (0.25, 0.4832):
        v0 = v_star_raw.copy()
        # X/Y 成分 (a3X, a2X, a1X, yX -> indices 2, 3, 4, 9) を (1 - eps) 倍
        for idx_x in (2, 3, 4, 9):
            v0[idx_x] *= (1.0 - eps)
        T = T10(v0)
        T = T / np.linalg.norm(T)
        log(f"\n   --- kappa = {kap:.4f} (X/Y suppressed by 1e-3 at n=0) ---")
        log(f"   {'step':>4s} | {'a3/a2':>8s} | {'y3d/y2L':>8s} | {'y1L/y2L':>8s} | {'y1d/y3d':>8s} | {'yX/y3d':>8s} | {'sin2_tW(L)':>10s} | {'sin2_tW(X)':>10s}")
        log("   " + "-" * 86)
        for n in range(1, 81):
            tr = m.tri(T)
            n_tr = np.linalg.norm(tr)
            sgn = 1.0 if float(np.vdot(tr, T)) >= 0 else -1.0
            T = (1.0 - kap) * T + kap * (sgn * tr / n_tr)
            T = T / np.linalg.norm(T)
            if n in (1, 5, 10, 15, 20, 25, 30, 35, 40, 50, 60, 80):
                c, _ = proj10(T)
                a3, a2, a3X, a2X, a1X, y3d, y1d, y2L, y1L, yX = c
                r_a32 = a3 / a2 if abs(a2) > 1e-12 else np.nan
                r_y32 = y3d / y2L if abs(y2L) > 1e-12 else np.nan
                r_12L = y1L / y2L if abs(y2L) > 1e-12 else np.nan
                r_13d = y1d / y3d if abs(y3d) > 1e-12 else np.nan
                r_X3 = yX / y3d if abs(y3d) > 1e-12 else np.nan
                s2_L = (0.6 * y1L**2) / (y2L**2 + 0.6 * y1L**2) if (y2L**2 + 0.6 * y1L**2) > 1e-20 else np.nan
                s2_X = (0.6 * a1X**2) / (a2X**2 + 0.6 * a1X**2) if (a2X**2 + 0.6 * a1X**2) > 1e-20 else np.nan
                log(f"   {n:4d} | {r_a32:8.4f} | {r_y32:8.4f} | {r_12L:8.4f} | {r_13d:8.4f} | {r_X3:8.4f} | {s2_L:10.6f} | {s2_X:10.6f}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
