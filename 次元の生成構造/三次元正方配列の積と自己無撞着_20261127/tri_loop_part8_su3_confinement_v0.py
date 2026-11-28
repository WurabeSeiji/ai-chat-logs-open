#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part VIII（純粋 SU(3)_C の多殻カラー閉じ込めポテンシャル・カシミール則・q-qbar 分離検証）
決定論的機械精度検証スクリプト（乱数なし）。

ヒッグス凝縮を導入しない純粋 G_2 ⊃ SU(3)_C 不変真空
  H_pure^(K) = O_8^{⊗K} ⊗ O_8^{int}  (K = 1, 2, 3; N = 64, 512, 4096)
の上で、SU(3)_C 既約表現（カラー 1 重項 1_lep, 1_meson / カラー 3 重項 3_quark / カラー 8 重項 8_sym, 8_gluon）
の動的挙動・殻深さ d 依存性・臨界崩壊点・2 サイト q-qbar (1 重項 vs 8 重項) 分離ポテンシャルを
打ち切りゼロの厳密閉包エンジンで直接計測する。

検証項目：
  [QCD-0] O_8 の G_2 ⊃ SU(3)_C 厳密不変性、各プローブの 2 次カシミール C_2 固有値 (0, 4/3, 3)、
          厳密閉包次元、および K=1 (N=64) 密配列との機械精度対照一致テスト
  [QCD-1] K=1, 2, 3 における各カラー表現 (1_lep, 1_meson, 3_quark, 8_sym, 8_gluon) の
          弱結合線形安定性（減衰率 / 質量ギャップ λ_rep）と臨界崩壊振幅 ε_c(K, R) のスケーリング
  [QCD-2] 多殻 K=2, 3 (N=512, 4096) における殻深さ d=0..K ごとの背景歪み ΔE_bg(d) と
          非シングレット・カシミールエネルギー密度 E_{C2}(d) の空間プロファイル（1 重項 vs 8 重項）
  [QCD-3] 空間分離 q-qbar 対（カラー 1 重項 vs カラー 8 重項）の距離別相互作用ポテンシャル
          （K=1 密配列および K=2 多殻 d=0, 1, 2 での厳密エネルギー・||Tri|| 分裂測定）
  [QCD-4] カシミールスケーリング則（C_2(1):C_2(3):C_2(8) = 0 : 4/3 : 3、比 9/4 = 2.25）の監査
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part5_multishell_gravity_v0 import (
    build_closure,
    build_structure_tensor,
    tri_out_triple_recursive,
    tri3,
)


def step_tri_dense(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def step_tri_K_gen(C, G_out, G_in, K):
    r_in = G_in.shape[0]
    nz_m = [m for m in range(r_in) if np.max(np.abs(C[..., m])) > 1e-15]
    P = np.zeros_like(C)
    cache = {}
    for m in nz_m:
        for n in nz_m:
            for p in nz_m:
                gvec = G_in[m, n, p, :]
                if np.max(np.abs(gvec)) < 1e-15:
                    continue
                key = (m, n, p)
                if key not in cache:
                    cache[key] = tri_out_triple_recursive(C[..., m], C[..., n], C[..., p], G_out, K)
                P += np.einsum("...,q->...q", cache[key], gvec)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(C), 0.0
    return P / nrm, nrm


def build_su3_algebra(O8):
    """O_8 の G_2 導分代数 (14D) と e_7 固定部分代数 SU(3)_C (8D) を厳密構成"""
    basis = []
    for i in range(1, 8):
        for j in range(i + 1, 8):
            M = np.zeros((8, 8), dtype=np.float64)
            M[i, j] = -1.0
            M[j, i] = 1.0
            basis.append(M)
    eqs = [
        (
            np.einsum("mi,mjk->ijk", M, O8)
            + np.einsum("mj,imk->ijk", M, O8)
            - np.einsum("km,ijm->ijk", M, O8)
        ).ravel()
        for M in basis
    ]
    _, s_g2, vt_g2 = np.linalg.svd(np.column_stack(eqs), full_matrices=True)
    g2_gens = [sum(v[k] * basis[k] for k in range(len(basis))) for v in vt_g2[np.sum(s_g2 > 1e-10):]]

    fix7 = [G[:, 7] for G in g2_gens]
    _, s_f7, vt_f7 = np.linalg.svd(np.column_stack(fix7), full_matrices=True)
    su3_gens = [sum(v[k] * g2_gens[k] for k in range(len(g2_gens))) for v in vt_f7[np.sum(s_f7 > 1e-10):]]
    # 標準正規化: Tr(T_a^T T_a) = 1 (3⊕3bar 上で C_2(3)=4/3, C_2(8)=3)
    su3_T = [G / np.linalg.norm(G, "fro") for G in su3_gens]

    # 3 カラー複素対 (a, b, sgn) from J_7 = L_{e7}
    pairs = []
    used = set()
    for a in range(1, 7):
        if a in used:
            continue
        vec = O8[7, a, :]
        b = int(np.argmax(np.abs(vec)))
        sgn = float(vec[b])
        pairs.append((a, b, sgn))
        used.add(a)
        used.add(b)
    return g2_gens, su3_T, pairs


def apply_gen(T, G):
    return (
        np.einsum("pi,pjk->ijk", G, T)
        + np.einsum("pj,ipk->ijk", G, T)
        + np.einsum("pk,ijp->ijk", G, T)
    )


def casimir_op(T, su3_T):
    C = np.zeros_like(T)
    for G in su3_T:
        C -= apply_gen(apply_gen(T, G), G)
    return C


def build_color_probes(O8, pairs):
    """SU(3)_C の厳密 C_2 固有状態プローブ (全て正規化 ||P||_F = 1)"""
    def make_pair_J(a, b, sgn):
        M = np.zeros((8, 8), dtype=np.float64)
        M[b, a] = sgn
        M[a, b] = -sgn
        return M

    def make_pair_P(a, b):
        M = np.zeros((8, 8), dtype=np.float64)
        M[a, a] = 1.0
        M[b, b] = 1.0
        return M

    J_pairs = [make_pair_J(a, b, sgn) for (a, b, sgn) in pairs]
    P_pairs = [make_pair_P(a, b) for (a, b, sgn) in pairs]

    probes = {}
    # 1_lep: レプトン型カラー 1 重項 (e_0, e_0, e_0)
    P = np.zeros((8, 8, 8), dtype=np.float64)
    P[0, 0, 0] = 1.0
    probes["1_lep"] = P

    # 1_meson: クォーク・反クォーク対カラー 1 重項 (b=0, sum_c P_c)
    P = np.zeros((8, 8, 8), dtype=np.float64)
    P[:, 0, :] = (P_pairs[0] + P_pairs[1] + P_pairs[2]) / np.sqrt(6.0)
    probes["1_meson"] = P

    # 8_sym_T3: クォーク・反クォーク対カラー 8 重項 (b=0, P_1 - P_2)
    P = np.zeros((8, 8, 8), dtype=np.float64)
    P[:, 0, :] = (P_pairs[0] - P_pairs[1]) / 2.0
    probes["8_sym_T3"] = P

    # 8_sym_T8: クォーク・反クォーク対カラー 8 重項 (b=0, P_1 + P_2 - 2 P_3)
    P = np.zeros((8, 8, 8), dtype=np.float64)
    P[:, 0, :] = (P_pairs[0] + P_pairs[1] - 2.0 * P_pairs[2]) / np.sqrt(12.0)
    probes["8_sym_T8"] = P

    # 8_gluon_T3: 反対称グルーオン型カラー 8 重項 (b=0, J_1 - J_2)
    P = np.zeros((8, 8, 8), dtype=np.float64)
    P[:, 0, :] = (J_pairs[0] - J_pairs[1]) / 2.0
    probes["8_gluon_T3"] = P

    # 8_gluon_T8_7: 反対称グルーオン型カラー 8 重項 (b=7, J_1 + J_2 - 2 J_3)
    P = np.zeros((8, 8, 8), dtype=np.float64)
    P[:, 7, :] = (J_pairs[0] + J_pairs[1] - 2.0 * J_pairs[2]) / np.sqrt(12.0)
    probes["8_gluon_T8_7"] = P

    # 3_quark: 単一カラー 3 重項 (e_1, e_0, e_0)
    P = np.zeros((8, 8, 8), dtype=np.float64)
    P[1, 0, 0] = 1.0
    probes["3_quark"] = P

    return probes, P_pairs, J_pairs


def extract_shell_profiles(C, b_out, b_in, C2_mat, K):
    """
    各殻深さ d = 0..K（中心 (0,...,0) からのハミング距離）において：
      - 局所サイト (0,...,0, 1,...,1) の自己ブロック (s_i, 0, s_i) での全エネルギー E_loc(d)
      - その局所 8x8x8 テンソルに対する SU(3)_C カシミール期待値 E_C2(d) = <T_loc, C_2 T_loc>
      - カシミール比 <C_2>(d) = E_C2(d) / E_loc(d)
    を厳密抽出する。
    """
    v0 = np.array([b[0, 0, 0] for b in b_out], dtype=np.float64)
    v1 = np.array([b[1, 0, 1] for b in b_out], dtype=np.float64)
    E_loc = np.zeros(K + 1)
    E_c2 = np.zeros(K + 1)
    for d in range(K + 1):
        ten = C
        for s in range(K):
            vec = v0 if s < (K - d) else v1
            ten = np.tensordot(vec, ten, axes=([0], [0]))
        # ten は長さ r_in の正規直交基底係数ベクトル
        E_loc[d] = float(np.dot(ten, ten))
        E_c2[d] = float(ten @ C2_mat @ ten)
    return E_loc, E_c2


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    D0 = np.zeros((8, 8, 8), dtype=np.float64)
    D0[0, 0, 0] = 1.0

    g2_gens, su3_T, pairs = build_su3_algebra(O8)
    probes, P_pairs, J_pairs = build_color_probes(O8, pairs)

    log("=" * 90)
    log("Part VIII 検証：純粋 SU(3)_C の多殻カラー閉じ込めポテンシャル・カシミール則・q-qbar 分離")
    log("=" * 90)

    # ==================================================================
    # [QCD-0] 代数監査・カシミール固有値・閉包次元・K=1 密配列対照テスト
    # ==================================================================
    log("\n" + "-" * 90)
    log("[QCD-0] 純粋真空 O_8 の SU(3)_C 厳密不変性・各カラー表現の C_2 固有値・厳密閉包次元")
    log("-" * 90)
    max_g2_err = max(float(np.linalg.norm(apply_gen(O8n, G))) for G in g2_gens)
    max_su3_err = max(float(np.linalg.norm(apply_gen(O8n, G))) for G in su3_T)
    log(f"  純粋真空 O_8 (ヒッグスなし): max ||G_2(O_8)|| = {max_g2_err:.3e}, max ||SU(3)_C(O_8)|| = {max_su3_err:.3e}")
    log(f"  3 カラー対 (e_7 複素構造): {pairs}")

    b_out = build_closure([O8n, D0], max_dim=16)
    G_out = build_structure_tensor(b_out)
    c_O8 = np.array([float(np.sum(O8n * b)) for b in b_out]); c_O8 /= np.linalg.norm(c_O8)
    c_D0 = np.array([float(np.sum(D0 * b)) for b in b_out]); c_D0 /= np.linalg.norm(c_D0)
    log(f"  外側 1 殻閉包 {{O_8, δ_000}} 次元 = {len(b_out)}D (打ち切りゼロ)\n")

    closures = {}
    log(f"  {'表現名':<14s} | {'C_2 固有値':>10s} | {'固有誤差':>10s} | {'内側閉包次元':>12s} | {'K=1 密配列対照誤差 (τ=20)':>26s}")
    for name, P in probes.items():
        CP = casimir_op(P, su3_T)
        c2_val = float(np.sum(P * CP))
        c2_err = float(np.linalg.norm(CP - c2_val * P))
        b_in = build_closure([O8n, P], max_dim=32)
        G_in = build_structure_tensor(b_in)
        c_vac = np.array([float(np.sum(O8n * b)) for b in b_in]); c_vac /= np.linalg.norm(c_vac)
        c_pr = np.array([float(np.sum(P * b)) for b in b_in]); c_pr /= np.linalg.norm(c_pr)
        # 内側基底上の C_2 行列
        r_in = len(b_in)
        C2_mat = np.zeros((r_in, r_in), dtype=np.float64)
        for i in range(r_in):
            ci = casimir_op(b_in[i], su3_T)
            for j in range(r_in):
                C2_mat[i, j] = float(np.sum(b_in[j] * ci))

        # K=1 密配列対照 (ε=0.10, τ=20)
        eps_chk = 0.10
        C1 = np.tensordot(c_O8, c_vac, axes=0) + eps_chk * np.tensordot(c_D0, c_pr, axes=0)
        C1 /= np.linalg.norm(C1)
        for _ in range(20):
            C1, nP_c = step_tri_K_gen(C1, G_out, G_in, 1)
        U_d = tensor_prod_3d(O8n, O8n) + eps_chk * tensor_prod_3d(D0, P)
        U_d /= np.linalg.norm(U_d)
        for _ in range(20):
            U_d, nP_d = step_tri_dense(U_d)
        err_k1 = abs(nP_c - nP_d)
        closures[name] = (b_in, G_in, c_vac, c_pr, C2_mat, c2_val)
        log(f"  {name:<14s} | {c2_val:10.6f} | {c2_err:10.2e} | {r_in:10d}D | {err_k1:26.3e}")

    # ==================================================================
    # [QCD-1] K=1, 2, 3 での弱結合減衰率 λ_rep（質量ギャップ）と臨界崩壊点 ε_c(K, R)
    # ==================================================================
    log("\n" + "-" * 90)
    log("[QCD-1] 純粋 SU(3)_C 各表現の弱結合減衰率 λ_R（質量ギャップ）と臨界崩壊振幅 ε_c(K, R)")
    log("-" * 90)

    def make_init_K(c_vac, c_pr, K, eps):
        bg = c_O8
        pr = c_D0
        for _ in range(K - 1):
            bg = np.tensordot(bg, c_O8, axes=0)
            pr = np.tensordot(pr, c_D0, axes=0)
        C = np.tensordot(bg, c_vac, axes=0) + eps * np.tensordot(pr, c_pr, axes=0)
        C /= np.linalg.norm(C)
        return C

    def total_c2(C, C2_mat):
        # 全空間でのカシミール期待値 <U, (I ⊗ C_2) U> = sum_outer c^T C2_mat c
        M = C.reshape(-1, C.shape[-1])
        return float(np.sum((M @ C2_mat) * M))

    def measure_weak_decay(name, K, eps=1e-4, steps=16):
        b_in, G_in, c_vac, c_pr, C2_mat, c2_val = closures[name]
        # 真空のみの軌道
        C_v = make_init_K(c_vac, c_pr, K, 0.0)
        C_p = make_init_K(c_vac, c_pr, K, eps)
        # 初期非真空成分ノルム
        d0 = float(np.linalg.norm(C_p - np.sum(C_p * C_v) * C_v))
        c2_0 = total_c2(C_p, C2_mat)
        norms = [d0]
        c2s = [c2_0]
        for st in range(1, steps + 1):
            C_v, nPv = step_tri_K_gen(C_v, G_out, G_in, K)
            C_p, nPp = step_tri_K_gen(C_p, G_out, G_in, K)
            # 位相符号を合わせて差分ノルム
            sgn = 1.0 if np.sum(C_p * C_v) >= 0 else -1.0
            dp = float(np.linalg.norm(C_p - sgn * np.sum(C_p * C_v) * C_v))
            norms.append(dp)
            c2s.append(total_c2(C_p, C2_mat))
        # 後期 (tau=8..16) の 1 ステップ幾何平均減衰率 λ = (d(16)/d(8))^(1/8)
        lam = (norms[-1] / norms[8]) ** (1.0 / 8.0) if norms[8] > 1e-30 else 0.0
        lam_c2 = (c2s[-1] / c2s[8]) ** (1.0 / 16.0) if (c2_val > 0 and c2s[8] > 1e-30) else 0.0
        return lam, lam_c2, norms[1] / norms[0], norms[-1], c2s[-1]

    def find_ec(name, K, steps=30):
        b_in, G_in, c_vac, c_pr, C2_mat, c2_val = closures[name]
        # 純粋真空の ||P|| = (3/32)^(K+1)
        vac_nP = (3.0 / 32.0) ** (K + 1)
        thresh = max(vac_nP * 3.0, 0.05)
        lo, hi = 1e-3, 1.5
        # 上限で崩壊するか確認
        C_hi = make_init_K(c_vac, c_pr, K, hi)
        for _ in range(steps):
            C_hi, nP_hi = step_tri_K_gen(C_hi, G_out, G_in, K)
        if nP_hi <= thresh:
            return np.nan, nP_hi
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            Cm = make_init_K(c_vac, c_pr, K, mid)
            for _ in range(steps):
                Cm, nPm = step_tri_K_gen(Cm, G_out, G_in, K)
            if nPm > thresh:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi), nP_hi

    for K in [1, 2]:
        log(f"\n  --- K = {K} (N = {8**(K+1)}, 真空 ||Tri|| = {(3/32)**(K+1):.6e}) ---")
        log(f"  {'表現名':<14s} | {'C_2':>6s} | {'1-step比 d1/d0':>14s} | {'漸近成長率 λ_R':>14s} | {'C_2成長 √λ_C2':>14s} | {'臨界振幅 ε_c':>12s}")
        reps_k = ["1_lep", "1_meson", "3_quark", "8_sym_T3", "8_sym_T8", "8_gluon_T3", "8_gluon_T8_7"] if K == 1 else ["1_lep", "1_meson", "8_gluon_T3", "8_sym_T3", "8_sym_T8"]
        for name in reps_k:
            c2_val = closures[name][5]
            lam, lam_c2, r1, d_end, c2_end = measure_weak_decay(name, K, eps=1e-4, steps=16)
            ec, nP_hi = find_ec(name, K, steps=24 if K == 1 else 18)
            ec_s = f"{ec:.6f}" if not np.isnan(ec) else f">1.5 (||P||={nP_hi:.2e})"
            log(f"  {name:<14s} | {c2_val:6.3f} | {r1:14.6f} | {lam:14.6f} | {lam_c2:14.6f} | {ec_s:>12s}")

    # K=3 (N=4096) は主要 3 表現 (1_lep 5D, 1_meson 7D, 8_gluon_T3 10D) で厳密計測
    log(f"\n  --- K = 3 (N = 4096, 真空 ||Tri|| = {(3/32)**4:.6e}) 主要表現の厳密閉包検証 ---")
    log(f"  {'表現名':<14s} | {'C_2':>6s} | {'1-step比 d1/d0':>14s} | {'漸近成長率 λ_R':>14s} | {'C_2成長 √λ_C2':>14s}")
    for name in ["1_lep", "1_meson", "8_gluon_T3"]:
        c2_val = closures[name][5]
        lam, lam_c2, r1, d_end, c2_end = measure_weak_decay(name, 3, eps=1e-4, steps=14)
        log(f"  {name:<14s} | {c2_val:6.3f} | {r1:14.6f} | {lam:14.6f} | {lam_c2:14.6f}")

    # ==================================================================
    # [QCD-2] 多殻 K=2, 3 における殻深さ d=0..K ごとのエネルギー・カシミール密度プロファイル
    # ==================================================================
    log("\n" + "-" * 90)
    log("[QCD-2] 多殻 K=2, 3 でのカラー 1 重項 vs 8 重項の殻深さ d プロファイル (τ=1, 2, 5, 10)")
    log("-" * 90)
    for K in [2, 3]:
        log(f"\n  [K = {K}, ε = 0.05] 殻深さ d = 0..{K} の相対歪み δE(d) = (E(d)-E_vac)/E_vac とカシミール比 <C_2>(d)")
        q2_reps = ["1_meson", "8_sym_T3", "8_gluon_T3"] if K == 2 else ["1_meson", "8_gluon_T3"]
        for name in q2_reps:
            b_in, G_in, c_vac, c_pr, C2_mat, c2_val = closures[name]
            C_v = make_init_K(c_vac, c_pr, K, 0.0)
            C_p = make_init_K(c_vac, c_pr, K, 0.05)
            log(f"    表現 {name} (C_2={c2_val:.1f}):")
            for st in range(1, 11):
                C_v, _ = step_tri_K_gen(C_v, G_out, G_in, K)
                C_p, nPp = step_tri_K_gen(C_p, G_out, G_in, K)
                if st in [1, 2, 5, 10]:
                    Ev, _ = extract_shell_profiles(C_v, b_out, b_in, C2_mat, K)
                    Ep, C2p = extract_shell_profiles(C_p, b_out, b_in, C2_mat, K)
                    rel = (Ep - Ev) / np.maximum(Ev, 1e-30)
                    c2_ratio = C2p / np.maximum(Ep, 1e-30)
                    rel_s = ", ".join(f"d={d}:{rel[d]:+.3e}" for d in range(K + 1))
                    c2_s = ", ".join(f"d={d}:{c2_ratio[d]:.3e}" for d in range(K + 1))
                    log(f"      τ={st:2d} ||P||={nPp:.4e} | δE=[{rel_s}] | <C2>=[{c2_s}]")

    # ==================================================================
    # [QCD-3] 空間分離 q-qbar 対（カラー 1 重項 vs 8 重項）の直接相互作用ポテンシャル
    # ==================================================================
    log("\n" + "-" * 90)
    log("[QCD-3] 空間分離 2 サイト q-qbar 対（1 重項 vs 8 重項）の距離別相互作用ポテンシャル")
    log("-" * 90)
    # K=1 (N=64 密配列): サイト A=0 にクォーク、サイト B=1 に反クォークを配置。
    # 3 カラー基底の 2 サイト相関状態：
    #   リンクプローブ P_link(c; A, B): サイト A (i=A) と サイト B (k=B) を結ぶカラー c 対
    #   カラー 1 重項: sum_{c=1}^3 [ (A, a_c), (B, b=0), (B, a_c) ] 等を全 3 カラー等重み和 (C_2 = 0)
    #   カラー 8 重項: カラー 1 - カラー 2 (C_2 = 3)
    # さらに「サイト A に q_c 局在 + サイト B に qbar_c 局在」の和 (重ね合わせ) も両方計測する。
    H64 = tensor_prod_3d(O8n, O8n)
    _, nP_vac64 = step_tri_dense(H64)

    # (a) 2 サイト・カラー相関リンク（距離 d=0: A=B=0 vs 距離 d=1: A=0, B=1）
    def build_qq_pair_64(site_A, site_B, weights):
        """site_A と site_B にカラー重み weights=(w1,w2,w3) で q-qbar 対 (b=0) を構成"""
        T = np.zeros((64, 64, 64), dtype=np.float64)
        for w, (a, b, sgn) in zip(weights, pairs):
            if abs(w) < 1e-15:
                continue
            for idx in (a, b):
                T[site_A * 8 + idx, site_A * 8 + 0, site_B * 8 + idx] += w
                if site_A != site_B:
                    T[site_B * 8 + idx, site_B * 8 + 0, site_A * 8 + idx] += w
        return T / np.linalg.norm(T)

    # (b) 2 サイト局在 q (site A) + qbar (site B) のカラー同期 (1 重項的) vs 反同期 (8 重項的)
    def build_two_site_local_64(site_A, site_B, wA, wB):
        T = np.zeros((64, 64, 64), dtype=np.float64)
        for w, (a, b, sgn) in zip(wA, pairs):
            for idx in (a, b):
                T[site_A * 8 + idx, site_A * 8 + 0, site_A * 8 + idx] += w
        for w, (a, b, sgn) in zip(wB, pairs):
            for idx in (a, b):
                T[site_B * 8 + idx, site_B * 8 + 0, site_B * 8 + idx] += w
        return T / np.linalg.norm(T)

    log("  (a) K=1 (64D 密配列) q-qbar カラー相関リンク：同一サイト (d=0) vs 分離サイト (d=1) [ε=0.10]")
    w_singlet = (1.0, 1.0, 1.0)
    w_octet = (1.0, -1.0, 0.0)
    log(f"  {'配置':<24s} | {'||P||(τ=1)':>12s} | {'||P||(τ=10)':>12s} | {'||P||(τ=30)':>12s} | {'非真空残留 d(10)':>16s} | {'非真空残留 d(30)':>16s}")
    # 真空軌道
    Uv_list = [H64.copy()]
    Uv = H64.copy()
    for _ in range(30):
        Uv, _ = step_tri_dense(Uv)
        Uv_list.append(Uv.copy())

    for label, sA, sB, w in [
        ("d=0 (A=0,B=0) Singlet 1", 0, 0, w_singlet),
        ("d=0 (A=0,B=0) Octet   8", 0, 0, w_octet),
        ("d=1 (A=0,B=1) Singlet 1", 0, 1, w_singlet),
        ("d=1 (A=0,B=1) Octet   8", 0, 1, w_octet),
    ]:
        P = build_qq_pair_64(sA, sB, w)
        U = H64 + 0.10 * P
        U /= np.linalg.norm(U)
        nPs = {}
        ds = {}
        for st in range(1, 31):
            U, nP = step_tri_dense(U)
            if st in (1, 10, 30):
                nPs[st] = nP
                sgn = 1.0 if np.sum(U * Uv_list[st]) >= 0 else -1.0
                ds[st] = float(np.linalg.norm(U - sgn * np.sum(U * Uv_list[st]) * Uv_list[st]))
        log(f"  {label:<24s} | {nPs[1]:12.6e} | {nPs[10]:12.6e} | {nPs[30]:12.6e} | {ds[10]:16.6e} | {ds[30]:16.6e}")

    # (b) 2 サイト局在：同じカラー対 (c1 at A, c1 at B) vs 異カラー対 (c1 at A, c2 at B)
    log("\n  (b) K=1 (64D 密配列) 2 サイト局在カラー対 (A=0, B=1, ε=0.10)：")
    log(f"  {'配置':<28s} | {'||P||(τ=1)':>12s} | {'||P||(τ=10)':>12s} | {'||P||(τ=30)':>12s} | {'非真空残留 d(30)':>16s}")
    for label, wA, wB in [
        ("同色同符号 (+c1 at A, +c1 at B)", (1, 0, 0), (1, 0, 0)),
        ("同色逆符号 (+c1 at A, -c1 at B)", (1, 0, 0), (-1, 0, 0)),
        ("異色対     (+c1 at A, +c2 at B)", (1, 0, 0), (0, 1, 0)),
        ("両サイト 1 重項 (1 at A, 1 at B)", (1, 1, 1), (1, 1, 1)),
        ("両サイト 8 重項 (T3 at A, T3 at B)", (1, -1, 0), (1, -1, 0)),
        ("両サイト反8重項 (T3 at A,-T3 at B)", (1, -1, 0), (-1, 1, 0)),
    ]:
        P = build_two_site_local_64(0, 1, wA, wB)
        U = H64 + 0.10 * P
        U /= np.linalg.norm(U)
        nPs = {}
        for st in range(1, 31):
            U, nP = step_tri_dense(U)
            if st in (1, 10, 30):
                nPs[st] = nP
        sgn = 1.0 if np.sum(U * Uv_list[30]) >= 0 else -1.0
        d30 = float(np.linalg.norm(U - sgn * np.sum(U * Uv_list[30]) * Uv_list[30]))
        log(f"  {label:<28s} | {nPs[1]:12.6e} | {nPs[10]:12.6e} | {nPs[30]:12.6e} | {d30:16.6e}")

    # ==================================================================
    # [QCD-4] 純粋 O_8^{int} 単体 (K=0) における 1 次摂動ヤコビアン固有値の C_2 依存性監査
    # ==================================================================
    log("\n" + "-" * 90)
    log("[QCD-4] 純粋 O_8 における Tri(T) ヤコビアン固有値スペクトルの SU(3)_C 既約表現（C_2）別監査")
    log("-" * 90)
    # 真空 O_8n 周りの線形化演算子 L(X) = Tri(O8, O8, X) + Tri(O8, X, O8) + Tri(X, O8, O8) / ||Tri(O8)||
    # ただし O8 は周期 2 なので 2 ステップ合成 L_2 = L(O8_1) o L(O8_0) の固有値（実効質量ギャップ）を直接測定！
    O8_0 = O8n.copy()
    P_0 = tri3(O8_0, O8_0, O8_0)
    n0 = float(np.linalg.norm(P_0))
    O8_1 = P_0 / n0

    def lin_step(X, bg):
        Y = tri3(bg, bg, X) + tri3(bg, X, bg) + tri3(X, bg, bg)
        # 正規化写像 P/||P|| の接空間射影: (Y - <Y, bg_next> bg_next) / ||Tri(bg)||
        Pbg = tri3(bg, bg, bg)
        nbg = float(np.linalg.norm(Pbg))
        bgn = Pbg / nbg
        return (Y - float(np.sum(Y * bgn)) * bgn) / nbg

    def lin_2step(X):
        return lin_step(lin_step(X, O8_0), O8_1)

    log("  (2 ステップ線形化写像 L_2 の 1 ステップ相当固有値 |μ| = (||L_2(P)|| / ||P||)^{1/2} および 2-step 射影):")
    log(f"  {'表現名':<14s} | {'C_2':>6s} | {'||L_1(P)||':>12s} | {'||L_2(P)||':>12s} | {'<P, L_2(P)>':>12s} | {'1-step 相当 √||L_2||':>20s}")
    for name in ["1_lep", "1_meson", "3_quark", "8_sym_T3", "8_sym_T8", "8_gluon_T3", "8_gluon_T8_7"]:
        P = probes[name]
        c2_val = closures[name][5]
        # 接空間に射影
        Pt = P - float(np.sum(P * O8_0)) * O8_0
        Pt /= np.linalg.norm(Pt)
        Y1 = lin_step(Pt, O8_0)
        Y2 = lin_2step(Pt)
        n1 = float(np.linalg.norm(Y1))
        n2 = float(np.linalg.norm(Y2))
        ov = float(np.sum(Pt * Y2))
        log(f"  {name:<14s} | {c2_val:6.3f} | {n1:12.6f} | {n2:12.6f} | {ov:12.6f} | {np.sqrt(n2):20.6f}")

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part8_su3_confinement_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
