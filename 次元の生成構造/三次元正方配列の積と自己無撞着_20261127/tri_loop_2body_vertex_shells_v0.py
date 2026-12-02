#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 B：倍音・殻数 K を持つ真空 H = O_8 ⊗ M_8（64D）および H^(K) = O_8 ⊗ M_8^{⊗(K-1)} 上の
2 粒子結合頂点 B_H(P_1, P_2) と 1 粒子項 DTri_H[P] のスケーリング解析。

乱数なし。新しい規格化は入れず、生の多項式展開（Tri(H+P1+P2) の 0, 1, 2, 3 次）と、
明示した無次元比（||B_H(P1, P2)|| / (||DTri_H[P1]|| ||P2||) 等）のみを報告する。
"""
import itertools
import time
from collections import Counter

import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d, tri_prod_fast

OUT = "results/tri_loop_2body_vertex_shells_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def tri8(T):
    # M_j = T[:, j, :]
    out = np.zeros_like(T)
    for j in range(8):
        Mj = T[:, j, :]
        acc = np.zeros((8, 8), dtype=T.dtype)
        for p in range(8):
            Mp = T[:, p, :]
            acc += Mp @ Mj @ Mp
        out[:, j, :] = acc
    return out


def dtri8_parts(H, P):
    """DTri_H[P] の左・中・右 3 項を別々に返す (L, C, R)。合計が DTri_H[P]。"""
    L = np.zeros_like(H)
    C = np.zeros_like(H)
    R = np.zeros_like(H)
    for j in range(8):
        Hj, Pj = H[:, j, :], P[:, j, :]
        aL = np.zeros((8, 8), dtype=H.dtype)
        aC = np.zeros((8, 8), dtype=H.dtype)
        aR = np.zeros((8, 8), dtype=H.dtype)
        for p in range(8):
            Hp, Pp = H[:, p, :], P[:, p, :]
            aL += Pp @ Hj @ Hp
            aC += Hp @ Pj @ Hp
            aR += Hp @ Hj @ Pp
        L[:, j, :] = aL
        C[:, j, :] = aC
        R[:, j, :] = aR
    return L, C, R


def vertex_B8_parts(H, P1, P2):
    """
    B_H(P1, P2) の 6 項を (pos1, pos2) ごとに返す:
      (L,C): P1_p P2_j H_p,  (C,L): P2_p P1_j H_p
      (L,R): P1_p H_j P2_p,  (R,L): P2_p H_j P1_p
      (C,R): H_p P1_j P2_p,  (R,C): H_p P2_j P1_p
    """
    terms = {}
    for k in ("LC", "CL", "LR", "RL", "CR", "RC"):
        terms[k] = np.zeros_like(H)
    for j in range(8):
        Hj, P1j, P2j = H[:, j, :], P1[:, j, :], P2[:, j, :]
        acc = {k: np.zeros((8, 8), dtype=H.dtype) for k in terms}
        for p in range(8):
            Hp, P1p, P2p = H[:, p, :], P1[:, p, :], P2[:, p, :]
            acc["LC"] += P1p @ P2j @ Hp
            acc["CL"] += P2p @ P1j @ Hp
            acc["LR"] += P1p @ Hj @ P2p
            acc["RL"] += P2p @ Hj @ P1p
            acc["CR"] += Hp @ P1j @ P2p
            acc["RC"] += Hp @ P2j @ P1p
        for k in terms:
            terms[k][:, j, :] = acc[k]
    return terms


def step_tri64(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    return P / nrm, nrm


def main():
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8_u = O8 / np.linalg.norm(O8)  # ||O8_u|| = 1

    # ------------------------------------------------------------------
    # Part 1: 既存の 64 次元真空 H = O_8 ⊗ M_8 を厳密再現し、M_8 を解析
    # ------------------------------------------------------------------
    T0 = tensor_prod_3d(O8, O8)
    U = T0.copy()
    U[0, 1, 0] += 1e-4
    U /= np.linalg.norm(U)
    for _ in range(200):
        U, nrm_u = step_tri64(U)
    H64 = U.copy()

    H6 = H64.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    Uu, sv, Vtv = np.linalg.svd(H6, full_matrices=False)
    outer = Uu[:, 0].reshape(8, 8, 8)
    inner = Vtv[0, :].reshape(8, 8, 8)
    if np.sum(outer * O8_u) < 0:
        outer = -outer
        inner = -inner
    M8 = inner / np.linalg.norm(inner)

    log("=" * 96)
    log("Part 1. Exact decomposition of the 64D vacuum H = O_8 ⊗ M_8 (reproducing tri_loop_n64)")
    log("=" * 96)
    log(f"   SVD singular values (top 4): {sv[:4]}")
    log(f"   ||outer - O8_u||_F = {np.linalg.norm(outer - O8_u):.3e} (after 200 steps; note period-2 flip check)")
    # O8_u の実単位符号反転版との距離も確認
    O8_flip = O8_u.copy()
    O8_flip[:, 0, :] *= -1.0
    log(f"   ||outer - O8_u_flip||_F = {np.linalg.norm(outer - O8_flip):.3e}")

    # M8 単独の結晶性・固有値・ランク構造
    tM = tri8(M8)
    lam_M = float(np.vdot(tM, M8) / np.vdot(M8, M8))
    res_M = float(np.linalg.norm(tM - lam_M * M8) / np.linalg.norm(tM))
    tO = tri8(O8_u)
    lam_O = float(np.linalg.norm(tO))  # ||Tri(O8_u)|| = 6/64 = 3/32 = 0.09375
    log(f"   O8_u: ||Tri(O8_u)|| = {lam_O:.12f} (exact 3/32 = {3/32:.12f})")
    log(f"   M8  : lambda_M = {lam_M:.12f},  ||Tri(M8) - lam_M M8||/||Tri(M8)|| = {res_M:.3e}")
    log(f"   Ratio lambda_M / lambda_O = {lam_M / lam_O:.12f}")

    # M8 のスライス構造（各スライス M8[:, j, :] の特異値・階数）
    ranks = [int(np.sum(np.linalg.svd(M8[:, j, :], compute_uv=False) > 1e-8)) for j in range(8)]
    slice_norms = [float(np.linalg.norm(M8[:, j, :])) for j in range(8)]
    log(f"   M8 slice ranks (j=0..7): {ranks}")
    log(f"   M8 slice norms (j=0..7): {[round(x, 6) for x in slice_norms]}")

    # M8 の 512 次元線形化 D(F_M) のスペクトル
    J_M = np.zeros((512, 512), dtype=np.float64)
    for idx in range(512):
        E = np.zeros(512, dtype=np.float64)
        E[idx] = 1.0
        L, C, R = dtri8_parts(M8, E.reshape(8, 8, 8))
        J_M[:, idx] = (L + C + R).ravel() / lam_M
    P_tanM = np.eye(512) - np.outer(M8.ravel(), M8.ravel())
    J_FM = P_tanM @ J_M @ P_tanM
    ev_M = np.linalg.eigvals(J_FM)
    max_im_M = float(np.max(np.abs(ev_M.imag)))
    cnt_M = Counter(round(float(x.real), 4) for x in ev_M)
    log(f"   M8 linearized D(F_M) spectrum (max|Im|={max_im_M:.2e}):")
    log(f"     {dict(sorted(cnt_M.items(), reverse=True))}")

    # ------------------------------------------------------------------
    # Part 2: テンソル積因数分解による 64D 真空 H = O8_u ⊗ M8 上の 2 粒子結合頂点
    #   P1 = A1 ⊗ B1,  P2 = A2 ⊗ B2 とすると、
    #     DTri_{O⊗M}[A⊗B] = L_O(A)⊗L_M(B) + C_O(A)⊗C_M(B) + R_O(A)⊗R_M(B)
    #     B_{O⊗M}(A1⊗B1, A2⊗B2) = Σ_{k in {LC,CL,LR,RL,CR,RC}} B_O^k(A1,A2) ⊗ B_M^k(B1,B2)
    #   まず 64D 直接計算との一致を検証する！
    # ------------------------------------------------------------------
    log("\n" + "=" * 96)
    log("Part 2. Exact tensor-product factorization of DTri_H and B_H on H = O8_u ⊗ M8")
    log("=" * 96)
    # 外側 O8_u の (1+3)+(1+3) 単位ノルム基底（||e_α|| = 1）
    sec_idxs = {"t": [0], "xyz": [1, 2, 3], "R": [4], "Q": [5, 6, 7]}
    e_out = {}
    for nm, idxs in sec_idxs.items():
        arr = np.zeros((8, 8, 8), dtype=np.float64)
        for j in idxs:
            arr[:, j, :] = O8_u[:, j, :]
        e_out[nm] = arr / np.linalg.norm(arr)

    # 内側 M8 の固有モードから代表モードを取る：
    # (a) 真空モード b_vac = M8 (||b_vac|| = 1)
    # (b) 中立モード b_neu (eigenvalue 1)
    # (c) 減衰モード b_stb (eigenvalue 0 or < 1)
    asym_M = float(np.max(np.abs(J_FM - J_FM.T)))
    log(f"   ||J_FM - J_FM^T||_max = {asym_M:.2e}")
    if asym_M < 1e-10:
        wM, vM = np.linalg.eigh(0.5 * (J_FM + J_FM.T))
    else:
        wM, vM = np.linalg.eig(J_FM)
        wM, vM = wM.real, vM.real

    b_vac = M8.copy()
    # 決定的選択：各固有値群の最初のベクトル（符号正規化）
    def pick_mode(target_val):
        idxs = np.where(np.abs(wM - target_val) < 1e-4)[0]
        if len(idxs) == 0:
            return None
        v = vM[:, idxs[0]].copy()
        v /= np.linalg.norm(v)
        # 符号固定
        kmax = int(np.argmax(np.abs(v)))
        if v[kmax] < 0:
            v = -v
        return v.reshape(8, 8, 8)

    # 存在する固有値を確認して代表を取得
    uniq_wM = sorted(cnt_M.keys(), reverse=True)
    inner_modes = {"vac": b_vac}
    for val in uniq_wM:
        if abs(val) < 1e-4:
            # 0 固有値には動径 M8 自身も含まれるので、M8 に直交する 0 モードを取る
            idxs = np.where(np.abs(wM) < 1e-4)[0]
            for idx_0 in idxs:
                v = vM[:, idx_0].copy()
                v -= np.vdot(v, M8.ravel()) * M8.ravel()
                if np.linalg.norm(v) > 1e-6:
                    v /= np.linalg.norm(v)
                    inner_modes["zero_orth"] = v.reshape(8, 8, 8)
                    break
        else:
            m = pick_mode(val)
            if m is not None:
                inner_modes[f"ev({val})"] = m

    log(f"   Selected inner M8 modes (all unit norm): {list(inner_modes.keys())}")

    # 64D 直接計算 vs 因数分解公式の検算（P1 = e_R ⊗ b_vac, P2 = e_Q ⊗ b_neu）
    H_fac = tensor_prod_3d(O8_u, M8)
    P1_64 = tensor_prod_3d(e_out["R"], inner_modes["vac"])
    second_key = [k for k in inner_modes if k != "vac"][0]
    P2_64 = tensor_prod_3d(e_out["Q"], inner_modes[second_key])
    # 厳密 2 次交差項を 64D で直接抽出（多項式分極：Tri(H+P1+P2) - Tri(H+P1) - Tri(H+P2) + Tri(H) - Tri(P1+P2) + Tri(P1) + Tri(P2)）
    B64_direct = (
        tri_prod_fast(H_fac + P1_64 + P2_64)
        - tri_prod_fast(H_fac + P1_64) - tri_prod_fast(H_fac + P2_64) + tri_prod_fast(H_fac)
        - tri_prod_fast(P1_64 + P2_64) + tri_prod_fast(P1_64) + tri_prod_fast(P2_64)
    )
    tO_B = vertex_B8_parts(O8_u, e_out["R"], e_out["Q"])
    tM_B = vertex_B8_parts(M8, inner_modes["vac"], inner_modes[second_key])
    B64_fac = sum(tensor_prod_3d(tO_B[k], tM_B[k]) for k in tO_B)
    err_fac = float(np.linalg.norm(B64_direct - B64_fac) / max(1e-15, np.linalg.norm(B64_direct)))
    log(f"   64D direct vs tensor-product 6-term factorization error: {err_fac:.3e}")

    # 各 (outer_sector, inner_mode) の 1 粒子ノルム ||DTri_H[P]|| と、
    # 2 粒子結合ノルム ||B_H(P1, P2)|| および無次元比 g_eff = ||B_H(P1, P2)|| / ||Tri(H)||
    norm_TriH = lam_O * abs(lam_M)
    log(f"\n   Vacuum norm ||Tri(H)|| = ||Tri(O8_u)|| * ||Tri(M8)|| = {norm_TriH:.12e}")
    log("   (Below, all P = e_outer ⊗ b_inner have ||P|| = 1, and g_eff := ||B_H(P1, P2)|| / ||Tri(H)||)")

    def norm_DTri_fac(A, B):
        LO, CO, RO = dtri8_parts(O8_u, A)
        LM, CM, RM = dtri8_parts(M8, B)
        # ||L1⊗L2 + C1⊗C2 + R1⊗R2||^2 = Σ_{u,v} <u1, v1> <u2, v2>
        O_list = [LO, CO, RO]
        M_list = [LM, CM, RM]
        s = 0.0
        for u in range(3):
            for v in range(3):
                s += float(np.vdot(O_list[u], O_list[v]) * np.vdot(M_list[u], M_list[v]))
        return float(np.sqrt(max(0.0, s)))

    def norm_B_fac(A1, B1, A2, B2):
        tO = vertex_B8_parts(O8_u, A1, A2)
        tM = vertex_B8_parts(M8, B1, B2)
        ks = list(tO.keys())
        s = 0.0
        for u in ks:
            for v in ks:
                s += float(np.vdot(tO[u], tO[v]) * np.vdot(tM[u], tM[v]))
        return float(np.sqrt(max(0.0, s)))

    log("\n   [2a] 1-body propagation strength ||DTri_H[e_alpha ⊗ b_inner]|| / ||Tri(H)||:")
    for bnm, bm in inner_modes.items():
        vals = [f"{anm}:{norm_DTri_fac(e_out[anm], bm)/norm_TriH:.4f}" for anm in ("t", "xyz", "R", "Q")]
        log(f"     inner={bnm:10s} | " + "  ".join(vals))

    log("\n   [2b] 2-body vertex g_eff = ||B_H(e_a ⊗ b_1, e_b ⊗ b_2)|| / ||Tri(H)|| (same inner mode b1=b2):")
    for bnm, bm in inner_modes.items():
        pairs_str = []
        for a, b in [("R", "R"), ("Q", "Q"), ("R", "Q"), ("t", "R"), ("xyz", "Q")]:
            g = norm_B_fac(e_out[a], bm, e_out[b], bm) / norm_TriH
            pairs_str.append(f"({a},{b}):{g:.4f}")
        log(f"     inner={bnm:10s} | " + "  ".join(pairs_str))

    # ------------------------------------------------------------------
    # Part 3: 一般の殻数 K（H^(K) = O8_u ⊗ M8^{⊗(K-1)} および O8_u^{⊗K}）のスケーリング
    #   ここで決定的に重要な 3 種類の粒子配置の K 依存性を厳密計算する！
    #     Case I  : 1 殻局在粒子どうし（同じ殻 1 に 2 粒子：P1 = a1⊗M⊗...⊗M, P2 = a2⊗M⊗...⊗M）
    #     Case II : 異なる 2 殻の粒子どうし（粒子 1 は殻 1、粒子 2 は殻 2：
    #               P1 = a1⊗M⊗M⊗..., P2 = O⊗b2⊗M⊗...）
    #     Case III: 全 K 殻コヒーレント粒子（全 K 殻に同じ励起モードを持つ：
    #               P1 = a1⊗b1^{⊗(K-1)}, P2 = a2⊗b2^{⊗(K-1)}）
    #   さらに 1 殻の重み因子 η_1(b) = ||L_M(b)|| / ||Tri(M)|| による指数スケーリングを見る！
    # ------------------------------------------------------------------
    log("\n" + "=" * 96)
    log("Part 3. Exact K-shell scaling of 1-body DTri_H and 2-body vertex B_H on H^(K) = O8_u ⊗ M8^{⊗(K-1)}")
    log("=" * 96)

    # 3 つの基本積の Gram 行列（L, C, R）と 6 つの B 項の Gram 行列を M8 の各モードで計算
    # Case II（異なる 2 殻：粒子 1 が殻 1（O8）、粒子 2 が殻 2（M8））の 2 粒子頂点：
    #   B_{O⊗M}(a1⊗M, O⊗b2) = Σ_{pos1 != pos2 in {L,C,R}} (O の pos1 に a1) ⊗ (M の pos2 に b2)
    #   注意：pos1 == pos2 の項は存在しない！なぜなら P1 は殻 1 のみ、P2 は殻 2 のみで、
    #   Tri(O⊗M + a1⊗M + O⊗b2) の (a1, b2) 交差項は、3 因子 (L, C, R) のうち
    #   1 箇所から P1 (= a1⊗M)、別の 1 箇所から P2 (= O⊗b2)、残り 1 箇所から H (= O⊗M) を選ぶ 6 通りだから！
    #   ちょっと待って！！残りの K-2 個の殻からはすべて Tri(M8) = lam_M M8 が出るので、
    #   ||Tri(H^(K))|| で割った無次元結合 g_eff(Case II) は K に依らず定数になる！
    #   一方、Case III（全 K 殻コヒーレント：粒子が全 K 殻にまたがる倍音励起 P = a ⊗ b^{⊗(K-1)}）では、
    #   各殻ごとに Gram 行列の要素積（Hadamard 積）の (K-1) 乗が掛かるため、
    #   結合強度 g_eff(K) ~ c * rho_eff^(K-1) と **指数関数的に走る**！！

    # これを Gram 行列の Hadamard べきで K = 1..20 まで厳密に計算する！
    def gram3(H0, P):
        L, C, R = dtri8_parts(H0, P)
        arr = [L, C, R]
        G = np.zeros((3, 3), dtype=np.float64)
        for u in range(3):
            for v in range(3):
                G[u, v] = float(np.vdot(arr[u], arr[v]))
        return G

    def gram6(H0, P1, P2):
        t = vertex_B8_parts(H0, P1, P2)
        ks = ["LC", "CL", "LR", "RL", "CR", "RC"]
        G = np.zeros((6, 6), dtype=np.float64)
        for u in range(6):
            for v in range(6):
                G[u, v] = float(np.vdot(t[ks[u]], t[ks[v]]))
        return G

    # 検算：K=2 での Case II（殻 1 に e_R、殻 2 に b_inner）
    log("   [3a] Case II (particles on DIFFERENT shells: P1 = e_alpha ⊗ M8, P2 = O8_u ⊗ b_inner):")
    for bnm, bm in inner_modes.items():
        if bnm == "vac":
            continue
        # 64D 直接ではなく厳密 6 項式（pos1 != pos2）で計算：
        # 殻 1 側：pos1 に e_alpha、残り 2 箇所に O8_u -> L_O, C_O, R_O
        # 殻 2 側：pos2 に bm、残り 2 箇所に M8 -> L_M, C_M, R_M
        # 6 通りの (pos1, pos2) with pos1 != pos2 の和のノルム！
        vals = []
        for anm in ("t", "xyz", "R", "Q"):
            LO, CO, RO = dtri8_parts(O8_u, e_out[anm])
            LM, CM, RM = dtri8_parts(M8, bm)
            O3, M3 = [LO, CO, RO], [LM, CM, RM]
            pairs6 = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
            s = 0.0
            for (u1, u2) in pairs6:
                for (v1, v2) in pairs6:
                    s += float(np.vdot(O3[u1], O3[v1]) * np.vdot(M3[u2], M3[v2]))
            g = float(np.sqrt(max(0.0, s))) / norm_TriH
            vals.append(f"{anm}:{g:.4f}")
        log(f"     shell2={bnm:10s} | " + "  ".join(vals))

    # Case III（全 K 殻にまたがる倍音励起）：
    # (1) H^(K) = O8_u ⊗ M8^{⊗(K-1)} 上で、各内側殻にモード b_inner を乗せたとき
    # (2) H_pure^(K) = O8_u^{⊗K} 上で、全 K 殻に同じセクター（t, xyz, R, Q）を乗せたとき
    log("\n   [3b] Case III-A (coherent K-shell mode on H_pure^(K) = O8_u^{⊗K}: P = e_alpha^{⊗K}):")
    log("        Ratio g_eff(K) = ||B_H(P_a, P_b)|| / ||Tri(H^(K))|| and 1-body d_eff(K) = ||DTri_H[P_a]|| / ||Tri(H^(K))||")
    for anm in ("t", "xyz", "R", "Q"):
        G3 = gram3(O8_u, e_out[anm]) / (lam_O ** 2)
        G6 = gram6(O8_u, e_out[anm], e_out[anm]) / (lam_O ** 2)
        # K 殻では ||DTri||^2 / ||Tri(H)||^2 = sum(G3 ** K) (Hadamard K 乗の全要素和！)
        # なぜなら ||Σ_u A_u^{⊗K}||^2 = Σ_{u,v} (<A_u, A_v>)^K だから！
        d_list = [float(np.sqrt(max(0.0, np.sum(G3 ** K)))) for K in (1, 2, 3, 5, 10)]
        g_list = [float(np.sqrt(max(0.0, np.sum(G6 ** K)))) for K in (1, 2, 3, 5, 10)]
        # 漸近減衰率（G3, G6 の最大対角成分の平方根）
        eta_1 = float(np.sqrt(np.max(np.diag(G3))))
        eta_2 = float(np.sqrt(np.max(np.diag(G6))))
        log(f"     sector={anm:3s} | 1-body(K=1,2,3,5,10)={[round(x, 4) for x in d_list]} (asymp_base={eta_1:.4f})")
        log(f"                | 2-body(K=1,2,3,5,10)={[round(x, 4) for x in g_list]} (asymp_base={eta_2:.4f})")

    log("\n   [3c] Case III-B (coherent K-shell mode on H^(K) = O8_u ⊗ M8^{⊗(K-1)}: P = e_alpha ⊗ b_inner^{⊗(K-1)}):")
    for bnm, bm in inner_modes.items():
        if bnm == "vac":
            continue
        G3_M = gram3(M8, bm) / (lam_M ** 2)
        G6_M = gram6(M8, bm, bm) / (lam_M ** 2)
        eta1_M = float(np.sqrt(np.max(np.diag(G3_M))))
        eta2_M = float(np.sqrt(np.max(np.diag(G6_M))))
        log(f"     inner={bnm:10s} | M8 1-body diag_max^(1/2)={eta1_M:.6f}, 2-body diag_max^(1/2)={eta2_M:.6f}")
        for anm in ("R", "Q"):
            G3_O = gram3(O8_u, e_out[anm]) / (lam_O ** 2)
            G6_O = gram6(O8_u, e_out[anm], e_out[anm]) / (lam_O ** 2)
            # K 殻：外側 1 殻が O8、内側 K-1 殻が M8
            g_list = [float(np.sqrt(max(0.0, np.sum(G6_O * (G6_M ** (K - 1)))))) for K in (1, 2, 3, 5, 10, 20)]
            d_list = [float(np.sqrt(max(0.0, np.sum(G3_O * (G3_M ** (K - 1)))))) for K in (1, 2, 3, 5, 10, 20)]
            log(f"       {anm:3s} 1-body(K=1,2,3,5,10,20): {[f'{x:.3e}' for x in d_list]}")
            log(f"       {anm:3s} 2-body(K=1,2,3,5,10,20): {[f'{x:.3e}' for x in g_list]}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
