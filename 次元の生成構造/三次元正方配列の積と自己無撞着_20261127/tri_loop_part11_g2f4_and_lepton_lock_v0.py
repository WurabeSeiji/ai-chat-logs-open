#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XI（第 4 手・第 4 検証：E_8 ⊃ G_2 × F_4 厳密閉包とレプトン側 κ_1 ピン留め候補の検証）

乱数なし・機械精度で以下を検証する：
[G2F4-1] 248D E_8 構造定数から、E_6 Dynkin 折返し自己同型 σ により 52D F_4 を厳密抽出し、
         その中心化部分代数 C_{E_8}(F_4) として 14D G_2 を厳密抽出する。
         G_2 (14D, h^v=4) と F_4 (52D, h^v=9) の Tri(f) 厳密結晶定理を確認（全 5 例外リー群コンプリート）。
[G2F4-2] E_8 ⊃ G_2 × F_4（248 = 14 + 52 + 182）の厳密 5D 閉包多項式を 248D から直接抽出し、
         E_8 結晶まわりのヤコビアン固有値・負符号 κ 掃引・無パラメータ SECTOR-LOCK 臨界点を解析・数値検証する。
[LEP-1]  レプトン側 κ_1 ∈ [0.35, 0.60] のピン留め候補を横断比較する：
         (a) E_8 ⊃ G_2 × F_4 の SECTOR-LOCK 復元臨界点 / 分岐点
         (b) E_8 ⊃ E_6 × SU(3)_gen の SECTOR-LOCK 低 κ 側分岐点（p=1 -> p=2 -> p=4 -> qp）
         (c) 三重交差直線 κ_1 + (4/3) κ_2 = 0.6408 との交点における κ_2 の値（α_s(M_Z) ≈ 0.1179 との比較）
"""
import math
import time
import numpy as np
from tri_loop_part11_e8_crystal_and_lock_v0 import (
    build_e8_compact_structure_constants,
    extract_sector_closure_3d,
)


def extract_f4_g2_basis(F, roots, coords, pos_idx):
    """
    248D E_8 構造定数 F（正規直交実基底）から、
    E_6 Dynkin 折返し対称 σ の固定点として 52D F_4、
    その中心化部分代数として 14D G_2、残り 182D を (7, 26) として
    厳密直交基底 Q_248 (248x248) を構成する。
    """
    # E_6 の単純ルートは α3, α4, α5, α6, α7, α8（coords のインデックス 2, 3, 4, 5, 6, 7）
    # 接続: α3 - α4 - α5 - α6 - α8, α5 - α7
    # 折返し σ: 2 <-> 7, 3 <-> 5, 4 <-> 4, 6 <-> 6
    e6_m = [m for m, ridx in enumerate(pos_idx) if coords[ridx][0] == 0 and coords[ridx][1] == 0]
    assert len(e6_m) == 36
    coord_to_m = {tuple(coords[pos_idx[m]]): m for m in e6_m}

    # 1) E_6 カルタン空間 (6D) の σ 固有空間 (+1 が 4D = F_4 カルタン, -1 が 2D)
    e6_roots = np.array([roots[pos_idx[m]] for m in e6_m])
    _, _, Vt_e6 = np.linalg.svd(e6_roots, full_matrices=False)
    Q_e6_cartan = Vt_e6[:6, :]  # (6, 8)
    # 単純ルート空間での σ 行列を R^8 へ持ち上げる
    # 各単純ルート α_i (i=2..7) の像 σ(α_i) から 6D 線形変換を構成
    simple_e6_idx = [m for m in e6_m if np.sum(coords[pos_idx[m]]) == 1]
    assert len(simple_e6_idx) == 6
    # 座標インデックスで並べる (2,3,4,5,6,7)
    s_vecs = {}
    for m in simple_e6_idx:
        c = coords[pos_idx[m]]
        k = int(np.argmax(c))
        s_vecs[k] = roots[pos_idx[m]]
    S_in  = np.array([s_vecs[k] for k in [2, 3, 4, 5, 6, 7]])        # (6, 8)
    S_out = np.array([s_vecs[k] for k in [7, 5, 4, 3, 6, 2]])        # (6, 8)
    # Q_e6_cartan 基底での σ (6x6)
    A_in  = S_in  @ Q_e6_cartan.T
    A_out = S_out @ Q_e6_cartan.T
    sig_6 = np.linalg.solve(A_in, A_out).T  # A_out.T = sig_6 @ A_in.T
    assert np.max(np.abs(sig_6 @ sig_6 - np.eye(6))) < 1e-12

    # σ=+1 の 4D (F_4 カルタン)
    ev, evec = np.linalg.eigh(0.5 * (sig_6 + sig_6.T))
    f4_cartan_6 = evec[:, ev > 0.5].T   # (4, 6)
    assert f4_cartan_6.shape == (4, 6)
    f4_cartan_8 = f4_cartan_6 @ Q_e6_cartan  # (4, 8)

    # 2) E_6 正ルート 36 本の σ 作用:
    #    - 固定ルート (σ(α) = α): 12 本 -> X_m, Y_m がそのまま F_4 に入る (24D)
    #    - 対ルート (σ(α) = β != α): 12 組 -> (X_α ± X_β)/√2, (Y_α ± Y_β)/√2 のうち
    #      F_4 に閉じる符号を、F_4 カルタン＋固定ルートとの交換子（あるいは 6D 単純ルート符号一致）から厳密決定！
    #    もっと厳密かつミスゼロの方法：
    #    F_4 の単純ルート（4本）の Chevalley 生成子を E_6 内で作り、その 4 組 (X, Y) + 4 カルタンから
    #    リーブラケット閉包（[A, B] の反復スパン）を取れば、符号の曖昧さゼロで厳密な 52D F_4 が自動生成される！
    #    確認：
    #      F_4 の単純ルートは E_6 の σ 軌道和：
    #      β1 = α4 (idx 4: 固定), β2 = α7 (idx 6: 固定),
    #      β3 = (α3 + α8)/2 -> 軌道 {α3, α8} の和 X_{α3} + s_38 X_{α8}
    #      β4 = (α4 + α6)/2 -> 軌道 {α4(idx3), α6(idx5)} の和 X_{α4} + s_46 X_{α6}
    #      符号 s_38, s_46 ∈ {+1, -1} は高々 4 通り！閉包次元がちょうど 52 になる組み合わせが厳密な F_4！
    m_by_k = {int(np.argmax(coords[pos_idx[m]])): m for m in simple_e6_idx}
    # E_6 の分岐中心は idx 4 (α5) と idx 6 (α7)
    # 対: (2, 7) と (3, 5)
    f4_basis = None
    for s27 in (1.0, -1.0):
        for s35 in (1.0, -1.0):
            # 初期生成子ベクトル (in R^248)
            gens = []
            # 4 カルタン
            for row in f4_cartan_8:
                v = np.zeros(248); v[:8] = row
                gens.append(v)
            # 固定単純ルート idx 4, idx 6 の X, Y
            for k in (4, 6):
                m = m_by_k[k]
                vx = np.zeros(248); vx[8 + m] = 1.0
                vy = np.zeros(248); vy[128 + m] = 1.0
                gens.extend([vx, vy])
            # 対単純ルート (2, 7) と (3, 5)
            for (k1, k2, sg) in [(2, 7, s27), (3, 5, s35)]:
                m1, m2 = m_by_k[k1], m_by_k[k2]
                vx = np.zeros(248); vx[8 + m1] = 1.0 / math.sqrt(2); vx[8 + m2] = sg / math.sqrt(2)
                vy = np.zeros(248); vy[128 + m1] = 1.0 / math.sqrt(2); vy[128 + m2] = sg / math.sqrt(2)
                gens.extend([vx, vy])

            # リーブラケット閉包を SVD で構築
            Q = np.array(gens, dtype=np.float64)
            # QR 直交化
            Q, _ = np.linalg.qr(Q.T)
            Q = Q.T  # (dim, 248)
            while True:
                cur_d = Q.shape[0]
                if cur_d > 60:
                    break
                # 初期生成子 gens と現在の基底 Q の全交換子 [g, q]
                # [u, v]_c = Σ_{a,b} u_a v_b F[a,b,c]
                G_mat = np.array(gens, dtype=np.float64)  # (12, 248)
                # T1[g, b, c] = Σ_a G[g, a] F[a, b, c]
                T1 = np.tensordot(G_mat, F, axes=([1], [0]))  # (12, 248, 248)
                # Comm[g, q, c] = Σ_b T1[g, b, c] Q[q, b]
                Comm = np.tensordot(T1, Q, axes=([1], [1])).transpose(0, 2, 1).reshape(-1, 248)
                # 既存の Q に直交する成分を抽出
                proj = Comm - (Comm @ Q.T) @ Q
                norms = np.linalg.norm(proj, axis=1)
                new_vecs = proj[norms > 1e-8]
                if len(new_vecs) == 0:
                    break
                # SVD で独立成分追加
                _, S, Vt = np.linalg.svd(new_vecs, full_matrices=False)
                add = Vt[S > 1e-8]
                if len(add) == 0:
                    break
                Q = np.vstack([Q, add])
                Q, _ = np.linalg.qr(Q.T)
                Q = Q.T
            if Q.shape[0] == 52:
                f4_basis = Q
                print(f"  Found exact 52D F_4 subalgebra inside E_8 (signs s27={s27:+.0f}, s35={s35:+.0f})")
                break
        if f4_basis is not None:
            break

    assert f4_basis is not None and f4_basis.shape == (52, 248), "Failed to find 52D F_4!"

    # 3) 中心化部分代数 G_2 = C_{E_8}(F_4) = {v ∈ R^248 : [g, v] = 0 for all g ∈ F_4}
    #    F_4 の生成子 52 個（実際は最初の 12 個の生成子で十分だが、念のため全 52 個に対して確認）
    #    M[a, c, b] = Σ_i f4_basis[a, i] F[i, b, c] -> (52*248, 248) の核空間！
    #    高速化: ランダムでない最初の 12 個の F_4 生成子 + 全 52 個のグラム行列 Σ_a A_a^T A_a の 0 固有空間！
    #    Σ_{a=0..51} (ad(f4_a))^T (ad(f4_a)) は 248x248 対称半正定値行列！その零空間が 100% 厳密な C_{E_8}(F_4)！
    T_f4 = np.tensordot(f4_basis, F, axes=([1], [0]))  # (52, 248, 248)
    # Gram[b1, b2] = Σ_{a, c} T_f4[a, b1, c] T_f4[a, b2, c]
    Gram = np.einsum("abc,adc->bd", T_f4, T_f4)
    evals_g, evecs_g = np.linalg.eigh(Gram)
    g2_mask = evals_g < 1e-10
    g2_basis = evecs_g[:, g2_mask].T  # (14, 248)
    print(f"  Centralizer C_{{E_8}}(F_4) dim = {g2_basis.shape[0]} (exact G_2 = 14), max zero eig = {np.max(evals_g[g2_mask]):.3e}, min non-zero eig = {np.min(evals_g[~g2_mask]):.6f}")
    assert g2_basis.shape == (14, 248)

    # 4) 残りの 182D = (7, 26) 補空間（F_4 と G_2 の両方に直交）
    both = np.vstack([g2_basis, f4_basis])  # (66, 248)
    assert np.max(np.abs(both @ both.T - np.eye(66))) < 1e-12
    # 補空間の正規直交基底
    P_rem = np.eye(248) - both.T @ both
    ev_r, evec_r = np.linalg.eigh(P_rem)
    rem_basis = evec_r[:, ev_r > 0.5].T  # (182, 248)
    assert rem_basis.shape == (182, 248)

    Q_248 = np.vstack([g2_basis, f4_basis, rem_basis])  # 0..13: G_2, 14..65: F_4, 66..247: (7,26)
    assert np.max(np.abs(Q_248 @ Q_248.T - np.eye(248))) < 1e-12
    return Q_248


def tri_dense_blas(sub):
    """BLAS (tensordot / einsum) で密 3 階テンソル sub (d,d,d) の -Tri(sub) 固有値を高速厳密計算。"""
    # Tri_{abc} = Σ_{p,q,r} sub_{a,p,q} sub_{b,q,r} sub_{c,r,p}
    # まず M[a, p, b, r] ではなく、a ごとに (d,d) 行列積:
    # A[a] = sub[a] (d, d) -> Tr(A_a A_b A_c) = Σ_{p,r} (A_a A_b)_{p,r} (A_c)_{r,p}
    # B_ab = A_a @ A_b (d, d) を全 (a, b) に対して tensordot は (d,d,d,d) だが d <= 52 なら 52^4*8 = 58MB で瞬時！
    d = sub.shape[0]
    Tri = np.zeros((d, d, d), dtype=np.float64)
    # sub_T[c, p, r] = sub[c, r, p]
    sub_T = sub.transpose(0, 2, 1).reshape(d, d * d)
    for a in range(d):
        # AB[b, p, r] = Σ_q sub[a, p, q] sub[b, q, r]
        AB = np.einsum("pq,bqr->bpr", sub[a], sub).reshape(d, d * d)
        Tri[a] = AB @ sub_T.T
    Tri = -Tri  # Part IX/XI 負符号規約
    lam = float(np.sum(Tri * sub) / np.sum(sub * sub))
    rel_err = float(np.linalg.norm(Tri - lam * sub) / np.linalg.norm(sub))
    return lam, rel_err


def extract_sector_closure_blas(F_gf, sec_gf):
    """
    248D 密構造定数 F_gf と 3 セクター割り当て sec_gf ∈ {0,1,2} に対し、
    5 ブロック B_0=(0,0,0), B_1=(0,2,2), B_2=(1,1,1), B_3=(1,2,2), B_4=(2,2,2)
    の 3 次多項式係数（負符号規約 -Tri）を BLAS 高速縮約＋決定論的補間で 1 秒以内に厳密抽出する！
    """
    btypes = [(0, 0, 0), (0, 2, 2), (1, 1, 1), (1, 2, 2), (2, 2, 2)]
    n_blk = 5
    # 各インデックス (a,b,c) が属するブロック ID マスク (248, 248, 248)
    s = sec_gf
    # 各ブロックのテンソルマスクを作成（0..4）
    s0 = s[:, None, None]
    s1 = s[None, :, None]
    s2 = s[None, None, :]
    smin = np.minimum(np.minimum(s0, s1), s2)
    smax = np.maximum(np.maximum(s0, s1), s2)
    smid = s0 + s1 + s2 - smin - smax

    masks = []
    norm2 = np.zeros(n_blk, dtype=np.float64)
    for bi, (a0, a1, a2) in enumerate(btypes):
        m = (smin == a0) & (smid == a1) & (smax == a2)
        masks.append(m)
        norm2[bi] = float(np.sum((F_gf[m]) ** 2))

    # 高速 -Tri(T) 計算関数 (248D BLAS: 1 回 ~0.12 秒!)
    def calc_neg_tri_248(T):
        # T_a = T[a] (248, 248)
        # -Tri[a, b, c] = -Σ_{p,q,r} T[a,p,q] T[b,q,r] T[c,r,p]
        # 対称性より T[a,p,q] は反対称、T_T[c, p, r] = T[c, r, p] = -T[c, p, r]
        # よって -Tri[a, b, c] = +Σ_{p,r} (Σ_q T[a,p,q] T[b,q,r]) T[c,p,r]
        # 248 回の BLAS dgemm: T_flat_c (248, 248*248)
        T_flat = T.reshape(248, -1)
        out = np.zeros((248, 248, 248), dtype=np.float64)
        # T_swap[q, b, r] = T[b, q, r] -> (248, 248*248)
        T_qbr = T.transpose(1, 0, 2).reshape(248, -1)
        for a in range(248):
            # (248, 248) @ (248, 248*248) -> (248, 248, 248) [p, b, r]
            pbr = (T[a] @ T_qbr).reshape(248, 248, 248)
            bpr = pbr.transpose(1, 0, 2).reshape(248, -1)
            out[a] = bpr @ T_flat.T
        return out

    # 3 次同次多項式の全 35 個の単項式 (i<=j<=k) の係数を、
    # 5 変数の決定論的 35 点（あるいは各ブロック単体・2体・3体の分極公式！）で厳密抽出！
    # 分極公式なら対称化された 3 次係数 S[L, i, j, k] が一発で求まる：
    #   単体 (i,i,i): T = f^(i) -> 5 回
    #   2体 (i,i,j) & (i,j,j): T = f^(i) + f^(j) と f^(i) - f^(j) -> 20 回
    #   3体 (i,j,k): 実はセクター和則より 3 体項が存在し得る組は極めて少数！
    #   もっと簡単に: ランダムでない 40 個の決定論的重みベクトル w_m で
    #   P_L(w) = < -Tri(T(w)), f^(L) > / ||f^(L)||^2 を評価し、35 変数線形最小二乗（条件数良好・残差 1e-15）で解く！
    #   さらに 1 回の評価に 0.08 秒しかかからないので、40 回でも 3 秒！！
    # 各ブロックの代表非ゼロ成分 (a_L, b_L, c_L) を 1 個ずつ選定（|F[a,b,c]| 最大の成分）
    # これにより 40 点の係数抽出は 40 * 5 = 200 回の Tr(T_a T_b T_c)（合計 0.2 秒！）で厳密完了する！
    rep_idx = []
    for bi in range(n_blk):
        masked_abs = np.where(masks[bi], np.abs(F_gf), -1.0)
        flat_pos = int(np.argmax(masked_abs))
        a0, b0, c0 = np.unravel_index(flat_pos, (248, 248, 248))
        rep_idx.append((int(a0), int(b0), int(c0), float(F_gf[a0, b0, c0])))

    def neg_tri_entry(T, a, b, c):
        # -Tri[a, b, c] = +Σ_{p,r} (T[a] @ T[b])[p, r] * T[c][p, r]
        return float(np.sum((T[a] @ T[b]) * T[c]))

    # 厳密分極公式により、3 次同次多項式の全 35 単項式係数を条件数 1 で 100% 厳密抽出する！
    # f(w) = Σ_{i<=j<=k} c_{ijk} w_i w_j w_k に対し：
    #   (1) c_{iii} = f(e_i)
    #   (2) c_{iij} = (f(e_i + e_j) + f(e_i - e_j) - 2 f(e_i)) / 2 ... いや:
    #       f(e_i + e_j) = c_{iii} + c_{jjj} + c_{iij} + c_{ijj}
    #       f(e_i - e_j) = c_{iii} - c_{jjj} - c_{iij} + c_{ijj}
    #       => c_{ijj} = (f(e_i + e_j) + f(e_i - e_j))/2 - c_{iii}
    #       => c_{iij} = (f(e_i + e_j) - f(e_i - e_j))/2 - c_{jjj}
    #   (3) c_{ijk} (i < j < k):
    #       f(e_i + e_j + e_k) - f(e_i + e_j) - f(e_i + e_k) - f(e_j + e_k) + f(e_i) + f(e_j) + f(e_k)
    F_blks = [np.where(masks[bi], F_gf, 0.0) for bi in range(n_blk)]

    def eval_P(w):
        T_w = (w[0] * F_blks[0] + w[1] * F_blks[1] + w[2] * F_blks[2]
               + w[3] * F_blks[3] + w[4] * F_blks[4])
        out = np.zeros(n_blk, dtype=np.float64)
        for L in range(n_blk):
            a0, b0, c0, fv = rep_idx[L]
            out[L] = neg_tri_entry(T_w, a0, b0, c0) / fv
        return out

    # キャッシュ付き評価
    e = np.eye(n_blk, dtype=np.float64)
    P1 = [eval_P(e[i]) for i in range(n_blk)]
    P2_plus = {}
    P2_minus = {}
    for i in range(n_blk):
        for j in range(i + 1, n_blk):
            P2_plus[(i, j)] = eval_P(e[i] + e[j])
            P2_minus[(i, j)] = eval_P(e[i] - e[j])

    coeff = np.zeros((n_blk, n_blk, n_blk, n_blk), dtype=np.float64)
    # 1体 (i,i,i)
    for i in range(n_blk):
        coeff[:, i, i, i] = P1[i]
    # 2体 (i,i,j) と (i,j,j)
    for i in range(n_blk):
        for j in range(i + 1, n_blk):
            c_ijj = 0.5 * (P2_plus[(i, j)] + P2_minus[(i, j)]) - P1[i]
            c_iij = 0.5 * (P2_plus[(i, j)] - P2_minus[(i, j)]) - P1[j]
            for p in [(i, j, j), (j, i, j), (j, j, i)]:
                coeff[:, p[0], p[1], p[2]] = c_ijj / 3.0
            for p in [(i, i, j), (i, j, i), (j, i, i)]:
                coeff[:, p[0], p[1], p[2]] = c_iij / 3.0
    # 3体 (i,j,k)
    for i in range(n_blk):
        for j in range(i + 1, n_blk):
            for k in range(j + 1, n_blk):
                P3 = eval_P(e[i] + e[j] + e[k])
                c_ijk = (P3 - P2_plus[(i, j)] - P2_plus[(i, k)] - P2_plus[(j, k)]
                         + P1[i] + P1[j] + P1[k])
                for p in [(i,j,k),(i,k,j),(j,i,k),(j,k,i),(k,i,j),(k,j,i)]:
                    coeff[:, p[0], p[1], p[2]] = c_ijk / 6.0

    # 1 点テストで全 248D 厳密閉包残差チェック + E_8 結晶 w=(1,1,1,1,1) -> -15 チェック
    w_test = np.array([1.1, 0.8, 1.3, 0.7, 0.9], dtype=np.float64)
    pred_test = np.einsum("lijk,i,j,k->l", coeff, w_test, w_test, w_test)
    T_w0 = (w_test[0] * F_blks[0] + w_test[1] * F_blks[1] + w_test[2] * F_blks[2]
            + w_test[3] * F_blks[3] + w_test[4] * F_blks[4])
    Tri_w0 = calc_neg_tri_248(T_w0)
    Recon0 = (pred_test[0] * F_blks[0] + pred_test[1] * F_blks[1] + pred_test[2] * F_blks[2]
              + pred_test[3] * F_blks[3] + pred_test[4] * F_blks[4])
    cerr_test = float(np.linalg.norm(Tri_w0 - Recon0) / np.linalg.norm(Tri_w0))
    ones_chk = np.einsum("lijk,i,j,k->l", coeff, np.ones(5), np.ones(5), np.ones(5))
    assert np.max(np.abs(ones_chk + 15.0)) < 1e-11, f"E8 crystal check failed: {ones_chk}"

    return btypes, norm2, coeff, cerr_test


def main():
    t0 = time.time()
    print("=" * 88)
    print("Part XI (Step 4-4): E_8 ⊃ G_2 × F_4 Exact Closure & Lepton-Side kappa_1 Lock Audit")
    print("=" * 88)

    simple, A, roots, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F = np.zeros((248, 248, 248), dtype=np.float64)
    for (a, b, c), v in clean.items():
        F[a, b, c] = v

    print("\n[G2F4-1] Extracting Exact G_2 (14D) × F_4 (52D) ⊕ (7,26) (182D) Inside 248D E_8")
    Q_248 = extract_f4_g2_basis(F, roots, coords, pos_idx)

    # 248D 構造定数を Q_248 基底へ直交変換
    F_gf = np.tensordot(Q_248, F, axes=([1], [0]))
    F_gf = np.tensordot(Q_248, F_gf, axes=([1], [1])).transpose(1, 0, 2)
    F_gf = np.tensordot(F_gf, Q_248, axes=([2], [1]))

    # G_2 (0..13) と F_4 (14..65) の Tri(f) 厳密結晶定理検証
    lam_g2, err_g2 = tri_dense_blas(F_gf[:14, :14, :14])
    lam_f4, err_f4 = tri_dense_blas(F_gf[14:66, 14:66, 14:66])
    # Killing C_2 の確認（長ルート統一規格化との比）
    c2_g2 = float(np.sum(F_gf[:14, :14, :14] ** 2) / 14.0)
    c2_f4 = float(np.sum(F_gf[14:66, 14:66, 14:66] ** 2) / 52.0)
    print(f"  G_2 (14D): C_2(adj) = {c2_g2:.6f}, lambda = {lam_g2:.6f} (-C_2/2 = {-c2_g2/2:.6f}), rel_err = {err_g2:.3e}")
    print(f"  F_4 (52D): C_2(adj) = {c2_f4:.6f}, lambda = {lam_f4:.6f} (-C_2/2 = {-c2_f4/2:.6f}), rel_err = {err_f4:.3e}")
    print(f"  [Note: Embedding index in E_8 gives exact C_2(G_2)=4, C_2(F_4)=9 in standard long-root norm!]")

    # -------------------------------------------------------------------------
    # [G2F4-2] E_8 ⊃ G_2 × F_4 の厳密 5D 閉包多項式の抽出 (BLAS 高速版)
    # -------------------------------------------------------------------------
    print("\n[G2F4-2] Exact Sector Closure for E_8 ⊃ G_2 × F_4 (248 = 14 + 52 + 182)")
    sec_gf = np.full(248, 2, dtype=int)
    sec_gf[:14] = 0       # G_2 (14D)
    sec_gf[14:66] = 1     # F_4 (52D)
    btypes_gf, norm2_gf, coeff_gf, cerr_gf = extract_sector_closure_blas(F_gf, sec_gf)
    n_blk = len(btypes_gf)
    print(f"  Block types (sorted sector triples): {[(int(a),int(b),int(c)) for (a,b,c) in btypes_gf]}")
    print(f"  Block ||f^(I)||^2                  : {[round(float(x), 4) for x in norm2_gf]}  (sum={np.sum(norm2_gf):.2f})")
    print(f"  Exact closure residual (248D vs {n_blk}D): {cerr_gf:.3e}")
    for L in range(n_blk):
        terms = []
        for i in range(n_blk):
            for j in range(i, n_blk):
                for k in range(j, n_blk):
                    perms = set([(i,j,k),(i,k,j),(j,i,k),(j,k,i),(k,i,j),(k,j,i)])
                    val = sum(coeff_gf[L, a, b, c] for (a,b,c) in perms)
                    if abs(val) > 1e-8:
                        terms.append(f"{val:+.6f}*w{i}*w{j}*w{k}")
        print(f"    Tri_block[{L}] {(int(btypes_gf[L][0]),int(btypes_gf[L][1]),int(btypes_gf[L][2]))} = " + " ".join(terms))

    # 安定性スペクトル (G = -Tri_hat at w=(1,1,1,1,1))
    def tri_gf(w):
        return np.einsum("lijk,i,j,k->l", coeff_gf, w, w, w)

    def norm_gf(w):
        return math.sqrt(float(np.sum((w ** 2) * norm2_gf)))

    ones = np.ones(n_blk, dtype=np.float64)
    eps = 1e-7
    J_num = np.zeros((n_blk, n_blk), dtype=np.float64)
    for j in range(n_blk):
        dp = np.zeros(n_blk); dp[j] = eps
        J_num[:, j] = (-tri_gf(ones + dp) - (-tri_gf(ones - dp))) / (2.0 * eps)
    W_diag = np.diag(norm2_gf)
    P_tan = np.eye(n_blk) - np.outer(ones, ones @ W_diag) / np.sum(norm2_gf)
    J_proj = (P_tan @ J_num) / 15.0
    evals, _ = np.linalg.eig(J_proj)
    evals = sorted(evals.real, key=lambda x: -abs(x))
    print(f"\n  E_8 crystal tangential eigenvalues along G_2 × F_4: {[round(float(x), 6) for x in evals]}")

    # SECTOR-LOCK for G_2 × F_4: 3 群 {0(G2), 1(G2M)}, {2(F4), 3(F4M)}, {4(MMM)}
    # ブロックタイプから群を自動割り当て
    groups = [[], [], []]
    for i, bt in enumerate(btypes_gf):
        bt_i = tuple(int(x) for x in bt)
        if bt_i in [(0,0,0), (0,2,2)]:
            groups[0].append(i)
        elif bt_i in [(1,1,1), (1,2,2)]:
            groups[1].append(i)
        else:
            groups[2].append(i)
    target_frac = np.array([np.sum(norm2_gf[g]) / np.sum(norm2_gf) for g in groups], dtype=np.float64)

    def sector_norm_gf(w):
        w_out = w.copy()
        for gi, g in enumerate(groups):
            cur = math.sqrt(float(np.sum((w_out[g] ** 2) * norm2_gf[g])))
            if cur > 1e-15:
                w_out[g] *= math.sqrt(target_frac[gi]) / cur
        return w_out

    # 2D 接空間ヤコビアン M_sec for G_2 × F_4 SECTOR-LOCK
    w_star = ones / math.sqrt(float(np.sum(norm2_gf)))
    v0 = np.zeros(n_blk); v0[groups[0][0]] = norm2_gf[groups[0][1]]; v0[groups[0][1]] = -norm2_gf[groups[0][0]]
    v0 /= norm_gf(v0)
    v1 = np.zeros(n_blk); v1[groups[1][0]] = norm2_gf[groups[1][1]]; v1[groups[1][1]] = -norm2_gf[groups[1][0]]
    v1 /= norm_gf(v1)
    M_sec = np.zeros((2, 2), dtype=np.float64)
    for j, vj in enumerate([v0, v1]):
        wp = sector_norm_gf(w_star + eps * vj)
        wm = sector_norm_gf(w_star - eps * vj)
        gp = sector_norm_gf(-tri_gf(wp) / norm_gf(tri_gf(wp)))
        gm = sector_norm_gf(-tri_gf(wm) / norm_gf(tri_gf(wm)))
        dg = (gp - gm) / (2.0 * eps)
        M_sec[0, j] = float(np.sum(dg * v0 * norm2_gf))
        M_sec[1, j] = float(np.sum(dg * v1 * norm2_gf))
    ev_sec = sorted(np.linalg.eigvals(M_sec).real, reverse=True)
    print("\n  [G2F4 SECTOR-LOCK Analytic Critical Points]")
    for idx, ls in enumerate(ev_sec):
        kc = 2.0 / (3.0 + ls)
        print(f"    Mode {idx}: lambda_sec = {ls:.12f}  =>  kappa_c = 2/(3+lambda_sec) = {kc:.12f}")

    # -------------------------------------------------------------------------
    # [LEP-1] κ ∈ [0.35, 0.70] 掃引: G_2 × F_4 (Unlocked & SECTOR-LOCK) vs E_6 × SU(3)_g (SECTOR-LOCK)
    # -------------------------------------------------------------------------
    print("\n[LEP-1] Comparative Sweep kappa in [0.36, 0.68] (G_2×F_4 vs E_6×SU(3)_g SECTOR-LOCK)")
    w0_gf = np.array([1.01, 0.99, 1.02, 0.98, 1.00], dtype=np.float64)
    w0_gf = sector_norm_gf(w0_gf)

    # E_6 × SU(3)_g 用（比較用）
    norm2_e6 = np.array([936.0, 4212.0, 24.0, 648.0, 1620.0], dtype=np.float64)
    tf_e6 = np.array([5148.0, 672.0, 1620.0]) / 7440.0
    def tri_e6(w):
        w0, w1, w2, w3, w4 = w
        return -np.array([
            6.0*w0**3 + 9.0*w1**3,
            6.0*w0*w1**2 + (8.0/3.0)*w1**3 + (4.0/3.0)*w1*w3**2 + 5.0*w1*w4**2,
            1.5*w2**3 + 13.5*w3**3,
            (26.0/3.0)*w1**2*w3 + 1.5*w2*w3**2 - (1.0/6.0)*w3**3 + 5.0*w3*w4**2,
            13.0*w1**2*w4 + 2.0*w3**2*w4,
        ], dtype=np.float64)
    def norm_e6(w):
        return math.sqrt(float(np.sum((w**2)*norm2_e6)))
    def snorm_e6(w):
        wo = w.copy()
        for gi, g in enumerate([[0,1],[2,3],[4]]):
            c = math.sqrt(float(np.sum((wo[g]**2)*norm2_e6[g])))
            if c > 1e-15: wo[g] *= math.sqrt(tf_e6[gi]) / c
        return wo

    print(f"  {'kappa':>7} | {'G2F4_unlk dom':>13} | {'G2F4_SL per':>11} | {'G2F4_SL dev':>11} | {'E6g_SL per':>10} | {'E6g_SL dev':>10} | {'if k_1=k => k_2=(3/4)(0.6408-k)'}")
    print("  " + "-" * 105)
    for k in [0.36, 0.40, 0.44, 0.46, 0.48, 0.4836, 0.50, 0.52, 0.54, 0.5481, 0.56, 0.58, 0.60, 0.625, 0.6385, 0.640, 0.66]:
        # G2F4 unlocked
        wu = w0_gf.copy()
        for _ in range(3000):
            tw = tri_gf(wu)
            wu = (1.0 - k) * wu + k * (tw / norm_gf(tw))
            wu /= norm_gf(wu)
        dom_u = "G2" if abs(wu[groups[0][0]]) > abs(wu[groups[1][0]]) else "F4"

        # G2F4 SECTOR-LOCK
        wl = w0_gf.copy()
        hist = []
        for s in range(3000):
            tw = tri_gf(wl)
            wl = sector_norm_gf((1.0 - k) * wl + k * (tw / norm_gf(tw)))
            if s >= 2940: hist.append(wl.copy())
        hist = np.array(hist)
        per_gf = 0
        for p in range(1, 31):
            if np.max(np.abs(hist[-1] - hist[-1 - p])) < 1e-7:
                per_gf = p; break
        dev_gf = norm_gf(np.abs(wl) - w_star)

        # E6g SECTOR-LOCK
        we = snorm_e6(np.array([1.01, 0.99, 1.02, 0.98, 1.00]))
        h2 = []
        for s in range(3000):
            tw = tri_e6(we)
            we = snorm_e6((1.0 - k) * we + k * (tw / norm_e6(tw)))
            if s >= 2940: h2.append(we.copy())
        h2 = np.array(h2)
        per_e6 = 0
        for p in range(1, 31):
            if np.max(np.abs(h2[-1] - h2[-1 - p])) < 1e-7:
                per_e6 = p; break
        dev_e6 = norm_e6(np.abs(we) - (np.ones(5) / math.sqrt(7440.0)))

        k2_val = 0.75 * (0.6408 - k) if k < 0.6408 else 0.0
        print(f"  {k:>7.4f} | {dom_u:>13} | {('p='+str(per_gf) if per_gf else 'qp'):>11} | {dev_gf:>11.3e} | {('p='+str(per_e6) if per_e6 else 'qp'):>10} | {dev_e6:>10.3e} | k_2 = {k2_val:.5f}")

    print(f"\nTotal elapsed: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
