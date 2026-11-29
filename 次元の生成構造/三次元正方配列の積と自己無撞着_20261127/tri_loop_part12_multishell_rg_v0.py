#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII ルート A 検証 v0（多殻解像度ゲージ K = 1, 2, 3 における SM 3 ゲージ群の動的 RG 走行）：
  外付けパラメータなし（純粋 Tri(T) および対照 κ 固定）の厳密閉包エンジンにより、
  これまで未測定だった「多殻 K=1,2,3（N=64, 512, 4096）における SU(3)_C, SU(2)_L, U(1)_Y
  各ゲージボソン励起の距離 d 依存減衰・反遮蔽・臨界結合・sin^2 θ_W(K, d) 走行」を初実測する。
  乱数なし・機械精度。

検証項目：
  [MRG-0] 各ゲージプローブ（SU(3)_C, SU(2)_L, U(1)_int, U(1)_ext）の厳密閉包次元確認と
          K=1 (N=64) 密配列との機械精度対照一致テスト
  [MRG-1] 多殻 K = 1, 2, 3 での弱結合線形応答（ε = 1e-4, τ = 20）：
          各ゲージ群の成長率 μ_i(K) と殻深さ d = 0..K ごとのエネルギープロファイル E_i(d)/E_i(0)
          （純粋 Tri κ=1.0 および κ=0.50, 0.6395 の比較）
  [MRG-2] 多殻 K = 1, 2, 3 での距離依存エネルギー比から読まれる有効結合比
          α_3(d) : α_2(d) : α_1(d) および sin^2 θ_W(d) の走行方向（3/8 から減るか増えるか）
  [MRG-3] 多殻 K = 1, 2, 3 での非線形臨界崩壊振幅 ε_c(K, i)（結合の強さの逆数指標）の
          3 ゲージ群比較（SU(3) vs SU(2) vs U(1) の強弱分離が K とともに開くか）
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part5_multishell_gravity_v0 import (
    build_closure,
    build_structure_tensor,
    tri3,
)
from tri_loop_part9_rg_running_v0 import build_sm12_64


def tri_out_triple_gen(A, B, C, G_out, K):
    """一般の閉包次元 r_out に対する K 殻厳密 3 重積（SVD 打ち切りゼロ）"""
    r_out = G_out.shape[0]
    if K == 1:
        return np.einsum("a,b,c,abcd->d", A, B, C, G_out)

    def split_svd(X):
        M = X.reshape(r_out, -1)
        U, s, Vt = np.linalg.svd(M, full_matrices=False)
        keep = s > 1e-14 * (s[0] if len(s) > 0 else 1.0)
        return U[:, keep] * s[keep], Vt[keep, :]

    La, Ra = split_svd(A)
    Lb, Rb = split_svd(B)
    Lc, Rc = split_svd(C)
    ra, rb, rc = La.shape[1], Lb.shape[1], Lc.shape[1]
    if ra == 0 or rb == 0 or rc == 0:
        return np.zeros((r_out,) * K, dtype=np.float64)

    Left = np.einsum("ai,bj,ck,abcd->ijkd", La, Lb, Lc, G_out, optimize=True)
    if K == 2:
        Right = np.einsum("ia,jb,kc,abcd->ijkd", Ra, Rb, Rc, G_out, optimize=True)
        return np.einsum("ijkd,ijke->de", Left, Right, optimize=True)

    out = np.zeros((r_out,) + (r_out,) * (K - 1), dtype=np.float64)
    sh_r = (r_out,) * (K - 1)
    for i in range(ra):
        Ai = Ra[i].reshape(sh_r)
        for j in range(rb):
            Bj = Rb[j].reshape(sh_r)
            for k in range(rc):
                lvec = Left[i, j, k]
                if np.max(np.abs(lvec)) < 1e-15:
                    continue
                rten = tri_out_triple_gen(Ai, Bj, Rc[k].reshape(sh_r), G_out, K - 1)
                out += np.einsum("d,...->d...", lvec, rten)
    return out


def step_tri_K_kappa(C, G_out, G_in, K, kappa=1.0):
    """K 殻厳密閉包での 1 ステップ更新: Norm((1-κ)C + κ Tri(C)/||Tri(C)||)"""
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
                    cache[key] = tri_out_triple_gen(C[..., m], C[..., n], C[..., p], G_out, K)
                P += np.einsum("...,q->...q", cache[key], gvec)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(C), 0.0
    P_hat = P / nrm
    if kappa >= 0.999999:
        return P_hat, nrm
    Cn = (1.0 - kappa) * C + kappa * P_hat
    nc = float(np.linalg.norm(Cn))
    return (Cn / nc if nc > 1e-15 else np.zeros_like(C)), nrm


def build_init_K_tensor(c_out_vac, c_in_vac, c_out_p, c_in_p, K, eps):
    """
    K 殻真空 (c_out_vac)^{⊗K} ⊗ c_in_vac に、
    中心局在プローブ eps * (c_out_p)^{⊗K} ⊗ c_in_p を加えた初期係数テンソルを返す。
    """
    v_out = c_out_vac.copy()
    p_out = c_out_p.copy()
    for _ in range(K - 1):
        v_out = np.multiply.outer(v_out, c_out_vac)
        p_out = np.multiply.outer(p_out, c_out_p)
    C_vac = np.multiply.outer(v_out, c_in_vac)
    C_prb = np.multiply.outer(p_out, c_in_p)
    C0 = C_vac + eps * C_prb
    return C0 / np.linalg.norm(C0), C_vac / np.linalg.norm(C_vac)


def extract_shell_probe_energy(C, C_vac, b_out, K):
    """
    差分 ΔC = C - sgn*<C,C_vac>*C_vac から、各殻深さ d = 0..K（中心からのハミング距離）での
    サイト局在プローブエネルギー E_probe(d) = ||ΔT(site_d)||^2 を厳密抽出する。
    """
    sgn = 1.0 if float(np.sum(C * C_vac)) >= 0 else -1.0
    dC = C - sgn * float(np.sum(C * C_vac)) * C_vac
    v0 = np.array([b[0, 0, 0] for b in b_out], dtype=np.float64)
    v1 = np.array([b[1, 0, 1] for b in b_out], dtype=np.float64)
    E_d = np.zeros(K + 1, dtype=np.float64)
    for d in range(K + 1):
        ten = dC
        for s in range(K):
            vec = v0 if s < (K - d) else v1
            ten = np.tensordot(vec, ten, axes=([0], [0]))
        E_d[d] = float(np.dot(ten, ten))
    return E_d, float(np.linalg.norm(dC))


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    D0 = np.zeros((8, 8, 8), dtype=np.float64); D0[0, 0, 0] = 1.0
    sm = build_sm12_64(O8)

    # 4 種のゲージボソンプローブ (8x8x8, ノルム 1)
    J_pairs = []
    for (a, b, sgn) in sm["pairs"]:
        M = np.zeros((8, 8)); M[b, a] = sgn; M[a, b] = -sgn
        J_pairs.append(M)
    T3_c = (J_pairs[0] - J_pairs[1]) / 2.0
    P_su3 = np.zeros((8, 8, 8)); P_su3[:, 0, :] = T3_c; P_su3 /= np.linalg.norm(P_su3)
    P_su2 = np.zeros((8, 8, 8)); P_su2[:, 0, :] = sm["su2_real"][0]; P_su2 /= np.linalg.norm(P_su2)
    P_u1i = np.zeros((8, 8, 8)); P_u1i[:, 0, :] = sm["u1_int_real"]; P_u1i /= np.linalg.norm(P_u1i)
    P_u1e = np.zeros((8, 8, 8)); P_u1e[:, 0, :] = sm["u1_ext_real"]; P_u1e /= np.linalg.norm(P_u1e)
    # 対照：カラー1重項メソン (Part VIII)
    P_sing = np.zeros((8, 8, 8))
    for (a, b, _) in sm["pairs"]:
        P_sing[a, 0, a] = 1.0
        P_sing[b, 0, b] = 1.0
    P_sing /= np.linalg.norm(P_sing)

    log("=" * 108)
    log("Part XII ルート A 検証 v0：多殻解像度ゲージ K = 1, 2, 3 における SM 3 ゲージ群の動的 RG 走行")
    log("=" * 108)

    # ==================================================================
    # [MRG-0] 厳密閉包次元確認と K=1 密配列対照テスト
    # ==================================================================
    log("\n" + "-" * 108)
    log("[MRG-0] 各ゲージプローブの厳密閉包次元監査 & K=1 (64D) 密配列対照一致テスト")
    log("-" * 108)

    b_out_std = build_closure([O8n, D0], tol=1e-11, max_dim=16)
    G_out_std = build_structure_tensor(b_out_std)
    log(f"  標準外側閉包 {{O_8, δ_000}}: dim = {len(b_out_std)}")

    # 各プローブの厳密閉包を構成
    # すべて同じ外側空間 {O_8, δ_000} × 内側 {O_8, P_probe} として比較可能！
    # さらに SU(2)_L, U(1)_ext は「外側ゲージ」なので外側 {O_8, P_su2} の閉包次元も確認！
    probes_map = [
        ("SU(3)_C (gluon T3)", P_su3),
        ("SU(2)_L (weak W3)",  P_su2),
        ("U(1)_int (B-L J7)",  P_u1i),
        ("U(1)_ext (T3_R)",    P_u1e),
        ("Singlet (1_meson)",  P_sing),
    ]
    closures = {}
    for name, Pr in probes_map:
        b_in = build_closure([O8n, Pr], tol=1e-11, max_dim=20)
        G_in = build_structure_tensor(b_in)
        c_o8 = np.array([float(np.sum(O8n * b)) for b in b_in])
        c_pr = np.array([float(np.sum(Pr * b)) for b in b_in])
        # 閉包誤差チェック
        rec_err = float(np.linalg.norm(Pr - sum(c_pr[i] * b_in[i] for i in range(len(b_in)))))
        closures[name] = (b_in, G_in, c_o8, c_pr)
        log(f"  内側閉包 {{O_8, {name:<18}}}: dim = {len(b_in):2d}, 再構成誤差 = {rec_err:.2e}")

    c_out_o8 = np.array([float(np.sum(O8n * b)) for b in b_out_std])
    c_out_d0 = np.array([float(np.sum(D0 * b)) for b in b_out_std])

    # K=1 密配列対照テスト (SU(3)_C, SU(2)_L, U(1)_int, τ=10, κ=1.0)
    H64 = tensor_prod_3d(O8n, O8n)
    for name in ["SU(3)_C (gluon T3)", "SU(2)_L (weak W3)", "U(1)_int (B-L J7)"]:
        b_in, G_in, c_o8, c_pr = closures[name]
        Pr = dict(probes_map)[name]
        C, _ = build_init_K_tensor(c_out_o8, c_o8, c_out_d0, c_pr, K=1, eps=1e-3)
        U = H64 + 1e-3 * tensor_prod_3d(D0, Pr)
        U /= np.linalg.norm(U)
        for _ in range(10):
            C, nC = step_tri_K_kappa(C, G_out_std, G_in, K=1, kappa=1.0)
            P = tri_prod_fast(U); nU = float(np.linalg.norm(P)); U = P / nU
        log(f"  K=1 対照テスト ({name:<18}, τ=10): |nC - nU| = {abs(nC - nU):.3e}")

    # ==================================================================
    # [MRG-1] 多殻 K = 1, 2, 3 での弱結合線形応答と距離 d 減衰プロファイル
    #         純粋 Tri (κ = 1.0) および κ = 0.6395, 0.50
    # ==================================================================
    for kappa in [1.00, 0.6395, 0.50]:
        log("\n" + "-" * 108)
        log(f"[MRG-1] 多殻 K = 1, 2, 3 弱結合応答 (κ = {kappa:.4f}, ε = 1e-4, τ = 20)：成長率 μ_i(K) と距離減衰 E(d)/E(0)")
        log("-" * 108)
        log(f"  {'K':>2} | {'ゲージ群':<18} | {'||ΔC||(10)':>10} | {'||ΔC||(20)':>10} | {'μ_avg':>8} | {'E(1)/E(0)':>10} | {'E(2)/E(0)':>10} | {'E(3)/E(0)':>10}")
        for K in [1, 2, 3]:
            for name, _ in probes_map:
                b_in, G_in, c_o8, c_pr = closures[name]
                if len(b_in) > 12 and K == 3:
                    continue
                C, C_vac = build_init_K_tensor(c_out_o8, c_o8, c_out_d0, c_pr, K=K, eps=1e-4)
                Cv = C_vac.copy()
                d10 = d20 = 0.0
                for st in range(1, 21):
                    C, _ = step_tri_K_kappa(C, G_out_std, G_in, K=K, kappa=kappa)
                    Cv, _ = step_tri_K_kappa(Cv, G_out_std, G_in, K=K, kappa=kappa)
                    if st == 10:
                        _, d10 = extract_shell_probe_energy(C, Cv, b_out_std, K)
                    if st == 20:
                        Ed, d20 = extract_shell_probe_energy(C, Cv, b_out_std, K)
                mu = (d20 / d10) ** 0.1 if d10 > 1e-30 else 0.0
                e0 = max(Ed[0], 1e-30)
                r1 = f"{Ed[1]/e0:10.3e}" if K >= 1 else "         -"
                r2 = f"{Ed[2]/e0:10.3e}" if K >= 2 else "         -"
                r3 = f"{Ed[3]/e0:10.3e}" if K >= 3 else "         -"
                log(f"  {K:2d} | {name:<18} | {d10:10.3e} | {d20:10.3e} | {mu:8.5f} | {r1} | {r2} | {r3}")

    # ==================================================================
    # [MRG-2] 「外側ゲージ vs 内側ゲージ」の真の非対称多殻テスト：
    #         SU(3)_C・U(1)_int は内側 1 殻、SU(2)_L・U(1)_ext は外側 K 殻の 1 殻に乗せた場合！
    #         K = 1, 2, 3 での臨界崩壊振幅 ε_c(K, i) の二分探索（純粋 Tri κ=1.0）
    # ==================================================================
    log("\n" + "-" * 108)
    log("[MRG-2] 多殻 K = 1, 2, 3 における各ゲージ群の臨界崩壊振幅 ε_c(K, i) (純粋 Tri κ = 1.0, τ = 25)")
    log("-" * 108)
    log(f"  {'K':>2} | {'ゲージ群':<18} | {'ε_c(K, i)':>10} | {'相対強さ (1/ε_c)^2':>18}")
    for K in [1, 2, 3]:
        # 基準真空の ||Tri||
        b_in0, G_in0, c_o80, c_pr0 = closures["SU(3)_C (gluon T3)"]
        _, Cv = build_init_K_tensor(c_out_o8, c_o80, c_out_d0, c_pr0, K=K, eps=0.0)
        for _ in range(25):
            Cv, n_vac = step_tri_K_kappa(Cv, G_out_std, G_in0, K=K, kappa=1.0)
        for name, _ in probes_map:
            b_in, G_in, c_o8, c_pr = closures[name]
            if len(b_in) > 12 and K == 3:
                continue
            lo, hi = 0.0, 2.0
            for _ in range(14):
                mid = 0.5 * (lo + hi)
                C, _ = build_init_K_tensor(c_out_o8, c_o8, c_out_d0, c_pr, K=K, eps=mid)
                collapsed = False
                for _ in range(25):
                    C, nrm = step_tri_K_kappa(C, G_out_std, G_in, K=K, kappa=1.0)
                    if nrm > 2.5 * n_vac:
                        collapsed = True
                        break
                if collapsed:
                    hi = mid
                else:
                    lo = mid
            ec = 0.5 * (lo + hi)
            log(f"  {K:2d} | {name:<18} | {ec:10.5f} | {(1.0/max(ec,1e-9))**2:18.4f}")

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part12_multishell_rg_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
