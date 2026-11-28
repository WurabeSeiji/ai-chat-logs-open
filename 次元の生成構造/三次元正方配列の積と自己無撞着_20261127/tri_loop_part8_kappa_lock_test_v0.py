#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part VIII 追試：2 作用結合定数 κ（自己保持 T と三角形ループ積 Tri(T) の競合）および
局所ファイバー正規化（サイト別 / リンク別ノルムロック）による純粋 SU(3)_C ロック機構の検証。
乱数なし・機械精度。

  [LOCK-0] K=0 (純粋 O_8 単体) の κ 掃引：
           静止不動点 O_8*(κ) の創発、SU(3)_C 不変性、および各カラー表現
           (1_lep, 1_meson, 3_quark, 8_sym_T3, 8_gluon_T3) の線形化固有値・質量ギャップ -ln|μ|
  [LOCK-1] K=1 (64D 密配列) における 3 種の正規化ロック比較 (Model A: 大域, B1: サイト別, B2: リンク別)：
           純粋真空の安定化境界 κ_c と、カラー 1 重項 vs 3 重項 vs 8 重項の動的選別・カシミール保存
  [LOCK-2] K=1 (64D 密配列) での空間分離 q-qbar 対 (d=0 vs d=1, 1 重項 vs 8 重項) の
           距離別ポテンシャル差 Δ||Tri|| と安定束縛の比較 (Model A / B1 / B2)
  [LOCK-3] K=2 (N=512 厳密閉包) における κ 掃引での多殻プロファイル (d=0, 1, 2) とコア崩壊の回避監査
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
from tri_loop_part8_su3_confinement_v0 import (
    build_su3_algebra,
    apply_gen,
    casimir_op,
    build_color_probes,
    extract_shell_profiles,
)


def norm_global(U):
    n = float(np.linalg.norm(U))
    return U / n if n > 1e-15 else np.zeros_like(U)


def norm_site_64(U):
    """K=1 (64D): 外側サイト A=0..7 ごとのファイバーノルムを均等 (1/sqrt(8)) にロック"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8).copy()
    target = 1.0 / np.sqrt(8.0)
    for A in range(8):
        n = float(np.linalg.norm(U6[A]))
        if n > 1e-15:
            U6[A] *= target / n
    return U6.reshape(64, 64, 64)


def norm_link_64(U, link_mask):
    """K=1 (64D): O_8 外側リンク (A,B,C) ごとの内側 8x8x8 ファイバーノルムを均等 (1/8) にロック"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).copy()  # (A,B,C, a,b,c)
    target = 1.0 / 8.0  # 64 links -> sum target^2 = 1.0
    for A in range(8):
        for B in range(8):
            for C in range(8):
                if link_mask[A, B, C]:
                    n = float(np.linalg.norm(U6[A, B, C]))
                    if n > 1e-15:
                        U6[A, B, C] *= target / n
                else:
                    # 非リンク成分はそのまま残すか全体再正規化（ここではリンクのみロックし最後に全体正規化）
                    pass
    U_out = U6.transpose(0, 3, 1, 4, 2, 5).reshape(64, 64, 64)
    return norm_global(U_out)


def step_kappa_0(U, kappa):
    """K=0 (8x8x8): (1-κ)U + κ Tri(U)/||Tri(U)|| の正規化"""
    P = tri3(U, U, U)
    nP = float(np.linalg.norm(P))
    if nP < 1e-15:
        return U.copy(), 0.0
    Un = (1.0 - kappa) * U + kappa * (P / nP)
    return norm_global(Un), nP


def step_kappa_64(U, kappa, mode="global", link_mask=None):
    """K=1 (64x64x64): Model A (global), B1 (site), B2 (link)"""
    P = tri_prod_fast(U)
    nP = float(np.linalg.norm(P))
    if nP < 1e-15:
        return U.copy(), 0.0
    Un = (1.0 - kappa) * U + kappa * (P / nP)
    if mode == "global":
        return norm_global(Un), nP
    elif mode == "site":
        return norm_site_64(Un), nP
    elif mode == "link":
        return norm_link_64(Un, link_mask), nP
    else:
        raise ValueError(mode)


def step_kappa_K_closure(C, G_out, G_in, K, kappa):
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
    nP = float(np.linalg.norm(P))
    if nP < 1e-15:
        return C.copy(), 0.0
    Cn = (1.0 - kappa) * C + kappa * (P / nP)
    return Cn / float(np.linalg.norm(Cn)), nP


def total_c2_64(U, su3_T):
    """64D テンソル U の内側 SU(3)_C カシミール期待値 <U, (I ⊗ C_2) U>"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)  # (A,B,C, a,b,c)
    val = 0.0
    for G in su3_T:
        dU = (
            np.einsum("pa,ABCabc->ABCpbc", G, U6)
            + np.einsum("pb,ABCabc->ABCapc", G, U6)
            + np.einsum("pc,ABCabc->ABCabp", G, U6)
        )
        val += float(np.sum(dU * dU))
    return val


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
    link_mask = np.abs(O8) > 0.5

    g2_gens, su3_T, pairs = build_su3_algebra(O8)
    probes, P_pairs, J_pairs = build_color_probes(O8, pairs)
    rep_list = ["1_lep", "1_meson", "3_quark", "8_sym_T3", "8_gluon_T3"]

    log("=" * 94)
    log("Part VIII 追試：2 作用結合定数 κ（自己保持 vs Tri(T)）＆ 局所ファイバー正規化ロック検証")
    log("=" * 94)

    # ==================================================================
    # [LOCK-0] K=0 (純粋 O_8 単体) での κ 掃引と厳密ヤコビアン成長率
    # ==================================================================
    log("\n" + "-" * 94)
    log("[LOCK-0] K=0 (純粋 O_8 単体): κ 掃引による静止不動点 O_8*(κ) と各表現の漸近成長率 μ(R; κ)")
    log("-" * 94)
    log(f"  {'κ':>5s} | {'||U-U_prev||':>12s} | {'max||SU3(O*)||':>14s} | {'1_lep':>8s} | {'1_meson':>8s} | {'3_quark':>8s} | {'8_symT3':>8s} | {'8_gluT3':>8s}")
    for kappa in [0.10, 0.25, 0.40, 0.50, 0.65, 0.80, 0.95, 1.00]:
        U = O8n.copy()
        for _ in range(150):
            Un, _ = step_kappa_0(U, kappa)
            diff = float(np.linalg.norm(Un - U))
            U = Un
        O_star = U.copy()
        su3_err = max(float(np.linalg.norm(apply_gen(O_star, G))) for G in su3_T)

        # 各表現の微小摂動 (eps=1e-5) の 20 ステップ漸近 1-step 成長率 μ = (d(20)/d(10))^(1/10)
        mus = {}
        for name in rep_list:
            P = probes[name]
            Uv = O_star.copy()
            Up = norm_global(O_star + 1e-5 * P)
            ds = []
            for st in range(1, 25):
                Uv, _ = step_kappa_0(Uv, kappa)
                Up, _ = step_kappa_0(Up, kappa)
                sgn = 1.0 if np.sum(Up * Uv) >= 0 else -1.0
                d = float(np.linalg.norm(Up - sgn * np.sum(Up * Uv) * Uv))
                ds.append(d)
            mu = (ds[23] / ds[13]) ** (1.0 / 10.0) if ds[13] > 1e-30 else 0.0
            mus[name] = mu
        log(f"  {kappa:5.2f} | {diff:12.3e} | {su3_err:14.3e} | {mus['1_lep']:8.5f} | {mus['1_meson']:8.5f} | {mus['3_quark']:8.5f} | {mus['8_sym_T3']:8.5f} | {mus['8_gluon_T3']:8.5f}")

    # ==================================================================
    # [LOCK-1] K=1 (64D 密配列) Model A (大域) vs B1 (サイト別) vs B2 (リンク別)
    # ==================================================================
    log("\n" + "-" * 94)
    log("[LOCK-1] K=1 (64D 密配列): 正規化ロック 3 方式 (global / site / link) × κ での真空安定化と表現分離")
    log("-" * 94)
    H64 = tensor_prod_3d(O8n, O8n)

    for mode in ["global", "site", "link"]:
        log(f"\n  === Model: {mode.upper()} 正規化 (ε = 0.05, τ = 40) ===")
        log(f"  {'κ':>5s} | {'表現':<10s} | {'||Tri||(40)':>11s} | {'非真空 d(40)':>12s} | {'<C2>(0)':>9s} | {'<C2>(40)':>10s} | {'漸近 μ(20→40)':>13s}")
        for kappa in [0.20, 0.50, 0.80]:
            # 真空軌道
            Uv = H64.copy()
            Uv_hist = {}
            for st in range(1, 41):
                Uv, _ = step_kappa_64(Uv, kappa, mode=mode, link_mask=link_mask)
                if st in (20, 40):
                    Uv_hist[st] = Uv.copy()
            for name in ["1_meson", "3_quark", "8_sym_T3", "8_gluon_T3"]:
                P = probes[name]
                U = H64 + 0.05 * tensor_prod_3d(D0, P)
                if mode == "global":
                    U = norm_global(U)
                elif mode == "site":
                    U = norm_site_64(U)
                else:
                    U = norm_link_64(U, link_mask)
                c2_0 = total_c2_64(U, su3_T)
                d20 = 0.0
                for st in range(1, 41):
                    U, nP = step_kappa_64(U, kappa, mode=mode, link_mask=link_mask)
                    if st == 20:
                        sgn = 1.0 if np.sum(U * Uv_hist[20]) >= 0 else -1.0
                        d20 = float(np.linalg.norm(U - sgn * np.sum(U * Uv_hist[20]) * Uv_hist[20]))
                sgn = 1.0 if np.sum(U * Uv_hist[40]) >= 0 else -1.0
                d40 = float(np.linalg.norm(U - sgn * np.sum(U * Uv_hist[40]) * Uv_hist[40]))
                c2_40 = total_c2_64(U, su3_T)
                mu = (d40 / d20) ** (1.0 / 20.0) if d20 > 1e-25 else 0.0
                log(f"  {kappa:5.2f} | {name:<10s} | {nP:11.5e} | {d40:12.5e} | {c2_0:9.5f} | {c2_40:10.5e} | {mu:13.6f}")

    # ==================================================================
    # [LOCK-2] K=1 (64D) 2 サイト q-qbar 分離 (d=0 vs d=1, 1 重項 vs 8 重項) @ κ=0.20, 0.50
    # ==================================================================
    log("\n" + "-" * 94)
    log("[LOCK-2] K=1 (64D): q-qbar 対 (d=0 vs d=1, 1 重項 vs 8 重項) の安定相ポテンシャル比較 [ε=0.10, τ=40]")
    log("-" * 94)

    def build_qq_pair_64(site_A, site_B, weights):
        T = np.zeros((64, 64, 64), dtype=np.float64)
        for w, (a, b, sgn) in zip(weights, pairs):
            if abs(w) < 1e-15:
                continue
            for idx in (a, b):
                T[site_A * 8 + idx, site_A * 8 + 0, site_B * 8 + idx] += w
                if site_A != site_B:
                    T[site_B * 8 + idx, site_B * 8 + 0, site_A * 8 + idx] += w
        return T / np.linalg.norm(T)

    w_sing = (1.0, 1.0, 1.0)
    w_oct = (1.0, -1.0, 0.0)
    for mode in ["global", "site"]:
        log(f"\n  --- Model: {mode.upper()}, κ = 0.20 (τ = 40) ---")
        log(f"  {'配置':<24s} | {'||Tri||(1)':>11s} | {'||Tri||(40)':>11s} | {'d(40)':>11s} | {'<C2>(40)':>11s}")
        Uv = H64.copy()
        for _ in range(40):
            Uv, nPv = step_kappa_64(Uv, 0.20, mode=mode, link_mask=link_mask)
        log(f"  {'Vacuum':<24s} | {'-':>11s} | {nPv:11.5e} | {0.0:11.5e} | {total_c2_64(Uv, su3_T):11.4e}")
        for label, sA, sB, w in [
            ("d=0 (A=0,B=0) Singlet 1", 0, 0, w_sing),
            ("d=0 (A=0,B=0) Octet   8", 0, 0, w_oct),
            ("d=1 (A=0,B=1) Singlet 1", 0, 1, w_sing),
            ("d=1 (A=0,B=1) Octet   8", 0, 1, w_oct),
        ]:
            P = build_qq_pair_64(sA, sB, w)
            U = H64 + 0.10 * P
            U = norm_global(U) if mode == "global" else norm_site_64(U)
            nP1 = 0.0
            for st in range(1, 41):
                U, nP = step_kappa_64(U, 0.20, mode=mode, link_mask=link_mask)
                if st == 1:
                    nP1 = nP
            sgn = 1.0 if np.sum(U * Uv) >= 0 else -1.0
            d40 = float(np.linalg.norm(U - sgn * np.sum(U * Uv) * Uv))
            c2_40 = total_c2_64(U, su3_T)
            log(f"  {label:<24s} | {nP1:11.5e} | {nP:11.5e} | {d40:11.5e} | {c2_40:11.4e}")

    # ==================================================================
    # [LOCK-3] K=2 (N=512 厳密閉包) での κ=0.20, 0.50 における多殻プロファイル (d=0, 1, 2)
    # ==================================================================
    log("\n" + "-" * 94)
    log("[LOCK-3] K=2 (N=512 厳密閉包): 2 作用結合 κ=0.20, 0.50 での多殻プロファイル (1_meson vs 8_gluon_T3)")
    log("-" * 94)
    b_out = build_closure([O8n, D0], max_dim=16)
    G_out = build_structure_tensor(b_out)
    c_O8 = np.array([float(np.sum(O8n * b)) for b in b_out]); c_O8 /= np.linalg.norm(c_O8)
    c_D0 = np.array([float(np.sum(D0 * b)) for b in b_out]); c_D0 /= np.linalg.norm(c_D0)

    for name in ["1_meson", "8_gluon_T3"]:
        P = probes[name]
        b_in = build_closure([O8n, P], max_dim=20)
        G_in = build_structure_tensor(b_in)
        c_vac = np.array([float(np.sum(O8n * b)) for b in b_in]); c_vac /= np.linalg.norm(c_vac)
        c_pr = np.array([float(np.sum(P * b)) for b in b_in]); c_pr /= np.linalg.norm(c_pr)
        r_in = len(b_in)
        C2_mat = np.zeros((r_in, r_in), dtype=np.float64)
        for i in range(r_in):
            ci = casimir_op(b_in[i], su3_T)
            for j in range(r_in):
                C2_mat[i, j] = float(np.sum(b_in[j] * ci))

        for kappa in [0.20, 0.50]:
            bg = np.tensordot(c_O8, c_O8, axes=0)
            pr = np.tensordot(c_D0, c_D0, axes=0)
            Cv = np.tensordot(bg, c_vac, axes=0); Cv /= np.linalg.norm(Cv)
            Cp = np.tensordot(bg, c_vac, axes=0) + 0.05 * np.tensordot(pr, c_pr, axes=0); Cp /= np.linalg.norm(Cp)
            log(f"  [K=2, {name}, κ={kappa:.2f}, ε=0.05]:")
            for st in range(1, 31):
                Cv, _ = step_kappa_K_closure(Cv, G_out, G_in, 2, kappa)
                Cp, nPp = step_kappa_K_closure(Cp, G_out, G_in, 2, kappa)
                if st in (1, 10, 20, 30):
                    Ev, _ = extract_shell_profiles(Cv, b_out, b_in, C2_mat, 2)
                    Ep, C2p = extract_shell_profiles(Cp, b_out, b_in, C2_mat, 2)
                    rel = (Ep - Ev) / np.maximum(Ev, 1e-30)
                    c2r = C2p / np.maximum(Ep, 1e-30)
                    rel_s = ", ".join(f"d={d}:{rel[d]:+.3e}" for d in range(3))
                    c2_s = ", ".join(f"d={d}:{c2r[d]:.3e}" for d in range(3))
                    log(f"    τ={st:2d} ||Tri||={nPp:.4e} | δE=[{rel_s}] | <C2>=[{c2_s}]")

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part8_kappa_lock_test_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
