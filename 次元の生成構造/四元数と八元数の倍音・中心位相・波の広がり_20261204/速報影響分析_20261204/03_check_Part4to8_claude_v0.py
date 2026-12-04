#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 03（Part IV〜VIII）のための軽い確認（Claude Code、2026-12-04）。
既存のスクリプトは変更せず、関数を import して使う。乱数なし。

  [A] Part IV〜VI が共通に使う背景 H の作り方
      (O8⊗O8 の (0,1,0) に +1e-4、毎歩ノルムで割って 200 歩) を、丸めの入り方だけ変えて 3 通り走らせ、
      同じ H に着くかを見る。
        A  : 既存どおり（最初にノルムで割る、毎歩ノルムで割る）
        B  : 毎歩、最大成分の 2 進指数で 2 のべき乗スケール（向きは厳密に同じはず）
        D  : 最初のノルム割りを省く（Tri は 3 次斉次なので向きは厳密に同じはず）
  [B] Part VI SC-5b の「purity = 0.25」が、コード内の代替値 (I/4) かどうか
  [B2] Part IV EW-3(b) の ||W_1(U)|| が止める歩数 τ にどれだけ依存するか
  [C] Part VII J3-3 の世代エネルギー比が τ にどれだけ依存するか
  [D] Part VIII LOCK-0 の静止不動点 O8*(κ) における写像のヤコビアン全固有値（512 次元）

実行: /usr/bin/python3 03_check_Part4to8_claude_v0.py
出力: 03_check_Part4to8_claude_v0.txt（このスクリプトと同じフォルダ）
"""
import os
import sys
import time
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.normpath(os.path.join(HERE, "..", "..", "三次元正方配列の積と自己無撞着_20261127"))
sys.path.insert(0, PAPER)

from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d  # noqa: E402
from tri_loop_part5_multishell_gravity_v0 import tri3  # noqa: E402

lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(s)


def inner_profile(H):
    """内側添字 (a, b, c) ごとのエネルギー分布（全体を 1 として）"""
    H6 = H.reshape(8, 8, 8, 8, 8, 8)  # (A,a,B,b,C,c)
    tot = float(np.sum(H6 ** 2))
    ea = np.einsum("AaBbCc->a", H6 ** 2) / tot
    eb = np.einsum("AaBbCc->b", H6 ** 2) / tot
    ec = np.einsum("AaBbCc->c", H6 ** 2) / tot
    return ea, eb, ec


def m8_of(H):
    H_mat = H.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    _, s, vt = np.linalg.svd(H_mat, full_matrices=False)
    return vt[0].reshape(8, 8, 8), s


def cosang(X, Y):
    return float(abs(np.sum(X * Y)) / (np.linalg.norm(X) * np.linalg.norm(Y)))


def main():
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)

    # ------------------------------------------------------------------
    log("=" * 90)
    log("[A] 背景 H の作り方（N=64、200 歩）を丸めの入り方だけ変えて比べる")
    log("=" * 90)
    T0 = tensor_prod_3d(O8, O8)
    seed = T0.copy()
    seed[0, 1, 0] += 1e-4

    UA = seed / np.linalg.norm(seed)
    UB = seed.copy()
    UD = seed.copy()
    log(f"  {'τ':>4s} | {'n_A(τ)':>10s} | {'1-|cos(A,B)|':>13s} | {'1-|cos(A,D)|':>13s} | {'nnz A':>7s} {'nnz B':>7s} {'nnz D':>7s} | {'min|A|≠0':>10s}")
    for st in range(1, 201):
        PA = tri_prod_fast(UA)
        nA = float(np.linalg.norm(PA))
        UA = PA / nA
        PB = tri_prod_fast(UB)
        mB = float(np.max(np.abs(PB)))
        k = math.frexp(mB)[1]
        UB = np.ldexp(PB, -k)
        PD = tri_prod_fast(UD)
        UD = PD / float(np.linalg.norm(PD))
        if st in (1, 2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 120, 150, 200):
            nzA = int(np.count_nonzero(UA)); nzB = int(np.count_nonzero(UB)); nzD = int(np.count_nonzero(UD))
            mnA = float(np.min(np.abs(UA[UA != 0]))) if nzA else 0.0
            log(f"  {st:4d} | {nA:10.6f} | {1.0 - cosang(UA, UB):13.3e} | {1.0 - cosang(UA, UD):13.3e} | {nzA:7d} {nzB:7d} {nzD:7d} | {mnA:10.3e}")

    for name, U in [("A", UA), ("B", UB), ("D", UD)]:
        Un = U / np.linalg.norm(U)
        ea, eb, ec = inner_profile(Un)
        M8, s = m8_of(Un)
        frac_probe = float(np.sum(M8[4:6, 0:2, 4:6] ** 2) / np.sum(M8 ** 2))
        log(f"\n  方法 {name}: 特異値 s0={s[0]:.6f}, s1={s[1]:.3e}（s1/s0 が 0 なら H は直積 O8型⊗M8）")
        log("    内側 第1添字 a のエネルギー分布: " + " ".join(f"{x:.4f}" for x in ea))
        log("    内側 第2添字 b のエネルギー分布: " + " ".join(f"{x:.4f}" for x in eb))
        log("    内側 第3添字 c のエネルギー分布: " + " ".join(f"{x:.4f}" for x in ec))
        log(f"    M8 のうち、プローブが仮定する枠 a,c∈{{4,5}}, b∈{{0,1}} に入っている割合 = {frac_probe:.6f}")
    HA = UA.copy()
    M8A, _ = m8_of(HA)
    HB = UB / np.linalg.norm(UB)
    HD = UD.copy()
    M8B, _ = m8_of(HB)
    M8D, _ = m8_of(HD)

    # [A2] 3 つの H は同じ軌道の上の別の位相か
    log("\n  [A2] 内側因子 M8 だけを 8×8×8 で先へ進め、方法 A の軌道が方法 B・D の M8(τ=200) をどこまで近く通るか")
    outs = []
    for U in (HA, HB, HD):
        H_mat = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
        u, s, vt = np.linalg.svd(H_mat, full_matrices=False)
        outs.append(u[:, 0].reshape(8, 8, 8))
    log(f"    外側因子どうしの |cos|: A-B={cosang(outs[0], outs[1]):.12f}, A-D={cosang(outs[0], outs[2]):.12f}, A-O8={cosang(outs[0], O8):.12f}")
    log(f"    M8 どうしの |cos|（τ=200）: A-B={cosang(M8A, M8B):.6f}, A-D={cosang(M8A, M8D):.6f}")
    M = M8A.copy()
    bestB = (0.0, 0); bestD = (0.0, 0)
    for t in range(1, 20001):
        P = tri3(M, M, M)
        M = P / np.linalg.norm(P)
        cb = cosang(M, M8B); cd = cosang(M, M8D)
        if cb > bestB[0]:
            bestB = (cb, t)
        if cd > bestD[0]:
            bestD = (cd, t)
    log(f"    方法 A の軌道 20000 歩のうち、B の M8 に最も近い |cos| = {bestB[0]:.9f}（t={bestB[1]}）、D の M8 に最も近い |cos| = {bestD[0]:.9f}（t={bestD[1]}）")

    # [A3] H を取り替えたときの見出しの数値
    log("\n  [A3] 背景を方法 A・B・D の H に取り替えたときの、Part IV・VI の見出しの数値")
    from tri_loop_part6_scattering_chsh_v0 import (build_site_scalar as bss, build_site_spin2 as bs2,
                                                   step_tri as st6, chsh_metrics as chm, site_observables as sobs)
    from tri_loop_part6_chsh_and_coulomb_v0 import extract_ab_rho_13
    from tri_loop_part4_electroweak_parity_v0 import build_site_probe as bsp4, apply_outer_gen as aog
    T1_ = np.zeros((8, 8))
    for (a, b) in [(0, 1), (2, 3)]:
        T1_[4 + a, 4 + b] = -0.5
        T1_[4 + b, 4 + a] = 0.5
    W1_ = T1_ / np.linalg.norm(T1_) * np.sqrt(2.0)
    for name, Hx, Mx in [("A", HA, M8A), ("B", HB, M8B), ("D", HD, M8D)]:
        rho, tr = extract_ab_rho_13(Hx, 1, 2, ch="all")
        pur, se, smax, sstd, Tm = chm(rho)
        ang = math.degrees(math.atan2(Tm[0, 2], -Tm[0, 0]))
        # Part IV EW-3(b) ε_H=0.16, τ=40
        U = Hx + 0.16 * bsp4(4, Mx); U /= np.linalg.norm(U)
        for _ in range(40):
            U, _n = st6(U)
        w1 = float(np.linalg.norm(aog(U, W1_)))
        # Part VI SC-3: ε=0.2730 と 0.2740 で崩壊するか
        res = []
        for eps in (0.2730, 0.2740):
            U = Hx + eps * bss(0, Mx); U /= np.linalg.norm(U)
            for _ in range(40):
                U, nf = st6(U)
            res.append(f"ε={eps:.4f}→||P||(40)={nf:.6f}")
        # Part VI SC-2b: δθ(τ=2)/ε² (ε_s2=0.01)
        Uf = Hx + 0.08 * bss(0, Mx); Uf /= np.linalg.norm(Uf)
        Us = Hx + 0.08 * bss(0, Mx) + 0.01 * bs2(1); Us /= np.linalg.norm(Us)
        for _ in range(2):
            Uf, _n = st6(Uf); Us, _n = st6(Us)
        dth = (sobs(Us, 0)[2] - sobs(Uf, 0)[2] + np.pi) % (2 * np.pi) - np.pi
        log(f"    H({name}): 真空 CHSH S_max={smax:.6f}, 相関行列の回転角={ang:+.3f}°, T[1,1]={Tm[1,1]:+.6f} | Part IV ||W1||(ε_H=0.16,τ=40)={w1:.6f}"
            f" | SC-3 {res[0]}, {res[1]} | SC-2b δθ(2)/ε²={dth / 1e-4:+.4f}")

    # [A4] 方法 A をさらに 200 歩進めたとき、直積からのずれ s1/s0 は減るか
    U = HA.copy()
    row = [f"τ=200: {m8_of(U)[1][1]:.3e}"]
    for st in range(201, 401):
        P = tri_prod_fast(U)
        U = P / np.linalg.norm(P)
        if st in (250, 300, 400):
            row.append(f"τ={st}: {m8_of(U)[1][1]:.3e}")
    log("\n  [A4] 方法 A の直積からのずれ s1（s0=1）: " + ", ".join(row))

    # ------------------------------------------------------------------
    log("\n" + "=" * 90)
    log("[B] Part VI SC-5b：崩壊相の purity=0.25 はコードの代替値 (I/4) か")
    log("=" * 90)
    from tri_loop_part6_scattering_chsh_v0 import build_site_scalar, step_tri, chsh_metrics
    P0 = build_site_scalar(0, M8A)
    for eps in [0.27, 0.28]:
        U = HA + eps * P0
        U /= np.linalg.norm(U)
        for _ in range(40):
            U, nf = step_tri(U)
        U6 = U.reshape(8, 8, 8, 8, 8, 8)
        amp = U6[1, 4:6, :, :, 2, 4:6].transpose(0, 3, 1, 2).reshape(4, 64)
        tr = float(np.trace(amp @ amp.T))
        mx = float(np.max(np.abs(amp)))
        log(f"  ε_mass={eps:.2f}: ||P||(40)={nf:.6f}, 取り出した振幅ブロックの Tr={tr:.3e}, 最大|成分|={mx:.3e}, しきい値 1e-20 未満か={tr < 1e-20}")
        if tr > 0:
            pur, se, smax, sstd, _ = chsh_metrics((amp @ amp.T) / tr)
            log(f"      代替値を使わずに計算: purity={pur:.4f}, S_E={se:.4f}, S_max={smax:.6f}")
        else:
            log("      Tr が倍精度で厳密に 0（振幅ブロックの全成分が 0）。密度行列は定義できない。")
        log(f"      全体の 0 でない成分の数={int(np.count_nonzero(U))}, 0 でない最小|成分|={float(np.min(np.abs(U[U != 0]))):.3e}")
    log("  ε_mass=0.28 の途中経過（代替値を使わず、Tr が 0 になるまで）:")
    U = HA + 0.28 * P0
    U /= np.linalg.norm(U)
    for st in range(1, 41):
        U, nf = step_tri(U)
        U6 = U.reshape(8, 8, 8, 8, 8, 8)
        amp = U6[1, 4:6, :, :, 2, 4:6].transpose(0, 3, 1, 2).reshape(4, 64)
        rho_raw = amp @ amp.T
        tr = float(np.trace(rho_raw))
        if tr > 0:
            pur, se, smax, sstd, _ = chsh_metrics(rho_raw / tr)
            if st % 2 == 0 or tr < 1e-20:
                log(f"    τ={st:2d}: ||P||={nf:.6f}, Tr={tr:.3e}, purity={pur:.4f}, S_max={smax:.6f}" + ("   ← 既存コードはここで I/4 に置き換える" if tr < 1e-20 else ""))
        else:
            log(f"    τ={st:2d}: ||P||={nf:.6f}, Tr=0（倍精度で厳密に 0）。以後は省略")
            break

    # ------------------------------------------------------------------
    log("\n" + "=" * 90)
    log("[B2] Part IV EW-3(b)：||W_1(U)|| と E_probe の τ 依存（ε_H=0.16, 0.22）")
    log("=" * 90)
    from tri_loop_part4_electroweak_parity_v0 import build_site_probe, apply_outer_gen
    T1 = np.zeros((8, 8))
    for (a, b) in [(0, 1), (2, 3)]:
        T1[4 + a, 4 + b] = -0.5
        T1[4 + b, 4 + a] = 0.5
    W1 = T1 / np.linalg.norm(T1) * np.sqrt(2.0)
    P4_4 = build_site_probe(4, M8A)
    for eps_h in [0.16, 0.22]:
        U = HA + eps_h * P4_4
        U /= np.linalg.norm(U)
        row = []
        for st in range(1, 81):
            U, nrm = step_tri(U)
            if st in (10, 20, 30, 40, 50, 60, 80):
                w = float(np.linalg.norm(apply_outer_gen(U, W1)))
                T6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
                e_pr = float(np.sum(T6[:, :, :, :, 2:4, :] ** 2))
                row.append(f"τ={st}: W1={w:.6f} E_pr={e_pr:.6f} n={nrm:.6f}")
        log(f"  ε_H={eps_h:.2f}: " + " | ".join(row))

    # ------------------------------------------------------------------
    log("\n" + "=" * 90)
    log("[C] Part VII J3-3：世代エネルギー E(O1):E(O2):E(O3) の τ 依存")
    log("=" * 90)
    from tri_loop_part7_jordan_generations_v0 import build_j3o_tensors
    J, D, J_off, _ = build_j3o_tensors(O8)
    Joff0 = J_off / np.linalg.norm(J_off)
    Pg1 = np.zeros((27, 27, 27)); Pg1[3, 3, 3] = 1.0
    Pg2 = np.zeros((27, 27, 27)); Pg2[11, 11, 11] = 1.0
    sls = [slice(3, 11), slice(11, 19), slice(19, 27)]
    for e1, e2 in [(0.010, 0.005), (0.14, 0.08), (0.18, 0.12)]:
        U = Joff0 + e1 * Pg1 + e2 * Pg2
        U /= np.linalg.norm(U)
        log(f"  (ε1, ε2) = ({e1}, {e2})")
        for st in range(1, 121):
            P = tri_prod_fast(U)
            nf = float(np.linalg.norm(P))
            U = P / nf
            if st in (5, 10, 20, 30, 40, 50, 60, 80, 120):
                eg = [float(np.sum(U[sl, :, :] ** 2)) for sl in sls]
                log(f"    τ={st:3d}: ||P||={nf:.6f}  E(O1)={eg[0]:.6e}  E(O2)={eg[1]:.6e}  E(O3)={eg[2]:.6e}  nnz={int(np.count_nonzero(U))}")

    # ------------------------------------------------------------------
    log("\n" + "=" * 90)
    log("[D] Part VIII LOCK-0：静止不動点 O8*(κ) での写像 F(U)=Norm((1-κ)U+κ Tri(U)/||Tri(U)||) のヤコビアン固有値")
    log("=" * 90)
    O8n = O8 / np.linalg.norm(O8)

    def step_k(U, kappa):
        P = tri3(U, U, U)
        nP = float(np.linalg.norm(P))
        V = (1.0 - kappa) * U + kappa * (P / nP)
        return V / float(np.linalg.norm(V))

    O_ref = None
    for kappa in [0.20, 0.50, 0.70, 0.76, 0.80]:
        U = O8n.copy()
        for _ in range(400):
            Un = step_k(U, kappa)
            diff = float(np.linalg.norm(Un - U))
            U = Un
        if O_ref is None:
            O_ref = U.copy()
        P = tri3(U, U, U)
        nP = float(np.linalg.norm(P))
        Ph = P / nP
        V = (1.0 - kappa) * U + kappa * Ph
        nV = float(np.linalg.norm(V))
        F = V / nV
        Jm = np.zeros((512, 512))
        for m in range(512):
            X = np.zeros(512); X[m] = 1.0
            X = X.reshape(8, 8, 8)
            dP = tri3(X, U, U) + tri3(U, X, U) + tri3(U, U, X)
            dPh = (dP - float(np.sum(dP * Ph)) * Ph) / nP
            dV = (1.0 - kappa) * X + kappa * dPh
            dF = (dV - float(np.sum(dV * F)) * F) / nV
            Jm[:, m] = dF.ravel()
        ev = np.linalg.eigvals(Jm)
        mag = np.sort(np.abs(ev))[::-1]
        n_unst = int(np.sum(mag > 1.0 + 1e-9))
        n_marg = int(np.sum(np.abs(mag - 1.0) <= 1e-9))
        # 値ごとにまとめる
        vals, counts = np.unique(np.round(mag, 6), return_counts=True)
        top = ", ".join(f"{v:.6f}×{c}" for v, c in sorted(zip(vals, counts), reverse=True)[:8])
        log(f"  κ={kappa:.2f}: 収束差 ||U-Uprev||={diff:.3e}, ||F(U*)-U*||={float(np.linalg.norm(F - U)):.3e}, |cos(O*, O*(κ=0.2))|={cosang(U, O_ref):.12f}")
        log(f"      |固有値|>1 の数={n_unst}, |固有値|=1 の数={n_marg}, 参考 1+0.4κ={1 + 0.4 * kappa:.6f}, 1-0.8κ={1 - 0.8 * kappa:.6f}, |1-2.4κ|={abs(1 - 2.4 * kappa):.6f}, |1-1.6κ|={abs(1 - 1.6 * kappa):.6f}")
        log(f"      |固有値| の大きい順（値×重複度）: {top}")

    # ------------------------------------------------------------------
    log("\n" + "=" * 90)
    log("[D2] Part VIII LOCK-0：8_gluon_T3 の測定成長率 μ が、摂動の大きさ ε と測定の歩数に依存するか")
    log("=" * 90)
    from tri_loop_part8_su3_confinement_v0 import build_su3_algebra, build_color_probes, casimir_op
    g2_gens, su3_T, pairs = build_su3_algebra(O8)
    probes, _, _ = build_color_probes(O8, pairs)
    Pg = probes["8_gluon_T3"]
    for kappa in [0.50, 0.70, 0.74, 0.80]:
        U = O8n.copy()
        for _ in range(400):
            U = step_k(U, kappa)
        O_star = U.copy()
        row = []
        for eps in [1e-3, 1e-5, 1e-7]:
            Uv = O_star.copy()
            Up = O_star + eps * Pg
            Up /= np.linalg.norm(Up)
            ds = []
            for _ in range(60):
                Uv = step_k(Uv, kappa)
                Up = step_k(Up, kappa)
                sgn = 1.0 if np.sum(Up * Uv) >= 0 else -1.0
                ds.append(float(np.linalg.norm(Up - sgn * np.sum(Up * Uv) * Uv)))
            mu30 = (ds[29] / ds[19]) ** 0.1 if ds[19] > 0 else float("nan")
            mu60 = (ds[59] / ds[49]) ** 0.1 if ds[49] > 0 else float("nan")
            row.append(f"ε={eps:.0e}: μ(20→30)={mu30:.5f}, μ(50→60)={mu60:.5f}, d(30)={ds[29]:.2e}, d(60)={ds[59]:.2e}")
        log(f"  κ={kappa:.2f} | " + " | ".join(row))

    # ------------------------------------------------------------------
    log("\n" + "=" * 90)
    log("[E] Part VIII QCD-2 / LOCK-3：<C2>(d) の分母の下限 1e-30 と、止める歩数")
    log("=" * 90)
    from tri_loop_part5_multishell_gravity_v0 import build_closure, build_structure_tensor
    from tri_loop_part8_su3_confinement_v0 import step_tri_K_gen, extract_shell_profiles
    from tri_loop_part8_kappa_lock_test_v0 import step_kappa_K_closure
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    b_out8 = build_closure([O8n, D0], max_dim=16)
    G_out8 = build_structure_tensor(b_out8)
    c_O8 = np.array([float(np.sum(O8n * b)) for b in b_out8]); c_O8 /= np.linalg.norm(c_O8)
    c_D0 = np.array([float(np.sum(D0 * b)) for b in b_out8]); c_D0 /= np.linalg.norm(c_D0)
    b_in8 = build_closure([O8n, Pg], max_dim=32)
    G_in8 = build_structure_tensor(b_in8)
    c_vac = np.array([float(np.sum(O8n * b)) for b in b_in8]); c_vac /= np.linalg.norm(c_vac)
    c_pr = np.array([float(np.sum(Pg * b)) for b in b_in8]); c_pr /= np.linalg.norm(c_pr)
    r_in = len(b_in8)
    C2_mat = np.zeros((r_in, r_in))
    for i in range(r_in):
        ci = casimir_op(b_in8[i], su3_T)
        for j in range(r_in):
            C2_mat[i, j] = float(np.sum(b_in8[j] * ci))

    def init_K(K, eps):
        bg = c_O8; pr = c_D0
        for _ in range(K - 1):
            bg = np.tensordot(bg, c_O8, axes=0)
            pr = np.tensordot(pr, c_D0, axes=0)
        C = np.tensordot(bg, c_vac, axes=0) + eps * np.tensordot(pr, c_pr, axes=0)
        return C / np.linalg.norm(C)

    log("  (E-1) QCD-2: K=3, 8_gluon_T3, ε=0.05, κ=1。E_loc(d) と E_C2(d) の生の値、下限なしの比")
    tE = time.time()
    C = init_K(3, 0.05)
    for st in range(1, 11):
        C, nP = step_tri_K_gen(C, G_out8, G_in8, 3)
        if st in (1, 2, 5, 10):
            Ep, C2p = extract_shell_profiles(C, b_out8, b_in8, C2_mat, 3)
            log(f"    τ={st:2d} ||P||={nP:.4e}")
            log("       E_loc(d)        = " + ", ".join(f"{x:.3e}" for x in Ep))
            log("       E_C2(d)         = " + ", ".join(f"{x:.3e}" for x in C2p))
            log("       文書の比 (下限 1e-30) = " + ", ".join(f"{x:.3e}" for x in C2p / np.maximum(Ep, 1e-30)))
            log("       下限なしの比     = " + ", ".join((f"{c/e:.3e}" if e > 0 else "E=0") for c, e in zip(C2p, Ep)))
    log(f"    (所要 {time.time() - tE:.1f}s)")

    log("  (E-2) LOCK-3: K=2, 8_gluon_T3, ε=0.05, κ=0.50。τ=30 より先")
    C = init_K(2, 0.05)
    for st in range(1, 201):
        C, nP = step_kappa_K_closure(C, G_out8, G_in8, 2, 0.50)
        if st in (20, 30, 40, 50, 60, 80, 100, 150, 200):
            Ep, C2p = extract_shell_profiles(C, b_out8, b_in8, C2_mat, 2)
            log(f"    τ={st:3d} ||Tri||={nP:.4e} | E_loc(d)=" + ", ".join(f"{x:.3e}" for x in Ep)
                + " | <C2>(d) 下限なし=" + ", ".join((f"{c/e:.3e}" if e > 0 else "E=0") for c, e in zip(C2p, Ep)))

    # ------------------------------------------------------------------
    log("\n" + "=" * 90)
    log("[F] Part V MS-4：強結合相 (ε=0.16) の Δφ(d) を作っている E_bg(d) の生の値")
    log("=" * 90)
    from tri_loop_part5_multishell_gravity_v0 import step_tri_K, extract_shell_bg_profile
    Mp = np.zeros((8, 8, 8))
    for a in [4, 5]:
        for b in [2, 3]:
            for c in [4, 5]:
                Mp[a, b, c] = M8A[a, b - 2, c]
    b_out5 = build_closure([O8, D0], max_dim=16)
    b_in5 = build_closure([M8A, Mp], max_dim=16)
    G_out5 = build_structure_tensor(b_out5)
    G_in5 = build_structure_tensor(b_in5)
    cO = np.array([float(np.sum(O8 * b)) for b in b_out5]); cO /= np.linalg.norm(cO)
    cD = np.array([float(np.sum(D0 * b)) for b in b_out5]); cD /= np.linalg.norm(cD)
    cM = np.array([float(np.sum(M8A * b)) for b in b_in5]); cM /= np.linalg.norm(cM)
    cP = np.array([float(np.sum(Mp * b)) for b in b_in5]); cP /= np.linalg.norm(cP)
    log(f"  閉包次元: 外側 {len(b_out5)}D, 内側 {len(b_in5)}D")
    v1 = np.array([b[1, 0, 1] for b in b_out5])
    log(f"  δ_000 の係数ベクトルを遠方サイト (1,0,1) に読むと（厳密には 0）: v1·c_D0 = {float(np.dot(v1, cD)):.3e}")
    for K in [2, 3]:
        bg = cO; pr = cD
        for _ in range(K - 1):
            bg = np.tensordot(bg, cO, axes=0)
            pr = np.tensordot(pr, cD, axes=0)
        C = np.tensordot(bg, cM, axes=0) + 0.16 * np.tensordot(pr, cP, axes=0)
        C /= np.linalg.norm(C)
        for st in range(1, 81):
            C, nP = step_tri_K(C, G_out5, G_in5, K)
            if st in (10, 20, 30, 40, 60, 80):
                Ed, thd = extract_shell_bg_profile(C, b_out5, b_in5, K)
                absC = np.sort(np.abs(C).ravel())[::-1]
                dphi = [0.5 * math.log(Ed[d] / Ed[K]) if (Ed[d] > 0 and Ed[K] > 0) else float("nan") for d in range(K + 1)]
                log(f"    K={K} τ={st:2d} ||P||={nP:.6f} | E_bg(d)=" + ", ".join(f"{x:.3e}" for x in Ed)
                    + " | Δφ(d)=" + ", ".join(f"{x:+.3f}" for x in dphi)
                    + f" | 係数 |C| 上位 3: {absC[0]:.3e}, {absC[1]:.3e}, {absC[2]:.3e}")

    log(f"\nDone in {time.time() - t0:.1f}s.")
    with open(os.path.join(HERE, "03_check_Part4to8_claude_v0.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
