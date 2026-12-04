#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 04（Part IX〜XI、速報 A・B・C）のための、丸めを変えた軽い再走行（Claude Code、2026-12-04）。

やること：既存スクリプトの関数をそのまま読み込み、Tri の計算だけを
    Tri_alt(T) = Tri(T * s) / s**3,   s = 1 + 2**-50
に差し替えて同じ反復を回す。Tri は 3 次斉次なので、厳密な計算では Tri_alt = Tri であり、
違うのは丸めの入り方だけである。元の走行（orig）と差し替えた走行（alt）を比べる。

既存のファイルは変更しない。既存スクリプトの run()/main() は呼ばない（results/ を上書きしないため）。
出力は標準出力のみ。実行：
    /usr/bin/python3 -B 04_rounding_recheck_claude_v0.py [A] [B] [C] [D] [E] [F]
"""
import sys
import time
import math

sys.dont_write_bytecode = True
SRC = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"
sys.path.insert(0, SRC)

import numpy as np

S = 1.0 + 2.0 ** -50
S3 = S ** 3


def make_alt(f):
    def g(T):
        return f(T * S) / S3
    return g


def section(t):
    print("\n" + "=" * 100)
    print(t)
    print("=" * 100, flush=True)


# ---------------------------------------------------------------------------------------------
def part_A():
    section("[A] Part IX SWEEP-2/3：10D 閉包の κ 掃引（601 点 × 2000 歩）。orig と alt の周期ラベルの比較")
    from bm_product_algebra_tables_v0 import make_mult_table
    from tri_loop_part5_multishell_gravity_v0 import build_closure, build_structure_tensor
    from tri_loop_part8_su3_confinement_v0 import build_su3_algebra, build_color_probes
    from tri_loop_part9_rg_running_v0 import build_sm12_64
    from tri_loop_part9_lock_window_sweep_v0 import run_batch_closure, detect_period_and_freq

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    _, su3_T, pairs = build_su3_algebra(O8)
    probes, _, _ = build_color_probes(O8, pairs)
    sm = build_sm12_64(O8)
    P_su2 = np.zeros((8, 8, 8)); P_su2[:, 0, :] = sm["su2_real"][0]; P_su2 /= np.linalg.norm(P_su2)
    kappas = np.round(np.linspace(0.6000, 0.9000, 601), 6)

    for tag, P_in in [("SWEEP-2 8_gluon_T3", probes["8_gluon_T3"]), ("SWEEP-3 SU(2)_L", P_su2)]:
        b_in = build_closure([O8n, P_in], max_dim=20)
        G_in = build_structure_tensor(b_in)
        c_vac = np.array([float(np.sum(O8n * b)) for b in b_in]); c_vac /= np.linalg.norm(c_vac)
        c_pr = np.array([float(np.sum(P_in * b)) for b in b_in]); c_pr /= np.linalg.norm(c_pr)
        res = {}
        for name, G in [("orig", G_in), ("alt", G_in * S)]:
            # G を一様に s 倍すると P が一様に s 倍になり、直後の P/||P|| で厳密には消える
            C_end, rec_nP, rec_c0 = run_batch_closure(G, c_vac, c_pr, kappas, eps=0.05, n_steps=2000, record_last=512)
            per = [detect_period_and_freq(rec_c0[i])[0] for i in range(len(kappas))]
            res[name] = (np.array(per), C_end, rec_c0)
        po, pa = res["orig"][0], res["alt"][0]
        dC = np.linalg.norm(np.abs(res["orig"][1]) - np.abs(res["alt"][1]), axis=1)
        print(f"\n[{tag}] 閉包次元 {len(b_in)}")
        print(f"  orig：p=1 {np.sum(po==1)} 点、p=2 {np.sum(po==2)} 点、p>=3 {np.sum(po>=3)} 点、非周期 {np.sum(po==0)} 点")
        print(f"  alt ：p=1 {np.sum(pa==1)} 点、p=2 {np.sum(pa==2)} 点、p>=3 {np.sum(pa>=3)} 点、非周期 {np.sum(pa==0)} 点")
        print(f"  周期ラベルが変わった κ 点：{int(np.sum(po != pa))} / {len(kappas)}")
        print(f"  最終状態 |C| の差が 1e-6 を超えた κ 点：{int(np.sum(dC > 1e-6))} / {len(kappas)}（最大 {dC.max():.3e}）")
        # 文書の表 2 に載っている窓ごとの比較
        for lo, hi, plabel in [(0.6030, 0.6045, 23), (0.6220, 0.6250, 24), (0.6315, 0.6320, 49), (0.6370, 0.6415, 25),
                               (0.6450, 0.6465, 51), (0.6490, 0.6555, 26), (0.7600, 0.7700, 2)]:
            m = (kappas >= lo - 1e-9) & (kappas <= hi + 1e-9)
            print(f"    窓 [{lo:.4f}, {hi:.4f}]（文書 p={plabel}）：orig {po[m].tolist()}")
            print(f"    {'':38s}alt  {pa[m].tolist()}  | 窓内の |C| 差の最大 {dC[m].max():.2e}")
        ch = np.where(po != pa)[0]
        if len(ch):
            print("  変わった点（κ：orig→alt）：" + ", ".join(f"{kappas[i]:.4f}:{po[i]}→{pa[i]}" for i in ch[:60]))


# ---------------------------------------------------------------------------------------------
def part_B():
    section("[B] Part IX 64D（SITE ロック、800 歩）。orig と alt の比較")
    from bm_product_algebra_tables_v0 import make_mult_table
    from tri_loop_large_crystal_v0 import tensor_prod_3d, tri_prod_fast
    from tri_loop_part8_su3_confinement_v0 import build_su3_algebra, build_color_probes
    import tri_loop_part8_kappa_lock_test_v0 as p8
    from tri_loop_part9_rg_running_v0 import build_sm12_64
    from tri_loop_part9_64d_lock_verify_v0 import run_64d_case

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    H64 = tensor_prod_3d(O8n, O8n)
    _, su3_T, pairs = build_su3_algebra(O8)
    probes, _, _ = build_color_probes(O8, pairs)
    sm = build_sm12_64(O8)
    U_deloc = p8.norm_site_64(H64 + 0.05 * tensor_prod_3d(O8n, probes["8_gluon_T3"]))
    U_cryst = H64.copy(); U_cryst[0, 1, 0] += 1e-4; U_cryst = p8.norm_site_64(U_cryst)
    orig_tri = p8.tri_prod_fast
    cases = [("64D-1 非局在 κ=0.6395", U_deloc, 0.6395), ("64D-1 非局在 κ=0.6340", U_deloc, 0.6340),
             ("64D-3 結晶化流 κ=0.6395", U_cryst, 0.6395)]
    for tag, U0, kappa in cases:
        for name, f in [("orig", orig_tri), ("alt", make_alt(orig_tri))]:
            p8.tri_prod_fast = f
            t = time.time()
            r = run_64d_case(U0, kappa, 800, sm, su3_T, mode="site")
            print(f"  {tag:<26s} {name:<4s}: 周期(nP/u0)={r['p_nP']}/{r['p_u0']}  平均||Tri||={r['nP_mean']:.6e}  <C2>={r['c2']:.4f}  "
                  f"sin2θW={r['sw2']:.4f}  α3:α2:α1={r['r31']:.2f}:{r['r21']:.2f}:1  ({time.time()-t:.0f}s)", flush=True)
    p8.tri_prod_fast = orig_tri


# ---------------------------------------------------------------------------------------------
def part_C():
    section("[C] Part X：GEN-0（種なし J_off）、COEX（25 点 × 60 歩）、GEN-3 の転移端付近")
    from bm_product_algebra_tables_v0 import make_mult_table
    from tri_loop_part7_jordan_generations_v0 import build_j3o_tensors
    import tri_loop_part10_ckm_cp_generations_v0 as ck
    import tri_loop_part10_kappa2_coexistence_v0 as k2
    from tri_loop_part9_lock_window_sweep_v0 import detect_period_and_freq

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    _, _, J_off, _ = build_j3o_tensors(O8)
    Joff0 = J_off / np.linalg.norm(J_off)
    J7 = O8[7, :, :].T.copy()
    orig_ck, orig_k2 = ck.tri_prod_fast, k2.tri_prod_fast

    print("\n(i) GEN-0：種を置かない J_off を step_kappa_27 で 200 歩。J_off からの向きのずれ sqrt(1-cos^2)")
    P = orig_ck(Joff0)
    lam = float(np.sum(P * Joff0))
    print(f"    Tri(J_off) = λ J_off：λ = {lam:.12f}（-1/64 = {-1/64:.12f}）、残差 {np.linalg.norm(P - lam*Joff0):.2e}")
    for kappa in [0.10, 0.25, 0.40, 0.60, 0.75]:
        for name, f in [("orig", orig_ck), ("alt", make_alt(orig_ck))]:
            ck.tri_prod_fast = f
            U = Joff0.copy()
            first = {}
            nP = 0.0
            for st in range(1, 201):
                U, nP = ck.step_kappa_27(U, kappa)
                ov = abs(float(np.sum(U * Joff0)))
                d = math.sqrt(max(0.0, 1.0 - ov * ov))
                for thr in (1e-12, 1e-6, 1e-1):
                    if thr not in first and d > thr:
                        first[thr] = st
            nz = int(np.sum(np.abs(U) > 1e-12))
            print(f"    κ={kappa:.2f} {name:<4s}: 最終 ||Tri||={nP:.6f}、最終のずれ={d:.3e}、ずれが初めて超えた歩 "
                  f"1e-12:{first.get(1e-12)} 1e-6:{first.get(1e-6)} 0.1:{first.get(1e-1)}、|成分|>1e-12 の個数={nz}")
    ck.tri_prod_fast = orig_ck

    print("\n(ii) COEX：ε=0.12、60 歩、κ 25 点。orig と alt の読出しの差")
    Pu = k2.build_yukawa_pert(4, 5, 1, 2, (1.0, 0.35, 0.12), 0.30)
    Pd = k2.build_yukawa_pert(6, 7, 3, 5, (1.0, 0.40, 0.15), 0.30)
    Uu0 = Joff0 + 0.12 * Pu; Uu0 /= np.linalg.norm(Uu0)
    Ud0 = Joff0 + 0.12 * Pd; Ud0 /= np.linalg.norm(Ud0)
    kappas = np.round(np.linspace(0.35, 0.95, 25), 4)
    out = {}
    for name, f in [("orig", orig_k2), ("alt", make_alt(orig_k2))]:
        k2.tri_prod_fast = f
        rows = []
        for k in kappas:
            Uu, Ud = Uu0.copy(), Ud0.copy()
            for _ in range(60):
                Uu, _ = k2.step_kappa_joff(Uu, float(k))
                Ud, _ = k2.step_kappa_joff(Ud, float(k))
            eu, ed, _, _, jcp, (t12, t23, t13) = ck.compute_ckm_and_jarlskog(
                ck.extract_3x3_complex_mass_matrix(Uu, J7), ck.extract_3x3_complex_mass_matrix(Ud, J7))
            rows.append((t12, t23, t13, abs(jcp), eu[2] / max(eu[0], 1e-12), np.linalg.norm(Uu), Uu.copy()))
        out[name] = rows
    k2.tri_prod_fast = orig_k2
    print(f"    {'κ':>6s} | {'θ12 orig':>9s} {'alt':>9s} | {'θ23 orig':>9s} {'alt':>9s} | {'|J| orig':>10s} {'alt':>10s} | {'m3/m1 orig':>11s} {'alt':>11s} | 状態の差")
    for i, k in enumerate(kappas):
        a, b = out["orig"][i], out["alt"][i]
        dU = np.linalg.norm(a[6] - b[6])
        print(f"    {k:6.3f} | {a[0]:9.3f} {b[0]:9.3f} | {a[1]:9.3f} {b[1]:9.3f} | {a[3]:10.3e} {b[3]:10.3e} | {a[4]:11.2f} {b[4]:11.2f} | {dU:.2e}")

    print("\n(iii) GEN-3 の転移端付近：ε=0.04、400 歩、κ=0.600〜0.660（刻み 0.0025）。最終 ||Tri|| と周期")
    U_base = Joff0 + 0.04 * Pu; U_base /= np.linalg.norm(U_base)
    ks = np.round(np.arange(0.6000, 0.6601, 0.0025), 4)
    res = {}
    for name, f in [("orig", orig_k2), ("alt", make_alt(orig_k2))]:
        k2.tri_prod_fast = f
        rows = []
        for k in ks:
            U = U_base.copy()
            rec = np.zeros(128)
            for st in range(400):
                U, nP = k2.step_kappa_joff(U, float(k))
                if st >= 272:
                    rec[st - 272] = nP
            p = detect_period_and_freq(rec, max_p=32, tol=1e-5)[0]
            rows.append((p, float(np.mean(rec)), U.copy()))
        res[name] = rows
    k2.tri_prod_fast = orig_k2
    print(f"    {'κ':>7s} | orig 周期 平均||Tri|| | alt 周期 平均||Tri|| | 状態の差")
    for i, k in enumerate(ks):
        a, b = res["orig"][i], res["alt"][i]
        print(f"    {k:7.4f} | {a[0]:4d} {a[1]:12.6f} | {b[0]:4d} {b[1]:12.6f} | {np.linalg.norm(a[2]-b[2]):.2e}")


# ---------------------------------------------------------------------------------------------
def part_D():
    section("[D] Part XI：5 次元閉包の写像（4000 歩）。TRIPLE-2 と LEP-1（initA）の orig / alt 比較")
    import tri_loop_part11_e8_triple_intersection_v0 as tr
    import tri_loop_part11_g2f4_lepton_window_audit_v0 as lp

    w0_base = np.array([1.01, 0.99, 1.02, 0.98, 1.00]); w0_base /= tr.norm_w(w0_base)
    ks = np.round(np.arange(0.6200, 0.6551, 0.0005), 4)
    res = {}
    for name, tri in [("orig", tr.tri5), ("alt", make_alt(tr.tri5))]:
        rows = []
        for k in ks:
            w = w0_base.copy()
            for _ in range(4000):
                tw = tri(w); nt = tr.norm_w(tw)
                w = (1.0 - k) * w + k * (tw / nt)
                w /= tr.norm_w(w)
            dom = "E6" if abs(w[0]) >= abs(w[2]) else "SU3g"
            nt_u = tr.norm_w(tr.tri5(w))
            wl = tr.sector_norm(w0_base.copy())
            for _ in range(4000):
                tw = tri(wl); nt = tr.norm_w(tw)
                wl = tr.sector_norm((1.0 - k) * wl + k * (tw / nt))
            dev = tr.norm_w(np.abs(wl) - tr.w_star) if hasattr(tr, "w_star") else tr.norm_w(np.abs(wl) - np.ones(5) / math.sqrt(7440.0))
            rows.append((dom, nt_u, dev))
        res[name] = rows
    nd = sum(1 for a, b in zip(res["orig"], res["alt"]) if a[0] != b[0])
    print(f"  TRIPLE-2：ロックなしの優勢セクターが変わった κ 点 {nd} / {len(ks)}")
    for name in ("orig", "alt"):
        r = res[name]
        jumps = [f"({ks[i-1]:.4f},{ks[i]:.4f}] {r[i-1][0]}→{r[i][0]}" for i in range(1, len(ks)) if r[i][0] != r[i-1][0]]
        rest = [f"({ks[i-1]:.4f},{ks[i]:.4f}]" for i in range(1, len(ks)) if r[i-1][2] >= 1e-4 and r[i][2] < 1e-4]
        print(f"    {name}: 優勢の切り替わり {jumps} ／ SECTOR-LOCK の復元端 {rest}")
    print("    ロックなし ||Tri|| の相対差の最大：%.2e" % max(abs(a[1] - b[1]) / abs(a[1]) for a, b in zip(res["orig"], res["alt"])))

    w0 = np.array([1.01, 0.99, 1.02, 0.98, 1.00])
    ks2 = np.round(np.arange(0.4600, 0.5101, 0.0005), 4)
    pers = {}
    orig_gf = lp.tri_gf
    for name, tri in [("orig", orig_gf), ("alt", make_alt(orig_gf))]:
        lp.tri_gf = tri
        pers[name] = [lp.run_point(k, w0) for k in ks2]
    lp.tri_gf = orig_gf
    po = np.array([r[0] for r in pers["orig"]]); pa = np.array([r[0] for r in pers["alt"]])
    print(f"\n  LEP-1（initA）：周期ラベルが変わった κ 点 {int(np.sum(po != pa))} / {len(ks2)}")
    for name, p in (("orig", po), ("alt", pa)):
        non2 = ks2[p != 2]
        print(f"    {name}: p=2 でない点 {len(non2)} 個、範囲 [{non2.min():.4f}, {non2.max():.4f}]、"
              f"κ=0.4800 の周期 {p[np.argmin(abs(ks2-0.48))]}、κ=0.4890 の周期 {p[np.argmin(abs(ks2-0.489))]}")
    ch = np.where(po != pa)[0]
    print("    変わった点（κ：orig→alt、0 は非周期）：" + ", ".join(f"{ks2[i]:.4f}:{po[i]}→{pa[i]}" for i in ch))
    # p=2 か p=2 でないか、だけで比べる
    print(f"    「p=2 か否か」が変わった κ 点：{int(np.sum((po == 2) != (pa == 2)))} / {len(ks2)}")


# ---------------------------------------------------------------------------------------------
def part_E():
    section("[E] 速報 B：O8 の 1 マス欠陥が不安定方向（乗数 25/9、28 重）に成分を持つか")
    from cmp_ops_common_v0 import cd_table, op_tri
    from cmp_ops_steps123_v0 import step_jacobian
    O8 = cd_table(8)
    U0 = O8 / np.linalg.norm(O8)
    J1, U1 = step_jacobian(op_tri, U0)
    J2, U2 = step_jacobian(op_tri, U1)
    s = float(np.sign(np.vdot(U2, U0)))
    u = U0.ravel()
    Pt = np.eye(u.size) - np.outer(u, u)
    M = Pt @ (s * (J2 @ J1)) @ Pt
    ev, V = np.linalg.eig(M)
    idx = np.where(np.abs(ev.real - 25.0 / 9.0) < 1e-6)[0]
    print(f"  2 歩写像の乗数 25/9 の個数：{len(idx)}（文書：28）")
    Vinv = np.linalg.inv(V)
    Pu = (V[:, idx] @ Vinv[idx, :]).real      # 不安定固有空間へのスペクトル射影
    amp = np.linalg.norm(Pu @ Pt, axis=0)      # 各マスの単位欠陥 e_pos の不安定成分の大きさ
    print(f"  512 マスの単位欠陥の不安定成分：最小 {amp.min():.4e}、最大 {amp.max():.4e}")
    print(f"  不安定成分が 1e-8 未満のマス：{int(np.sum(amp < 1e-8))} 個 ／ 値の種類（丸め 6 桁）：{sorted(set(np.round(amp, 6).tolist()))}")
    nzmask = (np.abs(O8.ravel()) > 0.5)
    print(f"  O8 の 0 でないマス（64 個）での最小 {amp[nzmask].min():.4e}、0 のマス（448 個）での最小 {amp[~nzmask].min():.4e}")

    # 別の作り方（固有ベクトル行列の逆を使わない）：左右の零空間を SVD で取り、射影を作る
    lam = 25.0 / 9.0
    A = M - lam * np.eye(M.shape[0])
    Uu, sv, Vt = np.linalg.svd(A)
    k = int(np.sum(sv < 1e-8))
    Vr = Vt[-k:].T            # 右零空間（固有ベクトル）
    Wl = Uu[:, -k:]           # 左零空間
    G = Wl.T @ Vr
    Pu2 = Vr @ np.linalg.solve(G, Wl.T)
    amp2 = np.linalg.norm(Pu2 @ Pt, axis=0)
    print(f"  [SVD による射影] 零空間の次元 {k}、cond(W^T V) = {np.linalg.cond(G):.2e}")
    print(f"    0 でないマス（64 個）：最小 {amp2[nzmask].min():.4e}、最大 {amp2[nzmask].max():.4e}")
    print(f"    0 のマス（448 個）   ：最小 {amp2[~nzmask].min():.4e}、最大 {amp2[~nzmask].max():.4e}")

    # 直接の確認：欠陥を入れた反復で、結晶から離れる歩（距離 > 1e-3）が orig と alt で同じか
    print("  [直接の確認] +1e-4 の欠陥を入れて 150 歩。結晶（U0 または U1）からの距離が初めて 1e-3 を超える歩と、最終状態")
    from cmp_ops_common_v0 import proj_dist
    alt = make_alt(op_tri)
    for pos in [(0, 0, 0), (1, 1, 0), (3, 5, 6), (0, 1, 0), (2, 2, 2), (1, 2, 4)]:
        outs = []
        for name, op in [("orig", op_tri), ("alt", alt)]:
            U = U0.copy(); U[pos] += 1e-4; U /= np.linalg.norm(U)
            first = None
            for st in range(1, 151):
                P = op(U); U = P / np.linalg.norm(P)
                d = min(proj_dist(U, U0), proj_dist(U, U1))
                if first is None and d > 1e-3:
                    first = st
            outs.append((first, d, int(np.sum(np.abs(U) > 1e-12)), U.copy()))
        print(f"      最終の結晶からの距離：orig {outs[0][1]:.3e} / alt {outs[1][1]:.3e}")
        dd = proj_dist(outs[0][3], outs[1][3])
        print(f"    マス {pos}（O8 の値 {O8[pos]:+.0f}）：離れる歩 orig {outs[0][0]} / alt {outs[1][0]}、最終の 0 でない成分 "
              f"orig {outs[0][2]} / alt {outs[1][2]}、orig と alt の最終状態の向きの差 {dd:.3e}")


    # 全 512 マス：150 歩後の結晶からの距離の分布（元スクリプトの判定は「1e-6 未満なら結晶へ戻った」）
    dist = np.zeros(512)
    for n, pos in enumerate(np.ndindex(O8.shape)):
        U = U0.copy(); U[pos] += 1e-4; U /= np.linalg.norm(U)
        for _ in range(150):
            P = op_tri(U); U = P / np.linalg.norm(P)
        dist[n] = min(proj_dist(U, U0), proj_dist(U, U1))
    print("  [全 512 マス、orig、150 歩後の結晶からの距離]")
    print(f"    0 でないマス（64 個）：最小 {dist[nzmask].min():.3e}、最大 {dist[nzmask].max():.3e}")
    print(f"    0 のマス（448 個）   ：最小 {dist[~nzmask].min():.3e}、最大 {dist[~nzmask].max():.3e}")
    for thr in (1e-6, 1e-3, 1e-1):
        print(f"    距離 > {thr:g} のマス：{int(np.sum(dist > thr))} / 512")


# ---------------------------------------------------------------------------------------------
def part_F():
    section("[F] 速報 C §4：フルテンソル直接反復（8^3, 24^3, 45^3）。orig と alt のログ比較")
    import tri_loop_part12_su5_sm_nonlinear_v0 as c3
    simple, A, R, coords, pos_idx, clean = c3.build_e8_compact_structure_constants()
    F_e8 = np.zeros((248, 248, 248))
    for (a, b, c), v in clean.items():
        F_e8[a, b, c] = v
    nbrs = {i: [j for j in range(8) if j != i and abs(A[i, j]) > 0.5] for i in range(8)}
    branch = [i for i in range(8) if len(nbrs[i]) == 3][0]
    legs = []
    for start in nbrs[branch]:
        path = [start]; prev, cur = branch, start
        while True:
            nxts = [j for j in nbrs[cur] if j != prev]
            if not nxts:
                break
            prev, cur = cur, nxts[0]; path.append(cur)
        legs.append(path)
    legs.sort(key=len)
    leg1, leg2, leg4 = legs
    cases = [("SU(3) -> SU(2) x U(1)", leg4[-2:], leg4[-2]),
             ("SU(5) -> SU(3) x SU(2) x U(1)", leg4, leg4[2]),
             ("SO(10) -> SU(5) x U(1)", [branch, leg1[0], leg2[0], leg4[0], leg4[1]], leg1[0])]
    orig = c3.tri_full
    logs = {}
    for name, f in [("orig", orig), ("alt", make_alt(orig))]:
        c3.tri_full = f
        lines = []
        for title, parent, drop in cases:
            c3.run_full_levi_nonlinear(title, F_e8, R, coords, pos_idx, parent, drop, lines.append)
        logs[name] = [l for l in lines if l.strip().startswith("[+s]") or l.strip().startswith("[-s]") or l.startswith("[")]
    c3.tri_full = orig
    for lo, la in zip(logs["orig"], logs["alt"]):
        if lo.startswith("["):
            print(lo)
        else:
            print("  orig" + lo[:230])
            print("  alt " + la[:230])
            print("       -> " + ("同じ" if lo == la else "違う"))


if __name__ == "__main__":
    which = sys.argv[1:] or ["A", "C", "D", "E", "F", "B"]
    t0 = time.time()
    print(f"s = 1 + 2**-50 = {S!r}。Tri_alt(T) = Tri(T*s)/s**3（厳密には Tri と同じ。丸めだけが違う）")
    for w in which:
        {"A": part_A, "B": part_B, "C": part_C, "D": part_D, "E": part_E, "F": part_F}[w]()
        print(f"  [経過 {time.time()-t0:.0f}s]", flush=True)
