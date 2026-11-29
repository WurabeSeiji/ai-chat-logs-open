#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part IX 第 2 段階：64D 密配列（O_8^ext ⊗ O_8^int, SITE 局所ファイバーロック）における
鋭い m/n ロック窓（アーノルドの舌）の狙い撃ち長時間検証（τ = 600〜1,000、乱数なし）。

第 1 段階（10D 厳密閉包）で発見した鋭いロック窓：
  - p = 24 窓: κ ∈ [0.6220, 0.6250] (代表点 κ = 0.6240, 0.6250)
  - p = 25 窓: κ ∈ [0.6370, 0.6415] (窓外 0.6340 → 窓内 0.6395 → 窓外 0.6440 の断面検証)
  - p = 2 転移窓: κ ∈ [0.7600, 0.7700] (代表点 κ = 0.7605)
  - 準周期帯: κ = 0.8000

検証項目：
  [64D-1] 非局在ゲージ波 H_64 + 0.05*(O_8 ⊗ 8_gluon_T3) の SITE ロック 64D 密配列検証 (τ = 800)
          （10D 閉包の p=24, p=25 窓がフル 64D SITE ロック系で機械精度で再現されるか）
  [64D-2] 局在グルーオン励起 H_64 + 0.05*(δ_000 ⊗ 8_gluon_T3) の SITE ロック 64D 長時間走行 (τ = 800)
          （空間局在・サイト結合が入った実 64D 系での鋭い m/n 窓・周期ロック・有効ゲージ比の検証）
  [64D-3] 結晶化流 H_64 + 1e-4*seed の SITE ロック長時間走行 (τ = 800, κ = 0.6250, 0.6395, 0.7605, 0.8000)
          （臨界減速後の最終アトラクタ周期・有効 sin^2 θ_W・α_3:α_2:α_1 の確定）
"""
import os
import time
from fractions import Fraction
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d
from tri_loop_part8_su3_confinement_v0 import build_su3_algebra, build_color_probes
from tri_loop_part8_kappa_lock_test_v0 import norm_site_64, step_kappa_64, total_c2_64
from tri_loop_part9_rg_running_v0 import build_sm12_64, measure_gauge_stiffness_64
from tri_loop_part9_lock_window_sweep_v0 import detect_period_and_freq


def run_64d_case(U0, kappa, n_steps, sm, su3_T, mode="site"):
    U = U0.copy()
    rec_nP = np.zeros(256, dtype=np.float64)
    rec_u0 = np.zeros(256, dtype=np.float64)
    rec_start = n_steps - 256
    nP = 0.0
    for st in range(n_steps):
        U, nP = step_kappa_64(U, kappa, mode=mode)
        if st >= rec_start:
            idx = st - rec_start
            rec_nP[idx] = nP
            rec_u0[idx] = U[0, 0, 0]
    p, freq, fstr, amp = detect_period_and_freq(rec_nP, max_p=64, tol=1e-5)
    # 振幅が非常に小さい場合や符号反転がある場合は u0 側でも周期確認
    p_u, freq_u, fstr_u, amp_u = detect_period_and_freq(rec_u0, max_p=64, tol=1e-5)
    m = measure_gauge_stiffness_64(U, sm)
    c2 = total_c2_64(U, su3_T)
    a3 = 1.0 / max(m["tr3"], 1e-12)
    a2 = 1.0 / max(m["tr2"], 1e-12)
    a1 = 1.0 / max(m["tr1_mix"], 1e-12)
    sw2 = (3.0 * a1) / (3.0 * a1 + 5.0 * a2)
    aem_as = (a2 * sw2) / a3
    return {
        "p_nP": p, "f_nP": fstr, "amp_nP": amp,
        "p_u0": p_u, "f_u0": fstr_u, "amp_u0": amp_u,
        "nP_mean": float(np.mean(rec_nP)),
        "c2": c2, "sw2": sw2, "aem_as": aem_as,
        "r31": a3 / a1, "r21": a2 / a1,
        "rec_nP": rec_nP, "rec_u0": rec_u0,
    }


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
    H64 = tensor_prod_3d(O8n, O8n)
    _, su3_T, pairs = build_su3_algebra(O8)
    probes, _, _ = build_color_probes(O8, pairs)
    sm = build_sm12_64(O8)
    P_glu = probes["8_gluon_T3"]

    log("=" * 96)
    log("Part IX 第 2 段階：フル 64D 密配列（SITE ロック）での鋭い m/n ロック窓・長時間検証 (τ = 800)")
    log("=" * 96)

    # ==================================================================
    # [64D-1] 非局在ゲージ波 H_64 + 0.05*(O_8 ⊗ 8_gluon_T3) の SITE ロック 64D 断面検証
    # ==================================================================
    log("\n" + "-" * 96)
    log("[64D-1] 非局在ゲージ波 H_64 + 0.05*(O_8 ⊗ 8_gluon_T3) [SITE ロック, τ = 800]：p=25 窓の断面＆主要窓")
    log("-" * 96)
    U_deloc = norm_site_64(H64 + 0.05 * tensor_prod_3d(O8n, P_glu))
    log(f"  {'κ':>7s} | {'分類':<12s} | {'周期p(nP/u0)':<12s} | {'m/n(nP)':<8s} | {'平均 ||Tri||':>11s} | {'<C2>':>8s} | {'sin2θW':>7s} | {'α3:α2:α1':<15s}")
    saved_series = {}
    for kappa, tag in [
        (0.6240, "p=24 窓内"),
        (0.6340, "p=25 窓外左"),
        (0.6395, "p=25 窓内"),
        (0.6440, "p=25 窓外右"),
        (0.7605, "p=2 転移窓"),
    ]:
        res = run_64d_case(U_deloc, kappa, 800, sm, su3_T, mode="site")
        ps = f"{res['p_nP'] if res['p_nP']>0 else 'q'}/{res['p_u0'] if res['p_u0']>0 else 'q'}"
        rstr = f"{res['r31']:.2f}:{res['r21']:.2f}:1.00"
        log(f"  {kappa:7.4f} | {tag:<12s} | {ps:<12s} | {res['f_nP']:<8s} | {res['nP_mean']:11.5e} | {res['c2']:8.4f} | {res['sw2']:7.4f} | {rstr:<15s}")
        saved_series[f"deloc_{int(round(kappa*10000))}"] = res["rec_nP"]

    # ==================================================================
    # [64D-2] 局在グルーオン励起 H_64 + 0.05*(δ_000 ⊗ 8_gluon_T3) の SITE ロック 64D 長時間走行
    # ==================================================================
    log("\n" + "-" * 96)
    log("[64D-2] 局在グルーオン励起 H_64 + 0.05*(δ_000 ⊗ 8_gluon_T3) [SITE ロック, τ = 800]")
    log("-" * 96)
    U_loc = norm_site_64(H64 + 0.05 * tensor_prod_3d(D0, P_glu))
    log(f"  {'κ':>7s} | {'分類':<12s} | {'周期p(nP/u0)':<12s} | {'m/n(nP)':<8s} | {'平均 ||Tri||':>11s} | {'<C2>':>8s} | {'sin2θW':>7s} | {'α3:α2:α1':<15s}")
    for kappa, tag in [
        (0.6240, "p=24 候補"),
        (0.6395, "p=25 候補"),
        (0.7605, "p=2 候補"),
        (0.8000, "準周期候補"),
    ]:
        res = run_64d_case(U_loc, kappa, 800, sm, su3_T, mode="site")
        ps = f"{res['p_nP'] if res['p_nP']>0 else 'q'}/{res['p_u0'] if res['p_u0']>0 else 'q'}"
        rstr = f"{res['r31']:.2f}:{res['r21']:.2f}:1.00"
        log(f"  {kappa:7.4f} | {tag:<12s} | {ps:<12s} | {res['f_nP']:<8s} | {res['nP_mean']:11.5e} | {res['c2']:8.4f} | {res['sw2']:7.4f} | {rstr:<15s}")
        saved_series[f"loc_{int(round(kappa*10000))}"] = res["rec_nP"]

    # ==================================================================
    # [64D-3] 結晶化流 H_64 + 1e-4*seed の SITE ロック長時間走行 (τ = 800)
    # ==================================================================
    log("\n" + "-" * 96)
    log("[64D-3] 結晶化流 H_64 + 1e-4*seed [SITE ロック, τ = 800] の長時間アトラクタ・有効結合比")
    log("-" * 96)
    U_cryst = H64.copy(); U_cryst[0, 1, 0] += 1e-4; U_cryst = norm_site_64(U_cryst)
    log(f"  {'κ':>7s} | {'周期p(nP/u0)':<12s} | {'m/n(nP)':<8s} | {'平均 ||Tri||':>11s} | {'<C2>':>8s} | {'sin2θW':>7s} | {'αem/αs':>7s} | {'α3:α2:α1':<15s}")
    for kappa in [0.6250, 0.6395, 0.7605, 0.8000]:
        res = run_64d_case(U_cryst, kappa, 800, sm, su3_T, mode="site")
        ps = f"{res['p_nP'] if res['p_nP']>0 else 'q'}/{res['p_u0'] if res['p_u0']>0 else 'q'}"
        rstr = f"{res['r31']:.2f}:{res['r21']:.2f}:1.00"
        log(f"  {kappa:7.4f} | {ps:<12s} | {res['f_nP']:<8s} | {res['nP_mean']:11.5e} | {res['c2']:8.4f} | {res['sw2']:7.4f} | {res['aem_as']:7.4f} | {rstr:<15s}")
        saved_series[f"cryst_{int(round(kappa*10000))}"] = res["rec_nP"]

    np.savez("results/tri_loop_part9_64d_lock_verify_v0.npz", **saved_series)
    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part9_64d_lock_verify_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
