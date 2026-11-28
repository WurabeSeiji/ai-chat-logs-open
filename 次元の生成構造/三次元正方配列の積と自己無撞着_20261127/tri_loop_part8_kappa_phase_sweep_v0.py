#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part VIII 補助検証：[LOCK-0] の精密 κ 相図掃引（κ ∈ [0.02, 1.00], 刻み 0.02）および
臨界結合定数 κ_{c,1}（グルーオン単独不安定化点）・κ_{c,2}（周期 2 転移点）の二分探索決定。
乱数なし・機械精度。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_part8_su3_confinement_v0 import build_su3_algebra, build_color_probes
from tri_loop_part8_kappa_lock_test_v0 import step_kappa_0, norm_global


def eval_kappa(kappa, O8n, probes, rep_list, n_vac=200, n_pert=30):
    U = O8n.copy()
    diff = 0.0
    for _ in range(n_vac):
        Un, _ = step_kappa_0(U, kappa)
        diff = float(np.linalg.norm(Un - U))
        U = Un
    O_star = U.copy()
    mus = {}
    for name in rep_list:
        P = probes[name]
        Uv = O_star.copy()
        Up = norm_global(O_star + 1e-5 * P)
        ds = []
        for _ in range(n_pert):
            Uv, _ = step_kappa_0(Uv, kappa)
            Up, _ = step_kappa_0(Up, kappa)
            sgn = 1.0 if np.sum(Up * Uv) >= 0 else -1.0
            d = float(np.linalg.norm(Up - sgn * np.sum(Up * Uv) * Uv))
            ds.append(d)
        # 後半 10 ステップの幾何平均成長率
        mu = (ds[-1] / ds[-11]) ** (1.0 / 10.0) if ds[-11] > 1e-30 else 0.0
        mus[name] = mu
    return diff, mus


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    _, su3_T, pairs = build_su3_algebra(O8)
    probes, _, _ = build_color_probes(O8, pairs)
    rep_list = ["1_lep", "1_meson", "3_quark", "8_sym_T3", "8_gluon_T3"]

    kappas = np.round(np.linspace(0.02, 1.00, 50), 4)
    diffs = np.zeros(len(kappas))
    mu_arr = {r: np.zeros(len(kappas)) for r in rep_list}

    lines = []
    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 88)
    log("Part VIII 精密相図掃引：K=0 純粋 O_8 の 2 作用結合定数 κ ∈ [0.02, 1.00]")
    log("=" * 88)
    log(f"  {'κ':>6s} | {'||U-Uprev||':>11s} | {'1_lep':>8s} | {'1_meson':>8s} | {'3_quark':>8s} | {'8_symT3':>8s} | {'8_gluT3':>8s}")
    for i, k in enumerate(kappas):
        diff, mus = eval_kappa(float(k), O8n, probes, rep_list)
        diffs[i] = diff
        for r in rep_list:
            mu_arr[r][i] = mus[r]
        if i % 2 == 0 or k >= 0.70:
            log(f"  {k:6.2f} | {diff:11.3e} | {mus['1_lep']:8.5f} | {mus['1_meson']:8.5f} | {mus['3_quark']:8.5f} | {mus['8_sym_T3']:8.5f} | {mus['8_gluon_T3']:8.5f}")

    # 二分探索 1: κ_{c,1} (8_gluon_T3 の μ が 1.0 を超える厳密臨界点)
    lo, hi = 0.65, 0.80
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        _, mus = eval_kappa(mid, O8n, probes, ["8_gluon_T3"], n_vac=200, n_pert=30)
        if mus["8_gluon_T3"] > 1.0:
            hi = mid
        else:
            lo = mid
    kc1 = 0.5 * (lo + hi)

    # 二分探索 2: κ_{c,2} (純粋真空 O_8 の周期 2 分岐点: ||U - Uprev|| > 1e-3)
    lo2, hi2 = 0.75, 0.95
    for _ in range(24):
        mid = 0.5 * (lo2 + hi2)
        diff_m, _ = eval_kappa(mid, O8n, probes, [], n_vac=400, n_pert=2)
        if diff_m > 1e-3:
            hi2 = mid
        else:
            lo2 = mid
    kc2 = 0.5 * (lo2 + hi2)

    log("\n" + "-" * 88)
    log(f"  ★臨界結合定数 κ_{{c,1}}（グルーオン単独不安定化 μ(8_gluon) = 1） = {kc1:.6f}  (理論候補 5/7 = {5/7:.6f} or 3/4 = 0.750000)")
    log(f"  ★臨界結合定数 κ_{{c,2}}（真空 O_8 周期 2 分岐 ||U-Uprev|| > 0）   = {kc2:.6f}  (理論候補 4/5 = 0.800000)")
    log(f"  Done in {time.time() - t0:.2f}s.")

    np.savez(
        "results/tri_loop_part8_kappa_phase_sweep_v0.npz",
        kappas=kappas,
        diffs=diffs,
        kc1=kc1,
        kc2=kc2,
        **{f"mu_{r}": mu_arr[r] for r in rep_list},
    )
    with open("results/tri_loop_part8_kappa_phase_sweep_v0.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("Saved results/tri_loop_part8_kappa_phase_sweep_v0.{txt,npz}")


if __name__ == "__main__":
    run()
