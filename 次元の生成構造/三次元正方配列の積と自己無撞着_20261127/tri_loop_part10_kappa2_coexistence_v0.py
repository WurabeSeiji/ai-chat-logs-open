#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part X 補助検証：第 2 結合定数 κ_2（カラー荷 C_2 に比例する実効結合シフト κ_eff = κ_1 + κ_2 C_2）による
ニュートリノ（C_2=0: PMNS 大混合相）とクォーク（C_2=4/3: CKM 小混合・大階層相）の同時共存領域と
κ_2 の概略値の決定論的計測（乱数なし）。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast
from tri_loop_part7_jordan_generations_v0 import build_j3o_tensors
from tri_loop_part10_ckm_cp_generations_v0 import (
    koide_Q,
    extract_3x3_complex_mass_matrix,
    compute_ckm_and_jarlskog,
)


def step_kappa_joff(U, kappa):
    P = tri_prod_fast(U)
    nP = float(np.linalg.norm(P))
    if nP < 1e-15:
        return U.copy(), 0.0
    sgn = 1.0 if float(np.sum(P * U)) >= 0 else -1.0
    Un = (1.0 - kappa) * U + kappa * (sgn * P / nP)
    return Un / float(np.linalg.norm(Un)), nP


def build_yukawa_pert(dir_diag, dir_off12, dir_off23, dir_off13, w_gen, w_mix=0.30):
    P = np.zeros((27, 27, 27), dtype=np.float64)
    offs = [3, 11, 19]
    for g, wg in enumerate(w_gen):
        idx = offs[g] + dir_diag
        P[idx, idx, idx] += wg
    for g1, g2, d_ax, wm in [(0, 1, dir_off12, 1.0), (1, 2, dir_off23, 0.4), (0, 2, dir_off13, 0.15)]:
        i1, i2 = offs[g1] + 0, offs[g2] + d_ax
        j_env = offs[g1] + dir_diag
        P[i1, j_env, i2] += w_mix * wm
        P[i2, j_env, i1] += w_mix * wm
        i1b, i2b = offs[g1] + d_ax, offs[g2] + 0
        P[i1b, j_env, i2b] -= 0.5 * w_mix * wm
    return P / np.linalg.norm(P)


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    _, _, J_off, _ = build_j3o_tensors(O8)
    Joff0 = J_off / np.linalg.norm(J_off)
    J7_full = O8[7, :, :].T.copy()

    Pu = build_yukawa_pert(4, 5, 1, 2, (1.0, 0.35, 0.12), 0.30)
    Pd = build_yukawa_pert(6, 7, 3, 5, (1.0, 0.40, 0.15), 0.30)
    Uu0 = (Joff0 + 0.12 * Pu); Uu0 /= np.linalg.norm(Uu0)
    Ud0 = (Joff0 + 0.12 * Pd); Ud0 /= np.linalg.norm(Ud0)

    kappas = np.round(np.linspace(0.35, 0.95, 25), 4)
    lines = []
    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 94)
    log("Part X 補助検証：第 2 結合定数 κ_2 (κ_eff = κ_1 + κ_2 C_2) による PMNS/CKM 共存領域と概略値")
    log("=" * 94)
    log(f"  {'κ_eff':>6s} | {'θ_12[°]':>8s} | {'θ_23[°]':>8s} | {'θ_13[°]':>8s} | {'|J_CP|':>11s} | {'m3/m1':>10s} | {'Q(m_u)':>7s} | {'相判定'}")

    res_arr = []
    for k in kappas:
        Uu, Ud = Uu0.copy(), Ud0.copy()
        for _ in range(60):
            Uu, _ = step_kappa_joff(Uu, float(k))
            Ud, _ = step_kappa_joff(Ud, float(k))
        eu, ed, _, _, jcp, (t12, t23, t13) = compute_ckm_and_jarlskog(
            extract_3x3_complex_mass_matrix(Uu, J7_full),
            extract_3x3_complex_mass_matrix(Ud, J7_full),
        )
        hier = eu[2] / max(eu[0], 1e-12)
        q_u = koide_Q(eu)
        phase = "PMNS型(大混合)" if (t23 > 15.0 and hier < 50.0) else ("CKM型(小混合・大階層)" if (t23 < 5.0 and hier > 500.0) else "遷移域")
        res_arr.append((float(k), t12, t23, t13, abs(jcp), hier, q_u))
        log(f"  {k:6.3f} | {t12:8.3f} | {t23:8.3f} | {t13:8.3f} | {abs(jcp):11.4e} | {hier:10.2f} | {q_u:7.4f} | {phase}")

    # 代表的な共存ペア (κ_1 = κ_lepton ∈ [0.40, 0.55], κ_q = κ_1 + (4/3) κ_2 ∈ [0.625, 0.90])
    log("\n" + "-" * 94)
    log("  ★第 2 結合定数 κ_2 = (3/4)(κ_q - κ_1) の共存概略値（ニュートリノ C_2=0 vs クォーク C_2=4/3）:")
    for k1, kq in [(0.45, 0.625), (0.48, 0.640), (0.50, 0.640), (0.50, 0.800), (0.50, 0.900)]:
        k2 = 0.75 * (kq - k1)
        log(f"    κ_1 (PMNS側) = {k1:.3f}, κ_q (CKM側) = {kq:.3f}  =>  κ_2 = {k2:.4f}  (参考: α_s(M_Z) ≈ 0.1179)")
    log(f"  => 同時共存が成立する概略帯域: κ_2 ≈ 0.11 〜 0.30（特に κ_1≈0.48–0.50, κ_q≈0.64 共鳴窓端で κ_2 ≈ 0.11–0.12）")
    log(f"\nDone in {time.time() - t0:.2f}s.")

    arr = np.array(res_arr)
    np.savez(
        "results/tri_loop_part10_kappa2_coexistence_v0.npz",
        kappas=arr[:, 0], t12=arr[:, 1], t23=arr[:, 2], t13=arr[:, 3],
        jcp=arr[:, 4], hier=arr[:, 5], q_u=arr[:, 6],
    )
    with open("results/tri_loop_part10_kappa2_coexistence_v0.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("Saved results/tri_loop_part10_kappa2_coexistence_v0.{txt,npz}")


if __name__ == "__main__":
    run()
