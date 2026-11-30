#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XIII 検証実験：κ 結合の符号規約（非整列 vs 整列）と複数ゲージ共存窓の有無（完全決定論・乱数なし）

目的：
  速報 C の課題 2「複数ゲージ群の同時共存には何が必要か」を検証する。
  特に以下の 2 つの符号規約を明示的に分離して比較する：
    [規約 A：符号非整列（Part VIII 規約）]
        T' = Norm( (1-κ) T + κ Tri(T)/||Tri(T)|| )
        ※ λ < 0 の固定点では μ_κ = (1 - (1+μ)κ) / (1 - 2κ) となり、
           μ > 1 と μ < 1 の安定性が入れ替わる（0 < κ < 2/(3+μ) で μ>1 が安定化）。
    [規約 B：符号整列（Part X / Part XI(b) 規約）]
        T' = Norm( (1-κ) T + κ sgn(<T, Tri(T)>) Tri(T)/||Tri(T)|| )
        ※ λ < 0 でも μ_κ = 1 - κ + κμ となり、安定性の反転は起きない。
    [規約 C：背景真空結合（固定背景結晶 U_bg との混合）]
        T' = Norm( (1-α) sgn(<T, Tri(T)>) Tri(T)/||Tri(T)|| + α U_bg )

検証内容：
  1. Part VIII の O_8 結晶での符号 (<O_8, Tri(O_8)>) と、規約 A/B での挙動確認。
  2. E_8 ブロック閉包（E_7×SU(2), E_6×SU(3), SU(5)×SU(5)）での κ 掃引（規約 A・B・C）。
  3. SU(3) (N=8, 512次元) のフルテンソル空間および Λ³ 射影空間での κ 掃引（規約 A・B）。
"""
import time
from pathlib import Path
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from cmp_ops_common_v0 import su3_f, op_tri
from tri_loop_part11_e8_crystal_and_lock_v0 import (
    build_e8_compact_structure_constants,
    extract_sector_closure_3d,
)
from tri_loop_part12_e8_nonlinear_competition_v0 import components, rotate_cartan

OUT_PATH = Path(__file__).resolve().parent / "results" / "tri_loop_part13_kappa_coexistence_window_v0.txt"


def exp1_o8_sign_check(log):
    log("=" * 92)
    log("[Exp 1] Part VIII O_8 結晶の符号規約確認（<O_8, Tri(O_8)> の符号と規約 A/B 比較）")
    log("=" * 92)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    U0 = O8 / np.linalg.norm(O8)
    P0 = op_tri(U0)
    lam_dot = float(np.sum(P0 * U0))
    nP0 = float(np.linalg.norm(P0))
    cos_sim = lam_dot / nP0
    P1 = op_tri(P0 / nP0)
    cos2 = float(np.sum(P1 * U0)) / float(np.linalg.norm(P1))
    log(f"  O_8 unit tensor: ||Tri(U0)|| = {nP0:.6f}, <U0, Tri(U0)> = {lam_dot:+.6f}, cos(U0, Tri(U0)) = {cos_sim:+.6f}")
    log(f"  Period-2 check:  cos(U0, Tri^2(U0)) = {cos2:+.6f}")
    log(f"  → O_8 は周期 2 結晶だが cos(U0, Tri(U0)) = {cos_sim:+.6f} > 0（内積が正）。")
    log("    したがって Part VIII (tri_loop_part8_kappa_lock_test_v0.py:77) は規約 A（符号非整列）だが、")
    log("    O_8 まわりでは sgn(<P,U>)=+1 のため規約 A と規約 B が完全に一致する。")
    log("  → 一方、リー代数結晶（λ < 0, cos = -1）では規約 A と規約 B が真逆の安定性反転を生む。")
    log("  → Part X (tri_loop_part10_kappa2_coexistence_v0.py:26-27) は規約 B（符号整列: sgn(<P,U>) 付き）を使用。")
    for conv in ("A_non_aligned", "B_aligned"):
        res = []
        for kap in (0.20, 0.50, 0.70, 0.90):
            U = U0.copy()
            for _ in range(200):
                P = op_tri(U)
                nP = float(np.linalg.norm(P))
                sgn = 1.0 if (conv == "A_non_aligned" or float(np.sum(P * U)) >= 0) else -1.0
                Un = (1.0 - kap) * U + kap * (sgn * P / nP)
                Un /= float(np.linalg.norm(Un))
                diff = float(np.linalg.norm(Un - U))
                U = Un
            res.append(f"κ={kap:.2f}:diff={diff:.2e}")
        log(f"  O_8 200-step ({conv:13s}): " + ", ".join(res))


def build_e8_block_closure(F_e8, R, coords, pos_idx, node, p, split_coset):
    n_i = coords[:, node]
    sub_pos = [ridx for ridx in pos_idx if n_i[ridx] % p == 0]
    comps = components(R, sub_pos)
    comps.sort(key=len, reverse=True)
    Qs = []
    for c in comps:
        _, s, Vt = np.linalg.svd(R[c], full_matrices=False)
        rk = int(np.sum(s > 1e-9))
        Qs.append(Vt[:rk])
    Q8 = np.vstack(Qs)
    Fr = rotate_cartan(F_e8, Q8)
    clean_r = {
        (int(a), int(b), int(c)): float(Fr[a, b, c])
        for a, b, c in np.argwhere(np.abs(Fr) > 1e-11)
    }
    sec = np.full(248, -1, dtype=int)
    off = 0
    for fi, Qf in enumerate(Qs):
        sec[off:off + Qf.shape[0]] = fi
        off += Qf.shape[0]
    pos_m = {ridx: m for m, ridx in enumerate(pos_idx)}
    for fi, c in enumerate(comps):
        for ridx in c:
            m = pos_m[ridx]
            sec[8 + m] = fi
            sec[128 + m] = fi
    nf = len(comps)
    for ridx in pos_idx:
        k = int(n_i[ridx] % p)
        if k == 0:
            continue
        s_id = nf + (min(k, p - k) - 1) if split_coset else nf
        m = pos_m[ridx]
        sec[8 + m] = s_id
        sec[128 + m] = s_id
    n_sec = int(sec.max()) + 1
    btypes, norm2, coeff, cerr = extract_sector_closure_3d(Fr, clean_r, sec, n_sec)
    return btypes, norm2, coeff, cerr


def exp2_e8_block_kappa(log):
    log("\n" + "=" * 92)
    log("[Exp 2] E_8 ブロック閉包（E_7×SU(2), E_6×SU(3), SU(5)×SU(5)）での κ 掃引（規約 A・B・C）")
    log("  理論予測（規約 A・符号非整列）：μ(3875)=7/5 → 0 < κ < 5/11 ≈ 0.4545 で E_8 結晶は閉包内安定")
    log("  理論予測（規約 B・符号整列）：  μ_κ = 1 + (2/5)κ > 1 → 全 κ>0 で E_8 結晶は不安定（勝者総取り）")
    log("=" * 92)
    simple, _A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F_e8 = np.zeros((248, 248, 248), dtype=np.float64)
    for (a, b, c), v in clean.items():
        F_e8[a, b, c] = v
    cases = [
        ("E_7 x SU(2)", 0, 2, False),
        ("E_6 x SU(3)", 1, 3, False),
        ("SU(5) x SU(5)", 3, 5, True),
    ]
    kappas = [0.10, 0.25, 0.40, 0.45, 0.46, 0.55, 0.70, 0.90, 1.00]
    for name, node, p, split_coset in cases:
        btypes, norm2, coeff, cerr = build_e8_block_closure(F_e8, R, coords, pos_idx, node, p, split_coset)
        nb = len(btypes)
        idx_f0 = btypes.index((0, 0, 0))
        idx_f1 = btypes.index((1, 1, 1))
        total_n2 = float(np.sum(norm2))

        def tri(w):
            return np.einsum("lijk,i,j,k->l", coeff, w, w, w)

        def fnorm(w):
            return float(np.sqrt(np.sum(norm2 * (w ** 2))))

        def fdot(a, b):
            return float(np.sum(norm2 * a * b))

        w_e8 = np.ones(nb) / np.sqrt(total_n2)
        lam0 = float(tri(np.ones(nb))[0])
        # 3875 eigenvector
        eps_j = 1e-6
        J = np.zeros((nb, nb))
        for j in range(nb):
            d = np.zeros(nb)
            d[j] = eps_j
            J[:, j] = (tri(np.ones(nb) + d) - tri(np.ones(nb) - d)) / (2 * eps_j * lam0)
        W_sqrt = np.sqrt(norm2)
        Jw = (W_sqrt[:, None]) * J * (1.0 / W_sqrt[None, :])
        u_w = W_sqrt / np.sqrt(total_n2)
        Pt = np.eye(nb) - np.outer(u_w, u_w)
        ev, evec = np.linalg.eig(Pt @ Jw @ Pt)
        idx75 = int(np.argmin(np.abs(ev.real - 1.4)))
        v75 = evec[:, idx75].real / W_sqrt
        v75 /= fnorm(v75)
        if v75[idx_f0] < 0:
            v75 = -v75

        log(f"\n--- {name} (nb={nb}, closure_err={cerr:.1e}, btypes={btypes}) ---")
        for conv in ("A_non_aligned", "B_aligned"):
            log(f"  [{conv}] (+v75 / -v75, eps=1e-2, 600 steps):")
            for kap in kappas:
                out_pair = []
                for sgn_v, lbl in ((+1.0, "+v"), (-1.0, "-v")):
                    w = w_e8 + sgn_v * 1e-2 * v75
                    w /= fnorm(w)
                    diffs = []
                    for st in range(600):
                        pw = tri(w)
                        npw = fnorm(pw)
                        if npw < 1e-30:
                            break
                        sgn_p = 1.0 if (conv == "A_non_aligned" or fdot(pw, w) >= 0) else -1.0
                        wn = (1.0 - kap) * w + kap * (sgn_p * pw / npw)
                        nwn = fnorm(wn)
                        if nwn < 1e-30:
                            break
                        wn /= nwn
                        if st >= 595:
                            diffs.append(fnorm(wn - w))
                        w = wn
                    e_frac = (norm2 * (w ** 2)) / (fnorm(w) ** 2)
                    e0, e1 = e_frac[idx_f0], e_frac[idx_f1]
                    ec = 1.0 - e0 - e1
                    d_last = diffs[-1] if diffs else 0.0
                    # Check period-2 if d_last > 1e-6
                    pw = tri(w)
                    sgn_p = 1.0 if (conv == "A_non_aligned" or fdot(pw, w) >= 0) else -1.0
                    w1 = (1.0 - kap) * w + kap * (sgn_p * pw / fnorm(pw))
                    w1 /= fnorm(w1)
                    pw1 = tri(w1)
                    sgn_p1 = 1.0 if (conv == "A_non_aligned" or fdot(pw1, w1) >= 0) else -1.0
                    w2 = (1.0 - kap) * w1 + kap * (sgn_p1 * pw1 / fnorm(pw1))
                    w2 /= fnorm(w2)
                    p2 = fnorm(w2 - w)
                    state = "FP" if d_last < 1e-7 else ("P2" if p2 < 1e-7 else "OSC")
                    out_pair.append(f"{lbl}:(f0={e0:.3f},f1={e1:.3f},c={ec:.3f},{state})")
                log(f"    κ={kap:4.2f} | " + "  |  ".join(out_pair))

        # Convention C: Background vacuum E_8 crystal coupling (aligned Tri + alpha * w_e8)
        log("  [C_bg_E8: T' = Norm((1-α) sgn·Tri_hat(T) + α U_E8)] (+v75 / -v75, eps=1e-2, 600 steps):")
        for alpha in (0.05, 0.15, 0.25, 0.35, 0.50):
            out_pair = []
            for sgn_v, lbl in ((+1.0, "+v"), (-1.0, "-v")):
                w = w_e8 + sgn_v * 1e-2 * v75
                w /= fnorm(w)
                for st in range(600):
                    pw = tri(w)
                    npw = fnorm(pw)
                    sgn_p = 1.0 if fdot(pw, w) >= 0 else -1.0
                    wn = (1.0 - alpha) * (sgn_p * pw / npw) + alpha * w_e8
                    wn /= fnorm(wn)
                    d_last = fnorm(wn - w)
                    w = wn
                e_frac = (norm2 * (w ** 2)) / (fnorm(w) ** 2)
                e0, e1 = e_frac[idx_f0], e_frac[idx_f1]
                ec = 1.0 - e0 - e1
                state = "FP" if d_last < 1e-7 else "OSC"
                out_pair.append(f"{lbl}:(f0={e0:.3f},f1={e1:.3f},c={ec:.3f},{state})")
            log(f"    α={alpha:4.2f} | " + "  |  ".join(out_pair))


def antisym3(T):
    return (
        T + T.transpose(1, 2, 0) + T.transpose(2, 0, 1)
        - T.transpose(1, 0, 2) - T.transpose(0, 2, 1) - T.transpose(2, 1, 0)
    ) / 6.0


def exp3_su3_fullspace_kappa(log):
    log("\n" + "=" * 92)
    log("[Exp 3] SU(3) (N=8, 512次元) フルテンソル空間 vs Λ³ 空間での κ 掃引（規約 A・B）")
    log("  理論予測（規約 A・符号非整列）：")
    log("    全空間最大 μ=3.118846 → κ_c = 2/(3+3.118846) ≈ 0.3269 で Λ³ 外の崩壊モードが安定化")
    log("    Λ³ 内最大 μ=2.0       → κ_c = 2/(3+2) = 0.4000 で SU(2)×U(1) 割れモードが安定化")
    log("    ただし Λ³ 内の μ=1/3 (<1) モードは全 κ>0 で μ_κ = (1 - 4κ/3)/(1-2κ) > 1 へ反転不安定化！")
    log("=" * 92)
    U0 = su3_f()
    U0 /= float(np.linalg.norm(U0))
    # Deterministic small perturbation containing both Λ³ and non-Λ³ components
    idx = np.arange(512, dtype=np.float64)
    pert_full = np.cos(idx * 0.7311 + 0.123).reshape(8, 8, 8)
    pert_full /= float(np.linalg.norm(pert_full))
    pert_l3 = antisym3(pert_full)
    pert_l3 /= float(np.linalg.norm(pert_l3))

    for space, pert in (("full_512D", pert_full), ("Lambda3_56D", pert_l3)):
        log(f"\n--- SU(3) {space} (eps=1e-3, 400 steps) ---")
        for conv in ("A_non_aligned", "B_aligned"):
            log(f"  [{conv}]")
            for kap in (0.10, 0.25, 0.30, 0.35, 0.42, 0.55, 0.80, 1.00):
                U = U0 + 1e-3 * pert
                if space == "Lambda3_56D":
                    U = antisym3(U)
                U /= float(np.linalg.norm(U))
                for _ in range(400):
                    P = op_tri(U)
                    nP = float(np.linalg.norm(P))
                    if nP < 1e-30:
                        break
                    sgn_p = 1.0 if (conv == "A_non_aligned" or float(np.sum(P * U)) >= 0) else -1.0
                    Un = (1.0 - kap) * U + kap * (sgn_p * P / nP)
                    if space == "Lambda3_56D":
                        Un = antisym3(Un)
                    Un /= float(np.linalg.norm(Un))
                    diff = float(np.linalg.norm(Un - U))
                    U = Un
                a_frac = float(np.linalg.norm(antisym3(U)) ** 2)
                ov_su3 = abs(float(np.sum(U * U0)))
                P = op_tri(U)
                lam_fin = float(np.sum(P * U))
                log(f"    κ={kap:4.2f} | antisym={a_frac:6.3f} | |<U,SU3>|={ov_su3:6.3f} | λ_Tri={lam_fin:+.5f} | diff={diff:.2e}")


def main():
    t0 = time.time()
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    exp1_o8_sign_check(log)
    exp2_e8_block_kappa(log)
    exp3_su3_fullspace_kappa(log)
    log(f"\nTotal elapsed: {time.time() - t0:.2f} s")
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved -> {OUT_PATH}")


if __name__ == "__main__":
    main()
