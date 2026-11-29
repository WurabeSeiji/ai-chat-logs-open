#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part IX 第 1 段階：ベクトル化・超微細スイープによる m/n ロック窓（アーノルドの舌）全探索。
乱数なし・機械精度。

  [SWEEP-1] 非線形 Tri(f) 自己帰還 RG 写像（|λ_Tri| = (3/2, 1, 0)）の長時間走行（τ = 5,000, 1,000 点）
            - 線形 1 ループ固定値 B = 0.500 が、非線形自己帰還 κ_nl により B_exp ≈ 0.718
              （sin^2 θ_W = 0.2312, α_em/α_s = 0.0663）へ到達する臨界領域を精密特定
  [SWEEP-2] 純粋 O_8 + 8_gluon_T3 厳密 10D 閉包（打ち切りゼロ）の超微細 κ 掃引
            - κ ∈ [0.6000, 0.9000], Δκ = 0.0005 (601 点) × τ = 2,000 ステップを一括ベクトル実行
            - 末尾 512 ステップの周期 p (1..64)・主周波数 f = m/n (FFT)・||Tri||・<C_2> を全点抽出し、
              有理比 m/n ロック窓（アーノルドの舌）と準振動帯の地図を作成
  [SWEEP-3] 同じく O_8 + SU(2)_L 厳密閉包（打ち切りゼロ）の超微細 κ 掃引（601 点 × τ = 2,000）
            - SU(3)_C グルーオンと SU(2)_L 弱ボソンのロック窓・臨界分岐の微細ズレを比較
"""
import os
import time
from fractions import Fraction
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_part5_multishell_gravity_v0 import build_closure, build_structure_tensor
from tri_loop_part8_su3_confinement_v0 import build_su3_algebra, casimir_op, build_color_probes
from tri_loop_part9_rg_running_v0 import build_sm12_64


def detect_period_and_freq(series, max_p=64, tol=1e-6):
    """末尾時系列 (長さ >= 256) から厳密周期 p (または 0=非周期/準周期) と FFT 主周波数を検出"""
    n = len(series)
    amp = float(np.max(series) - np.min(series))
    if amp < 1e-10:
        return 1, 0.0, "0/1 (fixed)", amp
    p_found = 0
    for p in range(1, max_p + 1):
        if float(np.max(np.abs(series[-p:] - series[-2 * p : -p]))) < tol * max(amp, 1.0):
            p_found = p
            break
    # FFT 主周波数 (DC 除く)
    s0 = series - np.mean(series)
    spec = np.abs(np.fft.rfft(s0))
    spec[0] = 0.0
    k_peak = int(np.argmax(spec))
    freq = k_peak / float(n)
    frac = Fraction(freq).limit_denominator(24)
    return p_found, freq, f"{frac.numerator}/{frac.denominator}", amp


def run_batch_closure(G_in, c_vac, c_pr, kappas, eps=0.05, n_steps=2000, record_last=512):
    """
    r 次元厳密閉包テンソル G_in (r,r,r,r) 上で、B 個の κ 値を同時ベクトル化走行。
    C: shape (B, r)
    """
    B = len(kappas)
    r = len(c_vac)
    C = np.tile(c_vac, (B, 1)) + eps * np.tile(c_pr, (B, 1))
    C /= np.linalg.norm(C, axis=1, keepdims=True)
    kv = kappas[:, None]

    # 高速縮約のため G_in を (r, r, r, r) で保持し、1 ステップを 3 段の einsum / matmul で実行
    # T1[b, j, k, d] = sum_a C[b, a] G_in[a, j, k, d] -> (B, r) @ (r, r^3) = (B, r^3)
    G_mat = G_in.reshape(r, r * r * r)
    rec_nP = np.zeros((B, record_last), dtype=np.float64)
    rec_c0 = np.zeros((B, record_last), dtype=np.float64)
    rec_start = n_steps - record_last

    for st in range(n_steps):
        # Step 1: (B, r) @ (r, r^3) -> (B, r, r, r)
        T1 = (C @ G_mat).reshape(B, r, r, r)
        # Step 2: sum_j C[b, j] T1[b, j, k, d] -> (B, r, r)
        T2 = np.einsum("bj,bjkd->bkd", C, T1)
        # Step 3: sum_k C[b, k] T2[b, k, d] -> (B, r)
        P = np.einsum("bk,bkd->bd", C, T2)
        nP = np.linalg.norm(P, axis=1, keepdims=True)
        nP_safe = np.maximum(nP, 1e-30)
        P_hat = P / nP_safe
        Cn = (1.0 - kv) * C + kv * P_hat
        C = Cn / np.maximum(np.linalg.norm(Cn, axis=1, keepdims=True), 1e-30)
        if st >= rec_start:
            idx = st - rec_start
            rec_nP[:, idx] = nP[:, 0]
            rec_c0[:, idx] = C[:, 0]
    return C, rec_nP, rec_c0


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 94)
    log("Part IX 第 1 段階：ベクトル化・超微細スイープによる m/n ロック窓（アーノルドの舌）全探索")
    log("=" * 94)

    # ==================================================================
    # [SWEEP-1] 非線形 Tri(f) 自己帰還 RG 写像 (τ = 5,000, 1,000 点)
    # ==================================================================
    log("\n" + "-" * 94)
    log("[SWEEP-1] 非線形 Tri(f) 自己帰還 RG 写像 (|λ_Tri|=(3/2, 1, 0), τ=5,000, 1,000 点掃引)")
    log("-" * 94)
    # x_i(τ) = α_i^{-1}(τ), 初期値統一 x_3=x_2=x_1=x_0 (= 40.0, GUT 統一 α_GUT^{-1} 相当)
    # 非線形 2 ループ／3 ボソン Tri 自己帰還:
    #   dx_i/dτ = δ * (1 - R * |λ_i| - κ_nl * (2*|λ_i|)^2 / x_i)
    # 1,000 点の κ_nl ∈ [0.0, 20.0] (R = 11/6 固定、および R = 1.5, 2.0 比較) をベクトル同時走行！
    knls = np.linspace(0.0, 25.0, 1001)
    lams = np.array([1.5, 1.0, 0.0])  # |λ_Tri|
    c2_adj = 2.0 * lams               # (3, 2, 0)
    delta = 0.01

    log("  (初期統一 x_0 = 40.0 から sin^2 θ_W = 0.23122 到達時の B_eff, α_em/α_s, α3:α2:α1 を 1,001 点同時計測):")
    for R_val, R_lbl in [(1.5, "R=3/2"), (11.0 / 6.0, "R=11/6 (3世代SM)"), (2.0, "R=2")]:
        x = np.full((len(knls), 3), 40.0, dtype=np.float64)
        best_err = np.full(len(knls), 1e9)
        best_x = np.zeros_like(x)
        best_tau = np.zeros(len(knls), dtype=int)
        for st in range(1, 5001):
            alive = np.all(x > 0.5, axis=1)
            if not np.any(alive):
                break
            xa = x[alive]
            ka = knls[alive, None]
            dx = delta * (1.0 - R_val * lams[None, :] - ka * (c2_adj[None, :] ** 2) / xa)
            x[alive] = xa + dx
            # sin^2 θ_W 計算
            ok = np.all(x > 0.5, axis=1)
            if np.any(ok):
                xo = x[ok]
                sw2 = (3.0 / xo[:, 2]) / (3.0 / xo[:, 2] + 5.0 / xo[:, 1])
                err = np.abs(sw2 - 0.23122)
                idx_ok = np.where(ok)[0]
                better = err < best_err[idx_ok]
                if np.any(better):
                    upd = idx_ok[better]
                    best_err[upd] = err[better]
                    best_x[upd] = x[upd]
                    best_tau[upd] = st
        # 実験値 α_em/α_s = 0.0663 (B = 0.718) に最も近い κ_nl を特定
        valid = best_err < 1e-3
        if np.any(valid):
            xv = best_x[valid]
            kv = knls[valid]
            tv = best_tau[valid]
            a3, a2, a1 = 1.0 / xv[:, 0], 1.0 / xv[:, 1], 1.0 / xv[:, 2]
            sw2_v = (3.0 * a1) / (3.0 * a1 + 5.0 * a2)
            aem_as_v = (a2 * sw2_v) / a3
            B_v = (xv[:, 0] - xv[:, 1]) / (xv[:, 1] - xv[:, 2])
            idx_m = int(np.argmin(np.abs(aem_as_v - 0.0663)))
            log(f"  [{R_lbl:<16s}] κ_nl=0 (線形): B={B_v[0]:.4f}, αem/αs={aem_as_v[0]:.4f}  |  "
                f"実測一致点 κ_nl={kv[idx_m]:.3f} (τ={tv[idx_m]}): B={B_v[idx_m]:.4f} (実測0.718), "
                f"sin2θW={sw2_v[idx_m]:.5f}, αem/αs={aem_as_v[idx_m]:.5f} (実測0.0663), "
                f"α3:α2:α1={a3[idx_m]/a1[idx_m]:.2f}:{a2[idx_m]/a1[idx_m]:.2f}:1.00")

    # ==================================================================
    # [SWEEP-2 & SWEEP-3] 8D O_8 + 8_gluon_T3 (10D) / SU(2)_L の超微細 κ 掃引 (601 点 × τ=2,000)
    # ==================================================================
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    _, su3_T, pairs = build_su3_algebra(O8)
    probes, _, _ = build_color_probes(O8, pairs)
    sm = build_sm12_64(O8)
    P_su2 = np.zeros((8, 8, 8), dtype=np.float64)
    P_su2[:, 0, :] = sm["su2_real"][0]
    P_su2 /= np.linalg.norm(P_su2)

    kappas = np.round(np.linspace(0.6000, 0.9000, 601), 6)

    for tag, P_in in [("SWEEP-2: 8_gluon_T3 (SU(3)_C)", probes["8_gluon_T3"]), ("SWEEP-3: SU(2)_L boson", P_su2)]:
        log("\n" + "-" * 94)
        log(f"[{tag}] 超微細 κ ∈ [0.6000, 0.9000] (Δκ=0.0005, 601 点) × τ = 2,000 厳密閉包掃引")
        log("-" * 94)
        b_in = build_closure([O8n, P_in], max_dim=20)
        G_in = build_structure_tensor(b_in)
        c_vac = np.array([float(np.sum(O8n * b)) for b in b_in]); c_vac /= np.linalg.norm(c_vac)
        c_pr = np.array([float(np.sum(P_in * b)) for b in b_in]); c_pr /= np.linalg.norm(c_pr)
        r_in = len(b_in)
        C2_mat = np.zeros((r_in, r_in), dtype=np.float64)
        for i in range(r_in):
            ci = casimir_op(b_in[i], su3_T)
            for j in range(r_in):
                C2_mat[i, j] = float(np.sum(b_in[j] * ci))

        ts = time.time()
        C_end, rec_nP, rec_c0 = run_batch_closure(G_in, c_vac, c_pr, kappas, eps=0.05, n_steps=2000, record_last=512)
        log(f"  厳密閉包次元 = {r_in}D, 601 点 × 2,000 ステップ計算時間 = {time.time() - ts:.2f}s")

        # 各点の周期・m/n 周波数・<C_2>・||Tri|| を解析し、連続ロック窓を抽出
        periods = []
        fracs = []
        amps = []
        c2_ends = np.einsum("bi,ij,bj->b", C_end, C2_mat, C_end)
        nP_means = np.mean(rec_nP, axis=1)

        for i in range(len(kappas)):
            p, freq, fstr, amp = detect_period_and_freq(rec_c0[i])
            periods.append(p)
            fracs.append(fstr)
            amps.append(amp)

        # 連続する同一 (period, frac) のロック窓をまとめる
        windows = []
        start = 0
        for i in range(1, len(kappas) + 1):
            if i == len(kappas) or periods[i] != periods[start] or fracs[i] != fracs[start]:
                windows.append((
                    kappas[start], kappas[i - 1], i - start,
                    periods[start], fracs[start],
                    float(np.mean(nP_means[start:i])),
                    float(np.mean(c2_ends[start:i])),
                    float(np.max(amps[start:i])),
                ))
                start = i

        log(f"  検出された全相・ロック窓の総数 = {len(windows)} （幅 >= 2 点 または非自明周期 p>=3 の窓を表示）:")
        log(f"  {'κ 範囲':<19s} | {'点数':>4s} | {'周期 p':>6s} | {'主周波数 m/n':<13s} | {'平均 ||Tri||':>12s} | {'平均 <C2>':>10s} | {'最大振幅':>10s}")
        for (ka, kb, cnt, p, fstr, mnP, mc2, mamp) in windows:
            if cnt >= 2 or p >= 3:
                p_s = str(p) if p > 0 else "quasi"
                log(f"  [{ka:.4f}, {kb:.4f}] | {cnt:4d} | {p_s:>6s} | {fstr:<13s} | {mnP:12.6f} | {mc2:10.5f} | {mamp:10.3e}")

        # 特に準周期 (p=0) や高周期 (p>=3) 点の件数サマリ
        n_fixed = sum(1 for p in periods if p == 1)
        n_p2 = sum(1 for p in periods if p == 2)
        n_high = sum(1 for p in periods if p >= 3)
        n_quasi = sum(1 for p in periods if p == 0)
        log(f"  [サマリ] 静止(p=1): {n_fixed}点, 周期2(p=2): {n_p2}点, 高周期ロック(p>=3): {n_high}点, 準周期/カオス(p=0): {n_quasi}点")

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part9_lock_window_sweep_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
