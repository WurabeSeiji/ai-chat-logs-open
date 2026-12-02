#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 P：54 次元結晶 U* の厳密 2 行写像
    a' = -(5/2) a^3 - (1/54) Tr(Y^3)
    Y' = -(5/6) a Y^2 + (1/90) Y^3
における κ ∈ [0.50, 0.85]（特に 0.68–0.72 近傍）の高精細分岐図・周期・リアプノフ指数・
有理周期窓（悪魔の階段候補）の決定論的スキャン。

(1) 1 世代優勢 (1, 0, 0) 上での κ > 0.690184 の分岐（周期 2 → 周期 4 → カオス → 純ゲージ崩壊？）
(2) 3 世代等重み U* (1, 1, 1)（A_4 対称部分空間）上での κ > 16/29 = 0.551724 の分岐
(3) 3 世代一般 (1+eps, 1, 1-eps) での κ ∈ [0.55, 0.80] の終状態相図

乱数なし・新規割り算なし。
"""
import time
import numpy as np

from tri_loop_54d_saddle_hierarchy_v0 import norm_aY, tri_aY, step_G_kappa_aY

OUT = "results/tri_loop_54d_kappa_bifurcation_07_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def detect_period(seq, tol=1e-7, max_p=64):
    """末尾の値 seq[-1] が何ステップ前と一致するかで周期を検出する。"""
    last = seq[-1]
    for p in range(1, min(max_p + 1, len(seq))):
        if abs(seq[-1 - p] - last) < tol:
            # 念のためもう 1 周期前も確認
            if len(seq) > 2 * p and abs(seq[-1 - 2 * p] - last) < tol * 10:
                return p
    return 0  # 非周期 / カオス / 周期 > max_p


def scan_1d_subspace(label, k_copies, kappas, n_trans=800, n_rec=200):
    """
    Y = y * diag(1,...,1, 0,...,0) (k_copies 個の 1) の 1D 射影力学系をスキャン。
    """
    log(f"\n{'='*94}")
    log(f"{label} (k_copies = {k_copies})")
    log(f"{'='*94}")
    # 初期値: 固定点近傍から r を 1e-3 ずらす
    coeffs = [2.5, -5.0 / 6.0, 1.0 / 90.0, k_copies / 54.0]
    rts = np.roots(coeffs)
    r_fp = float([z.real for z in rts if abs(z.imag) < 1e-12][0])
    diag_base = np.array([1.0 if i < k_copies else 0.0 for i in range(3)], dtype=complex)

    log(f"   Fixed point r* = {r_fp:+.10f}")
    log(f"   {'kappa':>8s} | {'period':>6s} | {'|y_end|':>11s} | {'r_min':>11s} | {'r_max':>11s} | {'regime'}")
    log("   " + "-" * 74)

    prev_reg = None
    transitions = []
    for kap in kappas:
        a = r_fp * (1.0 + 1e-3)
        Y = np.diag(diag_base)
        nv = norm_aY(a, Y)
        a, Y = a / nv, Y / nv
        r_seq = []
        y_seq = []
        collapsed = False
        for n in range(n_trans + n_rec):
            a, Y = step_G_kappa_aY(a, Y, float(kap))
            yv = Y[0, 0].real
            if abs(yv) < 1e-12:
                collapsed = True
                if n >= n_trans:
                    r_seq.append(0.0)
                    y_seq.append(0.0)
                continue
            if n >= n_trans:
                r_seq.append(a / yv)
                y_seq.append(yv)
        if collapsed and max(abs(y) for y in y_seq) < 1e-10:
            reg = "Pure-gauge collapse (y->0)"
            per = 0
            rmin, rmax, yend = 0.0, 0.0, 0.0
        else:
            per = detect_period(r_seq)
            rmin, rmax = min(r_seq), max(r_seq)
            yend = abs(y_seq[-1])
            if per == 1:
                reg = "Fixed point"
            elif per > 1:
                reg = f"Period-{per}"
            else:
                reg = "Aperiodic / Chaos"

        # 変化点または代表点だけログ出力（見やすくするため）
        is_key = (prev_reg is None) or (reg != prev_reg) or (abs(kap * 100 - round(kap * 100)) < 1e-6 and int(round(kap * 100)) % 2 == 0)
        if prev_reg is not None and reg != prev_reg:
            transitions.append((float(kap), prev_reg, reg))
        if is_key:
            log(f"   {kap:8.5f} | {per:6d} | {yend:11.4e} | {rmin:+11.5f} | {rmax:+11.5f} | {reg}")
        prev_reg = reg

    log("\n   Detected bifurcation / phase-transition thresholds:")
    for kv, r1, r2 in transitions:
        log(f"     kappa ≈ {kv:.5f}:  {r1}  -->  {r2}")


def main():
    t0 = time.time()
    log("=" * 96)
    log("Verification P: High-resolution kappa bifurcation scan near 0.7 on 54D exact 2-line map")
    log("=" * 96)

    # [1] 1 世代優勢 (1, 0, 0): kappa_c = 0.690184 の周辺 [0.680, 0.860] を 0.0005 刻みで精密スキャン！
    k_1gen = np.round(np.arange(0.680, 0.8601, 0.0005), 5)
    scan_1d_subspace("[1] 1-copy rank-1 (1, 0, 0) subspace", 1, k_1gen)

    # [2] 3 世代等重み U* (1, 1, 1) (A4 保護): kappa_c = 16/29 = 0.551724 の周辺 [0.545, 0.700] を 0.0005 刻みで精密スキャン！
    k_3gen = np.round(np.arange(0.545, 0.7001, 0.0005), 5)
    scan_1d_subspace("[2] 3-copy equal U* (1, 1, 1) [A4-protected]", 3, k_3gen)

    # [3] 3 世代一般摂動 (1+eps, 1, 1-eps) から出発したときの kappa ∈ [0.680, 0.820] の終状態！
    log(f"\n{'='*94}")
    log("[3] Full 3-generation broken orbit from U* + 1e-3*diag(1, 0, -1) across kappa = 0.68 .. 0.82")
    log(f"{'='*94}")
    y_star = np.sqrt(5.0) / 12.0
    a_star = -y_star / 5.0
    log(f"   {'kappa':>8s} | {'period(r1)':>10s} | {'|y1_end|':>11s} | {'|y2/y1|':>11s} | {'|y3/y2|':>11s} | {'regime'}")
    log("   " + "-" * 78)
    for kap in (0.680, 0.690, 0.695, 0.700, 0.710, 0.720, 0.740, 0.760, 0.780, 0.790, 0.800, 0.820):
        a = a_star
        Y = np.diag([y_star * 1.001, y_star, y_star * 0.999]).astype(complex)
        nv = norm_aY(a, Y)
        a, Y = a / nv, Y / nv
        r_seq = []
        for n in range(1000):
            a, Y = step_G_kappa_aY(a, Y, kap)
            if n >= 800:
                y1 = Y[0, 0].real
                r_seq.append(a / y1 if abs(y1) > 1e-15 else 0.0)
        y1, y2, y3 = abs(Y[0, 0].real), abs(Y[1, 1].real), abs(Y[2, 2].real)
        if y1 < 1e-10:
            reg = "Pure-gauge collapse"
            per = 0
            r21, r32 = 0.0, 0.0
        else:
            per = detect_period(r_seq)
            r21 = y2 / y1
            r32 = y3 / y2 if y2 > 1e-300 else 0.0
            reg = "Fixed (1,0,0)" if per == 1 else (f"Period-{per} (1,0,0)" if per > 1 else "Chaos (1,0,0)")
        log(f"   {kap:8.4f} | {per:10d} | {y1:11.4e} | {r21:11.4e} | {r32:11.6f} | {reg}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
