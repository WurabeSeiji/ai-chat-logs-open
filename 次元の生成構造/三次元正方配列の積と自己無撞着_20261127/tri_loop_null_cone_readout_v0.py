#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
光円錐の null 解（x^2 + y^2 + z^2 + (it)^2 + (iR)^2 + (iQ1)^2 + (iQ2)^2 + (iQ3)^2 = 0）
に基づく読出し写像の初検証 v0。
状態更新系 Tri(T) (64D: H = O_8 ⊗ M_8) は一切変更せず、読出し側だけを検証する（乱数なし）。

検証内容（光円錐のnull解の解釈.md の手順 1〜3）：
  1. 繊維 u_ij = T[i, j, :] の構造：
     - 8 成分複素表現 z_0..z_7 における複素二乗和 Σ z_k^2（8 次元ヌル条件の直接発現）
     - 読める 3 方向 (x, y, z) と読めない 5 方向 (R'^2 = t^2 + W^2) の分解
  2. 真空 H、大域位相励起 (O_8, δθ=0.3)、局在 P5 (H_4)、局在 P4 (δ_000) の 4 状態について、
     Tri 更新 (τ = 0..20) を通して：
     - 最小系 x^2 + y^2 + z^2 vs R'^2 の比と保存性
     - 読めない 5 方向の中で「更新で進む成分（時計 t 候補）」と「不変に残る成分（W 候補）」の分離
     - W^2 = R'^2 - t^2 が粒子種別ごとにどう読み分けられるか（W=0 ヌル解 vs W≠0 有質量解）
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri


def oct_mul(O8, x, y):
    return np.einsum("a,b,abc->c", x, y, O8)


def make_probe_from_outer(A_out, M8, phase_shift=0.0):
    c, s = np.cos(phase_shift), np.sin(phase_shift)
    R = np.eye(8, dtype=np.float64)
    R[4, 4] = c; R[4, 5] = -s
    R[5, 4] = s; R[5, 5] = c
    M_rot = np.einsum("pa,abc->pbc", R, M8)
    P_in = np.zeros((8, 8, 8), dtype=np.float64)
    P_in[:, 2:4, :] = M_rot[:, 0:2, :]
    P = tensor_prod_3d(A_out, P_in)
    n = float(np.linalg.norm(P))
    return P / n if n > 1e-15 else P


def analyze_null_cone(U, O8):
    """
    状態 U (64,64,64) の繊維と 8 次元複素構造から、
      - 複素二乗和 |Σ z_c^2| / Σ |z_c|^2（8 次元ヌル度）
      - 関係から定まる接 3 方向 vs 法 5 方向のエネルギー比
      - 読めない側の「回転成分（時計 t）」vs「不変成分（W 候補）」
    を計測する。
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)  # (A, a, C, b, B, c)

    # 1. 各外側軸 C=0..7 ごとに、内側 {4,5} 複素平面の代表複素数 z_C (背景 b=0 と 粒子 b=2) を抽出
    z_bg = np.zeros(8, dtype=np.complex128)
    z_pr = np.zeros(8, dtype=np.complex128)
    for C in range(8):
        blk_b = np.einsum("AB,AaBc->ac", O8[:, C, :], U6[:, :, C, 0, :, :])
        z_bg[C] = 0.5 * (blk_b[4, 4] + blk_b[5, 5]) + 1j * 0.5 * (blk_b[5, 4] - blk_b[4, 5])
        blk_p = np.einsum("AB,AaBc->ac", O8[:, C, :], U6[:, :, C, 2, :, :])
        z_pr[C] = 0.5 * (blk_p[4, 4] + blk_p[5, 5]) + 1j * 0.5 * (blk_p[5, 4] - blk_p[4, 5])

    # 2. 繊維 T_{i, j, :} における Σ z^2 = 0 チェック（観測者 i=(A=0, a=4) から全相手 j=(B, c) への繊維）
    #    背景 b=0,1 と粒子 b=2,3 の全繊維にわたる 8 次元複素二乗和
    #    外側 C=0..7 のエネルギー分布 E_bg(C), E_pr(C)
    E_bg_C = np.array([float(np.sum(U6[:, :, C, 0:2, :, :] ** 2)) for C in range(8)])
    E_pr_C = np.array([float(np.sum(U6[:, :, C, 2:4, :, :] ** 2)) for C in range(8)])
    E_bg_tot = float(np.sum(E_bg_C))
    E_pr_tot = float(np.sum(E_pr_C))

    # 3. 関係 u = z_pr / z_bg (各軸 C=0..7 の対数 w_C = ln(z_pr/z_bg) = φ_C + i θ_C)
    #    および 8 成分の実ベクトル v_amp (|z_pr|/|z_bg|) と v_ph (arg(z_pr/z_bg))
    amp_ratio = np.abs(z_pr) / np.maximum(np.abs(z_bg), 1e-300)
    phase_diff = np.angle(z_pr * np.conj(z_bg))

    # 4. 固定基底に貼らず、粒子の虚部 {1..7} の中から関係自体が選ぶ主方向 (n, m, m×n) を構成
    #    粒子エネルギー E_pr_C[1..7] の主成分方向と、背景歪み ΔE_bg_C[1..7] = E_bg_C[1..7] - mean
    dE_bg = E_bg_C - np.mean(E_bg_C)
    # 読める 3 方向（四元数部分空間 H_4 の虚部 3 軸 {1,2,3} に相当する最大エネルギー 3 軸）vs 読めない 5 方向
    # 無名性を保つため、虚軸 {1..7} を粒子エネルギー降順に並べ、上位 2 軸 (p, q) とその積 r = p*q を「読める 3 方向」とする
    order = np.argsort(-E_pr_C[1:]) + 1
    p_ax, q_ax = int(order[0]), int(order[1])
    e = np.eye(8)
    r_vec = oct_mul(O8, e[p_ax], e[q_ax])
    r_ax = int(np.argmax(np.abs(r_vec)))
    tan3 = [p_ax, q_ax, r_ax]
    norm5 = [c for c in range(8) if c not in tan3]

    # 読める 3 方向 (x^2+y^2+z^2) と 読めない 5 方向 (R'^2) のエネルギー（背景・粒子それぞれ）
    x2_bg = float(sum(E_bg_C[c] for c in tan3))
    r2_bg = float(sum(E_bg_C[c] for c in norm5))
    x2_pr = float(sum(E_pr_C[c] for c in tan3))
    r2_pr = float(sum(E_pr_C[c] for c in norm5))

    # 複素二乗和（8 成分 z_bg, z_pr の Σ z^2 と、対ごとの差）
    # 背景時計位相 θ_bg (C=0) と全 C の位相ばらつき
    th_bg = np.angle(z_bg)
    th_bg0 = float(th_bg[0])
    # 8 成分のうち、C=0（実部・時計基準）と残りの 4 成分（W 候補）のエネルギー
    e_t_pr = float(E_pr_C[0])
    e_W_pr = float(sum(E_pr_C[c] for c in norm5 if c != 0))
    # もし 8 次元ヌル x^2 + y^2 + z^2 - t^2 = W^2 の符号で見るなら:
    # ここではまず生の比 (x^2 / R'^2) と (e_W / E_pr) と (e_t / E_pr) をそのまま記録する
    return {
        "tan3": tan3,
        "E_bg_tot": E_bg_tot,
        "E_pr_tot": E_pr_tot,
        "x2_bg": x2_bg,
        "r2_bg": r2_bg,
        "x2_pr": x2_pr,
        "r2_pr": r2_pr,
        "e_t_pr": e_t_pr,
        "e_W_pr": e_W_pr,
        "th_bg0": th_bg0,
        "th_pr0": float(np.angle(z_pr[0])),
        "E_pr_C": E_pr_C,
        "E_bg_C": E_bg_C,
        "dE_bg_norm": float(np.linalg.norm(dE_bg)),
    }


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, _ = build_H_and_M8(O8)

    # 4 種類の状態を用意：
    # 1) 真空 H
    # 2) 大域位相励起 (O_8, δθ=0.30) -- 質量なし・光円錐的候補
    # 3) H_4 局在 P5 ({0,1,2,3} 四元数部分代数) -- 4 成分（1+3 のみ、W=0 候補！）
    # 4) δ_000 局在 P4 ({0} のみ) -- 静止質量候補
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    H4 = np.zeros((8, 8, 8))
    for a in range(4):
        for c in range(4):
            for b in range(4):
                H4[a, c, b] = O8[a, c, b]

    P_global = make_probe_from_outer(O8, M8, phase_shift=0.30)
    P_h4 = make_probe_from_outer(H4, M8, phase_shift=0.30)
    P_d0 = make_probe_from_outer(D0, M8, phase_shift=0.30)

    # 追加: 純粋空間 3 方向 {1,2,3} のみ（t=0, W=0）vs 1+3 (t,x,y,z) で等重み（x^2+y^2+z^2 - t^2 = 0 候補）
    A_null4 = np.zeros((8, 8, 8))
    A_null4[:, 0, :] = np.sqrt(3.0) * O8[:, 0, :]  # t^2 = 3
    A_null4[:, 1, :] = 1.0 * O8[:, 1, :]           # x^2 = 1
    A_null4[:, 2, :] = 1.0 * O8[:, 2, :]           # y^2 = 1
    A_null4[:, 3, :] = 1.0 * O8[:, 3, :]           # z^2 = 1  -> x^2+y^2+z^2 - t^2 = 0, W^2 = 0
    P_null4 = make_probe_from_outer(A_null4, M8, phase_shift=0.30)

    cases = [
        ("Case 0: 真空 H = O_8 ⊗ M_8", None),
        ("Case 1: 大域励起 O_8 (δθ=0.30)", P_global),
        ("Case 2: 4D光円錐候補 (t^2=x^2+y^2+z^2, W^2=0)", P_null4),
        ("Case 3: P5 四元数 H_4 局在 (δθ=0.30)", P_h4),
        ("Case 4: P4 静止質量 δ_000 (δθ=0.30)", P_d0),
    ]

    log("=" * 120)
    log("光円錐の null 解（x^2+y^2+z^2 + (it)^2 + (iR)^2 + (iQ1)^2 + (iQ2)^2 + (iQ3)^2 = 0）読出し検証 v0")
    log("状態更新系 Tri(T) (64D) は一切変更せず、読出し側の 3 方向 (x,y,z) vs 5 方向 (t + W) 分解を計測（乱数なし）")
    log("=" * 120)

    for title, Pr in cases:
        log(f"\n--- {title} ---")
        log(
            f"  {'τ':>3} | {'tan3':<9} | {'pr: x²/E':>9} | {'pr: t²/E':>9} | {'pr: W²/E':>9} | "
            f"{'(x²-t²)/E':>10} | {'bg: x²/R′²':>10} | {'θ_bg(0)':>8} | {'Δθ(0)':>8}"
        )
        if Pr is None:
            U = H.copy()
        else:
            U = (H + 0.08 * Pr) / np.linalg.norm(H + 0.08 * Pr)

        for st in range(0, 21):
            if st in (0, 1, 2, 4, 6, 10, 20):
                m = analyze_null_cone(U, O8)
                epr = max(m["E_pr_tot"], 1e-300)
                if Pr is None:
                    xf = tf = wf = dm = 0.0
                    dth = 0.0
                else:
                    xf = m["x2_pr"] / epr
                    tf = m["e_t_pr"] / epr
                    wf = m["e_W_pr"] / epr
                    dm = (m["x2_pr"] - m["e_t_pr"]) / epr
                    dth = float(((m["th_pr0"] - m["th_bg0"]) + np.pi) % (2 * np.pi) - np.pi)
                bg_rat = m["x2_bg"] / max(m["r2_bg"], 1e-300)
                log(
                    f"  {st:3d} | {str(m['tan3']):<9} | {xf:9.5f} | {tf:9.5f} | {wf:9.5f} | "
                    f"{dm:+10.5f} | {bg_rat:10.6f} | {m['th_bg0']:+8.4f} | {dth:+8.4f}"
                )
            if st < 20:
                U, _ = step_tri(U)

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_null_cone_readout_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
