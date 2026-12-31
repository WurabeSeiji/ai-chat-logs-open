#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
36 節「作りこみなしのモデルでは、非線形の強さの調節が任意パラメータか」で
Gemini が報告した数値計算の書き起こしと再現の試み（2026-12-31）

Gemini のシミュレータ本体は記録に残っていない。清書と、ブラウザから取った原文の
36 節（と 37・38 節の振り返りの記述）から、モデルを書き起こした。

実行:  python3 このファイル   （引数なし。乱数なし。全結果を作り直す）

----------------------------------------------------------------------
(a) 本文のどの式を使ったか
----------------------------------------------------------------------
  モード②「共有曲率の非線形」: 本文の表の式
        ∇²Φ = g ( |ψ|² − ρ̄ )          （ρ̄ は閉じた空間全体の |ψ|² の平均）
  モード①「純粋な局所非線形のみ」: 本文の表の式
        V = − g_eff |ψ|²
  どちらも「閉じた周期空間（トーラス）上で、複素波動場 ψ(x, y) だけを時間発展させ、
  読み出し層が波の山のピーク位置だけを後からトレース」（本文）。
  38 節で Gemini はこのシミュレータを「作り込みなしシミュレータ（シュレーディンガー型）」
  「ω ∝ k²（2次分散）」と呼んでいるので、時間発展はシュレーディンガー型とした:
        i ∂ψ/∂t = − (1/2) ∇²ψ + Φ ψ        （モード②）
        i ∂ψ/∂t = − (1/2) ∇²ψ − g_eff |ψ|² ψ （モード①）

----------------------------------------------------------------------
(b) 本文に書かれていて使ったパラメータ
----------------------------------------------------------------------
  ・格子 64 × 64、周期境界（トーラス）
  ・2 つの凝縮体（波束）。初期条件として相対的な回転（位相の傾き k0）を入れる
    （本文は k0 の値を書いていない）
  ・g = 10（拡散）、g = 40（凝縮・公転）、g = 85（引き込み・合体）
  ・読み出しは |ψ|² の山のピーク位置

----------------------------------------------------------------------
(c) 本文に無く、自分で置いたもの（Gemini の結果に合わせる調整はしていない。
    下の値は走らせる前に決め、走らせた後に変えていない）
----------------------------------------------------------------------
  1. 運動項の係数 1/2（本文に式が無い。係数を 1 にした式
     i∂tψ = −∇²ψ + Φψ は、時間を 2 倍に取り直すと g → g/2 の本式と同じになる。
     つまり係数 1 の流儀なら、下で出る g の境目は 2 倍の値になる）。
  2. 全体の量 M = ∫|ψ|² dx dy = 1（各波束 m = 0.5）。本文の無次元数は
     λ = g M L^(2−d) で、2 次元では λ = g M。M = 1 と置くと Gemini の g が
     そのまま λ になる。Gemini の M は記録に無いので、Gemini の g = 10・40・85 と
     ここでの g が同じ λ を指す保証は無い。
     初期の重なりのため実際の M は 1 からわずかにずれる（規格化のやり直しはしない。
     実際の値をログに出す）。
  3. 箱の一辺 L = 16（格子刻み dx = 0.25）。2 次元のこの系は長さの取り直しで
     形が変わらない（λ = gM が L によらない）ので、L は波束が格子で解像できるように
     置いただけ。統合版 HTML は格子刻み 1 の 1 次元計算で、この 2 次元の計算に当たる
     ものは入っていなかった（タブ 3 は 1 次元の φ⁴ と DBI）。HTML から取った値は無い。
  4. 初期条件 A（基準）: ガウス波束 2 個。
        ψ = Σ_{s=±1} sqrt(m/(πσ²)) exp(−|r − s(d/2) x̂|² / (2σ²)) exp(i s k0 y)
     間隔 d = 4（= L/4）。幅 σ と位相の傾き k0 は、本文が「形を保って公転」と言う
     g = 40 を基準に、点状の質量 2 個の見積もりの式で 1 回だけ決めた:
        σ² = 4π / (g_ref m)      （2 次元の自己重力のビリアル釣り合い 2K = g m²/(4π)）
        k0² = g_ref m / (4π)     （対数ポテンシャルの円軌道の速さ。間隔によらない）
     g_ref = 40、m = 0.5 で σ = 0.7927、k0 = 1.2616。
     つまり初期条件 A は「g = 40 で釣り合うはず」の形に組んである。g = 40 で
     回り合うこと自体は、この組み方からの帰結であって独立な確認ではない。
     確かめているのは (i) 波の場として本当に形を保って回るか、(ii) 同じ初期条件のまま
     g だけを 10・85 にしたとき拡散・合体になるか、である。
  5. 初期条件 B（g = 40 を使わない別の置き方）: σ = 1.0、k0 = 1.0、d = 4。
     g の境目が初期条件でどれだけ動くかを見るために並べた。
  6. 積分法: スプリットステップ・フーリエ法（Strang 分割、2 次）。
     運動項は波数空間で厳密、ポテンシャル項は実空間で位相を回すだけ。
     ポアソンの式は FFT で解く（Φ_k = − g ρ_k / k²、k = 0 の成分を 0 に置く。
     これが本文の「平均 ρ̄ を引く」に当たる）。
     時間刻み dt = 0.01、走行時間 T = 40（g = 40 の円軌道の見積もり周期
     2π(d/2)/k0 = 9.96 の約 4 周）。
  7. 減衰項・吸収境界・途中の規格化・フィルタは入れていない。
  8. 読み出し（山の追跡）: 初期条件は原点（格子点 N/2, N/2）について点対称
     ψ(−r) = ψ(r) で、式もこの対称性を保つので、山 B は常に山 A の点対称の位置にある。
     山 A は「前回の位置から半径 1.0 以内で |ψ|² が最大の格子点」を追い、
     放物線で格子刻み以下に補正する。間隔 = 2|r_A|（周期の最短像）。
     回った角度 = r_A の向きの累積。
     山のまわり半径 2.0（= d/2）の円の中の量 m_disc と、その中の rms 幅 w を測る。
     全体の広がりは参加面積 A_p = M² / ∫|ψ|⁴ で測る（山の追跡によらない量）。
  9. ふるまいの判定（走行の最後の 20% の時間平均で。規則は走らせる前に固定）:
        合体: 間隔の平均 < 1.0 かつ m_disc の平均 > 0.6
        拡散: m_disc の平均 < 0.25（初期の約半分を失った）
        公転: 上のどちらでもなく、累積の角度 ≥ 2π
        その他: どれでもない
     合体したあとは山が中心に落ちるので、「回った角度」は中心付近の山の揺れを拾うだけで
     意味を持たない（公転と判定された走行でだけ読む）。
 10. 確認用の追加計算: dt を半分にした計算、格子を 128 × 128 にした計算
     （g = 10・40・85、初期条件 A）。本文には無い。

出力（このプログラムと同じフォルダ、先頭 sec36_）:
  *_results.json          全走行の要約数値
  *_timeseries_g10_g40_g85.csv   3 つの g の時系列
  *_log.txt               標準出力の写し
  *_fig1_density_snapshots.png / *_fig2_timeseries.png /
  *_fig3_g_scan.png / *_fig4_local_nonlinearity.png
"""
import json
import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "sec36_schroedinger_poisson_two_condensates_on_64x64_torus_g_scan_diffuse_orbit_merge")


class Tee:
    def __init__(self, path):
        self.f = open(path, "w", encoding="utf-8")
        self.out = sys.stdout

    def write(self, s):
        self.out.write(s)
        self.f.write(s)

    def flush(self):
        self.out.flush()
        self.f.flush()


# ---------------------------------------------------------------- パラメータ
L = 16.0
N_MAIN = 64
M_EACH = 0.5
D_SEP = 4.0
G_REF = 40.0
SIGMA_A = float(np.sqrt(4 * np.pi / (G_REF * M_EACH)))
K0_A = float(np.sqrt(G_REF * M_EACH / (4 * np.pi)))
SIGMA_B, K0_B = 1.0, 1.0
DT = 0.01
T_END = 40.0
REC_EVERY = 5            # 0.05 ごとに読み出し
R_TRACK = 1.0
R_DISC = 2.0
G_SCAN = [0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 70, 85, 100, 120, 150]


def make_grid(n):
    dx = L / n
    x = (np.arange(n) - n // 2) * dx
    X, Y = np.meshgrid(x, x, indexing="ij")
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    K2 = KX ** 2 + KY ** 2
    return dx, x, X, Y, K2


def initial_psi(X, Y, sigma, k0):
    psi = np.zeros_like(X, dtype=complex)
    for s in (+1, -1):
        r2 = (X - s * D_SEP / 2) ** 2 + Y ** 2
        psi += np.sqrt(M_EACH / (np.pi * sigma ** 2)) * np.exp(-r2 / (2 * sigma ** 2)) * np.exp(1j * s * k0 * Y)
    return psi


def wrap(v):
    """周期の最短像（−L/2 以上 L/2 未満）"""
    return (v + L / 2) % L - L / 2


def run(mode, g, sigma, k0, n=N_MAIN, dt=DT, t_end=T_END, snap_times=()):
    """mode: 'poisson'（モード②）か 'local'（モード①）"""
    dx, x, X, Y, K2 = make_grid(n)
    psi = initial_psi(X, Y, sigma, k0)
    kin = np.exp(-0.5j * K2 * dt)
    inv_k2 = np.zeros_like(K2)
    inv_k2[K2 > 0] = 1.0 / K2[K2 > 0]      # ポアソンの式の逆演算子。k=0 は 0（平均を引く）

    def potential(rho):
        if mode == "poisson":
            return np.real(np.fft.ifft2(-g * np.fft.fft2(rho) * inv_k2))
        return -g * rho

    def energy(psi):
        rho = np.abs(psi) ** 2
        pk = np.fft.fft2(psi)
        kin_e = 0.5 * np.sum(K2 * np.abs(pk) ** 2) / n ** 2 * dx * dx
        pot_e = 0.5 * np.sum(potential(rho) * rho) * dx * dx
        return float(kin_e + pot_e)

    # 追跡用の円内の格子点の相対番号
    rt = int(np.ceil(R_TRACK / dx))
    off_t = [(i, j) for i in range(-rt, rt + 1) for j in range(-rt, rt + 1) if (i * i + j * j) * dx * dx <= R_TRACK ** 2 + 1e-12]
    off_t = np.array(off_t)
    rd = int(np.ceil(R_DISC / dx))
    off_d = np.array([(i, j) for i in range(-rd, rd + 1) for j in range(-rd, rd + 1)])

    pos = np.array([D_SEP / 2, 0.0])     # 山 A の位置（箱の中心を原点）
    angle_prev = np.arctan2(pos[1], pos[0])
    angle_cum = 0.0

    def readout(psi, pos):
        rho = np.abs(psi) ** 2
        ic = int(np.round(pos[0] / dx)) + n // 2
        jc = int(np.round(pos[1] / dx)) + n // 2
        ii = (ic + off_t[:, 0]) % n
        jj = (jc + off_t[:, 1]) % n
        m = int(np.argmax(rho[ii, jj]))
        ip, jp = int(ii[m]), int(jj[m])
        # 放物線で格子刻み以下に補正
        sub = []
        for axis in (0, 1):
            if axis == 0:
                yl, yc, yr = rho[(ip - 1) % n, jp], rho[ip, jp], rho[(ip + 1) % n, jp]
            else:
                yl, yc, yr = rho[ip, (jp - 1) % n], rho[ip, jp], rho[ip, (jp + 1) % n]
            den = yl - 2 * yc + yr
            s = 0.5 * (yl - yr) / den if den < -1e-300 else 0.0
            sub.append(min(0.5, max(-0.5, s)))
        px = wrap((ip - n // 2 + sub[0]) * dx)
        py = wrap((jp - n // 2 + sub[1]) * dx)
        # 円内の量と rms 幅
        di = (ip + off_d[:, 0]) % n
        dj = (jp + off_d[:, 1]) % n
        rx = (off_d[:, 0] - sub[0]) * dx
        ry = (off_d[:, 1] - sub[1]) * dx
        r2 = rx ** 2 + ry ** 2
        inside = r2 <= R_DISC ** 2
        w = rho[di, dj][inside]
        m_disc = float(np.sum(w) * dx * dx)
        width = float(np.sqrt(np.sum(w * r2[inside]) / np.sum(w)))
        mass = float(np.sum(rho) * dx * dx)
        a_part = float(mass ** 2 / (np.sum(rho ** 2) * dx * dx))
        return np.array([px, py]), float(rho[ip, jp]), m_disc, width, a_part, mass, float(rho.max())

    nsteps = int(round(t_end / dt))
    rec = {k: [] for k in ("t", "x", "y", "sep", "angle", "peak", "m_disc", "width", "a_part", "mass", "rho_max")}
    snaps = {}
    snap_steps = {int(round(ts / dt)): ts for ts in snap_times}
    e0 = energy(psi)

    def record(step):
        nonlocal pos, angle_prev, angle_cum
        pos, peak, m_disc, width, a_part, mass, rho_max = readout(psi, pos)
        ang = np.arctan2(pos[1], pos[0])
        if np.hypot(pos[0], pos[1]) > 0.5 * dx:        # 中心に落ちているときは角度を進めない
            dth = (ang - angle_prev + np.pi) % (2 * np.pi) - np.pi
            angle_cum += dth
            angle_prev = ang
        sep = float(np.hypot(wrap(2 * pos[0]), wrap(2 * pos[1])))
        for k, v in zip(rec.keys(), (step * dt, pos[0], pos[1], sep, angle_cum, peak, m_disc, width, a_part, mass, rho_max)):
            rec[k].append(float(v))

    record(0)
    if 0 in snap_steps:
        snaps[0.0] = np.abs(psi) ** 2
    # Strang 分割: ポテンシャル半歩 → 運動 1 歩 → ポテンシャル半歩
    for step in range(1, nsteps + 1):
        rho = np.abs(psi) ** 2
        psi = psi * np.exp(-0.5j * dt * potential(rho))
        psi = np.fft.ifft2(kin * np.fft.fft2(psi))
        rho = np.abs(psi) ** 2
        psi = psi * np.exp(-0.5j * dt * potential(rho))
        if step % REC_EVERY == 0:
            record(step)
        if step in snap_steps:
            snaps[snap_steps[step]] = np.abs(psi) ** 2
    e1 = energy(psi)

    t = np.array(rec["t"])
    tail = t >= 0.8 * t_end
    summ = {
        "mode": mode, "g": g, "sigma": sigma, "k0": k0, "n": n, "dt": dt, "t_end": t_end,
        "mass_initial": rec["mass"][0], "mass_final": rec["mass"][-1],
        "energy_initial": e0, "energy_final": e1,
        "energy_rel_drift": (e1 - e0) / abs(e0) if e0 != 0 else None,
        "sep_initial": rec["sep"][0],
        "sep_min": float(np.min(rec["sep"])), "sep_max": float(np.max(rec["sep"])),
        "sep_tail_mean": float(np.mean(np.array(rec["sep"])[tail])),
        "m_disc_initial": rec["m_disc"][0],
        "m_disc_min": float(np.min(rec["m_disc"])),
        "m_disc_tail_mean": float(np.mean(np.array(rec["m_disc"])[tail])),
        "width_initial": rec["width"][0],
        "width_tail_mean": float(np.mean(np.array(rec["width"])[tail])),
        "a_part_initial": rec["a_part"][0],
        "a_part_tail_mean": float(np.mean(np.array(rec["a_part"])[tail])),
        "a_part_max": float(np.max(rec["a_part"])),
        "rho_max_initial": rec["rho_max"][0],
        "rho_max_max": float(np.max(rec["rho_max"])),
        "rho_max_tail_mean": float(np.mean(np.array(rec["rho_max"])[tail])),
        "angle_total_rad": rec["angle"][-1],
        "turns_total": rec["angle"][-1] / (2 * np.pi),
    }
    # 最初に間隔が 1.0 を切った時刻
    below = np.where(np.array(rec["sep"]) < 1.0)[0]
    summ["t_first_sep_below_1"] = float(t[below[0]]) if len(below) else None
    if summ["sep_tail_mean"] < 1.0 and summ["m_disc_tail_mean"] > 0.6:
        summ["label"] = "merge"
    elif summ["m_disc_tail_mean"] < 0.25:
        summ["label"] = "diffuse"
    elif abs(summ["angle_total_rad"]) >= 2 * np.pi:
        summ["label"] = "orbit"
    else:
        summ["label"] = "other"
    return summ, rec, snaps


LABEL_JA = {"merge": "合体", "diffuse": "拡散", "orbit": "公転", "other": "その他"}


def line(s):
    return ("g=%6.1f  判定=%-4s  間隔: 初期%.3f 最小%.3f 最大%.3f 終盤平均%.3f | 円内の量: 初期%.3f 最小%.3f 終盤平均%.3f | "
            "rms幅: 初期%.3f 終盤%.3f | 参加面積: 初期%.2f 終盤%.2f | 最大密度: 初期%.4f 最大%.4f | 回転 %.2f 周 | "
            "エネルギーのずれ %.1e | M=%.6f | 間隔が初めて1.0を切る時刻 %s"
            % (s["g"], LABEL_JA[s["label"]], s["sep_initial"], s["sep_min"], s["sep_max"], s["sep_tail_mean"],
               s["m_disc_initial"], s["m_disc_min"], s["m_disc_tail_mean"], s["width_initial"], s["width_tail_mean"],
               s["a_part_initial"], s["a_part_tail_mean"], s["rho_max_initial"], s["rho_max_max"],
               s["turns_total"], s["energy_rel_drift"], s["mass_initial"], s["t_first_sep_below_1"]))


def main():
    sys.stdout = Tee(BASE + "_log.txt")
    t_start = time.time()
    print("36 節の再現: シュレーディンガー・ポアソン型、64x64 トーラス、2 つの凝縮体")
    print("L=%.1f  N=%d  dx=%.4f  dt=%.4f  T=%.1f  間隔 d=%.1f  各波束の量 m=%.2f" % (L, N_MAIN, L / N_MAIN, DT, T_END, D_SEP, M_EACH))
    print("初期条件 A: sigma=%.4f  k0=%.4f  （g_ref=40 の見積もり式から。見積もり周期 %.3f）" % (SIGMA_A, K0_A, 2 * np.pi * (D_SEP / 2) / K0_A))
    print("初期条件 B: sigma=%.4f  k0=%.4f  （g を参照しない置き方）" % (SIGMA_B, K0_B))
    print("参加面積の上限（一様） L^2 = %.1f" % (L * L))
    results = {"parameters": {"L": L, "N": N_MAIN, "dt": DT, "t_end": T_END, "d": D_SEP, "m_each": M_EACH,
                              "sigma_A": SIGMA_A, "k0_A": K0_A, "sigma_B": SIGMA_B, "k0_B": K0_B,
                              "r_track": R_TRACK, "r_disc": R_DISC, "g_ref_for_initial_condition_A": G_REF}}

    # ---- 1. 本文の 3 つの g（モード②、初期条件 A）
    print("\n[1] モード② 共有曲率の非線形、初期条件 A、本文の g = 10, 40, 85")
    snap_times = (0.0, 5.0, 10.0, 20.0, 40.0)
    main3 = {}
    for g in (10.0, 40.0, 85.0):
        s, rec, snaps = run("poisson", g, SIGMA_A, K0_A, snap_times=snap_times)
        main3[g] = (s, rec, snaps)
        print(line(s))
        print("        最初に間隔が 1.0 を切った時刻: %s" % s["t_first_sep_below_1"])
    results["mode2_ic_A_main"] = [main3[g][0] for g in (10.0, 40.0, 85.0)]

    # 時系列 CSV
    with open(BASE + "_timeseries_g10_g40_g85.csv", "w", encoding="utf-8") as f:
        f.write("g,t,x_A,y_A,separation,angle_cum_rad,peak_density,m_disc,rms_width,participation_area,mass,rho_max\n")
        for g in (10.0, 40.0, 85.0):
            rec = main3[g][1]
            for i in range(len(rec["t"])):
                f.write("%g,%.3f,%.5f,%.5f,%.5f,%.5f,%.6f,%.6f,%.5f,%.4f,%.8f,%.6f\n" % (
                    g, rec["t"][i], rec["x"][i], rec["y"][i], rec["sep"][i], rec["angle"][i], rec["peak"][i],
                    rec["m_disc"][i], rec["width"][i], rec["a_part"][i], rec["mass"][i], rec["rho_max"][i]))

    # 時刻ごとの値（ログ用）
    for g in (10.0, 40.0, 85.0):
        rec = main3[g][1]
        print("  g=%g の時系列（t, 間隔, 回転[周], 円内の量, rms幅, 参加面積, 最大密度）" % g)
        for tt in (0, 2, 4, 6, 8, 10, 15, 20, 25, 30, 35, 40):
            i = int(round(tt / (DT * REC_EVERY)))
            print("    t=%5.1f  %.3f  %+.3f  %.3f  %.3f  %7.2f  %.4f" % (
                rec["t"][i], rec["sep"][i], rec["angle"][i] / (2 * np.pi), rec["m_disc"][i], rec["width"][i], rec["a_part"][i], rec["rho_max"][i]))

    # ---- 2. 確認: dt 半分、格子 128
    print("\n[2] 確認（本文に無い追加）: dt を半分 / 格子 128x128、初期条件 A")
    checks = []
    for g in (10.0, 40.0, 85.0):
        s, _, _ = run("poisson", g, SIGMA_A, K0_A, dt=DT / 2)
        print("  dt=%.4f  N=64   " % (DT / 2) + line(s))
        checks.append(s)
        s, _, _ = run("poisson", g, SIGMA_A, K0_A, n=128)
        print("  dt=%.4f  N=128  " % DT + line(s))
        checks.append(s)
    results["mode2_ic_A_convergence_checks"] = checks

    # ---- 3. g を粗く振る（初期条件 A と B）
    scans = {}
    for name, sg, k0 in (("A", SIGMA_A, K0_A), ("B", SIGMA_B, K0_B)):
        print("\n[3-%s] モード② g を粗く振る、初期条件 %s (sigma=%.4f, k0=%.4f)" % (name, name, sg, k0))
        out = []
        for g in G_SCAN:
            s, _, _ = run("poisson", float(g), sg, k0)
            out.append(s)
            print(line(s))
        scans[name] = out
        results["mode2_ic_%s_g_scan" % name] = out
        labs = [(s["g"], LABEL_JA[s["label"]]) for s in out]
        print("  判定の並び: " + "  ".join("%g:%s" % p for p in labs))

    # ---- 4. モード① 局所非線形
    print("\n[4] モード① 純粋な局所非線形 V = -g_eff |psi|^2、初期条件 A")
    print("    （2 次元の集束型では、1 つの波束の量 m に対し g_eff*m が約 5.85 を超えると自己崩壊する（タウンズ解の値）。m=0.5 なら g_eff 約 11.7）")
    local = []
    local_rec = {}
    for g in (0.0, 5.0, 10.0, 40.0, 85.0):
        s, rec, _ = run("local", g, SIGMA_A, K0_A, t_end=10.0)
        local.append(s)
        local_rec[g] = rec
        # 直進からのずれ: x は 2.0 のまま、y は k0*t（周期で折り返し）。
        # 自由な波束は幅が sqrt(sigma^2 + t^2/sigma^2) で広がり、t=3 で約 3.9（箱の 1/4）になるので、
        # 山の追跡に意味があるのは初めのうちだけ。ずれは t <= 3 の範囲で測る。
        t = np.array(rec["t"])
        early = t <= 3.0
        dev_x = np.max(np.abs(np.array(rec["x"])[early] - D_SEP / 2))
        dev_y = np.max(np.abs(wrap(np.array(rec["y"])[early] - K0_A * t[early])))
        s["max_dev_from_straight_x_t_le_3"] = float(dev_x)
        s["max_dev_from_straight_y_t_le_3"] = float(dev_y)
        imax = int(np.argmax(rec["rho_max"]))
        s["t_of_rho_max_max"] = float(t[imax])
        print("g_eff=%5.1f  直進からのずれ(t<=3): x 最大 %.3f, y 最大 %.3f | 円内の量: 初期%.3f 終盤%.3f | rms幅: 初期%.3f 終盤%.3f | "
              "最大密度: 初期%.4f 最大%.4f（比 %.1f、時刻 %.2f） | エネルギーのずれ %.1e" % (
                  g, dev_x, dev_y, s["m_disc_initial"], s["m_disc_tail_mean"], s["width_initial"], s["width_tail_mean"],
                  s["rho_max_initial"], s["rho_max_max"], s["rho_max_max"] / s["rho_max_initial"], s["t_of_rho_max_max"], s["energy_rel_drift"]))
        for tt in (0, 0.5, 1, 1.5, 2, 3, 5, 10):
            i = int(round(tt / (DT * REC_EVERY)))
            print("      t=%4.1f  x_A=%+.3f  y_A=%+.3f  (k0*t を折り返した値 %+.3f)  円内の量 %.3f  rms幅 %.3f  最大密度 %.4f" % (
                rec["t"][i], rec["x"][i], rec["y"][i], wrap(K0_A * rec["t"][i]), rec["m_disc"][i], rec["width"][i], rec["rho_max"][i]))
    results["mode1_local_ic_A"] = local

    with open(BASE + "_results.json", "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=1)

    # ---------------------------------------------------------------- 図
    ext = [-L / 2, L / 2, -L / 2, L / 2]
    fig, axes = plt.subplots(3, len(snap_times), figsize=(3.0 * len(snap_times), 9.4))
    for r, g in enumerate((10.0, 40.0, 85.0)):
        snaps = main3[g][2]
        for c, ts in enumerate(snap_times):
            ax = axes[r, c]
            rho = snaps[ts]
            ax.imshow(rho.T, origin="lower", extent=ext, cmap="viridis", vmin=0, vmax=rho.max())
            ax.set_title("g=%g  t=%g  max=%.3f" % (g, ts, rho.max()), fontsize=9)
            ax.set_xticks([-8, 0, 8]); ax.set_yticks([-8, 0, 8])
    fig.suptitle("Sec.36 mode 2 (Schroedinger-Poisson on 64x64 torus), |psi|^2, each panel scaled to its own max", fontsize=10)
    fig.tight_layout()
    fig.savefig(BASE + "_fig1_density_snapshots.png", dpi=130)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    cols = {10.0: "#1f77b4", 40.0: "#2ca02c", 85.0: "#d62728"}
    for g in (10.0, 40.0, 85.0):
        rec = main3[g][1]
        t = np.array(rec["t"])
        axes[0, 0].plot(t, rec["sep"], color=cols[g], label="g=%g" % g, lw=1)
        axes[0, 1].plot(t, np.array(rec["angle"]) / (2 * np.pi), color=cols[g], label="g=%g" % g, lw=1)
        axes[1, 0].plot(t, rec["m_disc"], color=cols[g], label="g=%g" % g, lw=1)
        axes[1, 1].plot(t, rec["a_part"], color=cols[g], label="g=%g" % g, lw=1)
    axes[0, 0].set_ylabel("separation of the two tracked peaks"); axes[0, 0].axhline(D_SEP, color="gray", lw=0.5, ls=":")
    axes[0, 1].set_ylabel("cumulative rotation of peak A [turns]")
    axes[1, 0].set_ylabel("mass inside disc r<2 around peak A (initial 0.5)")
    axes[1, 1].set_ylabel("participation area M^2 / int|psi|^4  (box = 256)"); axes[1, 1].set_yscale("log")
    for ax in axes.flat:
        ax.set_xlabel("t"); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    fig.suptitle("Sec.36 mode 2, initial condition A (sigma=%.3f, k0=%.3f, d=4, M=1)" % (SIGMA_A, K0_A), fontsize=10)
    fig.tight_layout()
    fig.savefig(BASE + "_fig2_timeseries.png", dpi=130)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    mk = {"diffuse": "o", "orbit": "s", "merge": "^", "other": "x"}
    lc = {"diffuse": "#1f77b4", "orbit": "#2ca02c", "merge": "#d62728", "other": "gray"}
    for name, ls in (("A", "-"), ("B", "--")):
        out = scans[name]
        gs = [s["g"] for s in out]
        for ax, key, yl in ((axes[0, 0], "sep_tail_mean", "separation, mean over last 20%"),
                            (axes[0, 1], "m_disc_tail_mean", "disc mass, mean over last 20%"),
                            (axes[1, 0], "turns_total", "total rotation [turns]"),
                            (axes[1, 1], "a_part_tail_mean", "participation area, last 20%")):
            ax.plot(gs, [s[key] for s in out], ls, color="k", lw=0.7, label="IC " + name)
            for s in out:
                ax.plot(s["g"], s[key], mk[s["label"]], color=lc[s["label"]], ms=7, mfc=(lc[s["label"]] if name == "A" else "none"))
            ax.set_ylabel(yl); ax.set_xlabel("g"); ax.grid(alpha=0.3)
    axes[1, 1].set_yscale("log")
    for gg in (10, 40, 85):
        for ax in axes.flat:
            ax.axvline(gg, color="orange", lw=0.6, ls=":")
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker=mk[k], color=lc[k], ls="", label=k) for k in ("diffuse", "orbit", "merge", "other")]
    hs += [Line2D([], [], color="k", ls="-", label="IC A (filled)"), Line2D([], [], color="k", ls="--", label="IC B (open)")]
    axes[0, 0].legend(handles=hs, fontsize=8)
    fig.suptitle("Sec.36 mode 2: coarse scan of g (orange dotted = Gemini's 10, 40, 85)", fontsize=10)
    fig.tight_layout()
    fig.savefig(BASE + "_fig3_g_scan.png", dpi=130)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    for g in (0.0, 5.0, 10.0, 40.0, 85.0):
        rec = local_rec[g]
        t = np.array(rec["t"])
        axes[0].plot(t, rec["x"], lw=1, label="g_eff=%g" % g)
        axes[1].plot(t, rec["rho_max"], lw=1, label="g_eff=%g" % g)
        axes[2].plot(t, rec["m_disc"], lw=1, label="g_eff=%g" % g)
    axes[0].set_ylabel("x of peak A (straight line = 2.0)")
    axes[1].set_ylabel("max |psi|^2"); axes[1].set_yscale("log")
    axes[2].set_ylabel("disc mass around peak A")
    for ax in axes:
        ax.set_xlabel("t"); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    fig.suptitle("Sec.36 mode 1 (local nonlinearity V=-g_eff|psi|^2), initial condition A", fontsize=10)
    fig.tight_layout()
    fig.savefig(BASE + "_fig4_local_nonlinearity.png", dpi=130)
    plt.close(fig)

    print("\n実行時間 %.1f 秒" % (time.time() - t_start))


if __name__ == "__main__":
    main()
