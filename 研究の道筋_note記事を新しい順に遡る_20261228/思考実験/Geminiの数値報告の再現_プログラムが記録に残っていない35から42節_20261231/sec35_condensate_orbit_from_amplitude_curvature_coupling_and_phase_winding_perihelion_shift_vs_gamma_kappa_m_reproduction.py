#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
35 節「試しにシンプルなモデルを作る ― A と R の結合と、中心位相の回転だけの軌道」で
Gemini が報告した数値・ふるまいを、本文の式から書き起こして確かめるプログラム。

実行: python3 このファイル   （引数なし。乱数なし。出力は同じフォルダに上書き保存）

(a) 本文のどの式を使ったか
    - 重なり振幅の強度        A^2(r) = 1/r
    - 時間の目盛り            B(A)  = 1 - 2 κ A^2 + 2 (1-γ) κ^2 A^4
    - 空間の目盛り            G_s(A) = 1 - 2 γ κ A^2
    - 保存量（分散関係の解）  H(r, k_r) = sqrt( B (1 + G_s k_r^2 + m^2/r^2) )
    - 運動の式                dr/dτ = G_s k_r,  dθ/dτ = m/r^2,  dt/dτ = H/B
    - γ=1 の有効ポテンシャルの 3 項  -2κ/r + m^2/r^2 - 2κ m^2/r^3
      （軌道に沿って (dr/dτ)^2 = H^2 - 1 + 2κ/r - m^2/r^2 + 2κ m^2/r^3 が成り立つかを数値で確認）

(b) 本文（35 節）に書かれていて使ったパラメータ
    - γ = 1.0, 0.0, -1.0
    - κ → 0.05（弱結合）
    - 崩壊の判定の言葉「ホライゾン（B ≤ 0）」
    これ以外の値（κ と m の基準値、初期位置、刻み）は 35 節の本文に無い。

(c) 本文に無く、自分で置いたもの
  [統合版 HTML（43 節、タブ 1「凝縮体軌道 & GR 監査」）から取ったもの]
    - 既定値 κ = 0.45, γ = 1.0, m = 2.2
    - 初期条件 r = 14.0, k_r = 0, θ = 0
    - 積分法: 古典的 4 次ルンゲ・クッタ、刻み dτ = 0.04
    - k_r の式: dk_r/dτ = -(1/(2B)) [ B'(1 + G_s k_r^2 + m^2/r^2) + B (G_s' k_r^2 - 2 m^2/r^3) ]
      （本文は k_r の式を書いていない。H を保存量とするハミルトンの式
        dk_r/dt = -∂H/∂r に dt/dτ = H/B を掛けたもので、HTML の t1Derivs と同じ式）
    - 近日点の検出: dr/dτ が負から正に変わる歩を線形補間（HTML の t1Step と同じ）
    - 1 周あたりの移動 = 相続く近日点の θ の差 - 2π
    - 崩壊の判定: r ≤ 2.1 κ または B ≤ 0.04 または G_s ≤ 0.04（HTML と同じ。
      本文の「B ≤ 0」より手前で止める安全停止）
    - 比較に使う 1PN の式 Δφ = 2π (1+2γ) κ^2 / m^2 と GR の式 6π κ^2/m^2
      （HTML の t1UpdateUI。前者は 40 節の本文にもある）
    - スライダーの範囲 κ: 0.05〜0.70, m: 1.60〜3.20
  [このプログラムで独自に置いたもの]
    - 近日点を数える個数（6 個で打ち切り）、歩数の上限、脱出の判定（r > 2000 で「束縛されない」）
    - RK4 と独立な検算: 転回点のあいだの求積
        Δθ(1 往復) = 2 ∫ (m/r^2) / sqrt( G_s (E0^2/B - 1 - m^2/r^2) ) dr
      を r = c - d cos φ と置いて中点則（20000 点）で計算
    - 弱結合の走査のやり方: HTML の初期条件のまま κ だけ下げると軌道が束縛されなくなる
      （下の走査 C で示す）。そこで、ニュートン極限の軌道の形（半直弦 p = m^2/κ）を
      既定値と同じ p = 2.2^2/0.45 に保つよう m = sqrt(p κ) と置いて κ を下げる走査 B を加えた。
      これは本文にも HTML にも無い、こちらの置き方である（m は HTML のスライダー範囲の外に出る）。
    - 走査する κ, m, γ の値の組
  割り算・規格化・減衰項は足していない。Gemini の数値に合わせるためのパラメータ調整もしていない。
"""
import csv
import json
import math
import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = "sec35_condensate_orbit_from_amplitude_curvature_coupling_and_phase_winding_perihelion_shift_vs_gamma_kappa_m_reproduction"
LOG_PATH = os.path.join(HERE, BASE + "_run_log.txt")
JSON_PATH = os.path.join(HERE, BASE + "_results.json")
CSV_PATH = os.path.join(HERE, BASE + "_all_runs.csv")
PNG_PATH = os.path.join(HERE, BASE + "_figure.png")

_log_lines = []


def log(s=""):
    print(s)
    _log_lines.append(s)


# ---- HTML 既定値 -----------------------------------------------------------
KAPPA0, GAMMA0, M0 = 0.45, 1.0, 2.2
R0, KR0, TH0 = 14.0, 0.0, 0.0
DTAU = 0.04
# ---- 独自に置いたもの -------------------------------------------------------
N_PERI = 6
MAX_STEPS = 1_500_000
R_ESCAPE = 2000.0
P_SHAPE = M0 * M0 / KAPPA0  # 走査 B で保つ半直弦


def B_of(r, k, g):
    return 1 - 2 * k / r + 2 * (1 - g) * k * k / (r * r)


def Gs_of(r, k, g):
    return 1 - 2 * g * k / r


def H_of(r, kr, k, g, m):
    inside = B_of(r, k, g) * (1 + Gs_of(r, k, g) * kr * kr + m * m / (r * r))
    return math.sqrt(inside) if inside > 0 else float("nan")


def derivs(r, kr, k, g, m):
    B = 1 - 2 * k / r + 2 * (1 - g) * k * k / (r * r)
    Gs = 1 - 2 * g * k / r
    Bp = 2 * k / (r * r) - 4 * (1 - g) * k * k / (r * r * r)
    Gsp = 2 * g * k / (r * r)
    m2 = m * m
    dr = Gs * kr
    dkr = -(1 / (2 * B)) * (Bp * (1 + Gs * kr * kr + m2 / (r * r)) + B * (Gsp * kr * kr - 2 * m2 / (r * r * r)))
    dth = m / (r * r)
    return dr, dkr, dth


def run_orbit(k, g, m, r0=R0, n_peri=N_PERI, keep_trail=False, dtau=DTAU):
    """RK4 で進める。戻り値は結果の dict。"""
    r, kr, th = r0, KR0, TH0
    E0 = H_of(r, kr, k, g, m)
    res = dict(kappa=k, gamma=g, m=m, r0=r0, dtau=dtau, E0=E0)
    peri = []
    trail = [(r, th)] if keep_trail else None
    prev_dr = 0.0
    max_errH = 0.0
    max_err_veff = 0.0  # γ=1 のときだけ意味がある
    rmin, rmax = r, r
    tau = 0.0
    t_ext = 0.0
    status = "max_steps"
    if (not math.isfinite(E0)) or B_of(r, k, g) <= 0.04 or Gs_of(r, k, g) <= 0.04:
        status = "collapsed_at_start"
        n = 0
    else:
        for n in range(1, MAX_STEPS + 1):
            a1 = derivs(r, kr, k, g, m)
            a2 = derivs(r + 0.5 * dtau * a1[0], kr + 0.5 * dtau * a1[1], k, g, m)
            a3 = derivs(r + 0.5 * dtau * a2[0], kr + 0.5 * dtau * a2[1], k, g, m)
            a4 = derivs(r + dtau * a3[0], kr + dtau * a3[1], k, g, m)
            nr = r + (dtau / 6) * (a1[0] + 2 * a2[0] + 2 * a3[0] + a4[0])
            nkr = kr + (dtau / 6) * (a1[1] + 2 * a2[1] + 2 * a3[1] + a4[1])
            nth = th + (dtau / 6) * (a1[2] + 2 * a2[2] + 2 * a3[2] + a4[2])
            if (not math.isfinite(nr)) or (not math.isfinite(nkr)) or nr <= 2.1 * k \
                    or B_of(nr, k, g) <= 0.04 or Gs_of(nr, k, g) <= 0.04:
                status = "collapsed"
                break
            cur_dr = Gs_of(nr, k, g) * nkr
            if prev_dr < 0 and cur_dr >= 0:
                frac = -prev_dr / (cur_dr - prev_dr + 1e-12)
                peri.append((th + frac * (nth - th), r + frac * (nr - r), tau + frac * dtau))
            prev_dr = cur_dr
            r, kr, th = nr, nkr, nth
            tau += dtau
            t_ext += dtau * (E0 / B_of(r, k, g))
            if r < rmin:
                rmin = r
            if r > rmax:
                rmax = r
            if n % 50 == 0:
                e = abs(H_of(r, kr, k, g, m) - E0)
                if e > max_errH:
                    max_errH = e
                if g == 1.0:
                    lhs = cur_dr * cur_dr
                    rhs = E0 * E0 - 1 + 2 * k / r - m * m / (r * r) + 2 * k * m * m / (r ** 3)
                    ev = abs(lhs - rhs)
                    if ev > max_err_veff:
                        max_err_veff = ev
            if keep_trail and n % 10 == 0:
                trail.append((r, th))
            if len(peri) >= n_peri:
                status = "bound_orbit"
                break
            if r > R_ESCAPE:
                status = "unbound_escaped"
                break
    shifts = [(peri[i + 1][0] - peri[i][0] - 2 * math.pi) * 180 / math.pi for i in range(len(peri) - 1)]
    res.update(
        status=status, steps=n, tau_end=tau, t_ext_end=t_ext, theta_end_rad=th, r_end=r,
        revolutions_at_end=th / (2 * math.pi),
        r_min_seen=rmin, r_max_seen=rmax,
        n_perihelia=len(peri),
        shift_deg_each_orbit=shifts,
        shift_deg_mean=(sum(shifts) / len(shifts)) if shifts else None,
        max_abs_H_minus_E0=max_errH,
        max_abs_veff_identity_residual_gamma1=(max_err_veff if g == 1.0 else None),
        dphi_1PN_formula_deg=360.0 * (1 + 2 * g) * k * k / (m * m),
        dphi_GR_1PN_deg=1080.0 * k * k / (m * m),
    )
    if keep_trail:
        res["_trail"] = trail
        res["_peri"] = peri
    return res


def radial_F(r, k, g, m, E0):
    """(dr/dτ)^2 = G_s (E0^2/B - 1 - m^2/r^2)"""
    return Gs_of(r, k, g) * (E0 * E0 / B_of(r, k, g) - 1 - m * m / (r * r))


def quadrature_shift(k, g, m, r0=R0):
    """転回点のあいだの求積で 1 往復の θ の進みを求める（RK4 と独立な検算）。束縛軌道のみ。"""
    E0 = H_of(r0, 0.0, k, g, m)
    f = lambda r: E0 * E0 / B_of(r, k, g) - 1 - m * m / (r * r)
    eps = 1e-6 * r0
    inward = f(r0 - eps) > 0
    outward = f(r0 + eps) > 0
    if inward == outward:
        return None  # 円軌道か、動けない
    if inward:
        # r0 は遠日点。内側の転回点を探す（B > 0.04 の範囲）
        r_lo_lim = max(2.1 * k, 1e-3)
        rs = np.linspace(r0 - eps, r_lo_lim, 400001)
    else:
        if E0 >= 1.0:
            return None  # 束縛されない
        rs = np.geomspace(r0 + eps, 1e7, 400001)
    Bv = 1 - 2 * k / rs + 2 * (1 - g) * k * k / rs ** 2
    ok = Bv > 0.04
    fv = np.where(ok, E0 * E0 / np.where(ok, Bv, 1.0) - 1 - m * m / rs ** 2, np.nan)
    idx = None
    for i in range(1, len(rs)):
        if not ok[i]:
            break
        if fv[i] <= 0:
            idx = i
            break
    if idx is None:
        return None  # 転回点なし（落ち込む）
    a, b = rs[idx - 1], rs[idx]
    for _ in range(200):
        c = 0.5 * (a + b)
        if f(c) > 0:
            a = c
        else:
            b = c
    r_other = 0.5 * (a + b)
    r_in, r_out = (r_other, r0) if inward else (r0, r_other)
    c0, d0 = 0.5 * (r_in + r_out), 0.5 * (r_out - r_in)
    N = 20000
    phi = (np.arange(N) + 0.5) * math.pi / N
    r = c0 - d0 * np.cos(phi)
    Bv = 1 - 2 * k / r + 2 * (1 - g) * k * k / r ** 2
    Gs = 1 - 2 * g * k / r
    F = Gs * (E0 * E0 / Bv - 1 - m * m / r ** 2)
    integrand = (m / r ** 2) * d0 * np.sin(phi) / np.sqrt(F)
    dtheta = 2 * float(np.sum(integrand)) * math.pi / N
    return dict(r_peri=r_in, r_apo=r_out, shift_deg=(dtheta - 2 * math.pi) * 180 / math.pi,
                eccentricity=(r_out - r_in) / (r_out + r_in))


def veff_peak_gamma_general(k, g, m):
    """V_eff = sqrt(B (1 + m^2/r^2)) の山（内側の極大）と谷（極小）を格子で探す。"""
    r = np.linspace(max(2.1 * k, 0.3), 400.0, 2_000_000)
    Bv = 1 - 2 * k / r + 2 * (1 - g) * k * k / r ** 2
    V2 = Bv * (1 + m * m / r ** 2)
    d = np.diff(V2)
    peaks = np.where((d[:-1] > 0) & (d[1:] <= 0))[0] + 1
    valleys = np.where((d[:-1] < 0) & (d[1:] >= 0))[0] + 1
    out = {}
    if len(peaks):
        i = peaks[0]
        out["r_peak"] = float(r[i]); out["V_peak"] = float(math.sqrt(V2[i])) if V2[i] > 0 else None
    if len(valleys):
        i = valleys[0]
        out["r_valley"] = float(r[i]); out["V_valley"] = float(math.sqrt(V2[i]))
    return out


def strip(res):
    return {kk: vv for kk, vv in res.items() if not kk.startswith("_")}


def fmt(x, n=4):
    return "None" if x is None else f"{x:+.{n}f}"


def main():
    t_start = time.time()
    results = {"model": {
        "A2": "1/r", "B": "1-2k/r+2(1-g)k^2/r^2", "Gs": "1-2gk/r",
        "H": "sqrt(B(1+Gs kr^2+m^2/r^2))", "eqs": "dr/dtau=Gs kr, dtheta/dtau=m/r^2, dt/dtau=H/B",
        "html_defaults": dict(kappa=KAPPA0, gamma=GAMMA0, m=M0, r0=R0, kr0=KR0, dtau=DTAU),
        "own_choices": dict(n_perihelia=N_PERI, max_steps=MAX_STEPS, r_escape=R_ESCAPE, p_shape=P_SHAPE)}}
    all_rows = []

    log("=" * 100)
    log("35 節のモデルの再現  (python " + sys.version.split()[0] + ", numpy " + np.__version__ + ")")
    log(f"HTML 既定値: κ={KAPPA0}, γ={GAMMA0}, m={M0}, r0={R0}, k_r0={KR0}, RK4 dτ={DTAU}")
    log("=" * 100)

    # ------------------------------------------------------------------ 走査 A
    log("")
    log("[走査 A] HTML 既定値（κ=0.45, m=2.2, r0=14, k_r=0）で γ を変える")
    log("  γ | 状態 | 近日点数 | 実測 Δφ[°/周] 平均 (各周の最小〜最大) | 求積 Δφ[°] | 1PN 式 2π(1+2γ)κ²/m² [°] | GR 1PN 6πκ²/m² [°] | max|H-E0|")
    scanA = []
    trails = {}
    for g in [1.0, 0.5, 0.0, -0.5, -1.0, 1.5]:
        res = run_orbit(KAPPA0, g, M0, keep_trail=True)
        q = quadrature_shift(KAPPA0, g, M0)
        res["quadrature"] = q
        trails[g] = (res["_trail"], res["_peri"])
        s = res["shift_deg_each_orbit"]
        rng = f"({min(s):+.4f}〜{max(s):+.4f})" if s else "(なし)"
        log(f"  {g:+.1f} | {res['status']} | {res['n_perihelia']} | {fmt(res['shift_deg_mean'])} {rng} | "
            f"{fmt(q['shift_deg']) if q else 'None'} | {res['dphi_1PN_formula_deg']:+.4f} | {res['dphi_GR_1PN_deg']:+.4f} | {res['max_abs_H_minus_E0']:.2e}")
        if q:
            log(f"        近日点 r={q['r_peri']:.4f}, 遠日点 r={q['r_apo']:.4f}, 離心率 (r+-r-)/(r++r-)={q['eccentricity']:.4f}, E0={res['E0']:.6f}")
        scanA.append(strip(res)); all_rows.append(dict(scan="A", **strip(res)))
    by_g = {r_["gamma"]: r_ for r_ in scanA}
    m1, m0_, mm1 = by_g[1.0]["shift_deg_mean"], by_g[0.0]["shift_deg_mean"], by_g[-1.0]["shift_deg_mean"]
    log("")
    log(f"  γ=1 の実測 / GR の 1PN 式        = {m1:.4f} / {by_g[1.0]['dphi_GR_1PN_deg']:.4f} = {m1 / by_g[1.0]['dphi_GR_1PN_deg']:.4f}")
    log(f"  γ=0 の実測 / γ=1 の実測          = {m0_:.4f} / {m1:.4f} = {m0_ / m1:.4f}   （本文: 約 1/3 = 0.3333）")
    log(f"  γ=-1 の実測 / γ=1 の実測         = {mm1:.4f} / {m1:.4f} = {mm1 / m1:.4f}   （本文: 逆向き。1PN 式なら -1/3）")
    log(f"  γ=1 の軌道で (dr/dτ)² と H²-1+2κ/r-m²/r²+2κm²/r³ の差の最大 = {by_g[1.0]['max_abs_veff_identity_residual_gamma1']:.2e}")
    results["scan_A_gamma_at_html_defaults"] = scanA
    results["scan_A_ratios"] = dict(gamma1_over_GR1PN=m1 / by_g[1.0]["dphi_GR_1PN_deg"],
                                    gamma0_over_gamma1=m0_ / m1, gamma_minus1_over_gamma1=mm1 / m1)

    # 刻みの確認（γ=1 既定値）
    log("")
    log("[刻みの確認] γ=1 既定値で dτ を半分・2 倍にしたときの実測 Δφ 平均")
    dt_check = []
    for dt in [0.08, 0.04, 0.02]:
        res = run_orbit(KAPPA0, 1.0, M0, dtau=dt)
        log(f"  dτ={dt}: Δφ={res['shift_deg_mean']:+.6f}°, max|H-E0|={res['max_abs_H_minus_E0']:.2e}")
        dt_check.append(strip(res))
    results["dtau_check_gamma1"] = dt_check

    # ------------------------------------------------------------------ 走査 B
    log("")
    log(f"[走査 B] 軌道の形を保って弱結合へ（独自の置き方: m = sqrt(p κ), p = 2.2²/0.45 = {P_SHAPE:.5f}, r0=14, k_r=0）")
    log("  κ | m | γ | 状態 | 実測 Δφ[°/周] | 求積 Δφ[°] | 1PN 式[°] | 実測/1PN式 | γ=1 に対する比")
    scanB = []
    for k in [0.45, 0.20, 0.10, 0.05, 0.02]:
        m = math.sqrt(P_SHAPE * k)
        ref = None
        for g in [1.0, 0.0, -1.0]:
            res = run_orbit(k, g, m)
            q = quadrature_shift(k, g, m)
            res["quadrature"] = q
            sm = res["shift_deg_mean"]
            if g == 1.0:
                ref = sm
            ratio1 = sm / res["dphi_1PN_formula_deg"] if sm is not None else None
            ratio2 = sm / ref if (sm is not None and ref) else None
            res["ratio_measured_over_1PN_formula"] = ratio1
            res["ratio_to_gamma1"] = ratio2
            log(f"  {k:.2f} | {m:.5f} | {g:+.1f} | {res['status']} | {fmt(sm, 5)} | {fmt(q['shift_deg'], 5) if q else 'None'} | "
                f"{res['dphi_1PN_formula_deg']:+.5f} | {fmt(ratio1)} | {fmt(ratio2)}")
            scanB.append(strip(res)); all_rows.append(dict(scan="B", **strip(res)))
    results["scan_B_fixed_shape_weak_coupling"] = scanB

    # ------------------------------------------------------------------ 走査 C
    log("")
    log("[走査 C] HTML の初期条件のまま κ だけ変える（γ=1, m=2.2, r0=14, k_r=0。スライダー範囲 0.05〜0.70）")
    log("  κ | E0 | 状態 | 周回数(終了時 θ/2π) | 見えた r の最小〜最大 | 実測 Δφ[°/周] | GR 1PN[°] | 山の位置 r, 高さ V")
    scanC = []
    for k in [0.05, 0.10, 0.15, 0.17, 0.18, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.61, 0.62, 0.63, 0.64, 0.65, 0.70]:
        res = run_orbit(k, 1.0, M0, n_peri=4)
        pk = veff_peak_gamma_general(k, 1.0, M0)
        res["veff"] = pk
        log(f"  {k:.2f} | {res['E0']:.6f} | {res['status']} | {res['revolutions_at_end']:.3f} | {res['r_min_seen']:.3f}〜{res['r_max_seen']:.3f} | "
            f"{fmt(res['shift_deg_mean'])} | {res['dphi_GR_1PN_deg']:+.4f} | r={pk.get('r_peak')}, V={pk.get('V_peak')}")
        scanC.append(strip(res)); all_rows.append(dict(scan="C", **strip(res)))
    results["scan_C_kappa_at_html_initial_condition"] = scanC
    log(f"  （束縛の条件 E0 < 1 は、ニュートン近似で κ > m²/(2 r0) = {M0 * M0 / (2 * R0):.4f}）")

    # ------------------------------------------------------------------ 走査 D
    log("")
    log("[走査 D] HTML の初期条件のまま m だけ変える（γ=1, κ=0.45, r0=14, k_r=0。スライダー範囲 1.60〜3.20, 刻み 0.05）")
    log("  m | E0 | 状態 | 周回数 | 見えた r の最小 | 実測 Δφ[°/周] | GR 1PN[°] | 山 r | 山の高さ V | E0 - V山 | 12κ²/m²")
    scanD = []
    mvals = [round(1.60 + 0.05 * i, 2) for i in range(33)]
    for m in mvals:
        res = run_orbit(KAPPA0, 1.0, m, n_peri=4)
        pk = veff_peak_gamma_general(KAPPA0, 1.0, m)
        res["veff"] = pk
        vp = pk.get("V_peak")
        log(f"  {m:.2f} | {res['E0']:.6f} | {res['status']} | {res['revolutions_at_end']:.3f} | {res['r_min_seen']:.3f} | "
            f"{fmt(res['shift_deg_mean'])} | {res['dphi_GR_1PN_deg']:+.4f} | {pk.get('r_peak')} | {vp} | "
            f"{(res['E0'] - vp) if vp else None} | {12 * KAPPA0 ** 2 / m ** 2:.4f}")
        scanD.append(strip(res)); all_rows.append(dict(scan="D", **strip(res)))
    results["scan_D_m_at_html_initial_condition"] = scanD
    n_coll_D = sum(1 for r_ in scanD if r_["status"].startswith("collapsed"))
    n_coll_C = sum(1 for r_ in scanC if r_["status"].startswith("collapsed"))
    log(f"  走査 D で崩壊した m の個数: {n_coll_D} / {len(scanD)}   走査 C で崩壊した κ の個数: {n_coll_C} / {len(scanC)}")
    log(f"  山と谷がある条件 m² ≥ 12κ²: κ=0.45 で m ≥ {math.sqrt(12) * KAPPA0:.4f}、m=2.2 で κ ≤ {M0 / math.sqrt(12):.4f}")

    # スライダー範囲の外（独自）: m をさらに下げたときに崩壊が起きるか
    log("")
    log("[走査 D'] スライダー範囲の外まで m を下げる（独自。γ=1, κ=0.45, r0=14, k_r=0）")
    scanD2 = []
    for m in [1.59, 1.58, 1.57, 1.56, 1.55, 1.50, 1.40, 1.20, 1.00]:
        res = run_orbit(KAPPA0, 1.0, m, n_peri=4)
        pk = veff_peak_gamma_general(KAPPA0, 1.0, m)
        res["veff"] = pk
        log(f"  m={m:.2f} | E0={res['E0']:.6f} | {res['status']} | 周回数 {res['revolutions_at_end']:.3f} | r 最小 {res['r_min_seen']:.3f} | 山: r={pk.get('r_peak')}, V={pk.get('V_peak')}")
        scanD2.append(strip(res)); all_rows.append(dict(scan="D2", **strip(res)))
    results["scan_D2_m_below_slider_range"] = scanD2

    # ------------------------------------------------------------------ 保存
    results["elapsed_sec"] = time.time() - t_start
    with open(JSON_PATH, "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=1)
    cols = ["scan", "kappa", "gamma", "m", "r0", "dtau", "E0", "status", "steps", "tau_end", "t_ext_end",
            "revolutions_at_end", "r_min_seen", "r_max_seen", "n_perihelia", "shift_deg_mean",
            "dphi_1PN_formula_deg", "dphi_GR_1PN_deg", "max_abs_H_minus_E0"]
    with open(CSV_PATH, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cols + ["quadrature_shift_deg"])
        for row in all_rows:
            q = row.get("quadrature")
            w.writerow([row.get(c) for c in cols] + [q["shift_deg"] if q else None])

    # ------------------------------------------------------------------ 図
    fig, ax = plt.subplots(2, 2, figsize=(13, 11))
    a = ax[0, 0]
    cols_g = {1.0: "tab:blue", 0.0: "tab:orange", -1.0: "tab:red"}
    for g in [1.0, 0.0, -1.0]:
        tr, pe = trails[g]
        rr = np.array([p[0] for p in tr]); tt = np.array([p[1] for p in tr])
        a.plot(rr * np.cos(tt), rr * np.sin(tt), lw=0.8, color=cols_g[g],
               label=f"gamma={g:+.0f}: {by_g[g]['shift_deg_mean']:+.2f} deg/orbit")
        a.plot([p[1] * math.cos(p[0]) for p in pe], [p[1] * math.sin(p[0]) for p in pe], "o", ms=4, color=cols_g[g])
    th_ = np.linspace(0, 2 * math.pi, 200)
    a.plot(2 * KAPPA0 * np.cos(th_), 2 * KAPPA0 * np.sin(th_), "k-", lw=1)
    a.set_aspect("equal"); a.legend(fontsize=8, loc="upper right")
    a.set_title("Scan A: orbits at HTML defaults (kappa=0.45, m=2.2, r0=14)\ndots = perihelia, black circle = 2 kappa")
    a.set_xlabel("r cos(theta)"); a.set_ylabel("r sin(theta)")

    a = ax[0, 1]
    gs_ = [r_["gamma"] for r_ in scanA]
    order = np.argsort(gs_)
    gg = np.array(gs_)[order]
    a.plot(gg, np.array([scanA[i]["shift_deg_mean"] for i in order]), "o-", label="RK4 measured (mean)")
    a.plot(gg, np.array([scanA[i]["quadrature"]["shift_deg"] for i in order]), "x--", label="quadrature (independent)")
    a.plot(gg, np.array([scanA[i]["dphi_1PN_formula_deg"] for i in order]), "s:", label="1PN formula 2pi(1+2g)k^2/m^2")
    a.axhline(0, color="gray", lw=0.5)
    a.set_xlabel("gamma"); a.set_ylabel("perihelion shift [deg/orbit]"); a.legend(fontsize=8)
    a.set_title("Scan A: shift vs gamma at HTML defaults")

    a = ax[1, 0]
    for g in [1.0, 0.0, -1.0]:
        rows = [r_ for r_ in scanB if r_["gamma"] == g and r_["shift_deg_mean"] is not None]
        ks = [r_["kappa"] for r_ in rows]
        a.plot(ks, [r_["ratio_measured_over_1PN_formula"] for r_ in rows], "o-", color=cols_g[g], label=f"gamma={g:+.0f}")
    a.axhline(1, color="gray", lw=0.5)
    a.set_xscale("log"); a.set_xlabel("kappa  (m = sqrt(p kappa), fixed orbit shape; own choice)")
    a.set_ylabel("measured shift / 1PN formula"); a.legend(fontsize=8)
    a.set_title("Scan B: approach to the 1PN formula in weak coupling")

    a = ax[1, 1]
    rgrid = np.linspace(1.0, 16.0, 800)
    for m, c in [(1.6, "tab:red"), (1.9, "tab:orange"), (2.2, "tab:blue"), (2.8, "tab:green")]:
        Bv = 1 - 2 * KAPPA0 / rgrid
        V = np.sqrt(np.clip(Bv * (1 + m * m / rgrid ** 2), 0, None))
        a.plot(rgrid, V, color=c, label=f"m={m}: E0={H_of(R0, 0, KAPPA0, 1.0, m):.4f}")
        a.axhline(H_of(R0, 0, KAPPA0, 1.0, m), color=c, lw=0.6, ls="--")
    a.set_ylim(0.86, 1.06); a.set_xlabel("r"); a.set_ylabel("V_eff = sqrt(B(1+m^2/r^2))")
    a.legend(fontsize=8); a.set_title("Scan D: barrier vs E0 (dashed) at kappa=0.45, gamma=1, start r0=14")
    fig.suptitle("Sec.35 model reproduction: B=1-2k/r+2(1-g)k^2/r^2, Gs=1-2gk/r, H=sqrt(B(1+Gs kr^2+m^2/r^2)), RK4 dtau=0.04", fontsize=10)
    fig.tight_layout()
    fig.savefig(PNG_PATH, dpi=130)

    log("")
    log(f"経過時間 {time.time() - t_start:.1f} 秒")
    log("保存: " + JSON_PATH)
    log("保存: " + CSV_PATH)
    log("保存: " + PNG_PATH)
    log("保存: " + LOG_PATH)
    with open(LOG_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(_log_lines) + "\n")


if __name__ == "__main__":
    main()
