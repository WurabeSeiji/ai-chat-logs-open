#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
42 節（気が済むまで探求 ― 双曲伸縮、優先フレームの反証、強重力での分岐）で
Gemini が報告した数値を、残っている本文の式から書き起こして確かめるプログラム。

実行: python3 このファイル   （引数なし。乱数は使わない。1 分以内に終わる）
出力（このファイルと同じフォルダ）:
  sec42_..._results.json        全部の数値
  sec42_..._candidates_for_7p116.csv   7.116 が別の定義・別の式から出るかの候補表
  sec42_..._figure_critical_impact_parameter_and_isco.png
  sec42_..._figure_light_rays.png
  標準出力（実行ログ .txt は、このプログラム自身が同じ内容を書き出す）

(a) 本文のどの式を使ったか
  等方座標の静的球対称計量 ds^2 = -f(r) dt^2 + h(r) (dr^2 + r^2 dΩ^2)、Φ = M/r。
  42 節の表の 3 つの型:
    ① 一般相対論（ADM 拘束, シュバルツシルトの等方形）
         f = ((1-Φ/2)/(1+Φ/2))^2,  h = (1+Φ/2)^4
    ② 指数双曲伸縮型   f = e^{-2Φ},  h = e^{+2Φ}
    ③ 多項式逆数型     f = 1/K,  h = K,  K = 1 + 2Φ + 2Φ^2
  発見① の PPN: f = 1 - 2Φ + 2βΦ^2, h = 1 + 2γΦ、β = 2 - c2/2。
  発見② の計量: g_{μν} = e^{2Φ} η_{μν} + (e^{2Φ} - e^{-2Φ}) u_μ u_ν を
    速さ w で動く u で評価し、g'_00 と g'_0i の係数を読む。
    α1 への換算は、清書の注釈が引いている Will の総説 (arXiv:1403.7377) の
    PPN 計量の g_0i の優先フレーム項 -(1/2)(α1 - 2α2) w^i U を使う（α2 = 0 と置く。
    本文には換算式そのものは無い。注釈から取った）。
  光子球・臨界の衝突径数・ISCO は、本文に式が無いので、上の計量の測地線の
  標準の式から求めた（下の (c)）。

(b) 本文に書かれていて使ったパラメータ
  M = 1。光線の衝突径数 b/M = 12.0, 5.30, 5.00。
  太陽系の速さ w/c = 0.00123、観測の上限 |α1| < 1e-4。
  比べる相手の値（本文の表）: b_crit = 5.196 / 5.437 / 4.828、
  R_ISCO = 6.000 / 6.338 / 7.116、R_H = 2.000、喉 e = 2.718、最小球面 √2 = 1.414、
  GR 比 +4.6% / -7.1% / +5.6% / +18.6%、α1 ≈ -8、「約 8 万倍」。

(c) 本文に無く、自分で置いたもの
  ・面積半径 R(r) = r sqrt(h)。光子球は R^2/f の極値、b_crit = sqrt(R^2/f)。
  ・円軌道の角運動量 L^2 = f' R2^2 / (f R2' - f' R2)（R2 = R^2）、
    エネルギー E^2 = f^2 R2' / (f R2' - f' R2)。ISCO は L^2(r) の最小の位置。
    導関数は 5 点の中心差分（相対刻み 1e-3）。最小は対数格子で挟んで黄金分割で寄せ、
    最後に導関数の零点を二分法で詰める。
  ・光線の曲がる角度（漸近値）は軌道の式の積分
      α = 2 ∫_0^{w0} b dw / sqrt(n(w)^2 - b^2 w^2) - π   （w = 1/r, n = sqrt(h/f)）
    を w = w0 (1 - s^2) と置き換え、複合ガウス・ルジャンドル求積（64 区間×20 点。
    128 区間でも計算して差を出す）で求めた。
  ・光線の測地線の数値積分は 2 通り。
    [HTML 設定] 43 節の統合版 HTML のタブ 4（t4TraceRay）から取ったもの:
       ハミルトニアン H = (p^2 - n(r)^2)/2 の正準方程式、4 次のルンゲ・クッタ法、
       出発点 x0 = -24、y0 は b/n(r) の 6 回反復、刻み ds = 0.08/max(1, n^2)、
       最大 2200 歩、捕獲の判定半径（等方座標）GR 0.53・指数型 1.02・多項式逆数型 0.35、
       r > 26 で外向きなら終了、曲がる角度は atan2(-py, px)（±180° で折り返す）。
       プリセット b/M = 4.40（全部捕獲）も HTML から取った（本文には無い）。
       42 節の「ラボ」のプログラム自体は残っていないので、これが 42 節の計算と
       同じである保証は無い。
    [精密設定] 自分で置いたもの: 出発点 x0 = -2000、
       刻み ds = 0.01 * max(1, r/5) / max(1, n^2)、最大 400 万歩、r > 2000 で外向きなら終了、
       捕獲の判定半径は HTML と同じ、曲がる角度は進行方向の角度を折り返さずに積算。
  ・7.116 の出どころ探しで試した「別の定義」「別の式」は、全部こちらで考えた候補で、
    本文に根拠は無い（候補の一覧は CANDIDATES の所）。許容は相対差 0.3% 以内を「一致」と表示。
"""
import csv
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STEM = ("sec42_strong_gravity_photon_sphere_isco_light_rays_and_alpha1_for_gr_"
        "exponential_and_polynomial_reciprocal_metrics_reproduction")
OUT_JSON = os.path.join(HERE, STEM + "_results.json")
OUT_CSV = os.path.join(HERE, STEM + "_candidates_for_7p116.csv")
OUT_FIG1 = os.path.join(HERE, STEM + "_figure_critical_impact_parameter_and_isco.png")
OUT_FIG2 = os.path.join(HERE, STEM + "_figure_light_rays.png")
OUT_LOG = os.path.join(HERE, STEM + "_run_log.txt")

_log_lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _log_lines.append(s)


# ------------------------------------------------------------------
# 計量の型（M = 1、等方座標 r）
# ------------------------------------------------------------------
def f_gr(r):
    p = 1.0 / r
    return ((1 - p / 2) / (1 + p / 2)) ** 2


def h_gr(r):
    return (1 + 0.5 / r) ** 4


def f_exp(r):
    return math.exp(-2.0 / r)


def h_exp(r):
    return math.exp(2.0 / r)


def K_poly(r, c2=2.0):
    p = 1.0 / r
    return 1 + 2 * p + c2 * p * p


def f_rec(r):
    return 1.0 / K_poly(r)


def h_rec(r):
    return K_poly(r)


MODELS = {
    "gr": dict(label="GR (Schwarzschild, isotropic)", ja="① 一般相対論", f=f_gr, h=h_gr, rmin=0.5),
    "exp": dict(label="exponential  f=e^-2Phi, h=e^+2Phi", ja="② 指数双曲伸縮型", f=f_exp, h=h_exp, rmin=0.0),
    "rec": dict(label="polynomial reciprocal  f=1/K, h=K", ja="③ 多項式逆数型", f=f_rec, h=h_rec, rmin=0.0),
}

GEMINI = {
    "gr": dict(b_crit=5.196, R_isco=6.000, min_struct=2.000),
    "exp": dict(b_crit=5.437, R_isco=6.338, min_struct=2.718),
    "rec": dict(b_crit=4.828, R_isco=7.116, min_struct=1.414),
}


def d(fun, r):
    """5 点の中心差分（相対刻み 1e-3）。"""
    e = 1e-3 * r
    return (-fun(r + 2 * e) + 8 * fun(r + e) - 8 * fun(r - e) + fun(r - 2 * e)) / (12 * e)


def refine_stationary(fun, r0, width=2e-2):
    """極小の近くで d(fun)/dr = 0 を二分法で詰める（平らな極小での黄金分割の粗さを補う）。"""
    a, b = r0 * (1 - width), r0 * (1 + width)
    da, db = d(fun, a), d(fun, b)
    if not (np.isfinite(da) and np.isfinite(db)) or da * db > 0:
        return r0
    for _ in range(200):
        m = 0.5 * (a + b)
        dm = d(fun, m)
        if da * dm <= 0:
            b, db = m, dm
        else:
            a, da = m, dm
    return 0.5 * (a + b)


def golden_min(fun, a, b, tol=1e-13):
    g = (math.sqrt(5) - 1) / 2
    c = b - g * (b - a)
    dd = a + g * (b - a)
    fc, fd = fun(c), fun(dd)
    for _ in range(300):
        if abs(b - a) < tol * (abs(a) + abs(b)):
            break
        if fc < fd:
            b, dd, fd = dd, c, fc
            c = b - g * (b - a)
            fc = fun(c)
        else:
            a, c, fc = c, dd, fd
            dd = a + g * (b - a)
            fd = fun(dd)
    return 0.5 * (a + b)


def grid_min(fun, lo, hi, n=40000):
    """lo..hi の対数格子で fun の内部の極小を全部探し、黄金分割で詰める。"""
    rs = np.exp(np.linspace(math.log(lo), math.log(hi), n))
    vals = np.array([fun(float(r)) for r in rs])
    out = []
    for i in range(1, n - 1):
        if np.isfinite(vals[i - 1]) and np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) \
                and vals[i] < vals[i - 1] and vals[i] <= vals[i + 1]:
            out.append(refine_stationary(fun, golden_min(fun, float(rs[i - 1]), float(rs[i + 1]))))
    return out


def analyse(f, h, rmin, cent=None, rmax=200.0):
    """光子球・臨界衝突径数・ISCO を求める。
    cent(r) は遠心項に入る半径の 2 乗（既定は面積半径の 2 乗 r^2 h）。"""
    R2 = (lambda r: r * r * h(r)) if cent is None else cent
    Rarea = lambda r: r * math.sqrt(h(r))

    def bfun(r):
        fv = f(r)
        if fv <= 0:
            return float("nan")
        return math.sqrt(R2(r) / fv)

    lo = rmin + 1e-3 if rmin > 0 else 0.05
    ph = grid_min(bfun, lo, rmax, 20000)
    # 一番外側の極小を光子球とする
    r_ph = max(ph) if ph else None

    def denom(r):
        return f(r) * d(R2, r) - d(f, r) * R2(r)

    def L2(r):
        den = denom(r)
        if den <= 0:
            return float("nan")
        return d(f, r) * R2(r) ** 2 / den

    def E2(r):
        den = denom(r)
        if den <= 0:
            return float("nan")
        return f(r) ** 2 * d(R2, r) / den

    start = (r_ph * (1 + 1e-6)) if r_ph else lo
    isco = grid_min(L2, start, rmax, 40000)
    isco_E = grid_min(E2, start, rmax, 40000)
    res = dict(r_ph_iso=r_ph,
               R_ph_area=Rarea(r_ph) if r_ph else None,
               b_crit=bfun(r_ph) if r_ph else None,
               n_local_minima_of_b=len(ph),
               r_isco_iso_list=isco,
               r_isco_from_E2_min_list=isco_E)
    if isco:
        ri = max(isco)
        res.update(r_isco_iso=ri, R_isco_area=Rarea(ri), u_isco=1.0 / ri,
                   L_isco=math.sqrt(L2(ri)), E_isco=math.sqrt(E2(ri)),
                   Omega_isco=math.sqrt(d(f, ri) / d(R2, ri)))
    else:
        res.update(r_isco_iso=None, R_isco_area=None)
    return res, L2, bfun


# ------------------------------------------------------------------
# 光線: 屈折率 n(r) = sqrt(h/f) と dn/dr
# ------------------------------------------------------------------
def index_n(model, r):
    """統合版 HTML の t4Index と同じ式（n と dn/dr）。"""
    if model == "gr":
        u = 0.5 / r
        n = (1 + u) ** 3 / (1 - u)
        dn = -(0.5 / (r * r)) * (1 + u) ** 2 * (4 - 2 * u) / (1 - u) ** 2
        return n, dn
    if model == "exp":
        n = math.exp(2.0 / r)
        return n, -(2.0 / (r * r)) * n
    n = 1 + 2.0 / r + 2.0 / (r * r)
    return n, -2.0 / (r * r) - 4.0 / (r ** 3)


R_CAP = {"gr": 0.53, "exp": 1.02, "rec": 0.35}  # HTML から


def trace_ray(model, b, mode):
    if mode == "html":
        x0, max_steps, r_exit = -24.0, 2200, 26.0
    else:
        x0, max_steps, r_exit = -2000.0, 4000000, 2000.0
    y0 = b
    for _ in range(6 if mode == "html" else 60):
        y0 = b / index_n(model, math.hypot(x0, y0))[0]
    x, y = x0, y0
    px, py = index_n(model, math.hypot(x, y))[0], 0.0
    pts = [(x, y)]
    captured = False
    exited = False
    rcap = R_CAP[model]
    ang_prev = math.atan2(py, px)
    turn = 0.0  # 進行方向の回転の積算（時計回りを正）
    r_min_seen = math.hypot(x, y)
    steps = 0

    def deriv(xx, yy, pxx, pyy):
        r = math.hypot(xx, yy)
        n, dn = index_n(model, r)
        fac = n * dn / r
        return pxx, pyy, fac * xx, fac * yy

    for step in range(max_steps):
        r = math.hypot(x, y)
        r_min_seen = min(r_min_seen, r)
        if r <= rcap:
            captured = True
            break
        if r > r_exit and (x * px + y * py) > 0:
            exited = True
            break
        n = index_n(model, r)[0]
        if mode == "html":
            ds = 0.08 / max(1.0, n * n)
        else:
            ds = 0.01 * max(1.0, r / 5.0) / max(1.0, n * n)
        k1 = deriv(x, y, px, py)
        k2 = deriv(x + 0.5 * ds * k1[0], y + 0.5 * ds * k1[1], px + 0.5 * ds * k1[2], py + 0.5 * ds * k1[3])
        k3 = deriv(x + 0.5 * ds * k2[0], y + 0.5 * ds * k2[1], px + 0.5 * ds * k2[2], py + 0.5 * ds * k2[3])
        k4 = deriv(x + ds * k3[0], y + ds * k3[1], px + ds * k3[2], py + ds * k3[3])
        x += (ds / 6) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        y += (ds / 6) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        px += (ds / 6) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        py += (ds / 6) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        ang = math.atan2(py, px)
        da = ang - ang_prev
        while da > math.pi:
            da -= 2 * math.pi
        while da < -math.pi:
            da += 2 * math.pi
        turn -= da
        ang_prev = ang
        steps = step + 1
        if mode == "html":
            if step % 3 == 0:
                pts.append((x, y))
        else:
            if math.hypot(x, y) < 30 and step % 20 == 0:
                pts.append((x, y))
    n_end = index_n(model, math.hypot(x, y))[0]
    res = dict(captured=captured, exited=exited, steps=steps,
               r_min_seen=r_min_seen,
               hamiltonian_end=0.5 * (px * px + py * py - n_end * n_end),
               ang_mom_end=x * py - y * px,
               r_end=math.hypot(x, y))
    if captured:
        res["deflection_deg_atan2"] = None
        res["deflection_deg_unwrapped"] = None
        res["turn_before_capture_deg"] = math.degrees(turn)
    else:
        res["deflection_deg_atan2"] = math.degrees(math.atan2(-py, px))
        res["deflection_deg_unwrapped"] = math.degrees(turn)
    return res, pts


def n_of_w(model, w):
    return index_n(model, 1.0 / w)[0] if w > 0 else 1.0


def deflection_quadrature(model, b, r_ph, panels=64, order=20):
    """漸近の曲がる角度（rad）。b <= b_crit なら None。"""
    g = lambda r: r * index_n(model, r)[0] - b
    if g(r_ph) >= 0:
        return None, None
    lo, hi = r_ph, max(4 * b, 100.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    r0 = 0.5 * (lo + hi)
    w0 = 1.0 / r0
    xs, ws = np.polynomial.legendre.leggauss(order)
    tot = 0.0
    for k in range(panels):
        a, c = k / panels, (k + 1) / panels
        for xg, wg in zip(xs, ws):
            s = 0.5 * (c - a) * xg + 0.5 * (c + a)
            w = w0 * (1 - s * s)
            nn = n_of_w(model, w)
            val = nn * nn - b * b * w * w
            tot += 0.5 * (c - a) * wg * 2 * b * w0 * s / math.sqrt(val)
    return 2 * tot - math.pi, r0


# ------------------------------------------------------------------
def main():
    results = {"M": 1.0}
    say("=" * 78)
    say("42 節の再現: 強重力での 3 つの型の分岐と α1")
    say("=" * 78)

    # ---- 0. PPN の β・γ と sqrt(f h) ----
    say("\n[0] 弱場の展開係数（数値微分, Φ = 1e-3 での差分）と sqrt(f)sqrt(h)")
    results["ppn"] = {}
    for key, m in MODELS.items():
        P = 1e-3
        fP = lambda p: m["f"](1.0 / p)
        hP = lambda p: m["h"](1.0 / p)
        # f = 1 - 2Φ + 2βΦ^2 + a3 Φ^3: 2 点で a3 を消す
        b1 = (fP(P) - 1 + 2 * P) / (2 * P * P)
        b2 = (fP(2 * P) - 1 + 4 * P) / (8 * P * P)
        beta = 2 * b1 - b2
        g1 = (hP(P) - 1) / (2 * P)
        g2 = (hP(2 * P) - 1) / (4 * P)
        gamma = 2 * g1 - g2
        prod = [(p, math.sqrt(fP(p) * hP(p))) for p in (0.1, 0.5, 1.0)]
        results["ppn"][key] = dict(beta=beta, gamma=gamma, sqrt_fh_at_Phi=prod)
        say(f"  {m['ja']}: β = {beta:.6f}, γ = {gamma:.6f}; sqrt(f h) at Φ=0.1,0.5,1.0 = "
            + ", ".join(f"{v:.6f}" for _, v in prod))
    say("  本文: 3 つとも γ = 1, β = 1。GR は sqrt(f h) = 1 - Φ^2/4 "
        f"(Φ=0.1,0.5,1.0 で {1-0.01/4:.6f}, {1-0.25/4:.6f}, {1-1/4:.6f})、ほかの 2 つは厳密に 1。")

    # ---- 1. 最小構造 ----
    say("\n[1] 最小構造（面積半径 R = r sqrt(h) の最小、または地平面）")
    Rg = lambda r: r * math.sqrt(h_gr(r))
    Re = lambda r: r * math.sqrt(h_exp(r))
    Rr = lambda r: r * math.sqrt(h_rec(r))
    r_throat = golden_min(Re, 0.2, 5.0)
    results["minimal_structure"] = dict(
        gr_horizon_iso_r=0.5, gr_horizon_area_R=Rg(0.5), gr_f_at_horizon=f_gr(0.5),
        exp_throat_iso_r=r_throat, exp_throat_area_R=Re(r_throat),
        rec_area_R_at_r_1e_minus_9=Rr(1e-9), rec_area_R_is_monotone_down_to_0=all(
            Rr(a) < Rr(b) for a, b in zip(np.geomspace(1e-6, 10, 400)[:-1], np.geomspace(1e-6, 10, 400)[1:])))
    say(f"  ① GR: f = 0 となる等方半径 r = 0.5 (Φ = 2)、面積半径 R_H = {Rg(0.5):.6f}  [本文 2.000]")
    say(f"  ② 指数型: R の最小は r = {r_throat:.6f} で R_min = {Re(r_throat):.6f}  [本文 e = 2.718]")
    say(f"  ③ 多項式逆数型: r→0 で R → {Rr(1e-9):.6f}（R は r について単調増加: "
        f"{results['minimal_structure']['rec_area_R_is_monotone_down_to_0']}）  [本文 √2 = 1.414]")

    # ---- 2. 光子球と ISCO ----
    say("\n[2] 光子球・臨界の衝突径数・ISCO（等方座標 r と面積半径 R の両方）")
    results["models"] = {}
    L2funs, bfuns = {}, {}
    for key, m in MODELS.items():
        res, L2, bfun = analyse(m["f"], m["h"], m["rmin"])
        L2funs[key], bfuns[key] = L2, bfun
        results["models"][key] = res
        g = GEMINI[key]
        say(f"  {m['ja']}")
        say(f"    光子球: r_iso = {res['r_ph_iso']:.6f}, R_area = {res['R_ph_area']:.6f}, "
            f"b_crit = {res['b_crit']:.6f}  [本文 {g['b_crit']}]  "
            f"GR 比 {100*(res['b_crit']/(3*math.sqrt(3))-1):+.2f}%")
        say(f"    ISCO  : r_iso = {res['r_isco_iso']:.6f} (u = M/r = {res['u_isco']:.6f}), "
            f"R_area = {res['R_isco_area']:.6f}  [本文 {g['R_isco']}]  "
            f"GR 比 {100*(res['R_isco_area']/6-1):+.2f}%")
        say(f"            L_isco = {res['L_isco']:.6f}, E_isco = {res['E_isco']:.6f}, "
            f"Ω_isco = {res['Omega_isco']:.6f}; L^2 の極小の数 = {len(res['r_isco_iso_list'])}, "
            f"E^2 の最小の位置 r = {max(res['r_isco_from_E2_min_list']):.6f}")
    # 解析値との照合
    chk = dict(
        gr_b=3 * math.sqrt(3), exp_b=2 * math.e, rec_b=2 + 2 * math.sqrt(2),
        exp_isco_r=3 + math.sqrt(5),
        exp_isco_R=(3 + math.sqrt(5)) * math.exp((3 - math.sqrt(5)) / 4),
        gr_isco_r=(5 + 2 * math.sqrt(6)) / 2)
    results["closed_forms"] = chk
    say(f"  閉じた式: 3√3 = {chk['gr_b']:.6f}, 2e = {chk['exp_b']:.6f}, 2+2√2 = {chk['rec_b']:.6f}, "
        f"(3+√5)e^((3-√5)/4) = {chk['exp_isco_R']:.6f}, GR の ISCO の等方半径 (5+2√6)/2 = {chk['gr_isco_r']:.6f}")

    # 注釈の式の直接の確認（多項式逆数型, u = M/r）
    def L2_note(u):
        return (1 + 2 * u) * (1 + 2 * u + 2 * u * u) / (u * (1 - 2 * u * u))
    u_star = golden_min(L2_note, 0.01, 0.70)
    r_star = 1 / u_star
    u_gem = 1.0 / (-1 + math.sqrt(7.116 ** 2 - 1))  # R = 7.116 に当たる u
    eps = 1e-6
    slope_at_gem = (L2_note(u_gem + eps) - L2_note(u_gem - eps)) / (2 * eps)
    results["annotation_formula_check"] = dict(
        u_min=u_star, r_iso=r_star, R_area=math.sqrt(r_star ** 2 + 2 * r_star + 2),
        L2_min=L2_note(u_star), u_for_R_7p116=u_gem, r_iso_for_R_7p116=1 / u_gem,
        L2_at_u_for_7p116=L2_note(u_gem), dL2_du_at_u_for_7p116=slope_at_gem)
    say("\n  注釈の式 L^2 ∝ (1+2u)(1+2u+2u^2)/(u(1-2u^2)) の最小:")
    say(f"    u = {u_star:.6f}, r_iso = {r_star:.6f}, R_area = {math.sqrt(r_star**2+2*r_star+2):.6f}, "
        f"L^2 = {L2_note(u_star):.6f}")
    say(f"    R_area = 7.116 に当たる点は u = {u_gem:.6f} (r_iso = {1/u_gem:.6f})。そこで L^2 = "
        f"{L2_note(u_gem):.6f}、dL^2/du = {slope_at_gem:.4f}（0 でないので極値ではない）")
    # 多項式逆数型の ISCO の厳密な条件: d/du ln L^2 = 0 を多項式に直す
    # N = (1+2u)(1+2u+2u^2) = 1+4u+6u^2+4u^3, D = u - 2u^3; N' D - N D' = 0
    N = np.poly1d([4, 6, 4, 1])
    D = np.poly1d([-2, 0, 1, 0])
    P = N.deriv() * D - N * D.deriv()
    roots = [complex(z) for z in P.roots]
    real_pos = sorted(z.real for z in roots if abs(z.imag) < 1e-10 and 0 < z.real < 1 / math.sqrt(2))
    results["rec_isco_polynomial"] = dict(coeffs_high_to_low=[float(c) for c in P.coeffs],
                                          roots=[[z.real, z.imag] for z in roots],
                                          physical_roots_u=real_pos)
    say(f"    極値の条件の多項式（u の降べき）: {[float(c) for c in P.coeffs]}")
    say(f"    0 < u < 1/√2 の実根: {[f'{z:.8f}' for z in real_pos]}")

    # ---- 3. 7.116 の出どころ探し ----
    say("\n[3] 7.116 が別の定義・別の式から出るか（相対差 0.3% 以内に印）")
    cand = []

    def add(name, val, note=""):
        if val is None or not np.isfinite(val):
            cand.append((name, None, None, note))
            return
        cand.append((name, float(val), float(val / 7.116 - 1), note))

    rec = results["models"]["rec"]
    ri = rec["r_isco_iso"]
    add("rec 正しい式: ISCO の面積半径 R", rec["R_isco_area"], "注釈の値")
    add("rec 正しい式: ISCO の等方半径 r", ri)
    add("rec ISCO: r K = R^2/r", ri * K_poly(ri))
    add("rec ISCO: r + 2M (1 次の面積半径)", ri + 2)
    add("rec ISCO: r sqrt(h/f) = r K (光の衝突径数に当たる量)", ri * K_poly(ri))
    add("rec ISCO: L", rec["L_isco"])
    add("rec ISCO: L^2", rec["L_isco"] ** 2)
    add("rec ISCO: L/E (粒子の衝突径数)", rec["L_isco"] / rec["E_isco"])
    add("rec ISCO: 1/Ω^(2/3) (ケプラー半径)", rec["Omega_isco"] ** (-2.0 / 3.0))
    # 固有の動径距離（r=√2 の光子球から ISCO まで）
    xs, ws = np.polynomial.legendre.leggauss(60)
    def proper(a, b_):
        return sum(0.5 * (b_ - a) * w * math.sqrt(K_poly(0.5 * (b_ - a) * x + 0.5 * (b_ + a))) for x, w in zip(xs, ws))
    add("rec: 光子球 (r=√2) から ISCO までの固有の動径距離", proper(math.sqrt(2), ri))
    # 束縛限界の円軌道 (E = 1)
    _, L2r, _ = analyse(f_rec, h_rec, 0.0)
    def E2_rec(r):
        R2 = lambda q: q * q * h_rec(q)
        den = f_rec(r) * d(R2, r) - d(f_rec, r) * R2(r)
        return f_rec(r) ** 2 * d(R2, r) / den
    lo, hi = math.sqrt(2) * 1.0001, ri
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if E2_rec(mid) > 1:
            lo = mid
        else:
            hi = mid
    r_mb = 0.5 * (lo + hi)
    add("rec: 束縛限界の円軌道 (E=1) の面積半径", r_mb * math.sqrt(h_rec(r_mb)))
    add("rec: 束縛限界の円軌道の L", math.sqrt(L2r(r_mb)))
    add("rec: 光子球の面積半径", rec["R_ph_area"])
    add("gr: ISCO の等方半径", results["models"]["gr"]["r_isco_iso"])
    add("exp: ISCO の等方半径", results["models"]["exp"]["r_isco_iso"])
    add("6 × 1.186 (本文の +18.6% から)", 6 * 1.186, "本文の内部の整合だけ")

    # 式を変えた候補（どれも本文に根拠は無い）
    variants = []
    variants.append(("遠心項に等方半径 r を使う: V = f (1 + L^2/r^2), f = 1/K"
                     "（Φ = M/R と読んで面積半径の座標で -F dt^2 + dR^2/F + R^2 dΩ^2, F = 1/K とした場合も同じ式）",
                     f_rec, h_rec, 0.0, (lambda r: r * r)))
    variants.append(("f = 1 - 2Φ + 2Φ^2（逆数を 2 次で打ち切り）, h = K",
                     (lambda r: 1 - 2 / r + 2 / r ** 2), h_rec, 0.0, None))
    variants.append(("f = 1 - 2Φ + 2Φ^2, h = 1/f（多項式を時間側に置いた逆数型）",
                     (lambda r: 1 - 2 / r + 2 / r ** 2), (lambda r: 1 / (1 - 2 / r + 2 / r ** 2)), 0.0, None))
    variants.append(("f = 1/K, h = 1（空間は平ら）", f_rec, (lambda r: 1.0), 0.0, None))
    variants.append(("f = 1/K, h = K^2", f_rec, (lambda r: K_poly(r) ** 2), 0.0, None))
    variants.append(("f = 1/K^2, h = K^2", (lambda r: K_poly(r) ** -2), (lambda r: K_poly(r) ** 2), 0.0, None))
    variants.append(("f = 1/K, h = K, K = 1 + 2Φ（c2 = 0）",
                     (lambda r: 1 / K_poly(r, 0.0)), (lambda r: K_poly(r, 0.0)), 0.0, None))
    variants.append(("f = 1/K, h = K, K = (1+Φ)^2（c2 = 1）",
                     (lambda r: 1 / K_poly(r, 1.0)), (lambda r: K_poly(r, 1.0)), 0.0, None))
    variants.append(("f = 1/K, h = K, K = 1 + 2Φ + 4Φ^2（c2 = 4）",
                     (lambda r: 1 / K_poly(r, 4.0)), (lambda r: K_poly(r, 4.0)), 0.0, None))
    variants.append(("41 節の逆数型 s=1, r_k=1: K = (1 + (1+d)^2)/2, d = 2Φ ⇒ K = 1 + 2Φ + 2Φ^2（同じ式）",
                     f_rec, h_rec, 0.0, None))
    K3 = lambda r: 1 + 2 / r + 2 / r ** 2 + (4.0 / 3.0) / r ** 3
    variants.append(("f = 1/K, h = K, K = 1 + 2Φ + 2Φ^2 + (4/3)Φ^3（指数の 3 次打ち切り）",
                     (lambda r: 1 / K3(r)), K3, 0.0, None))
    variants.append(("f = 1 - 2Φ + 2Φ^2, h = 1 + 2Φ（PPN の 1PN 打ち切り）",
                     (lambda r: 1 - 2 / r + 2 / r ** 2), (lambda r: 1 + 2 / r), 0.0, None))
    variants.append(("f = 1 - 2Φ + 2Φ^2, h = 1 + 2Φ + 2Φ^2",
                     (lambda r: 1 - 2 / r + 2 / r ** 2), h_rec, 0.0, None))
    results["variants"] = []
    for name, ff, hh, rmin, cent in variants:
        try:
            vres, _, _ = analyse(ff, hh, rmin, cent=cent)
        except Exception as e:  # 極値が無いなど
            vres = dict(error=str(e), r_isco_iso=None, R_isco_area=None, b_crit=None, r_ph_iso=None)
        results["variants"].append(dict(name=name, **{k: v for k, v in vres.items()
                                                      if k in ("r_ph_iso", "b_crit", "r_isco_iso", "R_isco_area")}))
        add("別の式 [" + name + "]: ISCO の面積半径 R", vres.get("R_isco_area"),
            "ISCO なし" if vres.get("R_isco_area") is None else "")
        add("別の式 [" + name + "]: ISCO の等方半径 r", vres.get("r_isco_iso"))
        if vres.get("r_isco_iso"):
            add("別の式 [" + name + "]: ISCO の r + 2M", vres["r_isco_iso"] + 2)

    # c2 を動かしたとき R_ISCO = 7.116 になる c2 があるか
    def R_isco_c2(c2):
        r_, _, _ = analyse((lambda r: 1 / K_poly(r, c2)), (lambda r: K_poly(r, c2)), 0.0)
        return r_["R_isco_area"]
    scan = []
    for c2 in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 8.0):
        scan.append((c2, R_isco_c2(c2)))
    results["c2_scan_R_isco"] = scan
    say("  f = 1/K, h = K, K = 1 + 2Φ + c2 Φ^2 の ISCO の面積半径（c2 を動かす）:")
    say("    " + ", ".join(f"c2={c}: {('%.4f' % v) if v else 'なし'}" for c, v in scan))
    vals = [v for _, v in scan if v]
    results["c2_scan_max_R_isco"] = max(vals)
    lo_c, hi_c = 3.0, 4.0
    for _ in range(40):
        mid = 0.5 * (lo_c + hi_c)
        if R_isco_c2(mid) < 7.116:
            lo_c = mid
        else:
            hi_c = mid
    c2_hit = 0.5 * (lo_c + hi_c)
    results["c2_that_would_give_R_isco_7p116"] = c2_hit
    results["beta_for_that_c2"] = 2 - c2_hit / 2
    say(f"    R_ISCO = 7.116 になるのは c2 = {c2_hit:.4f}（このとき β = 2 - c2/2 = {2 - c2_hit/2:.4f}）。"
        "本文の c2 = 2 (β = 1) ではない。")
    # 極値の条件の多項式を低い次数で打ち切った場合（手計算の途中で高次を落とした場合に当たる）
    for name_, coeffs in (("12u^2 - 1 = 0", [12, 0, -1]), ("24u^3 + 12u^2 - 1 = 0", [24, 12, 0, -1])):
        rts = [z.real for z in np.roots(coeffs) if abs(z.imag) < 1e-12 and z.real > 0]
        for u_ in rts:
            r_ = 1 / u_
            add(f"極値の条件を打ち切り [{name_}]: 面積半径 R", math.sqrt(r_ * r_ + 2 * r_ + 2), f"u = {u_:.6f}")

    n_hit = 0
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as fp:
        wr = csv.writer(fp)
        wr.writerow(["candidate", "value", "relative_difference_from_7.116", "within_0.3_percent", "note"])
        for name, val, rel, note in cand:
            hit = (rel is not None and abs(rel) < 0.003)
            n_hit += hit and not name.startswith("6 × 1.186")
            wr.writerow([name, "" if val is None else f"{val:.6f}", "" if rel is None else f"{rel:+.5f}",
                         "YES" if hit else "", note])
            say(f"    {'★' if hit else ' '} {name}: "
                + ("なし" if val is None else f"{val:.6f} (7.116 との相対差 {100*rel:+.2f}%)")
                + (f"  [{note}]" if note else ""))
    results["candidates_for_7p116"] = [dict(name=n, value=v, rel_diff=r, note=t) for n, v, r, t in cand]
    results["n_candidates_within_0p3_percent_excluding_trivial"] = int(n_hit)
    say(f"  0.3% 以内で 7.116 に当たった候補の数（本文の内部整合 6×1.186 を除く）: {n_hit}")

    # ---- 4. 光線 ----
    say("\n[4] 光線（b/M = 12.0, 5.30, 5.00。4.40 は統合版 HTML のプリセット）")
    results["rays"] = {}
    ray_pts = {}
    for b in (12.0, 5.30, 5.00, 4.40):
        results["rays"][f"{b:.2f}"] = {}
        say(f"  b/M = {b:.2f}")
        for key, m in MODELS.items():
            bc = results["models"][key]["b_crit"]
            r_ph = results["models"][key]["r_ph_iso"]
            a64, r0 = deflection_quadrature(key, b, r_ph, 64)
            a128, _ = deflection_quadrature(key, b, r_ph, 128)
            html, pts_h = trace_ray(key, b, "html")
            fine, pts_f = trace_ray(key, b, "fine")
            ray_pts[(b, key)] = (pts_h, pts_f)
            entry = dict(b_crit=bc, expected_from_b_crit=("escape" if b > bc else "capture"),
                         turning_point_r_iso=r0,
                         deflection_deg_quadrature=None if a64 is None else math.degrees(a64),
                         quadrature_64_vs_128_panels_diff_deg=None if a64 is None else math.degrees(a64 - a128),
                         weak_field_4M_over_b_deg=math.degrees(4.0 / b),
                         html_settings=html, fine_settings=fine)
            results["rays"][f"{b:.2f}"][key] = entry

            def fmt(rr):
                if rr["captured"]:
                    return f"捕獲 (歩数 {rr['steps']})"
                if not rr["exited"]:
                    return f"歩数の上限 {rr['steps']} で未決 (r_end = {rr['r_end']:.2f})"
                return (f"脱出, 曲がり {rr['deflection_deg_unwrapped']:.3f}° "
                        f"(atan2 表示 {rr['deflection_deg_atan2']:.1f}°), 最接近 r = {rr['r_min_seen']:.4f}")
            say(f"    {m['ja']} (b_crit = {bc:.4f}):")
            say("      求積（漸近値）: " + ("転回点なし → 捕獲" if a64 is None else
                                    f"{math.degrees(a64):.4f}° (転回点 r_iso = {r0:.5f}, 64 区間と 128 区間の差 "
                                    f"{math.degrees(a64 - a128):.1e}°)"))
            say("      RK4 [HTML 設定]: " + fmt(html))
            say("      RK4 [精密設定] : " + fmt(fine)
                + f"  |H|_end = {abs(fine['hamiltonian_end']):.1e}, 角運動量 {fine['ang_mom_end']:.6f}")
    say(f"  弱場の式 4M/b: b = 12 で {math.degrees(4/12):.3f}°")

    # ---- 5. α1 ----
    say("\n[5] 優先フレーム: g = e^{2Φ} η + (e^{2Φ} - e^{-2Φ}) u u を、速さ w で動く u で評価")
    results["alpha1"] = {}
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    for w, Phi in ((0.00123, 1e-6), (0.01, 1e-6), (0.1, 1e-4)):
        gam = 1 / math.sqrt(1 - w * w)
        # 太陽静止系で、背景は速度 -w（x 方向）で動く: u^μ = γ(1, -w, 0, 0), u_μ = γ(-1, -w, 0, 0)
        u_low = np.array([-gam, -gam * w, 0.0, 0.0])
        g = math.exp(2 * Phi) * eta + (math.exp(2 * Phi) - math.exp(-2 * Phi)) * np.outer(u_low, u_low)
        c0i = g[0, 1] / (Phi * w)
        c00 = (g[0, 0] - (-1 + 2 * Phi - 2 * Phi * Phi)) / (Phi * w * w)
        alpha1 = -2 * c0i
        results["alpha1"][f"w={w},Phi={Phi}"] = dict(g00=g[0, 0], g0x=g[0, 1], coeff_g0i_over_Phi_w=c0i,
                                                    coeff_g00_excess_over_Phi_w2=c00, alpha1=alpha1,
                                                    ratio_to_limit_1e_minus_4=abs(alpha1) / 1e-4)
        say(f"  w = {w}, Φ = {Phi:g}: g'_0x = {g[0,1]:.6e} → g'_0x/(Φ w) = {c0i:.6f}; "
            f"(g'_00 - (-1+2Φ-2Φ^2))/(Φ w^2) = {c00:.6f}; α1 = -2 × 係数 = {alpha1:.6f}; "
            f"|α1|/1e-4 = {abs(alpha1)/1e-4:.0f}")
    say("  本文: g'_00 = -1 + 2Φ - 2Φ^2 + 4Φ w^2, g'_0i = +4Φ w_i, α1 ≈ -8, 上限の約 8 万倍。")
    say(f"  統合版 HTML の既定（w = 0.00123, Φ = 1e-6）の表示 |g'_0i| = 4Φw = {4*1e-6*0.00123:.3e}")

    # ---- 図 ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"gr": "#1f77b4", "exp": "#9467bd", "rec": "#e69f00"}
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for key, m in MODELS.items():
        rs = np.linspace(max(m["rmin"] + 0.02, 0.3), 10, 800)
        ax[0].plot(rs, [bfuns[key](float(r)) for r in rs], color=col[key], label=m["label"])
        res = results["models"][key]
        ax[0].plot([res["r_ph_iso"]], [res["b_crit"]], "o", color=col[key])
        ax[0].annotate(f"{res['b_crit']:.3f}", (res["r_ph_iso"], res["b_crit"]),
                       textcoords="offset points", xytext=(6, -12), color=col[key])
    for b in (12.0, 5.30, 5.00):
        ax[0].axhline(b, color="gray", ls=":", lw=0.8)
    ax[0].set_ylim(3.5, 12.5)
    ax[0].set_xlabel("isotropic radius r / M")
    ax[0].set_ylabel("b(r) = r sqrt(h/f)  (impact parameter with turning point at r)")
    ax[0].set_title("Critical impact parameter = minimum of b(r)")
    ax[0].legend(fontsize=8)
    for key, m in MODELS.items():
        res = results["models"][key]
        rs = np.linspace(res["r_ph_iso"] * 1.15, 14, 800)
        Rs = [float(r) * math.sqrt(m["h"](float(r))) for r in rs]
        ax[1].plot(Rs, [L2funs[key](float(r)) for r in rs], color=col[key], label=m["label"])
        ax[1].plot([res["R_isco_area"]], [res["L_isco"] ** 2], "o", color=col[key])
        ax[1].annotate(f"R_ISCO={res['R_isco_area']:.3f}", (res["R_isco_area"], res["L_isco"] ** 2),
                       textcoords="offset points", xytext=(6, -14), color=col[key])
    ax[1].axvline(7.116, color=col["rec"], ls="--", lw=1)
    ax[1].text(7.16, 17.3, "Gemini: 7.116\n(not an extremum)", color=col["rec"], fontsize=8)
    ax[1].set_ylim(10, 18)
    ax[1].set_xlim(3, 14)
    ax[1].set_xlabel("areal radius R / M")
    ax[1].set_ylabel("L^2 of circular orbit")
    ax[1].set_title("ISCO = minimum of L^2 along circular orbits")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT_FIG1, dpi=130)
    plt.close(fig)

    fig, axs = plt.subplots(2, 3, figsize=(15, 9))
    for j, b in enumerate((12.0, 5.30, 5.00)):
        for i, (mode, title) in enumerate((("html", "RK4, settings taken from the workbench HTML (x0=-24)"),
                                           ("fine", "RK4, fine settings (x0=-2000), zoom"))):
            a = axs[i, j]
            for key, m in MODELS.items():
                pts = ray_pts[(b, key)][i]
                arr = np.array(pts)
                st = results["rays"][f"{b:.2f}"][key]["html_settings" if mode == "html" else "fine_settings"]
                lab = m["label"].split("  ")[0] + (": captured" if st["captured"] else
                                                    (f": {st['deflection_deg_unwrapped']:.1f} deg" if st["exited"]
                                                     else ": undecided"))
                a.plot(arr[:, 0], arr[:, 1], color=col[key], label=lab, lw=1.5)
            th = np.linspace(0, 2 * np.pi, 200)
            a.plot(0.5 * np.cos(th), 0.5 * np.sin(th), color="k", lw=0.8)
            a.set_aspect("equal")
            lim = 26 if mode == "html" else 14
            a.set_xlim(-lim, lim)
            a.set_ylim(-lim * 0.75, lim * 0.75)
            a.set_title(f"b/M = {b:.2f}\n{title}", fontsize=9)
            a.legend(fontsize=7, loc="lower left")
            a.set_xlabel("x / M (isotropic)")
            a.set_ylabel("y / M")
    fig.tight_layout()
    fig.savefig(OUT_FIG2, dpi=120)
    plt.close(fig)

    with open(OUT_JSON, "w", encoding="utf-8") as fp:
        json.dump(results, fp, ensure_ascii=False, indent=1, default=float)
    say("\n保存:")
    for p in (OUT_JSON, OUT_CSV, OUT_FIG1, OUT_FIG2, OUT_LOG):
        say("  " + p)
    with open(OUT_LOG, "w", encoding="utf-8") as fp:
        fp.write("\n".join(_log_lines) + "\n")


if __name__ == "__main__":
    main()
