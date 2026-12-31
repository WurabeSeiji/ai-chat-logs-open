#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
41 節「二つともテストする ― 4 成分の誘導計量と、ADM の大域拘束＋3 波の位相差」で
Gemini が報告した式・数値・ふるまいを、残っている文章から書き起こして確かめるプログラム。

実行: python3 このファイル   （引数なし。乱数なし。numpy と matplotlib だけを使う）
出力（このファイルと同じフォルダ）:
  sec41_..._results.json            テスト 1・テスト 2 の全結果
  sec41_..._test2_run_summary.csv          テスト 2 の走行ごとの読み出し（コア中心 x=120）
  sec41_..._test2_center_time_series.csv   テスト 2 のコア中心の読み出しの時間変化（6 時間単位ごと）
  sec41_..._figure.png              図
  sec41_..._run_log.txt             標準出力の写し

(a) 本文のどの式を使ったか
  テスト 1
    Φ_0 = u(r) e^{iω0 t}, Φ_a = u(r) e^{i k0 x_a} (a=1,2,3), u = u0 + δu, δu = q/r
    g_μν = η_μν + Σ_A (∂_μΦ_A^* ∂_νΦ_A + c.c.)
    s = 2 ω0² u0², r_k = k0²/ω0², d = δu/u0
    線形誘導型:  -g00 = 1 - s(1+d)²,          g_ij = (1 + r_k s (1+d)²) δ_ij
    逆数型:      -g00 = [1 + s(1+d)²]^(-1),   g_ij は同じ
    係数比較:    -g00/(-g00(∞)) = 1 - 2Φ_N + 2βΦ_N²,  g_ij/g_ij(∞) = 1 + 2γΦ_N
    本文の閉じた式: 線形 γ = r_k(1-s)/(1+r_k s), β = -(1-s)/(2s)
                    逆数 γ = r_k(1+s)/(1+r_k s), β = 3/2 - 1/(2s)
    近日点移動の GR 比 (2+2γ-β)/3、光の曲がりの GR 比 (1+γ)/2
  テスト 2
    χ = 1 + Φ/2, N = (1-Φ/2)/(1+Φ/2), f = N², h = χ⁴
    物質波: ω²/f - k²/h = m²、光波: ω²/f = k²/h
    v_物質上限 = sqrt((ω2²-ω1²)/(k2²-k1²)), v_光 = ω_L/k_L, c_内,真 = v_光/v_物質上限
    「収穫」の f = 1-2Φ+2Φ² ≈ (1+2Φ)^(-1)

(b) 本文に書かれていて使ったパラメータ
  テスト 1: r_k = 1, s = 1（逆数型で γ=β=1 になるとされた点）、s∈(0,1)、γ=1 ⇔ r_k = 1/(1-2s)、s<0.5
  テスト 2: 光波 1 本（質量 0）と同じ質量 m の物質波 2 本、隣接セルの位相差で (ω, k) を読む、
            動かす量は「等価原理のズレ δη」と「周波数倍率（分解能）」の 2 つ。
            本文には数値は c_内,真 = 1.00 しか無い（κ、周波数、m、格子、δη の定義は本文に無い）。

(c) 本文に無く、自分で置いたもの
  (c-1) 統合版の HTML（43 節で Gemini が作った emergent_gravity_workbench、
        「// TAB 2: カンニングなし3波実測 (ADM大域拘束)」）からそのまま取ったもの。
        41 節の「検証ラボ」自体は記録に無いので、同じとは限らない。
    - 1 次元格子 N=240、Δx=1、Δt=0.24、両端は 0 固定
    - Φ(i) = κ / sqrt(1 + ((i-120)/24)²)、既定 κ = 0.55   （手で置いた形。拘束の式を格子上で解いてはいない）
    - δη の定義: 光波だけ空間側を h_L = h^(1+δη) に替える。 c_L = sqrt(f/h_L), c_M = sqrt(f/h)
    - 波の式: ∂t²ψ = c ∂x(c ∂xψ) - m² f ψ を、
        ψ_next[i] = (2ψ[i] - ψ_prev[i] + Δt²( c[i]( c[i+1/2](ψ[i+1]-ψ[i]) - c[i-1/2](ψ[i]-ψ[i-1]) ) - m² f[i] ψ[i] )) / (1 + damp[i])
        （c[i±1/2] は隣との平均）で進める（リープフロッグ）
    - 吸収層（スポンジ）: i<12 で 0.08((12-i)/12)²、i>224 で 0.08((i-224)/16)²。 上の式の割り算 1/(1+damp) がそれ。
      これは HTML にある減衰項で、こちらで足したものではない。
    - 注入: i=12 に ramp·e^{-iω(t+Δt)}、ramp = min(1, t/15)
    - 周波数: ω_L = 0.26F, ω_1 = 0.22F, ω_2 = 0.36F, m = 0.16F（F が周波数倍率、既定 1.0、スライダは 0.7〜2.4）
    - 読み出し: ψ(t)ψ*(t-Δt) と ψ[i+1]ψ*[i] を係数 α=0.06 の指数移動平均でならし、
      その偏角の絶対値から ω（÷Δt）と k を読む。i = 28〜212。
      無効の判定（振幅² の平均 < 0.05、k_L < 0.02、k_2 <= k_1 + 0.03、分子・分母の下限 1e-6、c_内,真 > 2.5）も HTML のまま。
    - バッジの判定: |δη|>0.01 かつ |c-1|>0.025 で「等価原理の破れを検出」、|c-1|>0.04 で「分解能限界で崩れ」、他は「合格」
    - スライダの範囲: κ 0〜0.65、F 0.7〜2.4（0.1 刻み）、δη -0.25〜0.25（0.05 刻み）
  (c-2) こちらで決めたもの
    - 走行の長さ t = 3000（12500 歩）。コア中心 x=120 の読み出しを 25 歩（6 時間単位）ごとに記録する。
      （HTML は 1 描画あたり 8 歩で止めずに回り続けるので、長さの指定は無い）
    - 結果を読む時刻の窓（「最初の通過の窓」）。HTML の吸収層は波をほとんど吸わずに跳ね返し、注入点も
      値を固定するので壁として働く。そのため時間がたつと定在波になって読み出しが崩れる（HTML の JS を
      そのまま node で動かしても同じ。下の走行でもそのまま記録している）。そこで代表値は、
        窓の始まり = 3 波のうち一番遅い波の先頭がコア中心に届く時刻 + 45
        窓の終わり = 光波が右の吸収層の始まり（x=224）で折り返してコア中心に戻る時刻
      のあいだの平均・最小・最大で出す。到達時刻は格子の群速度 c² sin k /(sin(ωΔt)/Δt) を x=12 から積んで求める。
      この窓の決め方だけは f, h を使う（結果をいつ読むかを決めるためで、c_内,真 の読み出しそのものには使わない）。
      窓の外の値（t=3000 の値、t≥1500 の有効な読み出しの数）も並べて出す。
    - テスト 1 の誘導計量を場から直接作る確認の値: ω0 = 1, s = 0.30（HTML タブ 3 の既定）, r_k = 1, q = 0.05 u0,
      評価点 (x,y,z) = (30, 20, 10), t = 0.7、微分は幅 1e-4 の中心差分
    - 展開係数の取り出し: 幅 1e-3 の中心差分（1 次・2 次）
    - f・h の形によらないかの確認に使った別の形 3 つ（κ=0.55, F=1, δη=0）:
        指数型 f = e^{-2Φ}, h = e^{2Φ} ／ Step A 型 f = (1-Φ)², h = 1 ／ 勝手な形 f = (1+Φ)^(-3), h = (1+Φ)^(1/2)
    - スライダの外の F = 0.35（長波長側）を 1 本だけ足した（「長波長で 1 に張り付く」の確認用）
    - 比較用の予測 2 つ（読み出しには使わない）:
        連続の式の局所分散から c_内,真 = c_L/c_M = h^(-δη/2)
        格子の局所分散 (4/Δt²)sin²(ωΔt/2) = c²·4 sin²(k/2) + m² f から k を解き、同じ読み出しの式に入れた値
  割り算・規格化・減衰項で、上に書いた以外のものは入れていない。Gemini の数値に合わせる調整はしていない。
"""
import csv
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "sec41_reproduce_gemini_test1_four_component_induced_metric_ppn_and_test2_adm_constraint_three_wave_phase_difference_c_inner_true_20261231")
F_JSON = BASE + "_results.json"
F_SUM = BASE + "_test2_run_summary.csv"
F_PROF = BASE + "_test2_center_time_series.csv"
F_FIG = BASE + "_figure.png"
F_LOG = BASE + "_run_log.txt"


class Tee:
    def __init__(self, path):
        self.f = open(path, "w", encoding="utf-8")
        self.o = sys.stdout

    def write(self, s):
        self.o.write(s)
        self.f.write(s)

    def flush(self):
        self.o.flush()
        self.f.flush()


def taylor12(F, e=1e-3):
    """F(0)=F0 のまわりの 1 次・2 次の展開係数（中心差分）"""
    return (F(e) - F(-e)) / (2 * e), (F(e) - 2 * F(0.0) + F(-e)) / (e * e)


# ------------------------------------------------------------------ テスト 1
def g00_linear(s, d):
    return 1 - s * (1 + d) ** 2          # -g00


def g00_recip(s, d):
    return 1.0 / (1 + s * (1 + d) ** 2)  # -g00


def gij(s, rk, d):
    return 1 + rk * s * (1 + d) ** 2


def ppn_numeric(model, s, rk):
    g00 = g00_linear if model == "linear" else g00_recip
    c1, c2 = taylor12(lambda d: g00(s, d) / g00(s, 0.0))
    g1, _ = taylor12(lambda d: gij(s, rk, d) / gij(s, rk, 0.0))
    # F = 1 + c1 d + (c2/2) d²（c2 は 2 階微分）。1 - 2Φ_N + 2βΦ_N², Φ_N = -(c1/2) d  →  β = c2 / c1²,  γ = g1 / (-c1)
    return g1 / (-c1), c2 / c1 ** 2


def ppn_closed(model, s, rk):
    if model == "linear":
        return rk * (1 - s) / (1 + rk * s), -(1 - s) / (2 * s)
    return rk * (1 + s) / (1 + rk * s), 1.5 - 1 / (2 * s)


def induced_metric_from_fields():
    """4 成分の場から誘導計量を中心差分で直接作り、本文の式と比べる"""
    w0, s, rk = 1.0, 0.30, 1.0
    k0 = np.sqrt(rk) * w0
    u0 = np.sqrt(s / (2 * w0 ** 2))
    q = 0.05 * u0
    X0 = np.array([0.7, 30.0, 20.0, 10.0])  # t, x, y, z

    def u(X):
        return u0 + q / np.sqrt(X[1] ** 2 + X[2] ** 2 + X[3] ** 2)

    def fields(X):
        return [u(X) * np.exp(1j * w0 * X[0])] + [u(X) * np.exp(1j * k0 * X[a]) for a in (1, 2, 3)]

    e = 1e-4
    dP = []
    for mu in range(4):
        Xp, Xm = X0.copy(), X0.copy()
        Xp[mu] += e
        Xm[mu] -= e
        dP.append([(a - b) / (2 * e) for a, b in zip(fields(Xp), fields(Xm))])
    g = np.diag([-1.0, 1.0, 1.0, 1.0])
    for mu in range(4):
        for nu in range(4):
            g[mu, nu] += sum(2 * (np.conj(dP[mu][A]) * dP[nu][A]).real for A in range(4))
    r = np.sqrt((X0[1:] ** 2).sum())
    d = (q / r) / u0
    grad_u = -q * X0[1:] / r ** 3
    return dict(
        params=dict(omega0=w0, s=s, r_k=rk, u0=u0, q=q, point_txyz=X0.tolist(), d=d),
        g_numeric=g.tolist(),
        minus_g00_formula=g00_linear(s, d), minus_g00_numeric=-g[0, 0],
        gxx_formula=gij(s, rk, d), gxx_numeric=g[1, 1], gyy_numeric=g[2, 2], gzz_numeric=g[3, 3],
        gxx_minus_formula=g[1, 1] - gij(s, rk, d), eight_dxu_dxu=8 * grad_u[0] ** 2,
        gxy_numeric=g[1, 2], eight_dxu_dyu=8 * grad_u[0] * grad_u[1],
        g0x_numeric=g[0, 1],
    )


def test1():
    print("=" * 78)
    print("テスト 1: 4 成分の誘導計量と PPN パラメータ")
    print("=" * 78)
    out = {}
    im = induced_metric_from_fields()
    out["induced_metric_from_fields"] = im
    print("[1-0] 場から中心差分で直接作った誘導計量（線形誘導型）と本文の式の比較")
    print("  置いた値:", {k: (round(v, 6) if isinstance(v, float) else v) for k, v in im["params"].items()})
    print(f"  -g00: 数値 {im['minus_g00_numeric']:.10f} / 式 1-s(1+d)^2 = {im['minus_g00_formula']:.10f}")
    print(f"  g_xx: 数値 {im['gxx_numeric']:.10f} / 式 1+r_k s(1+d)^2 = {im['gxx_formula']:.10f}"
          f" / 差 {im['gxx_minus_formula']:.3e}（本文が落とした 8(∂x u)^2 = {im['eight_dxu_dxu']:.3e}）")
    print(f"  g_yy {im['gyy_numeric']:.10f}, g_zz {im['gzz_numeric']:.10f}（方向で違うのは 8(∂i u)^2 の分だけ）")
    print(f"  g_xy: 数値 {im['gxy_numeric']:.3e}（8 ∂x u ∂y u = {im['eight_dxu_dyu']:.3e}）, g_0x: {im['g0x_numeric']:.3e}")

    print("[1-1] 展開係数から数値で取り出した (γ, β) と本文の閉じた式")
    rows = []
    for model, slist in (("linear", [0.1, 0.3, 0.5, 0.7, 0.9]), ("reciprocal", [0.3, 0.5, 1.0, 2.0])):
        for s in slist:
            for rk in (0.5, 1.0, 2.0):
                gn, bn = ppn_numeric(model, s, rk)
                gc, bc = ppn_closed(model, s, rk)
                rows.append(dict(model=model, s=s, r_k=rk, gamma_numeric=gn, beta_numeric=bn,
                                 gamma_closed=gc, beta_closed=bc))
                print(f"  {model:10s} s={s:4.2f} r_k={rk:3.1f}: γ 数値 {gn:+.6f} 式 {gc:+.6f} | β 数値 {bn:+.6f} 式 {bc:+.6f}")
    out["ppn_numeric_vs_closed"] = rows
    out["max_abs_diff"] = max(max(abs(r["gamma_numeric"] - r["gamma_closed"]),
                                  abs(r["beta_numeric"] - r["beta_closed"])) for r in rows)
    print(f"  数値と式の差の最大: {out['max_abs_diff']:.2e}")

    print("[1-2] 線形誘導型: β の符号（s = 0.01〜0.99 を 0.01 刻み）")
    ss = np.arange(1, 100) / 100.0
    betas = np.array([ppn_numeric("linear", s, 1.0)[1] for s in ss])
    out["linear_beta_scan"] = dict(s=ss.tolist(), beta=betas.tolist(), beta_max=float(betas.max()),
                                   s_at_beta_max=float(ss[betas.argmax()]))
    print(f"  β の最大 {betas.max():+.6f}（s={ss[betas.argmax()]:.2f}）、最小 {betas.min():+.4f}（s={ss[betas.argmin()]:.2f}）→ 全域で負")

    print("[1-3] 線形誘導型: γ=1 を強制（r_k = 1/(1-2s)）したときの β と近日点移動の GR 比")
    rows = []
    for s in (0.05, 0.10, 0.20, 0.30, 0.40, 0.45, 0.49):
        rk = 1 / (1 - 2 * s)
        gn, bn = ppn_numeric("linear", s, rk)
        ratio = (2 + 2 * gn - bn) / 3
        rows.append(dict(s=s, r_k=rk, gamma=gn, beta=bn, perihelion_ratio=ratio))
        print(f"  s={s:4.2f} r_k={rk:8.4f}: γ={gn:.6f} β={bn:+.6f} 近日点比={ratio:.4f}")
    out["linear_gamma1_forced"] = rows

    print("[1-4] 逆数型: r_k=1, s=1 の点と、-g00·g_xx")
    gn, bn = ppn_numeric("reciprocal", 1.0, 1.0)
    out["reciprocal_rk1_s1"] = dict(gamma=gn, beta=bn)
    print(f"  r_k=1, s=1: γ={gn:.6f} β={bn:.6f}")
    rows = []
    for s in (0.3, 1.0, 2.0):
        for rk in (1.0, 2.0):
            for d in (0.0, 0.1, 0.5):
                p = g00_recip(s, d) * gij(s, rk, d)
                rows.append(dict(s=s, r_k=rk, d=d, minus_g00_times_gxx=p))
    out["reciprocal_area_product"] = rows
    print("  r_k=1 のとき -g00·g_xx:", sorted({round(r["minus_g00_times_gxx"], 12) for r in rows if r["r_k"] == 1.0}),
          "（s, d によらず 1）")
    print("  r_k=2 のとき -g00·g_xx:", [round(r["minus_g00_times_gxx"], 4) for r in rows if r["r_k"] == 2.0])
    rows = []
    for s in (0.3, 0.5, 0.93, 0.95, 1.0, 2.0):
        g_, b_ = ppn_numeric("reciprocal", s, 1.0)
        rows.append(dict(s=s, gamma=g_, beta=b_))
        print(f"  逆数型 r_k=1 s={s:4.2f}: γ={g_:.6f} β={b_:+.6f}")
    out["reciprocal_rk1_s_scan"] = rows
    return out


# ------------------------------------------------------------------ テスト 2
T2N, DT, XC, R0, ALPHA = 240, 0.24, 120, 24.0, 0.06


def metric_shape(shape, phi):
    if shape == "ADM":
        chi = 1 + 0.5 * phi
        N = (1 - 0.5 * phi) / chi
        return N * N, chi ** 4
    if shape == "exponential":
        return np.exp(-2 * phi), np.exp(2 * phi)
    if shape == "stepA_flat_space":
        return (1 - phi) ** 2, np.ones_like(phi)
    if shape == "arbitrary":
        return (1 + phi) ** -3.0, (1 + phi) ** 0.5
    raise ValueError(shape)


def expansions():
    print("[2-0] ADM の解の弱場展開（中心差分で取り出した 1 次・2 次の係数）")
    out = {}
    fun = {
        "f=N^2": lambda p: metric_shape("ADM", np.float64(p))[0],
        "h=chi^4": lambda p: metric_shape("ADM", np.float64(p))[1],
        "(1+2Phi)^-1": lambda p: 1 / (1 + 2 * p),
        "f*h": lambda p: np.prod(metric_shape("ADM", np.float64(p))),
        "sqrt(f*h)": lambda p: np.sqrt(np.prod(metric_shape("ADM", np.float64(p)))),
    }
    for name, F in fun.items():
        c1, c2 = taylor12(F)
        out[name] = dict(c1=float(c1), c2_coefficient=float(c2 / 2))
        print(f"  {name:12s} = 1 {c1:+.4f} Φ {c2 / 2:+.4f} Φ² + …")
    c1f, c2f = taylor12(fun["f=N^2"])
    c1h, _ = taylor12(fun["h=chi^4"])
    out["beta"] = float(c2f / c1f ** 2)   # f = 1 + c1 Φ + (c2/2)Φ² = 1 - 2Φ + 2βΦ²
    out["gamma"] = float(c1h / 2)
    print(f"  → γ = {out['gamma']:.4f}, β = {out['beta']:.4f}")
    return out


def build_runs():
    runs = []

    def add(group, shape="ADM", kappa=0.55, freq=1.0, eta=0.0):
        runs.append(dict(group=group, shape=shape, kappa=kappa, freq=freq, eta=eta))

    add("baseline")
    for e in np.round(np.arange(-0.25, 0.2501, 0.05), 2):
        add("eta_scan", eta=float(e))
    for F in np.round(np.arange(0.7, 2.4001, 0.1), 1):
        add("freq_scan", freq=float(F))
    add("freq_below_slider", freq=0.35)
    for k in (0.0, 0.2, 0.4, 0.65):
        add("kappa_scan", kappa=k)
    for sh in ("exponential", "stepA_flat_space", "arbitrary"):
        add("shape", shape=sh)
    return runs


def lattice_k(omega, c, m2f):
    S = (4 / DT ** 2) * np.sin(omega * DT / 2) ** 2
    K = (S - m2f) / c ** 2
    with np.errstate(invalid="ignore"):
        return np.where((K >= 0) & (K <= 4), 2 * np.arcsin(np.sqrt(np.clip(K, 0, 4) / 4)), np.nan)


def measure_at(ct_i, cx_i, amp_i):
    """HTML の t2MeasureAt の移植（走行をまとめて扱う）。引数は (R, 3)。
    戻り値: vL, vM, cIn（無効は nan）と status（文字列）、読んだ ω, k"""
    om = np.abs(np.angle(ct_i)) / DT
    k = np.abs(np.angle(cx_i))
    R = ct_i.shape[0]
    vL = np.full(R, np.nan)
    vM = np.full(R, np.nan)
    cI = np.full(R, np.nan)
    status = ["ok"] * R
    for r in range(R):
        if (amp_i[r] < 0.05).any():
            status[r] = "null:amp2<0.05(wave%s)" % "".join(str(j) for j in range(3) if amp_i[r, j] < 0.05)
            continue
        if k[r, 0] < 0.02 or k[r, 2] <= k[r, 1] + 0.03:
            status[r] = "null:k"
            continue
        v_l = om[r, 0] / k[r, 0]
        num = max(1e-6, om[r, 2] ** 2 - om[r, 1] ** 2)
        den = max(1e-6, k[r, 2] ** 2 - k[r, 1] ** 2)
        v_m = np.sqrt(num / den)
        c_in = v_l / v_m
        if not np.isfinite(c_in) or c_in <= 0 or c_in > 2.5:
            status[r] = "null:cIn_out_of_range"
            continue
        vL[r], vM[r], cI[r] = v_l, v_m, c_in
    return vL, vM, cI, status, om, k


def badge(eta, c_in):
    if not np.isfinite(c_in):
        return "波面到達待ち（読み出し無効）"
    dev = abs(c_in - 1.0)
    if abs(eta) > 0.01 and dev > 0.025:
        return "等価原理の破れを検出"
    if dev > 0.04:
        return "分解能限界で崩れ"
    return "創発・光速一定 (合格)"


SAMPLE_EVERY = 25      # 歩（= 6 時間単位）ごとにコア中心の読み出しを記録
MARGIN_AFTER_ARRIVAL = 45.0   # 窓の始まり = 一番遅い波の到達 + これ（注入の立ち上がり 15 と移動平均の時定数 Δt/α = 4 の数倍）
X_SRC, X_REFLECT = 12, 224    # 注入点と、右の吸収層の始まり


def test2():
    print("=" * 78)
    print("テスト 2: ADM の拘束の解 f, h の上の 3 波と、位相差だけの読み出し c_内,真")
    print("=" * 78)
    out = dict(expansions=expansions())
    runs = build_runs()
    R = len(runs)
    idx = np.arange(T2N)
    f = np.zeros((R, T2N))
    h = np.zeros((R, T2N))
    c = np.zeros((R, 3, T2N))
    omega = np.zeros((R, 3, 1))
    m2f = np.zeros((R, 3, T2N))
    for r, cfg in enumerate(runs):
        phi = cfg["kappa"] / np.sqrt(1 + ((idx - XC) / R0) ** 2)
        f[r], h[r] = metric_shape(cfg["shape"], phi)
        hL = h[r] ** (1 + cfg["eta"])
        c[r, 0] = np.sqrt(np.maximum(1e-4, f[r] / hL))
        c[r, 1] = c[r, 2] = np.sqrt(np.maximum(1e-4, f[r] / h[r]))
        F = cfg["freq"]
        omega[r, :, 0] = (0.26 * F, 0.22 * F, 0.36 * F)
        m = 0.16 * F
        m2f[r, 1] = m2f[r, 2] = m * m * f[r]
    damp = np.zeros(T2N)
    damp[:12] = 0.08 * ((12 - idx[:12]) / 12) ** 2
    damp[225:] = 0.08 * ((idx[225:] - 224) / 16) ** 2
    invD = 1 / (1 + damp[1:-1])
    cR = 0.5 * (c[:, :, 1:-1] + c[:, :, 2:])
    cLf = 0.5 * (c[:, :, 1:-1] + c[:, :, :-2])
    cc = c[:, :, 1:-1]
    mm = m2f[:, :, 1:-1]
    print(f"  CFL: max(c)Δt/Δx = {c.max() * DT:.3f}（1 以下）、走行数 {R}")

    # ---- 予測と「最初の通過の窓」（どちらも読み出しには使わない。結果を読む時刻を決めるためだけ）
    klat = np.stack([[lattice_k(omega[r, j, 0], c[r, j], m2f[r, j]) for j in range(3)] for r in range(R)])  # (R,3,N)
    with np.errstate(invalid="ignore", divide="ignore"):
        vg = c ** 2 * np.sin(klat) / (np.sin(omega * DT) / DT)            # 格子の群速度
        pred_lat = (omega[:, 0] / klat[:, 0]) / np.sqrt((omega[:, 2] ** 2 - omega[:, 1] ** 2) / (klat[:, 2] ** 2 - klat[:, 1] ** 2))
        slow = 1.0 / vg
    pred_cont = h ** (-np.array([cfg["eta"] for cfg in runs])[:, None] / 2)

    def travel(r, j, a, b):
        seg = slow[r, j, a:b + 1]
        if not np.isfinite(seg).all():
            return np.inf
        return float(((seg[:-1] + seg[1:]) / 2).sum())

    windows = []
    for r in range(R):
        arr = [travel(r, j, X_SRC, XC) for j in range(3)]
        t_a = max(arr) + MARGIN_AFTER_ARRIVAL
        t_b = arr[0] + 2 * travel(r, 0, XC, X_REFLECT)   # 光波が右端で折り返してコア中心に戻る時刻
        evan = [j for j in range(3) if not np.isfinite(klat[r, j, X_SRC:X_REFLECT + 1]).all()]
        windows.append(dict(arrival=arr, t_a=t_a, t_b=t_b, evanescent_waves=evan))

    C = np.zeros((R, 3, T2N), dtype=complex)
    P = np.zeros_like(C)
    ct = np.zeros_like(C)
    cx = np.zeros_like(C)
    amp2 = np.zeros((R, 3, T2N))
    sl = slice(28, 213)
    sl1 = slice(29, 214)
    t = 0.0
    T_END = 3000.0
    nsteps = int(round(T_END / DT))
    series_t, series_c, series_vL, series_vM, series_amp = [], [], [], [], []
    t0 = time.time()
    for n in range(1, nsteps + 1):
        Nn = np.zeros_like(C)
        lap = cc * (cR * (C[:, :, 2:] - C[:, :, 1:-1]) - cLf * (C[:, :, 1:-1] - C[:, :, :-2]))
        Nn[:, :, 1:-1] = (2 * C[:, :, 1:-1] - P[:, :, 1:-1] + DT * DT * (lap - mm * C[:, :, 1:-1])) * invD
        ramp = min(1.0, t / 15.0)
        Nn[:, :, 12] = ramp * np.exp(-1j * omega[:, :, 0] * (t + DT))
        P, C = C, Nn
        ct[:, :, sl] += ALPHA * (C[:, :, sl] * np.conj(P[:, :, sl]) - ct[:, :, sl])
        cx[:, :, sl] += ALPHA * (C[:, :, sl1] * np.conj(C[:, :, sl]) - cx[:, :, sl])
        amp2[:, :, sl] += ALPHA * (np.abs(C[:, :, sl]) ** 2 - amp2[:, :, sl])
        t += DT
        if n % SAMPLE_EVERY == 0:
            vL, vM, cI, _, _, _ = measure_at(ct[:, :, XC], cx[:, :, XC], amp2[:, :, XC])
            series_t.append(t)
            series_c.append(cI)
            series_vL.append(vL)
            series_vM.append(vM)
            series_amp.append(np.abs(C).max(axis=(1, 2)))
    series_t = np.array(series_t)
    series_c = np.array(series_c)      # (時刻, 走行)
    series_vL = np.array(series_vL)
    series_vM = np.array(series_vM)
    series_amp = np.array(series_amp)
    print(f"  時間発展 {nsteps} 歩（t = {t:.1f}）、所要 {time.time() - t0:.1f} 秒")
    vL_end, vM_end, cI_end, st_end, _, _ = measure_at(ct[:, :, XC], cx[:, :, XC], amp2[:, :, XC])

    summary, series_rows = [], []
    for r, cfg in enumerate(runs):
        w = windows[r]
        in_win = (series_t >= w["t_a"]) & (series_t <= w["t_b"])
        cw, vLw, vMw = series_c[in_win, r], series_vL[in_win, r], series_vM[in_win, r]
        ok = np.isfinite(cw)
        has = bool(ok.any())
        mean_c = float(cw[ok].mean()) if has else float("nan")
        # 窓のあと、読み出しが初めて 1 から 0.1 以上外れるか無効になる時刻
        after = np.where((series_t > w["t_a"]) & (~np.isfinite(series_c[:, r]) | (np.abs(series_c[:, r] - 1) > 0.1)))[0]
        row = dict(
            run=r, **cfg,
            f_center=f[r, XC], h_center=h[r, XC], c_matter_center=c[r, 1, XC], c_light_center=c[r, 0, XC],
            pred_continuum_center=pred_cont[r, XC], pred_lattice_center=float(pred_lat[r, XC]),
            k_lattice_light_center=float(klat[r, 0, XC]), k_lattice_m1_center=float(klat[r, 1, XC]),
            k_lattice_m2_center=float(klat[r, 2, XC]),
            evanescent_waves="".join(str(j) for j in w["evanescent_waves"]),
            arrival_light=w["arrival"][0], arrival_m1=w["arrival"][1], arrival_m2=w["arrival"][2],
            window_t_a=w["t_a"], window_t_b=w["t_b"],
            window_samples=int(in_win.sum()), window_valid=int(ok.sum()),
            c_in_window_mean=mean_c,
            c_in_window_min=float(cw[ok].min()) if has else float("nan"),
            c_in_window_max=float(cw[ok].max()) if has else float("nan"),
            v_light_window_mean=float(vLw[ok].mean()) if has else float("nan"),
            v_matter_window_mean=float(vMw[ok].mean()) if has else float("nan"),
            badge_window_mean=badge(cfg["eta"], mean_c),
            t_first_bad_after_window_start=float(series_t[after[0]]) if len(after) else float("nan"),
            c_in_center_t3000=cI_end[r], status_center_t3000=st_end[r],
            n_valid_samples_t1500_to_3000=int(np.isfinite(series_c[series_t >= 1500, r]).sum()),
            n_near1_samples_t1500_to_3000=int((np.abs(series_c[series_t >= 1500, r] - 1) < 0.05).sum()),
            n_samples_t1500_to_3000=int((series_t >= 1500).sum()),
            max_abs_psi_t3000=float(series_amp[-1, r]),
        )
        summary.append(row)
        for it, tt in enumerate(series_t):
            series_rows.append(dict(run=r, group=cfg["group"], shape=cfg["shape"], kappa=cfg["kappa"], freq=cfg["freq"],
                                    eta=cfg["eta"], t=round(float(tt), 2), in_window=int(in_win[it]),
                                    v_light=series_vL[it, r], v_matter_limit=series_vM[it, r], c_in=series_c[it, r],
                                    max_abs_psi=series_amp[it, r]))

    def show(title, group, key):
        print(title)
        for row in summary:
            if row["group"] != group:
                continue
            ev = f" 伝わらない波: {row['evanescent_waves']}" if row["evanescent_waves"] else ""
            print(f"  {key}={row[key]!s:>17}: 窓 t=[{row['window_t_a']:.0f}, {row['window_t_b']:.0f}] 有効 {row['window_valid']}/{row['window_samples']} | "
                  f"v_光={row['v_light_window_mean']:.4f} v_物質上限={row['v_matter_window_mean']:.4f} "
                  f"c_内,真 平均 {row['c_in_window_mean']:.4f} [{row['c_in_window_min']:.4f}, {row['c_in_window_max']:.4f}] | "
                  f"予測 連続 {row['pred_continuum_center']:.4f} 格子 {row['pred_lattice_center']:.4f} | {row['badge_window_mean']} | "
                  f"崩れ始め t={row['t_first_bad_after_window_start']:.0f} | t=3000: {row['c_in_center_t3000']:.4f} ({row['status_center_t3000']}) | "
                  f"t≥1500 で有効 {row['n_valid_samples_t1500_to_3000']}/{row['n_samples_t1500_to_3000']}、うち |c-1|<0.05 は {row['n_near1_samples_t1500_to_3000']} | "
                  f"max|ψ|(t=3000)={row['max_abs_psi_t3000']:.2f}{ev}")

    print("（値はコア中心 x=120 の読み出し。「窓」は 3 波の先頭が全部届いてから、光波の右端での折り返しが戻るまで）")
    r0 = 0
    print("[2-1'] 既定の走行のコア中心の時間変化（30 時間単位ごと。nan は HTML の判定で無効）")
    line = []
    for it, tt in enumerate(series_t):
        if (it + 1) % 5 == 0 and tt <= 1500.01:
            line.append(f"{tt:.0f}:{series_c[it, r0]:.4f}")
    print("   " + " ".join(line))
    show("[2-1] 既定（ADM, κ=0.55, F=1.0, δη=0）", "baseline", "shape")
    show("[2-2] δη を動かす（κ=0.55, F=1.0）", "eta_scan", "eta")
    show("[2-3] 周波数倍率 F を動かす（κ=0.55, δη=0）", "freq_scan", "freq")
    show("[2-3'] スライダの外の長波長側（こちらで足した 1 本）", "freq_below_slider", "freq")
    show("[2-4] κ を動かす（F=1.0, δη=0）", "kappa_scan", "kappa")
    show("[2-5] f, h の形を替える（κ=0.55, F=1.0, δη=0）", "shape", "shape")
    out["runs"] = summary
    out["settings"] = dict(N=T2N, dt=DT, xc=XC, r0=R0, ema_alpha=ALPHA, t_end=T_END, steps=nsteps,
                           sample_every_steps=SAMPLE_EVERY, margin_after_arrival=MARGIN_AFTER_ARRIVAL,
                           x_source=X_SRC, x_reflect=X_REFLECT)
    return out, summary, series_rows


def write_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def figure(t1, summary, series_rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["Hiragino Sans", "Hiragino Maru Gothic Pro", "AppleGothic", "sans-serif"]
    plt.rcParams["axes.unicode_minus"] = False
    BLUE, ORANGE, AQUA, YELLOW, INK, SUB = "#257de0", "#f47230", "#00b894", "#f2a600", "#191919", "#666666"
    fig, axs = plt.subplots(2, 2, figsize=(13.5, 9.4), dpi=130)

    def style(ax, title, xl, yl):
        ax.set_title(title, fontsize=10.5, color=INK, loc="left")
        ax.set_xlabel(xl, color=SUB)
        ax.set_ylabel(yl, color=SUB)
        ax.grid(True, color="#e6e6e6", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=SUB)

    def err(ax, rows, key):
        x = np.array([r[key] for r in rows])
        y = np.array([r["c_in_window_mean"] for r in rows])
        lo = np.array([r["c_in_window_min"] for r in rows])
        hi = np.array([r["c_in_window_max"] for r in rows])
        ok = np.isfinite(y)
        ax.errorbar(x[ok], y[ok], yerr=[y[ok] - lo[ok], hi[ok] - y[ok]], fmt="o", color=BLUE, ms=6, capsize=3, lw=1.2,
                    label="走行の読み出し（最初の通過の窓の平均と最小・最大）")
        if (~ok).any():
            ax.plot(x[~ok], np.ones((~ok).sum()), "x", color=SUB, ms=8, label="窓の中に有効な読み出しが無い")

    ax = axs[0, 0]
    base = summary[0]
    ax.axvspan(base["window_t_a"], base["window_t_b"], color="#efefef", lw=0)
    ax.axhline(1, color="#bbbbbb", lw=1)
    names = {"ADM": ("ADM  f=N², h=χ⁴", BLUE), "exponential": ("指数型 f=e^(-2Φ), h=e^(2Φ)", ORANGE),
             "stepA_flat_space": ("Step A 型 f=(1-Φ)², h=1", AQUA), "arbitrary": ("勝手な形 f=(1+Φ)^(-3), h=(1+Φ)^(1/2)", YELLOW)}
    for sh, (lab, col) in names.items():
        pr = [p for p in series_rows if p["shape"] == sh and p["group"] in ("baseline", "shape") and p["t"] <= 1500]
        ax.plot([p["t"] for p in pr], [p["c_in"] for p in pr], color=col, lw=1.8, marker="o", ms=2.5, label=lab)
    ax.set_ylim(0.0, 2.5)
    ax.text(base["window_t_a"] + 5, 2.33, "ADM の窓", color=SUB, fontsize=9)
    style(ax, "テスト 2: コア中心の c_内,真 の時間変化（F=1, δη=0。切れ目は読み出し無効）",
          "時刻 t", "c_内,真（x=120）")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")

    ax = axs[0, 1]
    rows = [r for r in summary if r["group"] == "eta_scan"]
    x = [r["eta"] for r in rows]
    ax.axhline(1, color="#bbbbbb", lw=1)
    ax.plot(x, [r["pred_continuum_center"] for r in rows], color=ORANGE, lw=2, label="連続の式の予測 h^(-δη/2)")
    ax.plot(x, [r["pred_lattice_center"] for r in rows], color=AQUA, lw=2, ls="--", label="格子の分散からの予測")
    err(ax, rows, "eta")
    style(ax, "テスト 2: δη を動かす（ADM, κ=0.55, F=1.0）", "等価原理のズレ δη", "c_内,真（コア中心）")
    ax.legend(frameon=False, fontsize=8.5)

    ax = axs[1, 0]
    rows = [r for r in summary if r["group"] in ("freq_scan", "freq_below_slider")]
    rows.sort(key=lambda r: r["freq"])
    x = [r["freq"] for r in rows]
    ax.axhline(1, color="#bbbbbb", lw=1)
    ax.plot(x, [r["pred_lattice_center"] for r in rows], color=AQUA, lw=2, ls="--", label="格子の分散からの予測")
    err(ax, rows, "freq")
    style(ax, "テスト 2: 周波数倍率 F を動かす（ADM, κ=0.55, δη=0。スライダは 0.7〜2.4）", "周波数倍率 F", "c_内,真（コア中心）")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")

    ax = axs[1, 1]
    s = np.linspace(0.05, 0.99, 200)
    ax.axhline(1, color="#bbbbbb", lw=1)
    ax.text(0.06, 1.07, "GR: β = 1", color=SUB, fontsize=9)
    ax.plot(s, -(1 - s) / (2 * s), color=ORANGE, lw=2, label="線形誘導型 β = -(1-s)/(2s)")
    s2 = np.linspace(0.2, 2.0, 200)
    ax.plot(s2, 1.5 - 1 / (2 * s2), color=BLUE, lw=2, label="逆数型 β = 3/2 - 1/(2s)")
    pts = [r for r in t1["ppn_numeric_vs_closed"] if r["r_k"] == 1.0]
    ax.plot([r["s"] for r in pts], [r["beta_numeric"] for r in pts], "o", color=INK, ms=5, label="展開係数から数値で取り出した β")
    ax.set_ylim(-3, 1.6)
    style(ax, "テスト 1: β と背景強度 s", "s = 2ω0²u0²", "β")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")

    fig.suptitle("41 節の再現: 4 成分の誘導計量の PPN と、3 波の位相差だけで読む c_内,真", fontsize=13, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(F_FIG)
    plt.close(fig)


def jsonable(o):
    if isinstance(o, dict):
        return {k: jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


def main():
    sys.stdout = Tee(F_LOG)
    print("実行:", os.path.basename(__file__))
    print("numpy", np.__version__, "/ python", sys.version.split()[0])
    t1 = test1()
    t2, summary, series_rows = test2()
    write_csv(F_SUM, summary)
    write_csv(F_PROF, series_rows)
    with open(F_JSON, "w", encoding="utf-8") as fp:
        json.dump(jsonable(dict(test1=t1, test2=t2)), fp, ensure_ascii=False, indent=1)
    figure(t1, summary, series_rows)
    print("保存:")
    for p in (F_JSON, F_SUM, F_PROF, F_FIG, F_LOG):
        print("  ", p)


if __name__ == "__main__":
    main()
