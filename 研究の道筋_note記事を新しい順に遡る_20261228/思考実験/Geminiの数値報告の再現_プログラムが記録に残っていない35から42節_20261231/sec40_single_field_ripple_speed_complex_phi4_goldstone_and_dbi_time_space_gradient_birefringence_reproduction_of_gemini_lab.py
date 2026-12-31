#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
40 節「厳密に検証する」の「1枚場・作り込みゼロの数値実測ラボ」の書き起こしと再現。

Gemini が 40 節で使った「ラボ」のプログラムは記録に残っていない。
残っている本文の式と、43 節で Gemini が作った統合版 HTML のタブ 3
（`// TAB 3: 1枚場の限界 & PPN反証`）を手がかりに、同じ計算を書き起こして走らせる。

(a) 本文のどの式を使ったか
  ② 複素 φ⁴: L = |∂tφ|² − |∇φ|² − m²|φ|² − (λ/2)|φ|⁴
      運動方程式  φ_tt = φ_xx − (m² + λ|φ|²) φ
      背景        φ = A0 exp(−i ω0 t),  ω0² = m² + λ A0²
      低波数の音速 c_s² = λ A0² / (2 m² + 3 λ A0²)
      4 次の分散式 (ω²−k²)(ω²−k²−2λA0²) − 4 ω0² ω² = 0
  ④ DBI: L = 1 − sqrt(1 − X),  X = φ_t² − |∇φ|²
      運動方程式（L から導いたもの。HTML タブ 3 の dbiAcc と 1 次元で同じ形）
        φ_tt = [ (1−X)(∇²φ) + 2 φ_t (∇φ·∇φ_t) − (∇φ·∇)(∇φ)·∇φ ] / (1 + |∇φ|²)
        1 次元では  φ_tt = [ (1 − φ_t²) φ_xx + 2 φ_t φ_x φ_tx ] / (1 + φ_x²)
      時間勾配の背景 φ0 = v0 t :  c_s² = 1 − v0²
      空間勾配の背景 φ0 = s0 x :  c_r² = 1/(1 + s0²),  c_⊥² = 1
      有効計量の一般式  G^{μν} = L_X η^{μν} − (係数) L_XX ∂^μφ0 ∂^νφ0
        本文は係数 1、清書の注釈は係数 2 が要ると指摘している。ここで両方を計算して判定する。

(b) 本文に書かれていて使ったパラメータ
  ① φ⁴: λ > 0 で A0 を 0.4 → 2.0（報告値: 実測速度 0.25 → 0.54）。λ = −0.3（報告: 伝わらず育って崩れる）。
  ② DBI 時間勾配: v0 を 0.0 → 0.90（報告値: 1.00 → 0.44、sqrt(1−v0²) に乗る）。
  ③ DBI 空間勾配: s0（本文に数値は無い。報告: 動径は 1/sqrt(1+s0²)、接線は 1.00 のまま）。

(c) 本文に無く自分で置いたもの
  統合版 HTML のタブ 3 から取ったもの（40 節のラボと同じである保証は無い）:
    - m = 1、λ > 0 の既定値 λ = 1.0、s0 の既定値 1.20、v0 の既定値 0.75、A0 の既定値 1.0
    - 1 次元の周期格子 240 点、格子間隔 1、時間刻み dt = 0.10
    - 初期条件: φ⁴ は位相に 0.04·exp(−((i−120)/7)²) のこぶ、速度は −i ω0 φ。
                DBI は δφ = amp·exp(−((i−120)/5)²)（時間勾配 amp = 0.015、空間勾配 amp = 0.02）、δφ_t = 0
    - 積分法: HTML と同じ 2 次の予測子・修正子（φ⁴ は速度ベルレ形、DBI はホイン形）
    - 速さの測り方: t > 12 で格子 125〜228 の最大点を放物線補間し、c = (x − 120)/t。x > 220 で終了。
    - 崩壊の判定: |φ| の最大が 4·A0 を超えたら「不安定」（HTML の判定）。
    - φ⁴ の位相の読み方: exp(+i ω0 t) を掛けて背景の回転を戻してから atan2。
  自分で置いたもの（HTML にも無い）:
    - 振るパラメータの点: A0 = 0.4, 0.7, 1.0, 1.5, 2.0 / v0 = 0, 0.30, 0.60, 0.75, 0.90 / s0 = 0, 0.50, 1.20, 2.50
    - 速さの第 2 の測り方: 山の位置 x(t) の後半を直線で当てはめた傾き（(x−120)/t は出発時のずれを含むため）。
    - 接線方向の測定。HTML のタブ 3 は接線方向を走らせておらず、c⊥ = 1.00 は線を引いているだけである。
      ここでは 2 通りで測る。
        (i) 平面波: 背景の勾配 s0 が進む向きに直交する場合の 1 次元の式
              φ_tt = [ (1 + s⊥² − φ_t²) φ_ll + 2 φ_t φ_l φ_tl ] / (1 + s⊥² + φ_l²)
            （上の一般式で ∇φ = (s⊥, φ_l) と置いたもの）
        (ii) 2 次元の周期格子 240×240 に同じガウス形のこぶ（幅 5、amp 0.02）を置き、
             上の一般式をそのまま進めて、x 軸上と y 軸上の山の位置を測る。t = 100 まで。
    - λ < 0 の走行は、HTML なら山が x > 220 に着いた時点で止まるところを、止めずに t = 1500 まで続ける。
    - λ < 0 の育つ速さ: 位相のこぶを 0.04 から 1e-8 に小さくした別の走行で、
      |φ| − A0 のフーリエ成分（理論で最も育つ波数）の対数を直線で当てはめる。
      窓は「そのフーリエ成分の大きさが 1e-6·A0 を超えてから 1e-3·A0 を超えるまで」。
      理論値は 4 次の分散式で k² を格子の値 2 − 2cos k に置き換えて解いた Im ω の最大。
    - 有効計量の係数の判定: L(φ_t, φ_x, φ_y) の 2 階微分を中心差分（幅 1e-4）で数値的に取り、
      ゆらぎの 2 次の作用の係数から c² = −H_xx/H_tt 等を出して、係数 1 の式・係数 2 の式と比べる。
  割り算・規格化・減衰項は足していない。乱数は使っていない。

実行: python3 このファイル  （結果の JSON・CSV・PNG を同じフォルダに書く。標準出力はログに写す）
"""
import json
import os
import sys
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = "sec40_single_field_ripple_speed_complex_phi4_goldstone_and_dbi_time_space_gradient_birefringence"
N = 240
X0 = 120
DT = 0.10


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


def lap(a):
    return np.roll(a, -1) - 2 * a + np.roll(a, 1)


def cdiff(a):
    return 0.5 * (np.roll(a, -1) - np.roll(a, 1))


class PeakTracker:
    """HTML タブ 3 の「右進行ピーク抽出」と同じ。"""

    def __init__(self):
        self.xR = float(X0)
        self.cMeas = None
        self.done = False
        self.track = []  # (t, xR)

    def update(self, prof, t):
        if t > 12:
            seg = prof[125:229]
            bi = 125 + int(np.argmax(seg))
            if 125 < bi < 228:
                yL, yC, yR = prof[bi - 1], prof[bi], prof[bi + 1]
                den = yL - 2 * yC + yR
                sh = 0.5 * (yL - yR) / den if abs(den) > 1e-12 else 0.0
                self.xR = bi + max(-0.5, min(0.5, sh))
                self.cMeas = (self.xR - X0) / t
                self.track.append((t, self.xR))
                if self.xR > 220:
                    self.done = True

    def slope(self):
        """山の位置 x(t) の後半の直線当てはめの傾き（自分で足した測り方）。"""
        if len(self.track) < 20:
            return None
        tr = np.array(self.track)
        h = tr[len(tr) // 2:]
        return float(np.polyfit(h[:, 0], h[:, 1], 1)[0])


# ---------------------------------------------------------------- φ⁴
def phi4_theory_cs(A0, lam, m2=1.0):
    num = lam * A0 * A0
    den = 2 * m2 + 3 * lam * A0 * A0
    if num < 0 or den <= 0:
        return float("nan")
    return float(np.sqrt(num / den))


def phi4_dispersion_W(K2, A0, lam, m2=1.0):
    """4 次の分散式を W = ω² の 2 次式として解く。小さいほうの根を返す。"""
    w02 = m2 + lam * A0 * A0
    b = 2 * K2 + 2 * lam * A0 * A0 + 4 * w02
    c = K2 * (K2 + 2 * lam * A0 * A0)
    disc = b * b - 4 * c
    return 0.5 * (b - np.sqrt(disc + 0j))


def run_phi4(A0, lam, tmax=700.0, record=False, bump=0.04, stop_on_done=True, fit_lo=1e-4, fit_hi=0.05):
    w2 = 1 + lam * A0 * A0
    out = dict(A0=A0, lam=lam, omega0_sq=w2, c_theory=phi4_theory_cs(A0, lam))
    if w2 <= 0.1:
        out.update(status="HTML は ω0² <= 0.1 として走らせずに不安定と表示", t_end=0.0, c_meas=None)
        return out
    om0 = np.sqrt(w2)
    i = np.arange(N)
    th = bump * np.exp(-((i - X0) / 7.0) ** 2)
    re = A0 * np.cos(th)
    im = A0 * np.sin(th)
    vre = om0 * im
    vim = -om0 * re

    def acc(re, im):
        m2e = 1 + lam * (re * re + im * im)
        return lap(re) - m2e * re, lap(im) - m2e * im

    pk = PeakTracker()
    t = 0.0
    unstable = False
    series = []
    # 理論で最も育つ波数（λ<0 のときだけ意味がある）
    ks = 2 * np.pi * np.arange(1, N // 2) / N
    K2 = 2 - 2 * np.cos(ks)
    W = phi4_dispersion_W(K2, A0, lam)
    growth = np.where(W.real < 0, np.sqrt(np.maximum(-W.real, 0)), 0.0)
    nstar = int(np.argmax(growth)) + 1
    step = 0
    t_done = None
    c_done = None
    while t < tmax and not (pk.done and stop_on_done):
        a1r, a1i = acc(re, im)
        tr = re + DT * vre + 0.5 * DT * DT * a1r
        ti = im + DT * vim + 0.5 * DT * DT * a1i
        a2r, a2i = acc(tr, ti)
        re, im = tr, ti
        vre = vre + 0.5 * DT * (a1r + a2r)
        vim = vim + 0.5 * DT * (a1i + a2i)
        amp = np.hypot(re, im)
        maxA = amp.max()
        t += DT
        step += 1
        if record and step % 5 == 0:
            dev = amp - A0
            fk = np.abs(np.fft.rfft(dev)[nstar]) * 2 / N
            series.append((t, float(np.abs(dev).max()), float(fk), float(maxA)))
        if not np.isfinite(maxA) or maxA > 4.0 * A0:
            unstable = True
            break
        c, s = np.cos(om0 * t), np.sin(om0 * t)
        prof = np.arctan2(im * c + re * s, re * c - im * s)
        if not pk.done:
            pk.update(prof, t)
            if pk.done:
                t_done, c_done = t, pk.cMeas
    out.update(status="不安定（|φ| の最大が 4·A0 を超えた）" if unstable else ("山が x>220 に到達" if pk.done else "tmax まで走って終了"),
               t_end=round(t, 4), c_meas=pk.cMeas, c_slope=pk.slope(), x_peak=pk.xR, bump=bump,
               t_when_peak_passed_220=t_done, c_meas_when_peak_passed_220=c_done,
               max_amplitude_over_A0_at_end=float(maxA / A0),
               growth_theory_max=float(growth.max()), growth_theory_mode_n=nstar,
               growth_theory_k=float(ks[nstar - 1]))
    if record:
        out["series"] = series
        s = np.array(series)
        # 窓はフーリエ成分そのものの大きさで決める（max||φ|−A0| は、時間刻みによる一様な
        # 振幅の脈動 ~ (ω0·dt)² が最初から乗るので、窓の判定には使えない）
        sel = (s[:, 2] > fit_lo * A0) & (s[:, 2] < fit_hi * A0)
        if sel.sum() >= 5:
            # 最初に fit_hi·A0 を超えるまでの連続した区間だけ使う
            first_big = np.argmax(s[:, 2] >= fit_hi * A0) if (s[:, 2] >= fit_hi * A0).any() else len(s)
            sel[first_big:] = False
            if sel.sum() >= 5:
                p = np.polyfit(s[sel, 0], np.log(s[sel, 2]), 1)
                out["growth_measured"] = float(p[0])
                out["growth_fit_window"] = [float(s[sel, 0].min()), float(s[sel, 0].max())]
    return out


# ---------------------------------------------------------------- DBI
def run_dbi_1d(v0=0.0, s_par=0.0, s_perp=0.0, amp=0.02, tmax=700.0):
    """1 次元の DBI。s_par: 進む向きの背景勾配、s_perp: 進む向きに直交する背景勾配、v0: 背景の時間勾配。
    s_perp = 0 のとき HTML タブ 3 の dbiAcc と同じ式。"""
    i = np.arange(N)
    dp = amp * np.exp(-((i - X0) / 5.0) ** 2)
    dpt = np.zeros(N)

    def acc(dp, dpt):
        pt = v0 + dpt
        px = s_par + cdiff(dp)
        pxx = lap(dp)
        ptx = cdiff(dpt)
        return ((1 + s_perp ** 2 - pt * pt) * pxx + 2 * pt * px * ptx) / (1 + s_perp ** 2 + px * px)

    pk = PeakTracker()
    t = 0.0
    unstable = False
    while t < tmax and not pk.done:
        a1 = acc(dp, dpt)
        np_ = dp + DT * dpt + 0.5 * DT * DT * a1
        npt = dpt + DT * a1
        a2 = acc(np_, npt)
        dp = np_
        dpt = dpt + 0.5 * DT * (a1 + a2)
        if (not np.all(np.isfinite(dp))) or np.abs(dp).max() > 2.0:
            unstable = True
            break
        t += DT
        pk.update(dp, t)
    return dict(v0=v0, s_par=s_par, s_perp=s_perp, amp=amp,
                status="不安定" if unstable else ("山が x>220 に到達" if pk.done else "tmax まで走って終了"),
                t_end=round(t, 4), c_meas=pk.cMeas, c_slope=pk.slope(), x_peak=pk.xR)


def run_dbi_2d(s0, amp=0.02, tend=100.0):
    """2 次元の DBI。背景 φ0 = s0·x。x 軸上（動径＝勾配の向き）と y 軸上（接線＝直交の向き）の山を測る。"""
    ii, jj = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")  # 軸 0 = x, 軸 1 = y
    dp = amp * np.exp(-(((ii - X0) ** 2 + (jj - X0) ** 2) / 25.0))
    dpt = np.zeros((N, N))

    def d(a, ax):
        return 0.5 * (np.roll(a, -1, ax) - np.roll(a, 1, ax))

    def d2(a, ax):
        return np.roll(a, -1, ax) - 2 * a + np.roll(a, 1, ax)

    def acc(dp, dpt):
        pt = dpt
        px = s0 + d(dp, 0)
        py = d(dp, 1)
        pxx = d2(dp, 0)
        pyy = d2(dp, 1)
        pxy = d(d(dp, 0), 1)
        ptx = d(dpt, 0)
        pty = d(dpt, 1)
        one_minus_X = 1 - pt * pt + px * px + py * py
        num = (one_minus_X * (pxx + pyy) + 2 * pt * (px * ptx + py * pty)
               - px * px * pxx - 2 * px * py * pxy - py * py * pyy)
        return num / (1 + px * px + py * py)

    pkx, pky = PeakTracker(), PeakTracker()
    t = 0.0
    nsteps = int(round(tend / DT))
    for _ in range(nsteps):
        a1 = acc(dp, dpt)
        np_ = dp + DT * dpt + 0.5 * DT * DT * a1
        npt = dpt + DT * a1
        a2 = acc(np_, npt)
        dp = np_
        dpt = dpt + 0.5 * DT * (a1 + a2)
        t += DT
        if not pkx.done:
            pkx.update(dp[:, X0], t)
        if not pky.done:
            pky.update(dp[X0, :], t)
        if pky.done and pkx.done:
            break
    return dict(s0=s0, amp=amp, t_end=round(t, 4),
                radial_c_meas=pkx.cMeas, radial_c_slope=pkx.slope(), radial_x_peak=pkx.xR,
                tangential_c_meas=pky.cMeas, tangential_c_slope=pky.slope(), tangential_x_peak=pky.xR,
                radial_theory=1 / np.sqrt(1 + s0 * s0), tangential_theory=1.0,
                snapshot=dp.tolist() if False else None), dp


# ---------------------------------------------------------------- 有効計量の係数の判定
def dbi_L(pt, px, py):
    return 1 - np.sqrt(1 - (pt * pt - px * px - py * py))


def hessian_speeds(v0, s0, h=1e-4):
    """L の 2 階微分（中心差分）から、ゆらぎの 2 次の作用 ½H_tt δt² + ½H_xx δx² + ½H_yy δy² を取り、
    c_x² = −H_xx/H_tt, c_y² = −H_yy/H_tt を返す（交差の項 H_tx は v0·s0 = 0 の背景では 0）。"""
    p = np.array([v0, s0, 0.0])

    def f(q):
        return dbi_L(q[0], q[1], q[2])

    H = np.zeros(3)
    for a in range(3):
        e = np.zeros(3)
        e[a] = h
        H[a] = (f(p + e) - 2 * f(p) + f(p - e)) / (h * h)
    return -H[1] / H[0], -H[2] / H[0]


def metric_formula_speeds(v0, s0, coef):
    """G^{μν} = L_X η^{μν} − coef·L_XX ∂^μφ0 ∂^νφ0（η = diag(−,+,+)、X = φ_t² − |∇φ|²）から
    c_x² = −G^{xx}/G^{tt}, c_y² = −G^{yy}/G^{tt}。"""
    X = v0 * v0 - s0 * s0
    LX = 0.5 / np.sqrt(1 - X)
    LXX = 0.25 / (1 - X) ** 1.5
    # ∂^t φ0 = −v0（η^{tt} = −1）、∂^x φ0 = s0
    Gtt = -LX - coef * LXX * v0 * v0
    Gxx = LX - coef * LXX * s0 * s0
    Gyy = LX
    return -Gxx / Gtt, -Gyy / Gtt


# ---------------------------------------------------------------- main
def main():
    sys.stdout = Tee(os.path.join(HERE, BASE + "_run_log.txt"))
    res = {}
    f3 = lambda x: "None" if x is None else f"{x:.4f}"

    print("=" * 78)
    print("40 節のラボの書き起こし。格子 240 点・dt 0.10・初期条件・測り方は統合版 HTML タブ 3 から。")
    print("=" * 78)

    # ---------- A. 式から直接
    print("\n[A1] ② 複素 φ⁴（m = 1, λ = 1）: 式 c_s = sqrt(λA0²/(2m²+3λA0²)) と、4 次の分散式の小さい k での ω/k")
    res["phi4_formula"] = []
    for A0 in [0.4, 0.7, 1.0, 1.5, 2.0]:
        cs = phi4_theory_cs(A0, 1.0)
        k = 1e-3
        W = phi4_dispersion_W(k * k, A0, 1.0)
        cq = float(np.sqrt(W.real) / k)
        res["phi4_formula"].append(dict(A0=A0, cs_formula=cs, cs_from_quartic_k1e_3=cq))
        print(f"  A0={A0:.1f}: 式 {cs:.6f}   4 次の分散式(k=0.001) {cq:.6f}")
    print(f"  A0→∞ の上限 1/sqrt(3) = {1/np.sqrt(3):.6f}")
    for lam, A0 in [(-0.3, 0.4), (-0.3, 1.0), (-0.3, 2.0)]:
        cs2 = lam * A0 * A0 / (2 + 3 * lam * A0 * A0)
        print(f"  λ={lam}, A0={A0}: c_s² = {cs2:.6f}（ω0² = {1+lam*A0*A0:.3f}）")
        res.setdefault("phi4_negative_lambda_cs2", []).append(dict(lam=lam, A0=A0, cs2=cs2, omega0_sq=1 + lam * A0 * A0))

    print("\n[A2] ④ DBI: 式から")
    res["dbi_formula"] = dict(time=[], space=[])
    for v0 in [0.0, 0.30, 0.60, 0.75, 0.90]:
        c = float(np.sqrt(1 - v0 * v0))
        res["dbi_formula"]["time"].append(dict(v0=v0, c=c))
        print(f"  時間勾配 v0={v0:.2f}: sqrt(1−v0²) = {c:.6f}")
    for s0 in [0.0, 0.50, 1.20, 2.50]:
        c = float(1 / np.sqrt(1 + s0 * s0))
        res["dbi_formula"]["space"].append(dict(s0=s0, c_r=c, c_perp=1.0, gap_c2=s0 * s0 / (1 + s0 * s0)))
        print(f"  空間勾配 s0={s0:.2f}: c_r = 1/sqrt(1+s0²) = {c:.6f}, c_⊥ = 1, c_⊥²−c_r² = {s0*s0/(1+s0*s0):.6f}")

    print("\n[A3] ④ の有効計量の一般式の係数の判定（L の 2 階微分の中心差分 vs 係数 1 の式 vs 係数 2 の式）")
    res["metric_coefficient_check"] = []
    for (v0, s0) in [(0.5, 0.0), (0.9, 0.0), (0.0, 0.5), (0.0, 1.2)]:
        hx, hy = hessian_speeds(v0, s0)
        c1x, c1y = metric_formula_speeds(v0, s0, 1.0)
        c2x, c2y = metric_formula_speeds(v0, s0, 2.0)
        exact_x = (1 - v0 * v0) if s0 == 0 else 1 / (1 + s0 * s0)
        exact_y = (1 - v0 * v0) if s0 == 0 else 1.0
        row = dict(v0=v0, s0=s0, c2x_hessian=hx, c2y_hessian=hy, c2x_coef1=c1x, c2y_coef1=c1y,
                   c2x_coef2=c2x, c2y_coef2=c2y, c2x_text=exact_x, c2y_text=exact_y)
        res["metric_coefficient_check"].append(row)
        print(f"  v0={v0}, s0={s0}: c_x² 差分 {hx:.6f} / 係数1 {c1x:.6f} / 係数2 {c2x:.6f} / 本文の個別式 {exact_x:.6f}"
              f" ;  c_y² 差分 {hy:.6f} / 係数1 {c1y:.6f} / 係数2 {c2y:.6f} / 本文の個別式 {exact_y:.6f}")

    # ---------- B. 波を進めて測る
    print("\n[B1] ① 複素 φ⁴, λ = +1.0: 波を進めて測った速さ（(x−120)/t と、後半の傾き）")
    res["phi4_runs"] = []
    for A0 in [0.4, 0.7, 1.0, 1.5, 2.0]:
        r = run_phi4(A0, 1.0)
        res["phi4_runs"].append(r)
        print(f"  A0={A0:.1f}: 実測 (x−120)/t = {f3(r['c_meas'])}, 傾き = {f3(r['c_slope'])}, 式 = {r['c_theory']:.4f}, "
              f"終了 t = {r['t_end']:.1f}（{r['status']}）")

    print("\n[B2] ① 複素 φ⁴, λ = −0.3: 崩れるか")
    res["phi4_negative_lambda_runs"] = []
    neg_series = {}
    print("  (i) HTML の既定のこぶ（位相 0.04）。山が x>220 に着いても止めず、t = 1500 まで、または |φ| > 4·A0 まで走らせる")
    for A0 in [0.4, 1.0, 2.0]:
        r = run_phi4(A0, -0.3, tmax=1500.0, record=True, stop_on_done=False)
        ser = r.pop("series", [])
        neg_series[A0] = ser
        res["phi4_negative_lambda_runs"].append(r)
        if r["t_end"] == 0.0:
            print(f"  A0={A0:.1f}: {r['status']}")
            continue
        print(f"  A0={A0:.1f}: {r['status']}, 終了 t = {r['t_end']:.1f}, 終了時の max|φ|/A0 = {r['max_amplitude_over_A0_at_end']:.3f}, "
              f"走行中の max||φ|−A0|/A0 の最大 = {max(x[1] for x in ser)/A0:.3f}, "
              f"山が x>220 を通った時刻 = {r['t_when_peak_passed_220']}（そのときの (x−120)/t = {f3(r['c_meas_when_peak_passed_220'])}）")
    print("  (ii) 育つ速さの確認（自分で置いた測定）: こぶを 0.04 から 1e-8 に小さくし、")
    print("       最も育つ波数の |φ|−A0 のフーリエ成分が 1e-6·A0 から 1e-3·A0 の間で、その対数を直線で当てはめる")
    res["phi4_negative_lambda_growth_rate_runs"] = []
    for A0 in [0.4, 1.0]:
        r = run_phi4(A0, -0.3, tmax=1500.0, record=True, bump=1e-8, stop_on_done=False, fit_lo=1e-6, fit_hi=1e-3)
        r.pop("series", None)
        res["phi4_negative_lambda_growth_rate_runs"].append(r)
        print(f"  A0={A0:.1f}: 4 次の分散式の最大の Im ω = {r['growth_theory_max']:.4f}（k = {r['growth_theory_k']:.4f}, n = {r['growth_theory_mode_n']}）, "
              f"測った育つ速さ = {f3(r.get('growth_measured'))}, 当てはめの窓 t = {r.get('growth_fit_window')}")
    # 対照: λ=+1, A0=1 で同じ時間だけ走らせて振幅が育たないこと
    rpos = run_phi4(1.0, 1.0, tmax=700.0, record=True)
    pos_ser = rpos.pop("series", [])
    mx = max(s[1] for s in pos_ser)
    res["phi4_positive_lambda_control_max_amplitude_deviation"] = mx
    print(f"  対照 λ=+1.0, A0=1.0: 山が端に着くまで（t = {rpos['t_end']:.1f}）の max||φ|−A0| の最大 = {mx:.3e}")

    print("\n[B3] ② DBI・時間勾配: 波を進めて測った速さ")
    res["dbi_time_runs"] = []
    for v0 in [0.0, 0.30, 0.60, 0.75, 0.90]:
        r = run_dbi_1d(v0=v0, amp=0.015)
        r["c_theory"] = float(np.sqrt(1 - v0 * v0))
        res["dbi_time_runs"].append(r)
        print(f"  v0={v0:.2f}: 実測 (x−120)/t = {f3(r['c_meas'])}, 傾き = {f3(r['c_slope'])}, 式 = {r['c_theory']:.4f}, "
              f"終了 t = {r['t_end']:.1f}（{r['status']}）")

    print("\n[B4] ③ DBI・空間勾配: 勾配の向き（動径）に進む波、1 次元")
    res["dbi_space_radial_runs"] = []
    for s0 in [0.0, 0.50, 1.20, 2.50]:
        r = run_dbi_1d(s_par=s0, amp=0.02)
        r["c_theory"] = float(1 / np.sqrt(1 + s0 * s0))
        res["dbi_space_radial_runs"].append(r)
        print(f"  s0={s0:.2f}: 実測 (x−120)/t = {f3(r['c_meas'])}, 傾き = {f3(r['c_slope'])}, 式 = {r['c_theory']:.4f}, "
              f"終了 t = {r['t_end']:.1f}（{r['status']}）")

    print("\n[B5] ③ DBI・空間勾配: 勾配に直交する向き（接線）に進む平面波、1 次元（自分で置いた測定）")
    res["dbi_space_tangential_plane_wave_runs"] = []
    for s0 in [0.0, 0.50, 1.20, 2.50]:
        r = run_dbi_1d(s_perp=s0, amp=0.02)
        r["c_theory"] = 1.0
        res["dbi_space_tangential_plane_wave_runs"].append(r)
        print(f"  s0={s0:.2f}: 実測 (x−120)/t = {f3(r['c_meas'])}, 傾き = {f3(r['c_slope'])}, 式 = 1.0000, "
              f"終了 t = {r['t_end']:.1f}（{r['status']}）")

    print("\n[B6] ③ DBI・空間勾配: 2 次元 240×240、点状のこぶ、t = 100 まで（自分で置いた測定）")
    res["dbi_space_2d_runs"] = []
    snap = None
    for s0 in [1.20]:
        r, dp = run_dbi_2d(s0)
        r.pop("snapshot")
        res["dbi_space_2d_runs"].append(r)
        snap = dp
        print(f"  s0={s0:.2f}: 動径 (x−120)/t = {f3(r['radial_c_meas'])}, 傾き = {f3(r['radial_c_slope'])}, 式 = {r['radial_theory']:.4f}")
        print(f"           接線 (y−120)/t = {f3(r['tangential_c_meas'])}, 傾き = {f3(r['tangential_c_slope'])}, 式 = 1.0000, 終了 t = {r['t_end']:.1f}")
        cr, ct = r["radial_c_slope"], r["tangential_c_slope"]
        if cr and ct:
            print(f"           傾きから c_⊥²−c_r² = {ct*ct-cr*cr:.4f}, 式 s0²/(1+s0²) = {s0*s0/(1+s0*s0):.4f}")
            r["gap_c2_measured"] = ct * ct - cr * cr
            r["gap_c2_theory"] = s0 * s0 / (1 + s0 * s0)

    # ---------- 保存
    with open(os.path.join(HERE, BASE + "_results.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    with open(os.path.join(HERE, BASE + "_negative_lambda_growth_time_series.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["lambda", "A0", "t", "max_abs_amplitude_deviation", "fourier_amplitude_of_most_unstable_mode", "max_amplitude"])
        for A0, ser in neg_series.items():
            for s in ser:
                w.writerow([-0.3, A0, f"{s[0]:.2f}", f"{s[1]:.8e}", f"{s[2]:.8e}", f"{s[3]:.8e}"])
        for s in pos_ser:
            w.writerow([1.0, 1.0, f"{s[0]:.2f}", f"{s[1]:.8e}", f"{s[2]:.8e}", f"{s[3]:.8e}"])

    # ---------- 図
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    a = ax[0, 0]
    p = np.linspace(0.3, 2.2, 200)
    a.plot(p, np.sqrt(p * p / (2 + 3 * p * p)), "g-", label="formula sqrt(lam A0^2/(2+3 lam A0^2))")
    a.plot([r["A0"] for r in res["phi4_runs"]], [r["c_meas"] for r in res["phi4_runs"]], "o", label="measured (x-120)/t")
    a.plot([r["A0"] for r in res["phi4_runs"]], [r["c_slope"] for r in res["phi4_runs"]], "x", label="measured slope")
    a.axhline(1 / np.sqrt(3), color="gray", ls=":")
    a.set_xlabel("A0"); a.set_ylabel("ripple speed"); a.set_title("complex phi^4, lambda=+1, m=1"); a.legend(fontsize=8)

    a = ax[0, 1]
    for A0, ser in neg_series.items():
        if ser:
            s = np.array(ser)
            a.semilogy(s[:, 0], s[:, 1] / A0, label=f"lambda=-0.3, A0={A0}")
    s = np.array(pos_ser)
    a.semilogy(s[:, 0], np.maximum(s[:, 1], 1e-16), "k--", label="lambda=+1, A0=1 (control)")
    a.axhline(3.0, color="r", ls=":", lw=0.8)
    a.set_xlim(0, 400)
    a.set_xlabel("t"); a.set_ylabel("max | |phi|-A0 | / A0"); a.set_title("lambda<0: growth of amplitude deviation"); a.legend(fontsize=8)

    a = ax[0, 2]
    p = np.linspace(0, 0.95, 200)
    a.plot(p, np.sqrt(1 - p * p), "g-", label="formula sqrt(1-v0^2)")
    a.plot([r["v0"] for r in res["dbi_time_runs"]], [r["c_meas"] for r in res["dbi_time_runs"]], "o", label="measured (x-120)/t")
    a.plot([r["v0"] for r in res["dbi_time_runs"]], [r["c_slope"] for r in res["dbi_time_runs"]], "x", label="measured slope")
    a.axhline(0.44, color="gray", ls=":"); a.text(0.02, 0.45, "Gemini: 0.44 at v0=0.90", fontsize=8)
    a.set_xlabel("v0 = d(phi0)/dt"); a.set_ylabel("ripple speed"); a.set_title("DBI, time gradient"); a.legend(fontsize=8)

    a = ax[1, 0]
    p = np.linspace(0, 2.6, 200)
    a.plot(p, 1 / np.sqrt(1 + p * p), "g-", label="formula c_r = 1/sqrt(1+s0^2)")
    a.plot(p, np.ones_like(p), "r--", label="formula c_perp = 1")
    a.plot([r["s_par"] for r in res["dbi_space_radial_runs"]], [r["c_meas"] for r in res["dbi_space_radial_runs"]], "o", label="radial, 1D measured")
    a.plot([r["s_perp"] for r in res["dbi_space_tangential_plane_wave_runs"]],
           [r["c_meas"] for r in res["dbi_space_tangential_plane_wave_runs"]], "s", label="tangential plane wave, measured")
    r2 = res["dbi_space_2d_runs"][0]
    a.plot([r2["s0"]], [r2["radial_c_slope"]], "k^", label="2D radial (slope)")
    a.plot([r2["s0"]], [r2["tangential_c_slope"]], "kv", label="2D tangential (slope)")
    a.set_xlabel("s0 = d(phi0)/dx"); a.set_ylabel("ripple speed"); a.set_title("DBI, space gradient"); a.legend(fontsize=8)

    a = ax[1, 1]
    vm = np.abs(snap).max()
    a.imshow(snap.T, origin="lower", cmap="RdBu_r", vmin=-vm, vmax=vm)
    th = np.linspace(0, 2 * np.pi, 200)
    tt = r2["t_end"]
    a.plot(X0 + tt * np.cos(th) / np.sqrt(1 + 1.2 ** 2), X0 + tt * np.sin(th), "k:", lw=0.8)
    a.set_xlabel("x (direction of background gradient)"); a.set_ylabel("y")
    a.set_title(f"DBI 2D, s0=1.20, t={tt:.0f}; dotted: ellipse from formula")

    a = ax[1, 2]
    v = np.linspace(0, 0.95, 200)
    a.plot(v, 1 - v * v, "g-", label="coef 2 (= text's c_s^2 = 1-v0^2)")
    a.plot(v, (1 - v * v) / (1 - v * v / 2), "m--", label="coef 1 (text's general formula as written)")
    hv = [0.1 * i for i in range(10)]
    a.plot(hv, [hessian_speeds(x, 0.0)[0] for x in hv], "ko", ms=4, label="numerical Hessian of L")
    a.set_xlabel("v0"); a.set_ylabel("c_s^2"); a.set_title("coefficient of 2nd term of G^{mu nu}"); a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, BASE + "_figure.png"), dpi=110)
    print("\n保存: _results.json, _negative_lambda_growth_time_series.csv, _figure.png, _run_log.txt")


if __name__ == "__main__":
    main()
