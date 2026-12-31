#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
AB 二体閉鎖位相系の速度フィードバック系で、
偏差 χ が 1 往復するあいだにキャリアの位相 Φ が進む角度を、保存量から式で出し、数値で確かめる。

対象の系（木原範昭「AB二体閉鎖位相系における未来位相位置加速度写像と調和閉鎖による逆二乗則 v4」
13 章の連続形。式は論文のまま。足したものは無い）:
    d²χ/dτ² = α,   α = -g(ω) χ,   g(ω) = 4 sin²(ω/2),   dω/dτ = κ α
    第一積分   ω = ω0 + κ dχ/dτ
    保存量     I = χ²/2 + (1/κ²) W(ω),   W(ω) = ∫_{ω0}^{ω} (s-ω0)/g(s) ds = F(ω) - F(ω0)
               F(s) = ln sin(s/2) - ((s-ω0)/2) cot(s/2)
キャリアの位相は dΦ/dτ = ω（13.3 節の二波 x1 = ρ e^{i(Φ+χ/2)}, x2 = ρ e^{i(Φ-χ/2+π/2)} の Φ）。

この計算で出す量:
  (1) χ の周期 T。u = ω - ω0、s² = 2 W として
          T = 2 ∫_{-π/2}^{π/2} (s/u) dφ,   s = sqrt(2E) sin φ,   E = κ² I
      （dω/dτ = -κ g χ と保存量から。途中で W'(u) = u/g を使うと被積分関数が s/u になる）
  (2) χ の 1 周期で ∫ κ dχ/dτ dτ = 0 なので、キャリアの進みは厳密に ΔΦ = ω0 T。
      τ は Φ と χ の 2 つの位相の比較で消える（ΔΦ は「χ が上向きに 0 を横切るたびの Φ の差」）。
  (3) 小さい振幅での展開（手計算。docstring の下の関数 series_coefficient で同じ式を使う）:
          T = (2π/√g0) [ 1 + c2 E + O(E²) ],   c2 = g1²/(12 g0) - g2/8 = (3 - 2 cos²(ω0/2))/12
          g0 = g(ω0), g1 = g'(ω0) = 2 sin ω0, g2 = g''(ω0) = 2 cos ω0
      転回点から始めると E = κ² χmax²/2。
  (4) RK4 で直接進めて、χ の上向きの零点ごとに Φ を読み、(2) の ΔΦ = ω0 T と比べる。

条件は論文の実験 J と同じ: ω0 = 2π/96、κ = 0.05, 0.2, 0.5, -0.2、χ0 = 2°, 5°, 10°, 20°。
初期値は転回点（χ = χ0、dχ/dτ = 0、ω = ω0）。乱数は使わない。規格化・減衰・割り算の追加は無い。
離散写像（論文 13.2 節）はこのプログラムでは扱っていない。

出力（このファイルと同じフォルダ）: *_results.json, *_table.csv, *_figure.png, *_run_log.txt
実行: python3 このファイル   （10 秒ほど）
"""
import json, math, csv, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import mpmath as mp
mp.mp.dps = 40          # W(u) は対数の差なので、小さい u では倍精度だと桁落ちする。W と、その逆関数は 40 桁で計算する
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
STEM = Path(__file__).stem
W0 = 2 * math.pi / 96
KAPPAS = [0.05, 0.2, 0.5, -0.2]
CHI0_DEG = [2.0, 5.0, 10.0, 20.0]
LOG = []


def out(s=""):
    print(s)
    LOG.append(s)


def g(w):
    return 4 * math.sin(w / 2) ** 2


MW0 = 2 * mp.pi / 96


def F(s):
    return mp.log(mp.sin(s / 2)) - ((s - MW0) / 2) * mp.cot(s / 2)


def W(u):
    """W(u) = F(ω0+u) - F(ω0)（40 桁）。戻り値は mpf。"""
    return F(MW0 + mp.mpf(u)) - F(MW0)


def u_of_s(s):
    """W(u) = s²/2 を、u と s の符号をそろえて解く（40 桁、ニュートン法。W'(u) = u/g(ω0+u)）。"""
    s = mp.mpf(s)
    target = s * s / 2
    u = mp.sqrt(4 * mp.sin(MW0 / 2) ** 2) * s          # 最低次の解 u = √g0 s から始める
    for _ in range(60):
        du = (W(u) - target) * (4 * mp.sin((MW0 + u) / 2) ** 2) / u
        u -= du
        if abs(du) < mp.mpf(10) ** (-32) * abs(u):
            break
    assert (u > 0) == (s > 0) and -MW0 < u < 2 * mp.pi - MW0
    return u


GL_X, GL_W = np.polynomial.legendre.leggauss(48)     # φ∈[-π/2, π/2] のガウス＝ルジャンドル求積（被積分関数は滑らか）
GL_X2, GL_W2 = np.polynomial.legendre.leggauss(64)   # 点の数を変えた値との差を、求積の誤差の目安にする


def period_quadrature(E):
    amp = mp.sqrt(2 * mp.mpf(E))

    def integral(xs, ws):
        tot = mp.mpf(0)
        for x, w in zip(xs, ws):
            phi = mp.mpf(float(x)) * mp.pi / 2
            s = amp * mp.sin(phi)
            tot += mp.mpf(float(w)) * (s / u_of_s(s))
        return 2 * tot * mp.pi / 2
    a, b = integral(GL_X2, GL_W2), integral(GL_X, GL_W)
    return float(a), float(abs(a - b))


def series_coefficient():
    c = math.cos(W0 / 2)
    return (3 - 2 * c * c) / 12


def rk4_measure(kappa, chi0, dt=0.01, n_periods=6):
    """状態 (χ, p = dχ/dτ, Φ)。ω = ω0 + κ p。χ の上向きの零点での Φ と τ を、3 次のエルミート補間で読む。"""
    def deriv(y):
        chi, p, _ = y
        w = W0 + kappa * p
        return np.array([p, -g(w) * chi, w])
    y = np.array([chi0, 0.0, 0.0])
    tau = 0.0
    cross_phi, cross_tau = [], []
    chi_max_seen = []
    last_peak = abs(chi0)
    inv0 = chi0 ** 2 / 2
    inv_drift = 0.0
    step = 0
    while len(cross_phi) < n_periods + 1 and tau < 5000:
        k1 = deriv(y); k2 = deriv(y + 0.5 * dt * k1); k3 = deriv(y + 0.5 * dt * k2); k4 = deriv(y + dt * k3)
        yn = y + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
        if y[0] < 0 <= yn[0]:
            # χ の 3 次エルミート補間で零点の位置 θ∈[0,1] を求め、同じ θ で Φ を補間する
            c0, c1, p0, p1 = y[0], yn[0], y[1] * dt, yn[1] * dt
            h = lambda th: ((2 * th**3 - 3 * th**2 + 1) * c0 + (th**3 - 2 * th**2 + th) * p0
                            + (-2 * th**3 + 3 * th**2) * c1 + (th**3 - th**2) * p1)
            th = brentq(h, 0.0, 1.0, xtol=1e-15)
            f0, f1 = y[2], yn[2]
            m0, m1 = (W0 + kappa * y[1]) * dt, (W0 + kappa * yn[1]) * dt
            phi = ((2 * th**3 - 3 * th**2 + 1) * f0 + (th**3 - 2 * th**2 + th) * m0
                   + (-2 * th**3 + 3 * th**2) * f1 + (th**3 - th**2) * m1)
            cross_phi.append(phi); cross_tau.append(tau + th * dt)
        if y[1] > 0 >= yn[1]:
            chi_max_seen.append(max(y[0], yn[0]))
        y = yn; tau += dt
        step += 1
        if step % 500 == 0:                              # 保存量は 500 歩ごとに 40 桁で評価する
            inv = float(mp.mpf(float(y[0])) ** 2 / 2 + W(kappa * float(y[1])) / mp.mpf(kappa) ** 2)
            inv_drift = max(inv_drift, abs(inv - inv0) / inv0)
    dphi = np.diff(cross_phi); dT = np.diff(cross_tau)
    return dphi, dT, chi_max_seen, inv_drift


def main():
    t_start = time.time()
    g0 = g(W0)
    T0 = 2 * math.pi / math.sqrt(g0)
    c2 = series_coefficient()
    base = W0 * T0 - 2 * math.pi
    out(f"ω0 = 2π/96 = {W0:.12f}   g(ω0) = {g0:.15f}   √g0 = {math.sqrt(g0):.12f}")
    out(f"κ → 0 の周期 T0 = 2π/√g0 = {T0:.9f}（96 との差 {T0 - 96:+.6f}）")
    out(f"κ → 0 でのキャリアの進み ω0 T0 = {W0 * T0:.12f} rad = 2π + {base:.6e} rad（= {math.degrees(base):+.6f}°）")
    out(f"   これは g = 4 sin²(ω/2) を使うことによる、振幅にも κ にもよらない分。π ω0²/12 = {math.pi * W0**2 / 12:.6e}")
    out(f"展開の係数 c2 = (3 - 2cos²(ω0/2))/12 = {c2:.12f}   （ω0 → 0 で 1/12 = {1/12:.12f}）")
    out("")
    # 展開の係数を、求積の値から数値で確かめる
    out("[A] 展開の確認: (T/T0 - 1)/E が E → 0 で c2 に近づくか")
    for E in [1e-2, 1e-3, 1e-4, 1e-5]:
        T, _ = period_quadrature(E)
        out(f"   E = {E:.0e}: (T/T0 - 1)/E = {(T / T0 - 1) / E:.9f}   c2 = {c2:.9f}")
    out("")
    out("[B] 論文の実験 J の条件での値（初期値は転回点。E = κ² χ0²/2）")
    out("  κ | χ0[°] | E | T（求積） | T/T0 - 1 | 展開 c2·E | 進みの増分 ω0(T - T0) [rad] | [°] | RK4: ΔΦ - ω0 T の最大 | RK4: T の差の最大 | RK4: 包絡の変化 | RK4: 保存量のずれ")
    rows = []
    for kappa in KAPPAS:
        for deg in CHI0_DEG:
            chi0 = math.radians(deg)
            E = kappa ** 2 * chi0 ** 2 / 2
            T, err = period_quadrature(E)
            adv = W0 * (T - T0)
            dphi, dT, peaks, drift = rk4_measure(kappa, chi0)
            e_phi = float(np.max(np.abs(dphi - W0 * T)))
            e_T = float(np.max(np.abs(dT - T)))
            env = float(max(abs(p - chi0) for p in peaks) / chi0) if peaks else float("nan")
            rows.append(dict(kappa=kappa, chi0_deg=deg, E=E, T_quadrature=T, T_quadrature_error=err,
                             T_over_T0_minus_1=T / T0 - 1, series_c2_E=c2 * E,
                             advance_increment_rad=adv, advance_increment_deg=math.degrees(adv),
                             total_advance_minus_2pi_rad=W0 * T - 2 * math.pi,
                             rk4_dphi_first=float(dphi[0]), rk4_max_abs_dphi_minus_w0T=e_phi,
                             rk4_max_abs_T_diff=e_T, rk4_envelope_rel_change=env, rk4_invariant_rel_drift=drift))
            out(f"  {kappa:+.2f} | {deg:4.1f} | {E:.6e} | {T:.9f} | {T / T0 - 1:+.6e} | {c2 * E:+.6e} | {adv:+.6e} | {math.degrees(adv):+.6e} | {e_phi:.2e} | {e_T:.2e} | {env:.2e} | {drift:.2e}")
    out("")
    out("[C] κ の符号: κ = +0.2 と -0.2 で T が同じか（T は E = κ² I だけで決まる）")
    for deg in CHI0_DEG:
        a = next(r for r in rows if r["kappa"] == 0.2 and r["chi0_deg"] == deg)
        b = next(r for r in rows if r["kappa"] == -0.2 and r["chi0_deg"] == deg)
        out(f"   χ0 = {deg:4.1f}°: T(+0.2) - T(-0.2) = {a['T_quadrature'] - b['T_quadrature']:+.3e}   RK4 の ΔΦ の差 = {a['rk4_dphi_first'] - b['rk4_dphi_first']:+.3e}")
    out("")
    # 図
    Es = np.logspace(-6, math.log10(0.02), 30)
    Ts = np.array([period_quadrature(E)[0] for E in Es])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].loglog(Es, Ts / T0 - 1, "-", label="quadrature from the conserved quantity")
    ax[0].loglog(Es, c2 * Es, "--", label="leading term c2*E")
    ax[0].loglog([r["E"] for r in rows], [r["T_over_T0_minus_1"] for r in rows], "o", label="conditions of experiment J")
    ax[0].set_xlabel("E = kappa^2 * I  (= kappa^2 chi_max^2 / 2)"); ax[0].set_ylabel("T/T0 - 1")
    ax[0].set_title("Period of the deviation chi"); ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3, which="both")
    for kappa in KAPPAS:
        rr = [r for r in rows if r["kappa"] == kappa]
        ax[1].semilogy([r["chi0_deg"] for r in rr], [r["advance_increment_deg"] for r in rr], "o-", label=f"kappa = {kappa:+.2f}")
    ax[1].set_xlabel("chi_max [deg]"); ax[1].set_ylabel("omega0*(T - T0)  [deg per chi period]")
    ax[1].set_title("Extra carrier-phase advance per chi period"); ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3, which="both")
    fig.tight_layout(); fig.savefig(HERE / f"{STEM}_figure.png", dpi=140)
    # 保存
    (HERE / f"{STEM}_results.json").write_text(json.dumps(dict(
        omega0=W0, g0=g0, T0=T0, c2=c2, baseline_advance_minus_2pi_rad=base, rows=rows,
        curve=dict(E=Es.tolist(), T_over_T0_minus_1=(Ts / T0 - 1).tolist())), ensure_ascii=False, indent=1), encoding="utf-8")
    with open(HERE / f"{STEM}_table.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    out(f"python {sys.version.split()[0]} / numpy {np.__version__} / mpmath {mp.__version__}（{mp.mp.dps} 桁）")
    out(f"経過時間 {time.time() - t_start:.1f} 秒")
    (HERE / f"{STEM}_run_log.txt").write_text("\n".join(LOG) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
