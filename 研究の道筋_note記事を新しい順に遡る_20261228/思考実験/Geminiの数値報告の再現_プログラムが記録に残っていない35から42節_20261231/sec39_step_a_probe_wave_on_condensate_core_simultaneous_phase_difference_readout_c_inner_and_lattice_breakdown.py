#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
39 節（Step A：位相差の同時読み出しによる「創発する光速一定」の実測）の書き起こしと再現。

Gemini が 39 節で使ったシミュレータは記録に残っていない。本文の式から書き起こした。
`python3 このファイル` だけで、CSV・JSON・PNG・実行ログ（.txt）を全部作り直す。乱数は使わない。

(a) 本文（39 節）から使った式
  - コアの形            A^2(r) = (1 + (r/r0)^2)^(-1/2)
  - 目盛り              B(r) = G_s(r) = 1 - kappa * A^2(r)
  - 状態の式            (1/B) d^2 psi/dt^2 = div( G_s grad psi )   （psi は複素数、2 次元 x,y）
  - 時間の位相差        dtheta_t = arg< psi(t) psi*(t-dt) >_W ,   omega = |dtheta_t| / dt
  - 位置の位相差        dtheta_x = arg< psi(x+dx) psi*(x) >_W （y も同様）,
                        k = sqrt(dtheta_x^2 + dtheta_y^2) / dx
  - 外側の座標速度      v_out = omega / k
  - 内側の読み出し速度  c_in = (omega/sqrt(B)) / (k sqrt(G_s)) = v_out / sqrt(B G_s)
    （40 節で Gemini が書いた実装は c_in = v_out / B(i,j)。B = G_s なので同じ式。）

(b) 本文に書かれていて使ったパラメータ
  - kappa = 0.50
  - k0 = 0.28（長波長の初期値）、k0 を 1.2〜1.5 まで上げる（本文の「ミクロ限界」）

(c) 本文に無く、自分で置いたもの
  統合版の HTML（43 節、タブ 2「カンニングなし3波実測」。これは 41 節の 1 次元 3 波版で、39 節そのものではない）
  から取ったもの：
  - r0 = 24.0、コアの中心 x = 120、格子の刻み dx = 1、時間の刻み dt = 0.24、x 方向の観測する長さ 0〜240
  - 蛙飛び法（リープフロッグ、中心差分）。係数は隣り合う格子点の平均を面の値に使う
  - 波を入れる位置 x = 12、立ち上げ ramp = min(1, t/15)、連続波
  - 読み出しの下限：窓平均の |psi|^2 < 0.05 の点は読まない（NaN）
  - 観測域 x = 28〜212
  自分で置いたもの（HTML にも本文にも無い）：
  - 端の吸収層（減衰項。観測域の外にだけ入れた）：x < 0 と x > 240 に幅 120 の層を足し、
    psi_tt + 2 sigma psi_t = B div(Gs grad psi)、sigma = 0.10 * (層の中の深さ/120)^2。0 <= x <= 240 では sigma = 0。
    最初は HTML と同じ端の層（幅 12 と 16、更新値を 1+d で割る、d 最大 0.08）と、x = 12 の列を固定する入れ方で
    走らせたが、長い波（波長 22）が端と固定した列で反射して定在波になり、位相の勾配が読めなかった
    （c_内 が 13 などの値になった）。これは置いた境界の不備で、本文のモデルの性質ではないので、吸収層を作り直した。
  - 波の入れ方：x = 12 の列に強制項 F exp(-i omega0 t) を足す（列を固定しないので、戻ってきた波は通り抜けて左の層で吸収される）。
    F = 2 omega0 v(x=12) / dx は、出ていく平面波の振幅がおよそ 1 になるように決めた値（読み出しの下限 0.05 と比べるため。
    位相差の読み出しは振幅によらない）
  - y 方向の長さ 320、y 方向は周期境界（平面波をそのまま入れるため。コアが y 方向に 320 おきに並ぶことになる）
  - 入れる波の振動数 omega0 = k0（「遠方で速さ 1、波数 k0」と読んだ。本文に振動数の決め方は無い。
    実際には x = 12 の列でも B は 1 でない（kappa = 0.5 で約 0.89）ので、そこでの波数は k0 より大きい）
  - 窓 W：最後の 400 歩の時間平均と、5×5 格子点の空間平均（相関の積を平均してから偏角を取る）
  - 走らせる長さ：3000 歩（t = 720）
  - 追加の対照（本文に無い。c_in = 1 が何を意味するかを切り分けるため）：
      対照 1  kappa = -0.50（コアで速くなる媒質）
      対照 2  B = 1 - kappa A^2、G_s = 1（B と G_s が違う媒質）
      対照 3  kappa = 0.50 で走らせ、読み出しだけ kappa = 0.30 の B で割る（走行は本体と共通）
  - 1 次元の k0 の掃引（y 方向 1 点。レンズ・干渉を除いて格子の効果だけを見る）。
    dx = 1（HTML の値）と dx = 0.5（本文に dx が無いので振った値。dt = 0.12、r0 と長さは同じ）の 2 通り
  - 格子の分散関係からの予測（比較用。走行には使わない）：
      sin(omega dt/2) = (v dt/dx) sin(k dx/2),  v = sqrt(B G_s)  →  c_in の予測 = omega / (k v)

割り算・規格化について：
  c_in = v_out / sqrt(B G_s) の割り算は本文の定義そのもの。ほかに入れたのは、波源の強さ F の決め方（上記）だけ。
  減衰項は上に書いた両端の吸収層（観測域の外）だけ。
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
PREFIX = "sec39_step_a_probe_wave_on_condensate_core_simultaneous_phase_difference_readout_c_inner_and_lattice_breakdown"
LOG_PATH = os.path.join(HERE, PREFIX + "_run_log.txt")
JSON_PATH = os.path.join(HERE, PREFIX + "_summary.json")
CSV_AXIS_PATH = os.path.join(HERE, PREFIX + "_2d_runs_axis_profiles.csv")
CSV_SWEEP_PATH = os.path.join(HERE, PREFIX + "_1d_k0_sweep_core_and_far.csv")
PNG_PATH = os.path.join(HERE, PREFIX + "_figure.png")

# ---- 物理の長さ（HTML タブ 2 から）----
LX = 240.0
XC = 120.0
R0 = 24.0
X_SRC = 12.0
PAD = 120.0        # 吸収層の幅（x < 0 と x > LX）
SIGMA_MAX = 0.10
X_OBS0, X_OBS1 = 28.0, 212.0
RAMP_T = 15.0
AMP2_MIN = 0.05
# ---- 自分で置いたもの ----
LY = 320.0
T_END = 720.0
N_AVG = 400       # 時間平均の歩数（dx=1, dt=0.24 のとき。dx=0.5 では 800 歩で同じ時間幅）
W_HALF = 2        # 空間窓の半幅（格子点）
X_FAR = 40.0      # 「遠方」の代表点


class Tee:
    def __init__(self, path):
        self.f = open(path, "w", encoding="utf-8")

    def write(self, s):
        sys.__stdout__.write(s)
        self.f.write(s)

    def flush(self):
        sys.__stdout__.flush()
        self.f.flush()


def box_mean(a, w, two_d):
    """(2w+1) 点（1 次元）または (2w+1)^2 点（2 次元）の平均。x 方向は端を切り、y 方向は周期。"""
    out = np.zeros_like(a)
    n = 0
    for sx in range(-w, w + 1):
        ax = np.roll(a, sx, axis=0)
        if two_d:
            for sy in range(-w, w + 1):
                out += np.roll(ax, sy, axis=1)
                n += 1
        else:
            out += ax
            n += 1
    return out / n


def run(kappa, k0, dx=1.0, two_d=True, gs_flat=False):
    """状態の式を蛙飛び法で進め、最後の窓で位相差を読み出す。"""
    dt = 0.24 * dx
    nx = int(round((LX + 2 * PAD) / dx)) + 1
    ny = int(round(LY / dx)) if two_d else 1
    x = -PAD + np.arange(nx) * dx
    y = (np.arange(ny) - ny // 2) * dx
    X, Y = np.meshgrid(x, y, indexing="ij")
    r = np.sqrt((X - XC) ** 2 + Y ** 2)
    A2 = (1.0 + (r / R0) ** 2) ** (-0.5)
    B = 1.0 - kappa * A2
    G = np.ones_like(B) if gs_flat else B.copy()

    # 面の係数（隣の平均）
    Gxp = 0.5 * (G + np.roll(G, -1, axis=0))
    Gxm = 0.5 * (G + np.roll(G, 1, axis=0))
    Gyp = 0.5 * (G + np.roll(G, -1, axis=1))
    Gym = 0.5 * (G + np.roll(G, 1, axis=1))

    depth = np.where(x < 0, -x, np.where(x > LX, x - LX, 0.0))
    sig = (SIGMA_MAX * (depth / PAD) ** 2)[:, None]

    i_src = int(round((X_SRC + PAD) / dx))
    omega0 = k0
    force = 2.0 * omega0 * np.sqrt(B[i_src, :] * G[i_src, :]) / dx
    nsteps = int(round(T_END / dt))
    navg = int(round(N_AVG * 0.24 / dt))

    cur = np.zeros((nx, ny), dtype=complex)
    prev = np.zeros((nx, ny), dtype=complex)
    ct = np.zeros((nx, ny), dtype=complex)
    cx = np.zeros((nx, ny), dtype=complex)
    cy = np.zeros((nx, ny), dtype=complex)
    a2 = np.zeros((nx, ny))
    fac = dt * dt / (dx * dx)
    blew = False
    for n in range(nsteps):
        t = n * dt
        div = (Gxp * (np.roll(cur, -1, axis=0) - cur) - Gxm * (cur - np.roll(cur, 1, axis=0))
               + Gyp * (np.roll(cur, -1, axis=1) - cur) - Gym * (cur - np.roll(cur, 1, axis=1)))
        rhs = fac * B * div
        ramp = min(1.0, t / RAMP_T)
        rhs[i_src, :] += dt * dt * force * ramp * np.exp(-1j * omega0 * t)
        nxt = (2.0 * cur - (1.0 - sig * dt) * prev + rhs) / (1.0 + sig * dt)
        nxt[0, :] = 0.0
        nxt[-1, :] = 0.0
        prev, cur = cur, nxt
        if n >= nsteps - navg:
            ct += cur * np.conj(prev)
            cx += np.roll(cur, -1, axis=0) * np.conj(cur)
            cy += np.roll(cur, -1, axis=1) * np.conj(cur)
            a2 += np.abs(cur) ** 2
        if not np.isfinite(cur).all():
            blew = True
            break
    ct /= navg; cx /= navg; cy /= navg; a2 /= navg
    ct = box_mean(ct, W_HALF, two_d)
    cx = box_mean(cx, W_HALF, two_d)
    cy = box_mean(cy, W_HALF, two_d)
    a2 = box_mean(a2, W_HALF, two_d)

    omega = np.abs(np.angle(ct)) / dt
    thx = np.angle(cx)
    thy = np.angle(cy) if two_d else np.zeros_like(thx)
    k = np.sqrt(thx ** 2 + thy ** 2) / dx
    valid = (a2 >= AMP2_MIN) & (k > 0) & (X >= X_OBS0) & (X <= X_OBS1)
    with np.errstate(divide="ignore", invalid="ignore"):
        v_out = np.where(valid, omega / k, np.nan)
        v_eik = np.sqrt(B * G)
        c_in = v_out / v_eik
    # 格子の分散関係からの予測（軸の上、1 次元の局所近似）
    s = np.sin(omega0 * dt / 2.0) * dx / (v_eik * dt)
    with np.errstate(invalid="ignore"):
        k_pred = np.where(s <= 1.0, 2.0 / dx * np.arcsin(np.clip(s, 0, 1)), np.nan)
        c_pred = omega0 / (k_pred * v_eik)
    return dict(x=x, y=y, B=B, G=G, v_eik=v_eik, omega=np.where(valid, omega, np.nan),
                k=np.where(valid, k, np.nan), v_out=v_out, c_in=c_in, c_pred=c_pred,
                a2=a2, valid=valid, snap=cur.real.copy(), omega0=omega0, dt=dt, dx=dx,
                nsteps=nsteps, blew=blew, jc=ny // 2,
                ic=int(round((XC + PAD) / dx)), ifar=int(round((X_FAR + PAD) / dx)))


def f(v, nd=4):
    return "nan" if not np.isfinite(v) else f"{v:.{nd}f}"


def summarize(tag, res):
    jc, ic, ifar = res["jc"], res["ic"], res["ifar"]
    cin_ax = res["c_in"][:, jc]
    obs = (res["x"] >= X_OBS0) & (res["x"] <= X_OBS1)
    va = np.isfinite(cin_ax) & obs
    cin2 = res["c_in"][obs, :]
    fin = np.isfinite(cin2)
    d = dict(
        tag=tag, omega0=res["omega0"], dx=res["dx"], dt=res["dt"], nsteps=res["nsteps"], blew_up=bool(res["blew"]),
        core_B=float(res["B"][ic, jc]), core_v_eikonal=float(res["v_eik"][ic, jc]),
        core_omega_measured=float(res["omega"][ic, jc]), core_k_measured=float(res["k"][ic, jc]),
        core_v_out=float(res["v_out"][ic, jc]), core_c_in=float(cin_ax[ic]),
        core_c_in_lattice_prediction=float(res["c_pred"][ic, jc]),
        core_mean_amp2=float(res["a2"][ic, jc]),
        far_x=X_FAR, far_B=float(res["B"][ifar, jc]), far_v_out=float(res["v_out"][ifar, jc]),
        far_c_in=float(cin_ax[ifar]), far_c_in_lattice_prediction=float(res["c_pred"][ifar, jc]),
        axis_valid_fraction=float(va.sum() / obs.sum()),
        axis_c_in_min=float(np.nanmin(cin_ax[va])) if va.any() else float("nan"),
        axis_c_in_max=float(np.nanmax(cin_ax[va])) if va.any() else float("nan"),
        axis_x_of_c_in_min=float(res["x"][va][np.nanargmin(cin_ax[va])]) if va.any() else float("nan"),
        field_valid_fraction=float(fin.mean()),
        field_c_in_p05=float(np.percentile(cin2[fin], 5)) if fin.any() else float("nan"),
        field_c_in_median=float(np.median(cin2[fin])) if fin.any() else float("nan"),
        field_c_in_p95=float(np.percentile(cin2[fin], 95)) if fin.any() else float("nan"),
        field_fraction_abs_dev_gt_0p05=float((np.abs(cin2[fin] - 1) > 0.05).mean()) if fin.any() else float("nan"),
    )
    print(f"[{tag}] omega0={d['omega0']:.3f} dx={d['dx']} dt={d['dt']:.3f} 歩数={d['nsteps']} 発散={d['blew_up']}")
    print(f"   コア中心: B={f(d['core_B'])} sqrt(B Gs)={f(d['core_v_eikonal'])} omega実測={f(d['core_omega_measured'])} "
          f"k実測={f(d['core_k_measured'])} v_外={f(d['core_v_out'])} c_内={f(d['core_c_in'])} "
          f"(格子の予測 {f(d['core_c_in_lattice_prediction'])}) 平均|psi|^2={d['core_mean_amp2']:.3e}")
    print(f"   遠方 x={X_FAR:.0f}: B={f(d['far_B'])} v_外={f(d['far_v_out'])} c_内={f(d['far_c_in'])} "
          f"(格子の予測 {f(d['far_c_in_lattice_prediction'])})")
    print(f"   軸上(x=28〜212): 読めた割合={d['axis_valid_fraction']:.3f} c_内の最小={f(d['axis_c_in_min'])} "
          f"(x={f(d['axis_x_of_c_in_min'],1)}) 最大={f(d['axis_c_in_max'])}")
    print(f"   全面(x=28〜212, 全 y): 読めた割合={d['field_valid_fraction']:.3f} c_内の 5%点={f(d['field_c_in_p05'])} "
          f"中央値={f(d['field_c_in_median'])} 95%点={f(d['field_c_in_p95'])} "
          f"|c_内-1|>0.05 の割合={f(d['field_fraction_abs_dev_gt_0p05'],3)}")
    return d


def main():
    sys.stdout = Tee(LOG_PATH)
    t_start = time.time()
    print("39 節 Step A の書き起こし：(1/B) psi_tt = div(Gs grad psi), B = Gs = 1 - kappa (1+(r/r0)^2)^(-1/2)")
    print(f"numpy {np.__version__} / 格子 dx=1, dt=0.24, x=0〜{int(LX)}（両側に吸収層 {int(PAD)}）, y 幅 {int(LY)}（周期）, r0={R0}, 中心 x={XC}, 走行 t={T_END}")
    print()

    summary = {"parameters": dict(LX=LX, LY=LY, XC=XC, R0=R0, X_SRC=X_SRC, absorbing_layer_width=PAD,
                                  absorbing_sigma_max=SIGMA_MAX, obs=[X_OBS0, X_OBS1],
                                  ramp_t=RAMP_T, amp2_min=AMP2_MIN, T_END=T_END, n_avg_steps_at_dx1=N_AVG,
                                  window_half_cells=W_HALF, dt_over_dx=0.24, omega0_rule="omega0 = k0"),
               "runs_2d": [], "controls": [], "sweep_1d": []}

    # ---------- 1. 本体：2 次元、kappa = 0.50、k0 を振る ----------
    print("=== 1. 2 次元の本体（kappa = 0.50）===")
    k0_list = [0.28, 0.60, 0.90, 1.20, 1.50]
    results = {}
    for k0 in k0_list:
        res = run(0.50, k0)
        results[k0] = res
        summary["runs_2d"].append(dict(k0=k0, kappa=0.50, **summarize(f"2D kappa=0.50 k0={k0:.2f}", res)))
    print()

    # ---------- 2. 対照 ----------
    print("=== 2. 対照（k0 = 0.28）===")
    res_neg = run(-0.50, 0.28)
    summary["controls"].append(dict(name="control1_kappa_minus_0p50", **summarize("対照1 kappa=-0.50（コアで速い媒質）", res_neg)))
    res_flat = run(0.50, 0.28, gs_flat=True)
    summary["controls"].append(dict(name="control2_B_only_Gs_equal_1", **summarize("対照2 B=1-kappa A^2, Gs=1", res_flat)))
    r0 = results[0.28]
    jc, ic, ifar = r0["jc"], r0["ic"], r0["ifar"]
    A2c = 1.0
    A2far = (1.0 + ((X_FAR - XC) / R0) ** 2) ** (-0.5)
    wrong_core = r0["v_out"][ic, jc] / (1.0 - 0.30 * A2c)
    wrong_far = r0["v_out"][ifar, jc] / (1.0 - 0.30 * A2far)
    print(f"[対照3 走行は kappa=0.50・k0=0.28、読み出しだけ kappa=0.30 の B で割る] "
          f"コア中心 c_内={wrong_core:.4f}  遠方 x={X_FAR:.0f} c_内={wrong_far:.4f}")
    summary["controls"].append(dict(name="control3_run_kappa_0p50_divide_by_B_of_kappa_0p30",
                                    core_c_in=float(wrong_core), far_c_in=float(wrong_far)))
    print()

    # ---------- 3. 1 次元の k0 の掃引 ----------
    print("=== 3. 1 次元の k0 の掃引（kappa = 0.50、レンズ・干渉なし。格子の効果だけ）===")
    sweep_k0 = [0.28, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60, 1.80, 2.00]
    sweep_rows = []
    for dx in (1.0, 0.5):
        print(f"--- dx = {dx}（dt = {0.24*dx:.2f}）---")
        print("  k0    コア: v_外   c_内   予測c_内  平均|psi|^2 | 遠方x=40: v_外   c_内   予測c_内")
        for k0 in sweep_k0:
            r = run(0.50, k0, dx=dx, two_d=False)
            ic1, if1 = r["ic"], r["ifar"]
            row = dict(dx=dx, k0=k0, core_v_out=float(r["v_out"][ic1, 0]), core_c_in=float(r["c_in"][ic1, 0]),
                       core_c_in_lattice_prediction=float(r["c_pred"][ic1, 0]), core_mean_amp2=float(r["a2"][ic1, 0]),
                       far_v_out=float(r["v_out"][if1, 0]), far_c_in=float(r["c_in"][if1, 0]),
                       far_c_in_lattice_prediction=float(r["c_pred"][if1, 0]), blew_up=bool(r["blew"]))
            sweep_rows.append(row)
            print(f"  {k0:.2f}        {f(row['core_v_out'])} {f(row['core_c_in'])} {f(row['core_c_in_lattice_prediction'])}   "
                  f"{row['core_mean_amp2']:.3e} |           {f(row['far_v_out'])} {f(row['far_c_in'])} "
                  f"{f(row['far_c_in_lattice_prediction'])}")
        # しきい値
        rows = [r_ for r_ in sweep_rows if r_["dx"] == dx]
        for thr in (0.99, 0.95, 0.90):
            hit = [r_["k0"] for r_ in rows if np.isfinite(r_["core_c_in"]) and r_["core_c_in"] < thr]
            print(f"  コア中心の c_内 が {thr} を下回る最初の k0（掃引の刻みで）: {hit[0] if hit else 'なし'}")
        dead = [r_["k0"] for r_ in rows if not np.isfinite(r_["core_c_in"])]
        print(f"  コア中心が読めなくなる（平均|psi|^2 < {AMP2_MIN}）最初の k0: {dead[0] if dead else 'なし'}")
        far_hit = [r_["k0"] for r_ in rows if np.isfinite(r_["far_c_in"]) and r_["far_c_in"] < 0.95]
        print(f"  遠方 x=40 の c_内 が 0.95 を下回る最初の k0: {far_hit[0] if far_hit else 'なし'}")
        vc = 0.5
        w_cut = 2.0 / (0.24 * dx) * np.arcsin(vc * 0.24)
        print(f"  式からの遮断：コア中心（速さ 0.5）で伝わる上限の振動数 = (2/dt) asin(v dt/dx) = {w_cut:.4f}")
        summary.setdefault("core_cutoff_omega_by_dx", {})[str(dx)] = float(w_cut)
    summary["sweep_1d"] = sweep_rows
    print()

    # ---------- 保存 ----------
    with open(CSV_AXIS_PATH, "w", encoding="utf-8") as fh:
        fh.write("run,kappa,k0,x,B,sqrtBGs,mean_amp2,omega_measured,k_measured,v_out,c_in,c_in_lattice_prediction\n")
        allruns = [(f"2D_k0_{k0:.2f}", 0.50, k0, results[k0]) for k0 in k0_list]
        allruns += [("control1_kappa_-0.50", -0.50, 0.28, res_neg), ("control2_Gs_1", 0.50, 0.28, res_flat)]
        for name, kap, k0, r in allruns:
            j = r["jc"]
            for i in range(len(r["x"])):
                fh.write(f"{name},{kap},{k0},{r['x'][i]},{r['B'][i,j]:.8f},{r['v_eik'][i,j]:.8f},{r['a2'][i,j]:.6e},"
                         f"{r['omega'][i,j]:.8f},{r['k'][i,j]:.8f},{r['v_out'][i,j]:.8f},{r['c_in'][i,j]:.8f},"
                         f"{r['c_pred'][i,j]:.8f}\n")
    with open(CSV_SWEEP_PATH, "w", encoding="utf-8") as fh:
        keys = list(sweep_rows[0].keys())
        fh.write(",".join(keys) + "\n")
        for r_ in sweep_rows:
            fh.write(",".join(str(r_[k_]) for k_ in keys) + "\n")
    with open(JSON_PATH, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=1)

    # ---------- 図 ----------
    fig, axs = plt.subplots(2, 3, figsize=(17, 9.5))
    r = results[0.28]
    ax = axs[0, 0]
    ext = [r["x"][0], r["x"][-1], r["y"][0], r["y"][-1]]
    ax.imshow(r["snap"].T, origin="lower", extent=ext, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="equal")
    ax.set_title("Re psi at t=720 (2D, kappa=0.50, k0=0.28)")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_xlim(0, LX)
    r = results[1.20]
    ax = axs[1, 0]
    ax.imshow(r["snap"].T, origin="lower", extent=ext, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="equal")
    ax.set_title("Re psi at t=720 (2D, kappa=0.50, k0=1.20)")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_xlim(0, LX)

    ax = axs[0, 1]
    r = results[0.28]; j = r["jc"]
    ax.plot(r["x"], r["v_eik"][:, j], "k--", lw=1, label="sqrt(B Gs) (put in by hand)")
    ax.plot(r["x"], r["v_out"][:, j], color="C0", label="v_out = omega/k (measured)")
    ax.plot(r["x"], r["c_in"][:, j], color="C2", label="c_in = v_out / sqrt(B Gs)")
    ax.plot(r["x"], r["c_pred"][:, j], color="C3", ls=":", label="c_in, lattice dispersion (1D local)")
    ax.set_ylim(0, 1.3); ax.set_xlim(X_OBS0, X_OBS1); ax.axhline(1, color="gray", lw=0.5)
    ax.set_title("on axis y=0: kappa=0.50, k0=0.28"); ax.set_xlabel("x"); ax.legend(fontsize=8)

    ax = axs[0, 2]
    for n_, k0 in enumerate(k0_list):
        r = results[k0]; j = r["jc"]
        ax.plot(r["x"], r["c_in"][:, j], color=f"C{n_}", label=f"k0={k0:.2f}")
        ax.plot(r["x"], r["c_pred"][:, j], color=f"C{n_}", ls=":", lw=1)
    ax.set_ylim(0, 1.6); ax.set_xlim(X_OBS0, X_OBS1); ax.axhline(1, color="gray", lw=0.5)
    ax.set_title("c_in on axis, 2D, kappa=0.50 (dotted: lattice prediction;\ngaps: mean|psi|^2 < 0.05, not read)")
    ax.set_xlabel("x"); ax.legend(fontsize=8)

    ax = axs[1, 1]
    for res_, lab, col in ((results[0.28], "kappa=+0.50, B=Gs", "C2"), (res_neg, "control 1: kappa=-0.50", "C1"),
                           (res_flat, "control 2: Gs=1", "C4")):
        j = res_["jc"]
        ax.plot(res_["x"], res_["v_out"][:, j], color=col, ls="--", lw=1)
        ax.plot(res_["x"], res_["c_in"][:, j], color=col, label=lab + " (solid c_in, dashed v_out)")
    j = results[0.28]["jc"]
    A2ax = (1.0 + ((results[0.28]["x"] - XC) / R0) ** 2) ** (-0.5)
    ax.plot(results[0.28]["x"], results[0.28]["v_out"][:, j] / (1 - 0.30 * A2ax), color="C3",
            label="control 3: run kappa=0.50, divided by B of kappa=0.30")
    ax.set_ylim(0, 1.7); ax.set_xlim(X_OBS0, X_OBS1); ax.axhline(1, color="gray", lw=0.5)
    ax.set_title("controls at k0=0.28, on axis"); ax.set_xlabel("x"); ax.legend(fontsize=7)

    ax = axs[1, 2]
    for dx, col in ((1.0, "C0"), (0.5, "C1")):
        rows = [r_ for r_ in sweep_rows if r_["dx"] == dx]
        kk = [r_["k0"] for r_ in rows]
        ax.plot(kk, [r_["core_c_in"] for r_ in rows], "o-", color=col, label=f"core centre, dx={dx}")
        ax.plot(kk, [r_["far_c_in"] for r_ in rows], "s--", color=col, mfc="none", label=f"far x=40, dx={dx}")
        ax.plot(kk, [r_["core_c_in_lattice_prediction"] for r_ in rows], ":", color=col, lw=1)
    ax.axvspan(1.2, 1.5, color="gray", alpha=0.15, label="Gemini: k0 = 1.2-1.5")
    ax.axhline(1, color="gray", lw=0.5); ax.set_ylim(0.5, 1.1)
    ax.set_title("1D sweep, kappa=0.50: c_in vs k0 (omega0 = k0)\n(dotted: lattice prediction; missing point = not read)")
    ax.set_xlabel("k0"); ax.legend(fontsize=7)
    fig.suptitle("Sec. 39 Step A re-implementation: (1/B) psi_tt = div(Gs grad psi), B = Gs = 1 - kappa (1+(r/r0)^2)^(-1/2), r0=24",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(PNG_PATH, dpi=110)

    print("保存したファイル:")
    for p in (LOG_PATH, JSON_PATH, CSV_AXIS_PATH, CSV_SWEEP_PATH, PNG_PATH):
        print("  " + p)
    print(f"所要時間 {time.time() - t_start:.1f} 秒")
    sys.stdout.flush()


if __name__ == "__main__":
    main()
