#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Case 2 無改変解凍状態（全6候補 S0..S5）における「1次〜N次 偶奇倍音構造」探索スクリプト v0：
外から倍音を足すのではなく、保存済み初期値そのものを無改変フル 64×64×64 tri_prod_fast で
N_STEPS = 256 ステップ走らせ、全非ゼロ生 (i, j, k) 成分・内側 rot/aniso 複素セクター・
全64頂点エネルギーの時系列 FFT から、
  1. 基本波（1次の波 f_1）とその周期 T_1 = 1/f_1（波が読んでいる系の大きさ）
  2. 2次, 3次, ..., 16次までの偶数・奇数倍音 (n * f_1, ナイキスト折り返し考慮) の有無とエネルギー比
  3. 複数倍音が重なった結果としての時間・空間局在度（ピーク幅 ~ 1/N）
を確証バイアスなしで 100% 探索する。

厳守事項：
- 初期値は results/tri_loop_n64_tau10000_case2_exact_states.npz のみ（種・プローブ・摂動ゼロ）。
- Tri 計算は無改変フル 64×64×64 の tri_prod_fast のみ。乱数ゼロ・圧縮ゼロ。
"""

import csv
import json
import os
import time
import numpy as np

from tri_loop_large_crystal_v0 import tri_prod_fast


NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_case2_harmonics_search_v0.txt"
OUT_JSON = "results/tri_loop_case2_harmonics_search_v0.json"
OUT_CSV_PEAKS = "results/case2_harmonics_peaks_v0.csv"
OUT_CSV_SUM = "results/case2_harmonics_summary_v0.csv"

SNAPSHOTS = [
    ("S0", 0, "U_tau0", "Layer1_supercooled"),
    ("S1", 100, "U_tau100", "Layer2_thaw_burst"),
    ("S2", 1000, "U_tau1000", "Layer3_dynamic_rank2"),
    ("S3", 5000, "U_tau5000", "Layer3_late_rank4_onset"),
    ("S4", 6541, "U_tau6541", "Layer4_transition"),
    ("S5", 10000, "U_tau10000", "Layer4_static_fixedpoint"),
]

N_STEPS = 256
NZ_THR = 1e-6
MAX_HARM = 16


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def fold_freq(f):
    """実数信号の周波数 f (cycles/step) を [0, 0.5] にナイキスト折り返しする。"""
    f_mod = abs(f) % 1.0
    return f_mod if f_mod <= 0.5 else (1.0 - f_mod)


def fold_complex_freq(f):
    """複素信号の周波数 f (cycles/step) を [-0.5, 0.5) に折り返す。"""
    return float(((f + 0.5) % 1.0) - 0.5)


def find_local_peaks(freqs, power, top_k=12, rel_thr=1e-6):
    """パワースペクトルの極大ピークをエネルギー降順で抽出する。"""
    p_tot = float(np.sum(power))
    if p_tot < 1e-30:
        return []
    peaks = []
    n = len(power)
    for i in range(1, n - 1):
        if power[i] >= power[i - 1] and power[i] >= power[i + 1] and power[i] > rel_thr * p_tot:
            # 放物線補間で精密ピーク周波数を推定
            y0, y1, y2 = float(power[i - 1]), float(power[i]), float(power[i + 1])
            denom = (y0 - 2.0 * y1 + y2)
            delta = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-30 else 0.0
            delta = max(-0.5, min(0.5, delta))
            df = float(freqs[1] - freqs[0])
            f_est = float(freqs[i]) + delta * df
            peaks.append({
                "bin": i,
                "freq": f_est,
                "period": (1.0 / abs(f_est)) if abs(f_est) > 1e-9 else float("inf"),
                "power": y1,
                "frac": y1 / p_tot,
            })
    # 端 (i=0: DC, i=n-1: Nyquist) も強ければ記録
    if power[0] > rel_thr * p_tot and power[0] >= power[1]:
        peaks.append({"bin": 0, "freq": 0.0, "period": float("inf"), "power": float(power[0]), "frac": float(power[0] / p_tot)})
    if power[-1] > rel_thr * p_tot and power[-1] >= power[-2]:
        peaks.append({"bin": n - 1, "freq": float(freqs[-1]), "period": 1.0 / abs(float(freqs[-1])), "power": float(power[-1]), "frac": float(power[-1] / p_tot)})

    peaks.sort(key=lambda x: -x["power"])
    return peaks[:top_k]


def analyze_harmonics_real(freqs, power, f1, df_tol):
    """
    基本周波数 f1 (cycles/step) に対する n = 1..MAX_HARM 次倍音（偶数・奇数）のエネルギーを集計する。
    """
    p_tot = float(np.sum(power))
    if p_tot < 1e-30 or not np.isfinite(f1) or f1 <= 1e-9:
        return [], 0.0, 0.0, 0

    df = float(freqs[1] - freqs[0])
    harmonics = []
    e_odd = 0.0
    e_even = 0.0
    max_alive_n = 0
    used_bins = set()

    for n in range(1, MAX_HARM + 1):
        fn_raw = n * f1
        fn_fold = fold_freq(fn_raw)
        # fn_fold の ±df_tol 以内のビンを合算（重複カウント防止のため最寄りクラスタを記録）
        mask = np.abs(freqs - fn_fold) <= df_tol
        idxs = [int(i) for i in np.where(mask)[0]]
        p_n = float(np.sum(power[idxs])) if idxs else 0.0
        frac_n = p_n / p_tot
        # 重複エイリアスかどうかのフラグ
        alias_overlap = any(i in used_bins for i in idxs)
        if not alias_overlap:
            used_bins.update(idxs)
            if frac_n > 1e-5:
                max_alive_n = n
                if n % 2 == 1:
                    e_odd += frac_n
                else:
                    e_even += frac_n
        harmonics.append({
            "n": n,
            "parity": "odd" if n % 2 == 1 else "even",
            "f_raw": float(fn_raw),
            "f_fold": float(fn_fold),
            "frac": frac_n,
            "alias_overlap": alias_overlap,
        })
    return harmonics, float(e_odd), float(e_even), int(max_alive_n)


def analyze_candidate(U0, snap_id, tau0, phase, n_steps=N_STEPS):
    U = U0.copy()

    # まず 256 ステップ走らせて全スナップショットの履歴を保持（256 × 64^3 × 8B ≈ 512MB は大きいので、
    # 非ゼロ (i,j,k) の和集合マスクだけ先に作るか、2パスにする。2パスでも1候補7秒なのでメモリ超軽量＆厳密！）
    # → さらに高速に：1パス目で「全ステップで1度でも |U|>1e-7 の座標マスク」と rot/aniso/頂点時系列を記録し、
    #   実は 1パス目でも最大 ~3500 座標しか動かないので、ステップ0のマスク＋動的拡張、あるいは
    #   全64×64×64のうち「背景8チャネル (a,c in {4,5}, b in {0,1})」は最大 8^3 × 8 = 4096 成分しかない！
    #   全状態地図で確認した通り Case 2 は 100.000000% この 4096 成分内に閉じており、念のため
    #   外部漏れエネルギー max_outside も毎ステップ検算する！

    # 背景8チャネルの座標固定インデックス（4096 成分）
    U_bg_hist = np.zeros((n_steps, 8, 2, 8, 2, 8, 2), dtype=np.float64)
    vert_E_hist = np.zeros((n_steps, 64), dtype=np.float64)
    z_rot0_hist = np.zeros((n_steps, 8, 8, 8), dtype=np.complex128)
    z_ani0_hist = np.zeros((n_steps, 8, 8, 8), dtype=np.complex128)
    max_outside_bg = 0.0
    nrm_hist = np.zeros(n_steps, dtype=np.float64)

    for t in range(n_steps):
        U6 = U.reshape(8, 8, 8, 8, 8, 8)
        sub = U6[:, 4:6, :, 0:2, :, 4:6]
        U_bg_hist[t] = sub
        e_sub = float(np.sum(sub * sub))
        max_outside_bg = max(max_outside_bg, max(0.0, 1.0 - e_sub))

        U2 = U * U
        vert_E_hist[t] = (np.sum(U2, axis=(1, 2)) + np.sum(U2, axis=(0, 2)) + np.sum(U2, axis=(0, 1))) / 3.0

        m00 = U6[:, 4, :, 0, :, 4]
        m01 = U6[:, 4, :, 0, :, 5]
        m10 = U6[:, 5, :, 0, :, 4]
        m11 = U6[:, 5, :, 0, :, 5]
        z_rot0_hist[t] = 0.5 * (m00 + m11) + 1j * 0.5 * (m10 - m01)
        z_ani0_hist[t] = 0.5 * (m00 - m11) + 1j * 0.5 * (m01 + m10)

        if t < n_steps - 1:
            U, nrm = step_tri(U)
            nrm_hist[t] = nrm
        else:
            _, nrm = step_tri(U)
            nrm_hist[t] = nrm

    # ハン窓
    win = np.hanning(n_steps)
    win_norm = float(np.sum(win ** 2))

    # 1. 全生 (i, j, k) (4096成分) の実数 FFT パワースペクトル総和
    X_flat = U_bg_hist.reshape(n_steps, -1)  # (T, 4096)
    X_mean = np.mean(X_flat, axis=0, keepdims=True)
    X_ac = (X_flat - X_mean) * win[:, None]
    dc_energy_frac = float(np.sum(X_mean ** 2) / max(np.mean(np.sum(X_flat ** 2, axis=1)), 1e-30))

    fft_all = np.fft.rfft(X_ac, axis=0)
    freqs_r = np.fft.rfftfreq(n_steps, d=1.0)
    P_all = np.sum(np.abs(fft_all) ** 2, axis=1) / win_norm
    df = float(freqs_r[1] - freqs_r[0])

    peaks_all = find_local_peaks(freqs_r, P_all, top_k=12, rel_thr=1e-5)

    # 2. 複素 rot0 / ani0 の両側複素 FFT（正負の回転方向を分離！）
    freqs_c = np.fft.fftfreq(n_steps, d=1.0)
    Z_r = z_rot0_hist.reshape(n_steps, -1)
    Z_a = z_ani0_hist.reshape(n_steps, -1)
    P_rot_c = np.sum(np.abs(np.fft.fft(Z_r * win[:, None], axis=0)) ** 2, axis=1) / win_norm
    P_ani_c = np.sum(np.abs(np.fft.fft(Z_a * win[:, None], axis=0)) ** 2, axis=1) / win_norm

    # 複素スペクトルのソート上位ピーク
    def top_complex_peaks(fc, pc, k=8):
        pt = float(np.sum(pc))
        if pt < 1e-30:
            return []
        order = np.argsort(pc)[::-1]
        out = []
        used = []
        for idx in order:
            if pc[idx] < 1e-5 * pt:
                break
            f = float(fc[idx])
            if any(abs(f - uf) < 2.5 * df for uf in used):
                continue
            used.append(f)
            out.append({
                "freq": f,
                "period": (1.0 / abs(f)) if abs(f) > 1e-9 else float("inf"),
                "frac": float(pc[idx] / pt),
            })
            if len(out) >= k:
                break
        return out

    peaks_rot_c = top_complex_peaks(freqs_c, P_rot_c, k=8)
    peaks_ani_c = top_complex_peaks(freqs_c, P_ani_c, k=8)

    # 3. 頂点エネルギー時系列 (64頂点) の実数 FFT（振幅変調・包絡線の倍音）
    V_ac = (vert_E_hist - np.mean(vert_E_hist, axis=0, keepdims=True)) * win[:, None]
    P_vert = np.sum(np.abs(np.fft.rfft(V_ac, axis=0)) ** 2, axis=1) / win_norm
    peaks_vert = find_local_peaks(freqs_r, P_vert, top_k=8, rel_thr=1e-4)

    # 4. 基本波 f1 の選定と 1..16 次倍音チェック
    # 非 DC ピークのうち最大エネルギーの周波数を f1_dom とし、さらに最小の有意ピーク（frac > 0.01）も f1_low として両方チェック
    non_dc_peaks = [p for p in peaks_all if p["freq"] > 1.5 * df]
    f1_dom = non_dc_peaks[0]["freq"] if non_dc_peaks else 0.0
    sig_low = [p for p in non_dc_peaks if p["frac"] > 0.01]
    f1_low = min(sig_low, key=lambda p: p["freq"])["freq"] if sig_low else f1_dom

    harms_dom, e_odd_dom, e_even_dom, nmax_dom = analyze_harmonics_real(freqs_r, P_all, f1_dom, df_tol=1.6 * df)
    harms_low, e_odd_low, e_even_low, nmax_low = analyze_harmonics_real(freqs_r, P_all, f1_low, df_tol=1.6 * df)

    # 5. 倍音以外の非調和（インコメンシュレート）成分比
    e_harm_tot_dom = e_odd_dom + e_even_dom
    e_non_harm_dom = max(0.0, 1.0 - e_harm_tot_dom) if float(np.sum(P_all)) > 1e-24 else 0.0

    # 6. 時間波形の局在度（代表的高エネルギー成分のピーク尖度 crest factor と 1/N 相当幅）
    # 全 (i,j,k) の AC パワー和時系列 s(t) = sum_{i,j,k} (U[i,j,k](t) - mean)^2 の変動係数と尖度
    # および最もエネルギーの大きい成分 1 本の波形のクレストファクター max|x| / rms(x)
    # （純粋な正弦波なら crest = sqrt(2) = 1.4142、N次倍音パルスなら ~ sqrt(2N)）
    comp_ac_e = np.sum((X_flat - X_mean) ** 2, axis=0)
    top_c = int(np.argmax(comp_ac_e))
    if comp_ac_e[top_c] > 1e-20:
        sig = X_flat[:, top_c] - float(X_mean[0, top_c])
        rms = float(np.sqrt(np.mean(sig ** 2)))
        crest_top = float(np.max(np.abs(sig)) / max(rms, 1e-30))
        # 上位 50% パワーを占める独立ピーク数（実効周波数モード数）
        p_norm = P_all / max(float(np.sum(P_all)), 1e-30)
        freq_pr = float(1.0 / max(np.sum(p_norm ** 2), 1e-30))
    else:
        crest_top = 0.0
        freq_pr = 0.0

    # 空間側の逆参加率（初期値 t=0 の N_eff）
    neff_space = float(1.0 / max(float(np.sum(U0 ** 4)), 1e-30))

    # 判定
    if float(np.sum(P_all)) < 1e-18:
        verdict = "STATIC_DC_ONLY_NO_WAVE"
    elif nmax_low >= 3 and e_even_low > 1e-3 and e_odd_low > 1e-3:
        verdict = f"HARMONICS_ODD_AND_EVEN(N_max={nmax_low})"
    elif nmax_low >= 3 and e_odd_low > 1e-3:
        verdict = f"HARMONICS_ODD_ONLY(N_max={nmax_low})"
    elif len(non_dc_peaks) >= 2 and e_non_harm_dom > 0.05:
        verdict = "MULTI_FREQ_NON_HARMONIC"
    else:
        verdict = "SINGLE_FUNDAMENTAL_ONLY(N=1)"

    return {
        "snap_id": snap_id,
        "tau0": tau0,
        "phase": phase,
        "verdict": verdict,
        "max_outside_bg_err": max_outside_bg,
        "dc_energy_frac": dc_energy_frac,
        "ac_total_power": float(np.sum(P_all)),
        "f1_dom": float(f1_dom),
        "T1_dom": (1.0 / f1_dom) if f1_dom > 1e-9 else float("inf"),
        "f1_low": float(f1_low),
        "T1_low": (1.0 / f1_low) if f1_low > 1e-9 else float("inf"),
        "nmax_dom": nmax_dom,
        "e_odd_dom": e_odd_dom,
        "e_even_dom": e_even_dom,
        "e_non_harm_dom": e_non_harm_dom,
        "nmax_low": nmax_low,
        "e_odd_low": e_odd_low,
        "e_even_low": e_even_low,
        "crest_top_entry": crest_top,
        "freq_pr": freq_pr,
        "neff_space_t0": neff_space,
        "peaks_all": peaks_all,
        "peaks_rot_c": peaks_rot_c,
        "peaks_ani_c": peaks_ani_c,
        "peaks_vert": peaks_vert,
        "harmonics_dom": harms_dom,
        "harmonics_low": harms_low,
    }


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)

    if not os.path.exists(NPZ_PATH):
        raise FileNotFoundError(f"入力ファイルが見つかりません: {NPZ_PATH}")

    data = np.load(NPZ_PATH)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 126)
    log(f"Case 2 無改変初期値（全6候補 S0..S5）の 1次〜N次 偶奇倍音構造・局在度探索レポート")
    log(f"入力: {NPZ_PATH} | 反復: 無改変フル 64^3 tri_prod_fast ({N_STEPS} ステップ, Δf = {1.0/N_STEPS:.5f})")
    log("※純粋正弦波のクレストファクター = √2 = 1.4142（N次倍音で局在パルス化すると増大）")
    log("=" * 126)

    all_res = []
    peak_rows = []
    sum_rows = []

    for snap_id, tau0, key, phase in SNAPSHOTS:
        res = analyze_candidate(data[key], snap_id, tau0, phase, n_steps=N_STEPS)
        all_res.append(res)

        log(f"\n### {snap_id} (τ0={tau0}, {phase}) -> 判定: {res['verdict']}")
        log(f"  背景8チャネル外漏れ検算 max_outside = {res['max_outside_bg_err']:.3e} | DC比 = {res['dc_energy_frac']:.6f} | AC総パワー = {res['ac_total_power']:.6e}")
        log(
            f"  基本波候補: f1_dom={res['f1_dom']:.5f} (周期 T1={res['T1_dom']:.2f}歩), "
            f"f1_low={res['f1_low']:.5f} (周期 T1={res['T1_low']:.2f}歩)"
        )
        log(
            f"  [f1_dom基準 倍音] N_max={res['nmax_dom']:2d} | 奇数倍音和={res['e_odd_dom']:.5f}, "
            f"偶数倍音和={res['e_even_dom']:.5f}, 非調和残差={res['e_non_harm_dom']:.5f}"
        )
        log(
            f"  [f1_low基準 倍音] N_max={res['nmax_low']:2d} | 奇数倍音和={res['e_odd_low']:.5f}, "
            f"偶数倍音和={res['e_even_low']:.5f} | 波形クレスト比={res['crest_top_entry']:.4f} (正弦波=1.4142)"
        )

        log("  [全生 (i,j,k) 実数FFT 上位ピーク]:")
        for idx, p in enumerate(res["peaks_all"][:8], start=1):
            ratio_f = (p["freq"] / res["f1_low"]) if res["f1_low"] > 1e-9 else 0.0
            log(f"    P{idx}: f={p['freq']:.5f} (T={p['period']:7.2f}歩, f/f1_low={ratio_f:6.3f}) | E_frac={p['frac']:.6f}")
            peak_rows.append({
                "snap_id": snap_id, "tau0": tau0, "sector": "ALL_IJK_REAL", "rank": idx,
                "freq": p["freq"], "period": p["period"], "ratio_to_f1_low": ratio_f, "frac": p["frac"],
            })

        log("  [複素 rot0 FFT 上位ピーク (正負回転分離)]:")
        for idx, p in enumerate(res["peaks_rot_c"][:6], start=1):
            log(f"    R{idx}: f={p['freq']:+.5f} (T={p['period']:7.2f}歩) | E_frac={p['frac']:.6f}")
            peak_rows.append({
                "snap_id": snap_id, "tau0": tau0, "sector": "ROT0_COMPLEX", "rank": idx,
                "freq": p["freq"], "period": p["period"], "ratio_to_f1_low": (p["freq"] / res["f1_low"]) if res["f1_low"] > 1e-9 else 0.0, "frac": p["frac"],
            })

        if res["peaks_ani_c"]:
            log("  [複素 ani0 FFT 上位ピーク (正負回転分離)]:")
            for idx, p in enumerate(res["peaks_ani_c"][:6], start=1):
                log(f"    A{idx}: f={p['freq']:+.5f} (T={p['period']:7.2f}歩) | E_frac={p['frac']:.6f}")
                peak_rows.append({
                    "snap_id": snap_id, "tau0": tau0, "sector": "ANI0_COMPLEX", "rank": idx,
                    "freq": p["freq"], "period": p["period"], "ratio_to_f1_low": (p["freq"] / res["f1_low"]) if res["f1_low"] > 1e-9 else 0.0, "frac": p["frac"],
                })

        if res["harmonics_low"]:
            alive_h = [h for h in res["harmonics_low"] if h["frac"] > 1e-4 and not h["alias_overlap"]]
            if alive_h:
                h_str = ", ".join(f"n={h['n']}({h['parity'][0]}):{h['frac']:.4f}" for h in alive_h)
                log(f"  [f1_low 基準 有意倍音一覧 (>1e-4)]: {h_str}")

        sum_rows.append({
            "snap_id": snap_id,
            "tau0": tau0,
            "phase": phase,
            "verdict": res["verdict"],
            "dc_frac": res["dc_energy_frac"],
            "f1_low": res["f1_low"],
            "T1_low": res["T1_low"],
            "nmax_low": res["nmax_low"],
            "e_odd_low": res["e_odd_low"],
            "e_even_low": res["e_even_low"],
            "e_non_harm_dom": res["e_non_harm_dom"],
            "crest_top_entry": res["crest_top_entry"],
            "freq_pr": res["freq_pr"],
            "neff_space_t0": res["neff_space_t0"],
        })

    log("\n" + "=" * 126)
    log("[総括表] 全6候補 倍音構造探索サマリ")
    log("=" * 126)
    log("  ID |   τ0  | 判定                              | DC比   | f1_low  | T1(歩) | N_max | 奇数和 | 偶数和 | クレスト")
    for r in sum_rows:
        t1_s = f"{r['T1_low']:6.2f}" if np.isfinite(r["T1_low"]) else "   inf"
        log(
            f"  {r['snap_id']} | {r['tau0']:5d} | {r['verdict']:33s} | {r['dc_frac']:6.4f} | "
            f"{r['f1_low']:7.5f} | {t1_s} | {r['nmax_low']:5d} | {r['e_odd_low']:6.4f} | {r['e_even_low']:6.4f} | {r['crest_top_entry']:7.4f}"
        )

    elapsed = time.time() - t0
    log(f"\n完了 (所要時間: {elapsed:.2f}s)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump({"input_npz": NPZ_PATH, "n_steps": N_STEPS, "results": all_res}, f, ensure_ascii=False, indent=2)

    if peak_rows:
        with open(OUT_CSV_PEAKS, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(peak_rows[0].keys()))
            w.writeheader()
            w.writerows(peak_rows)

    if sum_rows:
        with open(OUT_CSV_SUM, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(sum_rows[0].keys()))
            w.writeheader()
            w.writerows(sum_rows)

    print(f"\n出力保存先:\n  {OUT_TXT}\n  {OUT_JSON}\n  {OUT_CSV_PEAKS}\n  {OUT_CSV_SUM}")


if __name__ == "__main__":
    main()
