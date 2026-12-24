#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""山が戻るか崩れるかの分析（exact_13 〜 exact_18）を順に流し、図を作る。新しい走行はしない。2026-12-24
前に要るもの: exact_1, run_4, exact_4 の結果。
図: 2p10 の走行の大きさ（前後 25 歩の平均）と、各上り坂の真ん中の 1 点から平均した 2 次の式だけで解いた線（次の谷の歩まで。最後の坂は 5,440 歩から）。
出力: slow/ の各ファイル、slow/logs/、slow/figure_13_lines.tsv、figures/figure_13_one_pair_peaks_from_the_averaged_equation_20261224.png（英語 _en）
引数: figure を付けると図だけ作る
"""
import importlib, os, pathlib, subprocess, sys
H = pathlib.Path(__file__).resolve().parent; SLOW = H / "runs/exact_one_pair_20261224/slow"
STEPS = ["exact_13_real_coordinates_and_averaged_second_order_coefficients_20261224.py", "exact_14_peaks_that_come_back_and_the_last_one_direction_and_growth_20261224.py", "exact_15_the_directions_that_keep_growing_and_how_near_every_peak_comes_20261224.py", "exact_16_all_growing_directions_reached_from_the_runs_20261224.py", "exact_17_is_the_averaged_equation_a_square_of_matrices_spectrum_20261224.py", "exact_18_height_of_every_peak_from_the_rise_by_the_averaged_equation_20261224.py"]


def figure():
    import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from scipy.integrate import solve_ivp
    E = importlib.import_module(STEPS[1][:-3]); m = E.smooth(E.Z["2p10"]); s = np.linalg.norm(m, axis=1); s = s[:-E.W]; ex = [n for n in range(26, len(s) - 1) if (s[n] > s[n - 1] and s[n] >= s[n + 1]) or (s[n] < s[n - 1] and s[n] <= s[n + 1])]; p = [0] + ex + [len(s) - 1]; lines = []
    for i, (a, b) in enumerate(zip(p, p[1:])):
        if s[b] <= 1.15 * s[a]: continue
        last = b == p[-1]; n = 5440 if last else a + (b - a) // 2; end = 5700 if last else p[i + 2]; y = solve_ivp(lambda t, r: E.q2(r, r), (0, end - n), m[n], method="DOP853", rtol=1e-11, atol=1e-15, t_eval=np.arange(0, end - n + 1)); lines.append((n, y.t + n, np.linalg.norm(y.y, axis=0)))
    (SLOW / "figure_13_lines.tsv").write_text("started_from\ttau\tsize_averaged_equation\n" + "\n".join(f"{n}\t{int(t)}\t{v:.8g}" for n, T, V in lines for t, v in zip(T, V)) + "\n"); plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False
    for en in (False, True):
        fig, x = plt.subplots(figsize=(11.5, 5.6)); x.plot(np.arange(len(s)), s, color="#191919", lw=4, alpha=.35, label="run" if en else "走行")
        for i, (n, T, V) in enumerate(lines): x.plot(T, V, color="#2a78d6", lw=1.6, label=("averaged second-order equation, from one point" if en else "平均した 2 次の式（丸の 1 点から先だけ）") if i == 0 else None); x.plot(T[0], V[0], "o", color="#2a78d6", ms=8, mec="white", mew=1.5)
        x.set_yscale("log"); x.set_ylim(5e-3, .6); x.set_xlim(0, 6000); x.grid(color="#e8e8e8", lw=.7); x.tick_params(labelsize=9, colors="#666666"); [x.spines[z].set_visible(False) for z in ("top", "right")]; x.set_xlabel("step" if en else "歩"); x.set_ylabel("size of the change of form / size of the pair" if en else "形の変化の大きさ ÷ 粒の大きさ"); x.legend(frameon=False, loc="upper left", fontsize=10); x.text(5560, .27, "predicted peak 0.24,\nthe run loses the form" if en else "予想の高さ 0.24\n走行は形を失う", ha="right", fontsize=9.5, color="#444444"); x.text(2414, .023, "peaks that come back" if en else "戻る山", ha="center", fontsize=9.5, color="#444444")
        x.set_title("Disturbance 2⁻¹⁰: the height of every peak follows from one point on the way up" if en else "乱れ 2⁻¹⁰：山の高さは、上り坂の途中の 1 点から決まっている", loc="left", fontsize=12.5); fig.tight_layout(); fig.savefig(H / f"figures/figure_13_one_pair_peaks_from_the_averaged_equation_20261224{'_en' if en else ''}.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    if sys.argv[1:] != ["figure"]:
        (SLOW / "logs").mkdir(parents=True, exist_ok=True); env = dict(os.environ, OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
        for p in STEPS: subprocess.run([sys.executable, p], cwd=H, env=env, check=True, stdout=open(SLOW / f"logs/{p[:8]}.txt", "w"), stderr=subprocess.STDOUT); print("done", p, flush=True)
    figure()
