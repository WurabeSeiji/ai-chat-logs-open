#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行 4 本、平均しない 2 次の式、平均した 2 次の式を同じ測り方（前後 25 歩の平均）で並べる図と表。計算済みの結果を読むだけ。2026-12-24
入力: runs/analysis_one_pair_second_order_every_step_20261224/second_order_every_step.tsv、runs/analysis_one_pair_second_order_20261224/coefficients.npz（平均した式の係数）
出力: figures/figure_9_one_pair_second_order_every_step_20261224.png（英語 _en）、runs/analysis_one_pair_second_order_every_step_20261224/comparison_mean_of_50_steps.txt
"""
import importlib
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = importlib.import_module("analysis_one_pair_second_order_every_step_with_the_phases_of_the_runs_not_averaged_20261224"); A = B.A; z = np.load(A.OUT / "coefficients.npz"); assert (z["ls"] == B.LS).all()
d = np.genfromtxt(B.OUT / "second_order_every_step.tsv", skip_header=1); s = 2. ** -10; j, i, k = np.indices((B.NP, B.N, B.N)); x = 4 * s * np.cos(np.sqrt(2) * (144 * j + 12 * i + k)); f = np.arctan2(4, 3) / 4; c = B.solve(B.e240(3 * f), A.J(f) @ x.ravel())[:B.M] / B.LS
# 平均した式の係数 Q は、作ったときの座標（split の列）で書かれている。今の座標と同じ列か、W を作り直して確かめる
W = 0
for a in range(64):
    g = 2 * np.pi * (a + .17) / 64; u, v, _ = np.linalg.svd(np.array(A.tangents(g)).T, full_matrices=False); u = u[:, v > 1e-9 * v[0]]; E = B.e104(g); E = E - u @ (u.T @ E); W = W + E.conj().T @ E / 64 / 16
W = W * (B.LS[:, None] == B.LS[None, :]); same = np.abs(W - z["W"]).max(); assert same < 1e-9, same
eq = np.array(A.solve(z["Q"], z["W"], c, 6000, 1.25)); mean = lambda t, y: np.array([np.nanmean(y[np.abs(t - a) <= 25]) for a in t]); txt = [f"coordinates of the averaged coefficients against the ones used here: {same:.1e}"]; D = {}
for e in B.RUNS:
    q = d[(d[:, 0] == e) & (d[:, 1] == e)]; t = q[:, 2]; ok = np.isfinite(q[:, 3]); t, m, r = t[ok], mean(t[ok], q[ok, 3]), mean(t[ok], q[ok, 4]); a = np.interp(t * 2. ** e / s, eq[:, 0], eq[:, 1]) * 2. ** e / s; D[e] = (t, r, m, a); txt.append(f"2^{e}: largest difference from the run (means of 50 steps), averaged / not averaged, to step x strength: " + "  ".join(f"{b}: {np.nanmax(np.abs(a / r - 1)[t * 2. ** e <= b]):.3f} / {np.nanmax(np.abs(m / r - 1)[t * 2. ** e <= b]):.3f}" for b in (.3, .5, 1, 1.4, 2, 5.4) if t[-1] * 2. ** e > b - .1))
print("\n".join(txt)); (B.OUT / "comparison_mean_of_50_steps.txt").write_text("\n".join(txt) + "\n"); plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False; nm = {-14: "2⁻¹⁴", -12: "2⁻¹²", -11: "2⁻¹¹", -10: "2⁻¹⁰"}
rr = np.genfromtxt(B.NEW / "readout.tsv", skip_header=1); rr = rr[(rr[:, 0] == -10) & (rr[:, 1] > 1)]; rr = rr[np.isfinite(rr[:, 10])]
for en in (False, True):
    fig, ax = plt.subplots(2, 2, figsize=(13, 8), sharex=True)
    for a, e in zip(ax.flat, B.RUNS):
        t, r, m, v = D[e]; R = (rr[:, 1], mean(rr[:, 1], rr[:, 10])) if e == -10 else (t, r)
        a.plot(*R, color="#191919", lw=2.6, alpha=.45, label="run" if en else "走行"); a.plot(t, v, color="#eb6834", lw=1.4, label="2nd order, averaged over the phase" if en else "2 次、位相で平均"); a.plot(t, m, color="#2a78d6", lw=1.4, label="2nd order, phases of the run" if en else "2 次、走行が通った位相")
        if e == -10:
            a.plot(R[0][-1], R[1][-1], "x", color="#191919", ms=8, mew=2); a.plot(t[-1], m[-1], "x", color="#2a78d6", ms=8, mew=2); a.annotate("run loses the form" if en else "走行：形を失う", (R[0][-1], R[1][-1]), xytext=(4, 30), textcoords="offset points", ha="right", fontsize=9, color="#444444"); a.annotate("equation diverges" if en else "式：発散", (t[-1], m[-1]), xytext=(-9, -3), textcoords="offset points", ha="right", fontsize=9, color="#444444")
            a.set_ylim(5.5e-3, .5)
        a.set_yscale("log"); a.set_title(("disturbance " if en else "乱れ ") + nm[e], loc="left", fontsize=11.5); a.grid(color="#e8e8e8", lw=.7); a.set_xlim(0, 6000); a.tick_params(labelsize=9, colors="#666666")
        for q, w in a.spines.items():
            w.set_visible(q in ("left", "bottom")); w.set_color("#bbbbbb")
    for a in ax[1]:
        a.set_xlabel("step τ" if en else "歩 τ", color="#666666")
    fig.legend(*ax[0, 0].get_legend_handles_labels(), frameon=False, ncol=3, fontsize=10, loc="upper right"); fig.suptitle("rest that no pair fits (pair = 1, mean of 50 steps)" if en else "合わない残り（粒の大きさ = 1、50 歩の平均）", x=.01, ha="left", fontsize=12); fig.tight_layout(); fig.savefig(B.H / "figures" / f"figure_9_one_pair_second_order_every_step_20261224{'_en' if en else ''}.png", dpi=130, facecolor="white"); plt.close(fig)
