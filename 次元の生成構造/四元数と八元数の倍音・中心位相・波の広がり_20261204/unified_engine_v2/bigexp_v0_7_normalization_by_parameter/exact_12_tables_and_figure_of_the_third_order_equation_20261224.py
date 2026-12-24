#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""3 次の式（exact_10）の結果を表と図にまとめる。計算済みの結果を読むだけ。2026-12-24
ずれ = 走行と式の差（向きも含む）÷ 同じ歩の走行の大きさ。平均はしない。
付け替えの決め方の違いによるずれを見分けるため、中央値と、|sin 24φ| が小さい歩を除いた最大も書く（除いた割合も書く）。
入力: runs/exact_one_pair_20261224/ の third_order_*, second_order_*, read_*, distance_*
出力: runs/exact_one_pair_20261224/tables_third_order.txt、figures/figure_12_one_pair_third_order_multiprecision_20261224.png（英語 _en）
"""
import json, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/exact_one_pair_20261224"; RUNS = ["2p14", "2p12", "2p11", "2p10"]; S = {r: 2. ** -int(r[2:]) for r in RUNS}; TXT = []
tab = lambda d: np.genfromtxt(OUT / d / "steps.tsv", skip_header=1, delimiter="\t"); js = lambda d: json.loads((OUT / d / "summary.json").read_text())


def say(s): TXT.append(s); print(s)


def sin24(r):
    """|sin 24φ|。読出しの表の 16 進の φ から"""
    B = 256; return np.array([abs(np.sin(24 * float(int(l.split("\t")[1], 16) / (1 << B)))) for l in (OUT / f"read_{r}_B{B}/steps.tsv").read_text().splitlines()[1:]])


K = ("full", "reading", "only104"); T = {(k, r): tab(f"third_order_{k}_{r}_phases_{r}_B256") for k in K for r in RUNS}; T2 = {r: tab(f"second_order_{r}_phases_{r}_B256") for r in RUNS}; s24 = {r: sin24(r) for r in RUNS}
say("A what one step drops (kind reading): median of one_step / run^4, and ratios between strengths at the same step (fourth order: 256 for a factor 4)")
for r in RUNS: q = T["reading", r][1:]; k = q[:, 1] < .05; say(f"  {r}: {np.median((q[:, 4] / q[:, 1] ** 4)[k]):.3f}")
for a, b in (("2p12", "2p14"), ("2p10", "2p12")): say(f"  {a} / {b}: " + "  ".join(f"step {n}: {T['reading', a][n, 4] / T['reading', b][n, 4]:.1f}" for n in (1, 2, 3)))
say("B largest difference / run, for step x strength up to 0.3 / 0.5 / 1 / 1.4 / 2 / 2.9 / 5.9; then median over all steps; first step above 1% and 10%")
ED = (.3, .5, 1, 1.4, 2, 2.93, 5.9)
for r in RUNS:
    for k, q in [("second order", T2[r])] + [(k, T[k, r]) for k in K]:
        e = q[:, 3] / q[:, 1]; x = q[:, 0] * S[r]; first = lambda v: int(q[e > v][0, 0]) if (e > v).any() else None; say(f"  {r} {k}: " + "  ".join("-" if i and x[-1] <= ED[i - 1] else f"{100 * e[x <= z].max():.3g}%" for i, z in enumerate(ED)) + f"; median {100 * np.median(e):.2g}%; above 1%: {first(.01)}, above 10%: {first(.1)}; last step {int(q[-1, 0])}")
say("C where the difference of the kind full comes from: largest difference / run at steps with |sin 24phi| above 0.1 (share of the steps), and the largest one with its |sin 24phi|")
for r in RUNS:
    q = T["full", r]; e = q[:, 3] / q[:, 1]; w = s24[r][:len(e)]; n = int(e.argmax()); say(f"  {r}: {100 * e[w > .1].max():.3g}% ({100 * (w > .1).mean():.0f}% of the steps); largest at step {n}, |sin 24phi| = {w[n]:.2g}")
say("D size at the end of the 2p10 run, and largest size in steps 5400 to 5627")
q = tab("read_2p10_B256"); say(f"  run: {q[-1, 4]:.4g}")
for k in K: q = T[k, "2p10"]; say(f"  {k}: last step {int(q[-1, 0])}, {q[-1, 2]:.4g}; largest {q[q[:, 0] >= 5400][:, 2].max() if q[-1, 0] >= 5400 else float('nan'):.4g}; {js(f'third_order_{k}_2p10_phases_2p10_B256')['stop']}")
say("E 2p10, kind full, other phases and a changed x0; 2p12 with other phases")
for d in sorted(p.name for p in OUT.glob("third_order_full_*_B256*") if "2p10_phases" in p.name or "2p12_phases" in p.name): s = js(d); q = tab(d); n = int(q[:, 2].argmax()); say(f"  {s['run']} phases {s['phases_of']} x0 x ({s['x0_factor']}): {s['stop']}; largest size {q[n, 2]:.4g} at step {n}; last {q[-1, 2]:.4g}")
a, b = T["full", "2p10"], tab("third_order_full_2p10_phases_2p10_B256_x0_2m20"); m = min(len(a), len(b)); g = np.abs(a[:m, 2] / b[:m, 2] - 1); say("  difference of the sizes made by x0 x (1 + 2^-20), largest up to step " + "  ".join(f"{n}: {g[:n + 1].max():.1e}" for n in (10, 1000, 2000, 3000, 4000, 5000, m - 1)))
say("F 256 and 384 bits, kind full, tables the same to the last printed digit: " + ", ".join(f"{r} {(OUT / f'third_order_full_{r}_phases_{r}_B256/steps.tsv').read_bytes() == (OUT / f'third_order_full_{r}_phases_{r}_B384/steps.tsv').read_bytes()}" for r in RUNS))
(OUT / "tables_third_order.txt").write_text("\n".join(TXT) + "\n")
plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False; nm = {"2p14": "2⁻¹⁴", "2p12": "2⁻¹²", "2p11": "2⁻¹¹", "2p10": "2⁻¹⁰"}; mean = lambda y, w=25: np.array([y[max(0, n - w):n + w + 1].mean() for n in range(len(y))])
for en in (False, True):
    fig, ax = plt.subplots(2, 2, figsize=(13, 8), sharex=True)
    for x, r in zip(ax.flat, RUNS):
        q = T["reading", r]; q2 = T2[r]; ok = q2[:, 2] < 1; rr = tab(f"read_{r}_B256"); x.plot(rr[:, 0], mean(rr[:, 4]), color="#191919", lw=3.4, alpha=.38, label="run" if en else "走行"); x.plot(q2[ok, 0], mean(q2[ok, 2]), color="#eb6834", lw=1.2, label="second order" if en else "2 次の式"); k3 = q[:, 2] < 1; x.plot(q[k3, 0], mean(q[k3, 2]), color="#2a78d6", lw=1.5, label="third order, all terms" if en else "3 次の式（全部の項）"); x.set_yscale("log"); x.set_xlim(0, 6000); x.set_title(("disturbance " if en else "乱れ ") + nm[r], loc="left", fontsize=11.5); x.grid(color="#e8e8e8", lw=.7); x.tick_params(labelsize=9, colors="#666666"); [x.spines[z].set_visible(False) for z in ("top", "right")]
    ax[0, 0].legend(frameon=False, fontsize=10); [x.set_xlabel("step" if en else "歩") for x in ax[1]]; [x.set_ylabel("size of the change of form / size of the pair" if en else "形の変化の大きさ ÷ 粒の大きさ", fontsize=9.5) for x in ax[:, 0]]
    fig.suptitle("One pair: the run, second and third order (no fitted number; lines: mean of 51 steps)" if en else "粒 1 つ：走行と、2 次・3 次の式（合わせた数は無い。線は前後 25 歩の平均）", x=.01, ha="left", fontsize=13); fig.tight_layout(); fig.savefig(H / f"figures/figure_12_one_pair_third_order_multiprecision_20261224{'_en' if en else ''}.png", dpi=150); plt.close(fig)
