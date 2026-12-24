#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""多倍長の読出し・2 次の式・距離の結果を表と図にまとめる。計算済みの結果を読むだけで、新しい計算はしない。2026-12-24
入力: runs/exact_one_pair_20261224/ の read_*, second_order_*, distance_*, inputs_*
ずれの測り方: 走行の c_n と 2 次の式の c_n の差（向きも含めた差。大きさだけの差ではない）を、同じ歩の走行の大きさで割る。平均はしない。
出力: runs/exact_one_pair_20261224/tables.txt、figures/figure_10_one_pair_second_order_multiprecision_20261224.png、figures/figure_11_one_pair_2p10_distance_to_the_nearest_one_pair_state_20261224.png（英語はどちらも _en）
"""
import json, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/exact_one_pair_20261224"; RUNS = ["2p14", "2p12", "2p11", "2p10"]; S = {r: 2. ** -int(r[2:]) for r in RUNS}; TXT = []
tab = lambda d: np.genfromtxt(OUT / d / "steps.tsv", skip_header=1, delimiter="\t"); js = lambda d: json.loads((OUT / d / "summary.json").read_text()); sec = {r: tab(f"second_order_{r}_phases_{r}_B256") for r in RUNS}


def say(s): TXT.append(s); print(s)


say("A readings (exact_2)")
for r in RUNS:
    for B in (256, 384):
        s = js(f"read_{r}_B{B}"); say(f"  {r} B={B}: {s['steps_read']} steps read, {s['stop']}; all terms against the state, largest difference {s['all_terms_against_the_state_largest_difference']:.1e}; F_red(E_red c) against c {s['F_red_of_E_red_c_against_c_largest_difference']:.1e}; most iterations {s['most_iterations']}")
    same = (OUT / f"second_order_{r}_phases_{r}_B256/steps.tsv").read_bytes() == (OUT / f"second_order_{r}_phases_{r}_B384/steps.tsv").read_bytes(); say(f"  {r}: tables of the second-order equation with 256 and 384 bits the same to the last printed digit: {same}")
say("B second-order equation against the run, largest difference / run at single steps, for step x strength up to 0.1 / 0.3 / 0.5 / 1 / 1.4 / 2 / 2.9 / 5.9")
for r in RUNS:
    q = sec[r]; say(f"  {r}: " + "  ".join("-" if x > q[-1, 0] * S[r] and x > .1 and y >= q[-1, 0] * S[r] else f"{100 * (q[:, 3] / q[:, 1])[q[:, 0] * S[r] <= x].max():.3g}%" for x, y in zip((.1, .3, .5, 1, 1.4, 2, 2.9, 5.9), (0, .1, .3, .5, 1, 1.4, 2, 2.9))) + f"; last step {int(q[-1, 0])}; {js(f'second_order_{r}_phases_{r}_B256')['stop']}")
say("C one step of the second-order equation from the values of the run: what is dropped / run^3, median over the steps; and the ratio between strengths at the same step (third order: 64 for a factor 4)")
for r in RUNS: q = sec[r][1:]; k = q[:, 1] < .05; say(f"  {r}: {np.median((q[:, 5] / q[:, 1] ** 3)[k]):.3f}")
for a, b in (("2p12", "2p14"), ("2p10", "2p12")): say(f"  {a} / {b}: " + "  ".join(f"step {n}: {sec[a][n, 5] / sec[b][n, 5]:.2f}" for n in (1, 2, 3)))
say("D phases of another run in the second-order equation")
for r in ("2p12", "2p10"):
    for o in RUNS:
        if o != r: s = js(f"second_order_{r}_phases_{o}_B256"); say(f"  {r} with the phases of {o}: {s['stop']} (step {s['steps']})")
say("E which input moves the step of divergence, 2p10")
for d in sorted(OUT.glob("inputs_2p10_*")):
    s = js(d.name); q = tab(d.name); say(f"  phases {s['phases']}, x0 {s['x0']}, directions {s['directions']}: {s['stop']}; passes 1 at step {int(q[q[:, 1] > 1][0, 0]) if (q[:, 1] > 1).any() else '-'}; largest part of the directions along changes of basis {s['largest_part_along_changes_of_basis_in_the_directions']:.3f}")
say("F distance to the nearest one-pair state, 2p10")
a, b = tab("distance_2p10_B192_5500_5640"), tab("distance_2p10_B256_5600_5635"); da = {int(q[0]): q[1] for q in a}; say(f"  192 bits from step 5500 against 256 bits from step 5600: largest difference {max(abs(da[int(q[0])] - q[1]) / q[1] for q in b):.1e} (relative) over {len(b)} steps"); k = np.isfinite(a[:, 2]); say(f"  against the rest read in exact_2, steps {int(a[k][0, 0])} to {int(a[k][-1, 0])}: largest difference {100 * abs(a[k][:, 1] / a[k][:, 2] - 1).max():.2f}%")
bad = js("distance_2p10_B192_5500_5640")["not_reached"]; say(f"  steps where the slope did not reach zero (the value is only an upper bound): {bad}"); say("  " + "  ".join(f"{int(q[0])}: {q[1]:.4g}" for q in a if q[0] >= 5620)); g = a[1:, 1] / a[:-1, 1]; say("  growth per step: " + "  ".join(f"{int(n)}: {v:.3f}" for n, v in zip(a[1:, 0], g) if n in (5510, 5550, 5600, 5620, 5625, 5630, 5633, 5635)))
say("  fall of 1/distance per step (constant if the growth is proportional to the square of the distance): " + "  ".join(f"{m}-{n}: {(1 / da[m] - 1 / da[n]) / (n - m):.3f}" for m, n in ((5500, 5520), (5520, 5540), (5540, 5560), (5560, 5580), (5580, 5600), (5600, 5610), (5610, 5620), (5620, 5625), (5625, 5630), (5630, 5635))))
(OUT / "tables.txt").write_text("\n".join(TXT) + "\n")
plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False; nm = {"2p14": "2⁻¹⁴", "2p12": "2⁻¹²", "2p11": "2⁻¹¹", "2p10": "2⁻¹⁰"}; INK, BLUE = "#191919", "#2a78d6"


def dress(a, t): a.set_title(t, loc="left", fontsize=11.5); a.grid(color="#e8e8e8", lw=.7); a.tick_params(labelsize=9, colors="#666666"); [a.spines[x].set_visible(False) for x in ("top", "right")]


mean = lambda y, w=25: np.array([y[max(0, n - w):n + w + 1].mean() for n in range(len(y))])
for en in (False, True):
    fig, ax = plt.subplots(2, 2, figsize=(13, 8), sharex=True)
    for x, r in zip(ax.flat, RUNS):
        q = sec[r]; rr = tab(f"read_{r}_B256"); x.plot(rr[:, 0], mean(rr[:, 4]), color=INK, lw=3, alpha=.4, label="run" if en else "走行"); ok = q[:, 2] < 1; x.plot(q[ok, 0], mean(q[ok, 2]), color=BLUE, lw=1.4, label="second-order equation" if en else "2 次の式"); x.set_yscale("log"); x.set_xlim(0, 6000); dress(x, ("disturbance " if en else "乱れ ") + nm[r])
        if r == "2p10": x.set_ylim(4e-3, 1); x.annotate("equation diverges\n(step 3,360)" if en else "式が発散\n（3,360 歩）", (3360, .19), xytext=(3420, .22), fontsize=9.5, color="#444444"); x.annotate("run loses the form" if en else "走行が形を失う", (5627, .06), xytext=(4950, .085), fontsize=9.5, color="#444444")
    ax[0, 0].legend(frameon=False, fontsize=10); [x.set_xlabel("step" if en else "歩") for x in ax[1]]; [x.set_ylabel("size of the change of form / size of the pair" if en else "形の変化の大きさ ÷ 粒の大きさ", fontsize=9.5) for x in ax[:, 0]]
    fig.suptitle("One pair: the run and the second-order equation (no fitted number; both lines: mean of 51 steps)" if en else "粒 1 つ：走行と 2 次の式（合わせた数は無い。線はどちらも前後 25 歩の平均）", x=.01, ha="left", fontsize=13); fig.tight_layout(); fig.savefig(H / f"figures/figure_10_one_pair_second_order_multiprecision_20261224{'_en' if en else ''}.png", dpi=150); plt.close(fig)
    fig, x = plt.subplots(figsize=(9.5, 5.2)); ok = np.array([int(n) not in bad for n in a[:, 0]]); x.plot(a[ok, 0], a[ok, 1], color=BLUE, lw=2, marker="o", ms=3.5); x.plot(a[~ok, 0], a[~ok, 1], "o", mfc="white", mec=BLUE, ms=6); x.axvline(5627.5, color="#999999", lw=1, ls=":"); x.text(5626.5, .75, "earlier reading\nstopped here" if en else "前の読み方が\n止まった所", ha="right", va="top", fontsize=9.5, color="#444444"); x.set_ylim(0, 1); x.set_xlabel("step" if en else "歩"); x.set_ylabel("distance / size of the pair" if en else "距離 ÷ 粒の大きさ")
    if (~ok).any(): x.text(5641, .8, "open: upper bound" if en else "白丸：上限の値", ha="right", fontsize=9.5, color="#444444")
    dress(x, "Disturbance 2⁻¹⁰: distance from the state to the nearest one-pair state" if en else "乱れ 2⁻¹⁰：状態から、一番近い「粒 1 つの状態」までの距離"); fig.tight_layout(); fig.savefig(H / f"figures/figure_11_one_pair_2p10_distance_to_the_nearest_one_pair_state_20261224{'_en' if en else ''}.png", dpi=150); plt.close(fig)
