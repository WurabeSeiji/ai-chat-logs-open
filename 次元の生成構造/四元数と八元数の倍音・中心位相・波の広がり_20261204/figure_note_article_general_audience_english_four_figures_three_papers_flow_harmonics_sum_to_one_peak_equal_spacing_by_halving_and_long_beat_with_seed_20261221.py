#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""The four figures of the note article (general audience, English). 2026-12-21

English version of figure_note_article_general_audience_japanese_four_figures_..._20261220.py.
The computations are the same; only the text in the figures is in English.

Fig. 1: flow of the three papers of 12/16, 12/17 and 12/20 (explanatory figure).
Fig. 2: from the phases of the 64 ordered pairs (including each entry with itself) of array 1 (2x2x2, +-1),
        read as the complex numbers T_a + i T_b, count the weights of the harmonics 0..7 as integers and draw
        the weighted sum of cosines. Direct reading (odd orders) and dual reading by sum and difference (even orders).
        Same computation as Sections 3.1-3.3 of the paper, recounted inside this program.
Fig. 3: explanatory figure: repeatedly splitting one turn into two indistinguishable parts puts the central phases
        at equal spacing (Section 5.2 of the paper, eq. (13)).
Fig. 4: long runs of N = 8 with a seed: displacement of cell (2,3,4) at even steps (the .tsv of the readout of 12/19,
        equal seeds 1/16, 1/32, 1/64). Each line is drawn up to 1.12 times the step T where it returns to 0.
        Without seed it is 0. No division or normalization. No random numbers.
Output: results/<this file name>_fig1.png ... _fig4.png and .txt (run record)
"""
import csv, hashlib, math, pathlib, time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Wedge

plt.rcParams["font.family"] = "DejaVu Sans"
BLUE, RED, GREEN, ORANGE, SKY, GREY = "#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9", "#666666"
INK, INK2, EDGE = "#191919", "#666666", "#c8c8c8"
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
SRC = HERE / "results" / "readout_n8_packed_8x8x8_long_run_to_40000_three_neighbours_times_1_plus_eps_displacement_at_even_and_next_step_every_20_steps_static_swing_moving_parts_along_i_j_k_and_their_turning_points_20261219.tsv"
REC = []


def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)


def clean(ax):
    ax.tick_params(labelsize=13, colors=INK2, length=3)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(EDGE)


# ---------------------------------------------------------------- Fig. 1
def fig1():
    fig, ax = plt.subplots(figsize=(16, 9)); blank(ax); ax.set_xlim(0, 16); ax.set_ylim(0, 9)
    ax.text(0.4, 8.35, "Flow of the three papers", fontsize=30, color=INK, weight="bold")
    ax.text(0.4, 7.7, "Building a foothold for reading spacetime only from the relations among states, without a background spacetime", fontsize=17, color=INK2)
    boxes = [
        (0.4, "#fbeee4", RED, "December 16", "What happens if a seed\nis added at every step?",
         ["A small seed was added", "at every step.", "The collapse of the state", "stopped.", "", "But the octonion structure", "placed at the start was lost;", "the state entered a tiny", "2×2×2 space."]),
        (5.6, "#e8f1f8", BLUE, "December 17", "A starting point that does\nnot break without a seed",
         ["A 2×2×2 array of only", "+1 and −1, laid out in", "every block, did not break", "at all in 40,000 steps,", "without a seed.", "", "But it is too rigid:", "no distance or direction", "can be read."]),
        (10.8, "#e9f5ee", GREEN, "December 20 (this time)", "The rigid state holds the\nmaterial for a scale",
         ["Packing the same array into", "every cell, without a seed:", "· a harmonic structure", "· a reference wave (base wave)", "· an equally spaced scale", "can be read.", "", "With a seed, a long-period", "beat appears."]),
    ]
    for x, bg, col, date, head, lines in boxes:
        ax.add_patch(FancyBboxPatch((x, 0.5), 4.7, 6.6, boxstyle="round,pad=0.02,rounding_size=0.18", fc=bg, ec=col, lw=2.5))
        ax.text(x + 0.3, 6.55, date, fontsize=17, color=col, weight="bold")
        ax.text(x + 0.3, 5.45, head, fontsize=19, color=INK, weight="bold", linespacing=1.25)
        for n, s in enumerate(lines):
            ax.text(x + 0.3, 4.45 - 0.44 * n, s, fontsize=15.5, color=INK)
    for x in (5.12, 10.32):
        ax.add_patch(FancyArrowPatch((x, 3.8), (x + 0.46, 3.8), arrowstyle="-|>", mutation_scale=34, color=GREY, lw=3))
    fig.subplots_adjust(0, 0, 1, 1); fig.savefig(str(OUT) + "_fig1.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- Fig. 2
def fig2():
    sigma = [+1, +1, +1, -1, -1, -1, +1, -1]                     # array 1 (index 4x+2y+z)
    w = [0] * 8
    for a in range(8):
        for b in range(8):                                       # 64 ordered pairs (including each entry with itself)
            m = {(1, 1): 1, (-1, 1): 3, (-1, -1): 5, (1, -1): 7}[(sigma[a], sigma[b])]   # phase / 45 deg (direct reading)
            w[m] += 1; w[m - 1] += 1                              # the dual reading has order m - 1
    pts = [round(sum(w[k] * math.cos(math.radians(45 * k * j)) for k in range(8)), 9) for j in range(8)]
    REC.append(f"fig2: weights of harmonics 0..7 from the 64 ordered pairs of array 1 = {w}; linear sum on the 8 points = {pts}")
    xs = [x / 4 for x in range(-720, 721)]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(16, 9), gridspec_kw={"height_ratios": [1, 1.5]})
    cols = [GREY, SKY, BLUE, GREEN, ORANGE, RED, "#CC79A7", INK]
    for k in range(8):
        a1.plot(xs, [math.cos(math.radians(k * x)) for x in xs], color=cols[k], lw=1.8, alpha=0.9)
    a1.set_title("Eight waves (harmonics of order 0 to 7). All eight have the same weight, 16", fontsize=19, loc="left", color=INK, pad=10)
    a1.set_xlim(-180, 180); a1.set_xticks([]); a1.set_yticks([-1, 0, 1]); clean(a1)
    a2.plot(xs, [sum(w[k] * math.cos(math.radians(k * x)) for k in range(8)) for x in xs], color=BLUE, lw=3.2)
    a2.plot([45 * j if j <= 4 else 45 * j - 360 for j in range(8)], pts, "o", color=RED, ms=13, mec="white", mew=2, zorder=5)
    a2.axhline(0, color=EDGE, lw=1)
    a2.annotate("A peak stands only here (value 128)", (0, 128), (30, 112), fontsize=19, color=INK, arrowprops=dict(arrowstyle="-", color=GREY))
    a2.annotate("The other 7 points are exactly 0", (-90, 0), (-176, 52), fontsize=19, color=INK, arrowprops=dict(arrowstyle="-", color=GREY))
    a2.set_title("Adding the eight together, a peak stands at only one of the 8 points on the circle", fontsize=19, loc="left", color=INK, pad=10)
    a2.set_xlim(-180, 180); a2.set_xticks(range(-180, 181, 45)); a2.set_xlabel("Position on the circle (degrees)", fontsize=16, color=INK2); clean(a2)
    fig.suptitle("Inside an indistinguishable state, a harmonic structure gathers at one point", fontsize=25, color=INK, x=0.02, ha="left", weight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(str(OUT) + "_fig2.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- Fig. 3
def fig3():
    fig, axs = plt.subplots(1, 4, figsize=(16, 9))
    for ax, N in zip(axs, (1, 2, 4, 8)):
        blank(ax); ax.set_aspect("equal"); ax.set_xlim(-1.45, 1.45); ax.set_ylim(-1.9, 1.75)
        for n in range(N):
            ax.add_patch(Wedge((0, 0), 1.0, 90 - 360 * (n + 1) / N, 90 - 360 * n / N, width=0.24,
                               fc=("#cfe3f1" if n % 2 == 0 else "#f6d9c4") if N > 1 else "#dddddd", ec="white", lw=2.5))
            if N > 1:
                ph = 360 * (n + 0.5) / N; t = math.radians(90 - ph)
                ax.plot([0.88 * math.cos(t)], [0.88 * math.sin(t)], "o", color=RED, ms=11, mec="white", mew=1.8, zorder=5)
                if N <= 4:
                    ax.text(1.25 * math.cos(t), 1.25 * math.sin(t) + (0.27 if N == 2 else 0), f"{ph:g}°", fontsize=16, color=INK, ha="center", va="center")
        ax.text(0, 0, "1 turn" if N == 1 else f"{N} parts", fontsize=21, color=INK, ha="center", va="center", weight="bold")
        ax.text(0, -1.55, {1: "Read the whole as\none turn of phase", 2: "Split into two\nindistinguishable parts", 4: "Split each\ninto two again", 8: "The centers line up\nevery 45°"}[N],
                fontsize=16, color=INK, ha="center", va="center", linespacing=1.3)
    for ax in axs[:-1]:
        ax.annotate("", xy=(1.62, 0), xytext=(1.28, 0), xycoords="data", annotation_clip=False, arrowprops=dict(arrowstyle="-|>", color=GREY, lw=3, mutation_scale=28))
    fig.suptitle("Equal spacing because the parts cannot be told apart", fontsize=27, color=INK, x=0.02, ha="left", weight="bold")
    fig.text(0.02, 0.86, "If the two parts had different widths, that would be a mark telling them apart. There is no mark, so the widths are equal.\nThe red points are the central phases.",
             fontsize=16, color=INK2, va="top", linespacing=1.4)
    fig.subplots_adjust(0.01, 0.02, 0.99, 0.80, wspace=0.12); fig.savefig(str(OUT) + "_fig3.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- Fig. 4
def fig4():
    rows = list(csv.DictReader(open(SRC, encoding="utf-8"), delimiter="\t"))
    runs = [("equal_eps_1over16_on_i_j_k", "Seed strength 1/16", RED), ("equal_eps_1over32_on_i_j_k", "Seed strength 1/32", ORANGE), ("equal_eps_1over64_on_i_j_k", "Seed strength 1/64", GREEN)]
    fig, ax = plt.subplots(figsize=(16, 9))
    for name, label, col in runs:
        R = [r for r in rows if r["run"] == name]
        tau = [int(r["tau_even"]) for r in R]; ue = [float(r["u(2,3,4)_even"]) for r in R]
        turns = [k for k in range(1, len(tau) - 1) if (ue[k] - ue[k - 1]) * (ue[k + 1] - ue[k]) < 0]
        kp, kr = turns[0], turns[1]                               # peak and return to 0 (read as in the figure of 12/19)
        n = max(i for i, t in enumerate(tau) if t <= 1.12 * tau[kr])
        ax.plot(tau[:n + 1], [u * 1e5 for u in ue[:n + 1]], color=col, lw=3.2)
        ax.plot([tau[kp]], [ue[kp] * 1e5], "o", color=col, ms=12, mec="white", mew=2, zorder=5)
        ax.text(tau[kp] + 130, ue[kp] * 1e5 + 0.1, f"{label}\npeak at step {tau[kp]:,}, back to 0 at step {tau[kr]:,}", fontsize=15, color=INK, ha="left", va="bottom", linespacing=1.3)
        REC.append(f"fig4: {name}: peak tau {tau[kp]}, peak value {ue[kp]:.6e}, return tau {tau[kr]}, value at return {ue[kr]:.3e}")
    ax.axhline(0, color=BLUE, lw=3.2)
    ax.text(5200, -0.12, "No seed: 0 throughout", fontsize=18, color=BLUE, ha="left", va="top")
    ax.set_xlim(0, 8700); ax.set_ylim(-0.7, 3.5); clean(ax)
    ax.set_xlabel("Number of times the calculation is repeated", fontsize=17, color=INK2); ax.set_ylabel("Displacement from the reference (in units of 1/100,000)", fontsize=16, color=INK2)
    fig.suptitle("A long-period beat appears only when a seed is added", fontsize=27, color=INK, x=0.02, ha="left", weight="bold")
    fig.text(0.02, 0.875, "Halving the seed halves the peak height and doubles the period (8×8×8, displacement of cell (2,3,4), values at even steps)", fontsize=16, color=INK2)
    fig.tight_layout(rect=(0, 0, 1, 0.86)); fig.savefig(str(OUT) + "_fig4.png", dpi=110); plt.close(fig)


if __name__ == "__main__":
    t0 = time.time()
    fig1(); fig2(); fig3(); fig4()
    sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
    REC += ["", "program sha256: " + sha(__file__), f"source sha256: {sha(SRC)}  {SRC.name}", time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(REC) + "\n", encoding="utf-8")
    print("\n".join(REC))
