#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Make the English versions of the 5 figures of the thought-experiment paper (2026-12-28), PNG and SVG.

The layout, the formulas, the checks and the numbers are those of the Japanese program
  make_the_5_figures_of_the_thought_experiment_paper_from_formulas_and_the_data_tables_png_and_svg_ja_v1_20261228.py
which is imported (not changed): square_angle, sha256 and the two checks use the same code.
Only the text is English: it is read from data/*_en.tsv (written first by
write_the_english_data_tables_..._v1_20261228.py) or typed in here where the Japanese program types it in.
Because English text is longer, the font sizes and the heights of some boxes and rows differ from the
Japanese figures.  No engine, no state files, no random numbers.

Run:  python3 <this file>
Output: figures/*_en.png, figures/*_en.svg, logs/run_log_en.txt, sha256.tsv (rewritten for the whole folder)
"""
import csv
import datetime as dt
import importlib.util
import math
import os
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
JA_NAME = "make_the_5_figures_of_the_thought_experiment_paper_from_formulas_and_the_data_tables_png_and_svg_ja_v1_20261228.py"
spec = importlib.util.spec_from_file_location("ja_program", os.path.join(HERE, JA_NAME))
JA = importlib.util.module_from_spec(spec)
spec.loader.exec_module(JA)
sha256, square_angle = JA.sha256, JA.square_angle

DATA = os.path.join(HERE, "data")
FIG = os.path.join(HERE, "figures")
LOGS = os.path.join(HERE, "logs")
LOG_LINES = []


def log(s):
    print(s)
    LOG_LINES.append(s)


def read_tsv(name):
    path = os.path.join(DATA, name)
    with open(path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    log(f"read data/{name}: {len(rows)} rows, sha256 {sha256(path)}")
    return rows


def wrap(text, chars):
    return "\n".join(textwrap.fill(p, chars) for p in text.split("\n"))


def save(fig, stem):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(FIG, f"{stem}.{ext}"), dpi=150)
        log(f"   written figures/{stem}.{ext}")
    plt.close(fig)


def setup():
    plt.rcParams["font.family"] = ["DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["svg.fonttype"] = "path"
    plt.rcParams["mathtext.fontset"] = "dejavusans"


# ------------------------------------------------------------------ figure 1
def figure_1():
    log("figure 1: panel")
    rows = {r["box"]: r for r in read_tsv("figure_1_panel_text_en.tsv")}
    fig = plt.figure(figsize=(16, 7.6))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 76)
    ax.axis("off")
    ax.text(50, 73.2, "Figure 1  Motive, insight, hypotheses and direction of this paper "
            "(a hypothesis paper; neither a proof nor an experiment)", ha="center", va="center", fontsize=14)

    def box(key, x, y, w, h, face, edge, chars, title_color="black", ls="-"):
        r = rows[key]
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=0.6",
                                    facecolor=face, edgecolor=edge, linewidth=1.6, linestyle=ls))
        ax.text(x + 1.4, y + h - 2.6, r["title"], ha="left", va="center", fontsize=13.5,
                fontweight="bold", color=title_color)
        ax.text(x + 1.4, y + h - 5.4, wrap(r["body"], chars), ha="left", va="top", fontsize=11,
                linespacing=1.5)

    box("motive", 2, 49, 56, 21, "#f2f5fa", "#2c6fb0", 88)
    box("insight", 60, 49, 38, 21, "#fff1dc", "#d95f02", 58, title_color="#b34d00")
    w = 30.67
    for i, k in enumerate(("hyp1", "hyp2", "hyp3")):
        box(k, 2 + i * (w + 2), 24.5, w, 21, "#eef7ee", "#2e7d32", 47, title_color="#1b5e20")
    ax.text(2, 46.9, "[The author's hypotheses. They need verification]", fontsize=10.5, color="#1b5e20",
            va="center")
    box("review", 2, 2, 47, 19.5, "#f4f4f4", "#666666", 74, ls="--")
    box("direction", 51, 2, 47, 19.5, "#f3eefa", "#6a3d9a", 74, title_color="#4a2a7a")
    save(fig, "figure_1_panel_motive_insight_3_hypotheses_what_to_reconsider_and_direction_en")


# ------------------------------------------------------------------ figure 2
def figure_2():
    log("figure 2: timeline")
    periods = read_tsv("figure_2_periods_en.tsv")
    threads = read_tsv("figure_2_threads_en.tsv")
    events = read_tsv("figure_2_timeline_events_en.tsv")
    d = lambda s: dt.datetime.strptime(s, "%Y-%m-%d")
    fig, ax = plt.subplots(figsize=(16, 8.6))
    fig.subplots_adjust(left=0.30, right=0.985, top=0.84, bottom=0.07)
    n = len(threads)
    ypos = {t["thread"]: n - 1 - i for i, t in enumerate(threads)}
    colors = {"a": "#1f77b4", "b": "#2ca02c", "c": "#d95f02", "d": "#9467bd",
              "e": "#17a2b8", "f": "#8c564b", "g": "#e377c2", "h": "#444444"}
    for t in threads:
        ax.axhline(ypos[t["thread"]], color="#cccccc", linewidth=0.8, zorder=1)
    counts = {}
    for t in threads:
        k = t["thread"]
        evs = sorted((d(e["date"]) for e in events if e["thread"] == k))
        counts[k] = len(evs)
        level = 0
        prev = None
        for x in evs:
            if prev is not None and (x - prev).days <= 8:
                level = (level + 1) % 3
            else:
                level = 0
            prev = x
            mk = "s" if k == "h" else "o"
            ax.plot([x], [ypos[k]], mk, color=colors[k], markersize=8, zorder=3)
            ax.annotate(f"{x.month}/{x.day}", (x, ypos[k]), xytext=(0, 9 + 11 * level),
                        textcoords="offset points", ha="center", va="bottom", fontsize=8.5,
                        color=colors[k])
    log("   events by thread: " + ", ".join(f"{k}: {v}" for k, v in counts.items())
        + f"; total {sum(counts.values())}")
    ax.set_yticks([ypos[t["thread"]] for t in threads])
    ax.set_yticklabels([t["label"] for t in threads], fontsize=10.5)
    ax.set_ylim(-0.6, n - 1 + 0.75)
    ax.set_xlim(d("2026-04-01"), d("2027-01-08"))
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    ax.tick_params(axis="x", labelsize=11)
    for m in range(4, 13):
        ax.axvline(dt.datetime(2026, m, 1), color="#e3e3e3", linewidth=0.8, zorder=0)
    band_y0, band_h = 1.015, 0.10
    shades = ["#e8eef7", "#f4f4f4"]
    for i, p in enumerate(periods):
        x0, x1 = mdates.date2num(d(p["start"])), mdates.date2num(d(p["end"])) + 1
        tr = ax.get_xaxis_transform()
        ax.add_patch(Rectangle((x0, band_y0), x1 - x0, band_h, transform=tr, clip_on=False,
                               facecolor=shades[i % 2], edgecolor="#888888", linewidth=0.8))
        ax.text((x0 + x1) / 2, band_y0 + band_h / 2, wrap(p["label"], 17), transform=tr, ha="center",
                va="center", fontsize=7.6, clip_on=False, linespacing=1.3)
    fig.suptitle("Figure 2  April to December 2026. Dates of the note articles on 7 threads of the same subject "
                 "(circles).\nSquares are corrections and restarts. Dates are written month/day",
                 fontsize=13, y=0.985)
    save(fig, "figure_2_timeline_april_to_december_2026_7_threads_of_the_same_subject_and_corrections_en")


# ------------------------------------------------------------------ figure 3
def figure_3():
    log("figure 3: the same triple")
    table = read_tsv("figure_3_triple_table_en.tsv")
    zs = [(2, 1), (1, 2), (2, -2)]
    sq = [(a * a - b * b, 2 * a * b) for a, b in zs]
    s_re = sum(x for x, _ in sq)
    s_im = sum(y for _, y in sq)
    s_abs = sum(a * a + b * b for a, b in zs)
    log(f"   check: z = {zs}; z^2 = {sq}; sum of real parts {s_re}, sum of cross terms {s_im}, "
        f"sum of a^2 + b^2 {s_abs}")
    if not (s_re == 0 and s_im == 0 and s_abs == 18):
        log("   CHECK FAILED: the example of panel (c) does not close. Nothing drawn.")
        sys.exit(1)
    a0, b0 = 2, 1
    x0, y0, r0 = a0 * a0 - b0 * b0, 2 * a0 * b0, a0 * a0 + b0 * b0
    assert (x0, y0, r0) == (3, 4, 5) and x0 * x0 + y0 * y0 == r0 * r0

    fig = plt.figure(figsize=(16, 11))
    fig.suptitle(r"Figure 3  The same triple  $(a^2-b^2,\ 2ab,\ a^2+b^2)$  appears in separate systems.  "
                 r"$(a^2-b^2)^2+(2ab)^2=(a^2+b^2)^2$", fontsize=14, y=0.975)
    gs = fig.add_gridspec(2, 3, left=0.05, right=0.97, top=0.90, bottom=0.05, hspace=0.30, wspace=0.25,
                          height_ratios=[1.0, 0.72])
    ax = fig.add_subplot(gs[0, 0])
    ax.set_title("(a) Plane of the state (a, b). The law is linear", fontsize=11.5)
    ax.axhline(0, color="#999999", linewidth=0.8)
    ax.axvline(0, color="#999999", linewidth=0.8)
    th = [i * math.pi / 180 for i in range(361)]
    rr = math.sqrt(5)
    ax.plot([rr * math.cos(t) for t in th], [rr * math.sin(t) for t in th], color="#bbbbbb", linewidth=1)
    ax.plot([0, a0], [0, b0], color="#1f77b4", linewidth=2)
    ax.plot([a0], [b0], "o", color="#1f77b4", markersize=9)
    ax.annotate("(a, b) = (2, 1)", (a0, b0), xytext=(-6, 12), textcoords="offset points", fontsize=11, ha="right")
    ang = math.degrees(math.atan2(b0, a0))
    ax.text(0.9, 0.12, f"angle {ang:.2f}°", fontsize=10, color="#1f77b4")
    ax.set_xlim(-3, 3); ax.set_ylim(-3, 3); ax.set_aspect("equal")
    ax.set_xlabel("a"); ax.set_ylabel("b"); ax.grid(True, linewidth=0.3)
    ax = fig.add_subplot(gs[0, 1])
    ax.set_title(r"(b) Plane of the readout. $x=a^2-b^2,\ y=2ab,\ r=a^2+b^2$", fontsize=11.5)
    ax.axhline(0, color="#999999", linewidth=0.8)
    ax.axvline(0, color="#999999", linewidth=0.8)
    ax.plot([r0 * math.cos(t) for t in th], [r0 * math.sin(t) for t in th], color="#bbbbbb", linewidth=1)
    ax.add_patch(Polygon([(0, 0), (x0, 0), (x0, y0)], closed=True, facecolor="#fff1dc",
                         edgecolor="#d95f02", linewidth=2))
    ax.plot([x0], [y0], "o", color="#d95f02", markersize=9)
    ax.text(x0 / 2, -0.55, r"$a^2-b^2=3$", ha="center", fontsize=11)
    ax.text(x0 + 0.2, y0 / 2, r"$2ab=4$" + "\n(cross term)", ha="left", va="center", fontsize=11)
    ax.text(x0 / 2 - 0.55, y0 / 2 + 0.45, r"$a^2+b^2=5$", ha="center", va="center", fontsize=11, rotation=53.13,
            rotation_mode="anchor")
    ax.text(-5.6, -5.4, f"angle {2 * ang:.2f}° (twice the angle of the state)", fontsize=10, color="#d95f02")
    ax.set_xlim(-6, 6); ax.set_ylim(-6, 6); ax.set_aspect("equal")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.grid(True, linewidth=0.3)
    ax = fig.add_subplot(gs[0, 2])
    ax.set_title(r"(c) Example of $\Sigma z_n^2=0$ (exact, integers)." + "\n" + r"Joining the $z_n^2$ closes the path",
                 fontsize=11.5)
    ax.axhline(0, color="#999999", linewidth=0.8)
    ax.axvline(0, color="#999999", linewidth=0.8)
    px, py = 0, 0
    cols = ["#1f77b4", "#2ca02c", "#9467bd"]
    names = ["(2+i)^2=3+4i", "(1+2i)^2=-3+4i", "(2-2i)^2=-8i"]
    offs = [(10, -6), (12, 8), (-10, 0)]
    has = ["left", "left", "right"]
    for (dx, dy), c, nm, of, ha in zip(sq, cols, names, offs, has):
        ax.annotate("", xy=(px + dx, py + dy), xytext=(px, py),
                    arrowprops=dict(arrowstyle="-|>", color=c, linewidth=2.2, shrinkA=0, shrinkB=0))
        ax.annotate(f"${nm}$", (px + dx / 2, py + dy / 2), xytext=of, textcoords="offset points",
                    fontsize=11, color=c, ha=ha, va="center")
        px, py = px + dx, py + dy
    ax.text(-7.1, -1.2, r"$\Sigma(a^2-b^2)=3-3+0=0$" + "\n"
            + r"$\Sigma\,2ab=4+4-8=0$" + " (the cross terms sum to zero)\n"
            + r"$\Sigma(a^2+b^2)=5+5+8=18$" + " (remains)", fontsize=10.5, va="top", linespacing=1.7)
    ax.set_xlim(-7.5, 7.5); ax.set_ylim(-5, 9.5); ax.set_aspect("equal")
    ax.set_xlabel("real part"); ax.set_ylabel("imaginary part"); ax.grid(True, linewidth=0.3)
    ax = fig.add_subplot(gs[1, :])
    ax.axis("off")
    ax.set_title("(d) The correspondence in 5 papers (2026). The reading of the cross term 2ab is the grammar of charge "
                 "on Aug 2 and mass on Oct 15; it is not decided (both are listed)", fontsize=11)
    head = ["Date", "Paper", r"$a^2-b^2$", r"$2ab$ (cross term)", r"$a^2+b^2$"]
    cells = [[r["date"], r["paper"], r["a2_minus_b2"], r["two_ab"], r["a2_plus_b2"]] for r in table]
    tb = ax.table(cellText=cells, colLabels=head, loc="center", cellLoc="center",
                  colWidths=[0.07, 0.19, 0.25, 0.23, 0.26])
    tb.auto_set_font_size(False)
    tb.set_fontsize(10.5)
    tb.scale(1, 2.05)
    for (r, c), cell in tb.get_celld().items():
        cell.set_linewidth(0.6)
        if r == 0:
            cell.set_facecolor("#e8eef7")
        elif c == 3:
            cell.set_facecolor("#fff1dc")
    save(fig, "figure_3_the_same_triple_state_plane_readout_plane_sum_of_squares_zero_and_table_of_5_papers_en")


# ------------------------------------------------------------------ figure 4
def figure_4():
    log("figure 4: second order")
    checks = [(3.0, 91.62), (1.0, 107.36)]
    for R, want in checks:
        got = math.degrees(square_angle(1.0 / R))
        ok = abs(got - want) < 0.005
        log(f"   check: geodesic square with side 1, R = {R:g}: vertex angle {got:.6f} deg; "
            f"paper 0 figure C prints {want}; same to 2 decimals: {ok}")
        if not ok:
            log("   CHECK FAILED. Nothing drawn.")
            sys.exit(1)
    n = 200
    xs = [10 ** (-3 + 3.0 * i / (n - 1)) for i in range(n)]
    y_cosh = [math.cosh(x) - 1 for x in xs]
    y_sq = [square_angle(x) - math.pi / 2 for x in xs]
    for x in (0.001, 0.01, 0.1, 1.0):
        log(f"   x = {x:g}: cosh(x) - 1 = {math.cosh(x) - 1:.6e} (x^2/2 = {x * x / 2:.6e}); "
            f"angle - pi/2 = {square_angle(x) - math.pi / 2:.6e} rad (x^2/4 = {x * x / 4:.6e})")
    fig, ax = plt.subplots(figsize=(11, 7.6))
    fig.subplots_adjust(left=0.10, right=0.97, top=0.86, bottom=0.11)
    ax.loglog(xs, y_cosh, color="#d95f02", linewidth=2.4,
              label=r"What normalization drops: $\cosh\varphi-1$  (horizontal axis: $\varphi$, "
                    "the logarithm of the ratio of magnitudes)")
    ax.loglog(xs, y_sq, color="#1f77b4", linewidth=2.4,
              label=r"Shift of the vertex angle of the geodesic square: $\theta-\pi/2$ (radian)"
                    "\n" r"(horizontal axis: $s/R$, side length ÷ radius of curvature)")
    ax.loglog(xs, [x * x / 2 for x in xs], color="#d95f02", linewidth=0.9, linestyle=":",
              label=r"$\varphi^2/2$")
    ax.loglog(xs, [x * x / 4 for x in xs], color="#1f77b4", linewidth=0.9, linestyle=":",
              label=r"$(s/R)^2/4$")
    ax.loglog(xs, xs, color="#888888", linewidth=1.0, linestyle="--", label="Guide: first order (slope 1)")
    for R, want in checks:
        x = 1.0 / R
        ax.plot([x], [square_angle(x) - math.pi / 2], "o", color="#1f77b4", markersize=8, zorder=5)
        off, ha = ((-30, -78), "left") if R > 1 else ((-10, -74), "right")
        ax.annotate(f"Figure C of Paper 0\nR = {R:g}, {want}°", (x, square_angle(x) - math.pi / 2),
                    xytext=off, textcoords="offset points", ha=ha, va="center", fontsize=10,
                    color="#1f77b4", arrowprops=dict(arrowstyle="-", color="#1f77b4", linewidth=0.7))
    ax.set_xlabel(r"Small quantity ($\varphi$ or $s/R$)", fontsize=12)
    ax.set_ylabel("Deviation from the first-order readout", fontsize=12)
    ax.set_xlim(1e-3, 1.0)
    ax.set_ylim(1e-7, 2.0)
    ax.grid(True, which="both", linewidth=0.3)
    ax.legend(fontsize=9.6, loc="upper left", framealpha=1.0)
    ax.text(0.985, 0.04, "The side length of the geodesic square itself is not distorted\n"
            "(deviation 0; it cannot be drawn on a logarithmic axis).\n"
            "Neither deviation has a first-order term; both begin at second order (area).",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10,
            bbox=dict(facecolor="white", edgecolor="#888888", linewidth=0.6))
    fig.suptitle("Figure 4  What the sum, the conjugate and the normalization drop begins at second order.\n"
                 "Two separate systems (readout of complex numbers, Oct 23; geodesic square on the sphere, Jun 21): "
                 "the same slope 2", fontsize=12.5, y=0.965)
    save(fig, "figure_4_what_is_dropped_begins_at_second_order_cosh_minus_1_and_angle_of_the_geodesic_square_en")


# ------------------------------------------------------------------ figure 5
def figure_5():
    log("figure 5: the 17 goals")
    goals = read_tsv("figure_5_goals_en.tsv")
    assert [int(g["goal"]) for g in goals] == list(range(1, 18))
    color = {"Derived": "#cfe8cf", "Constructed": "#d6e6f7", "Reading": "#fdebc8", "Hypothesis": "#ead9f5",
             "Not yet": "#ececec"}
    cnt = {}
    for g in goals:
        cnt[g["class_1"]] = cnt.get(g["class_1"], 0) + 1
    log("   goals by first class: " + ", ".join(f"{k}: {v}" for k, v in cnt.items()))
    fig = plt.figure(figsize=(16, 12.5))
    ax = fig.add_axes([0.02, 0.07, 0.96, 0.86])
    ax.set_xlim(0, 100)
    nrow = 17
    ax.set_ylim(-1.9, nrow + 1.2)
    ax.axis("off")
    cols = [(0, 20, "Research goal"), (20, 21, "Class"), (41, 23, "Where the basis is (dates in 2026)"),
            (64, 25, "What remains open"), (89, 11, "The author's view")]
    for x, w, name in cols:
        ax.add_patch(Rectangle((x, nrow), w, 1, facecolor="#e8eef7", edgecolor="#666666", linewidth=0.8))
        ax.text(x + w / 2, nrow + 0.5, name, ha="center", va="center", fontsize=11, fontweight="bold")
    for i, g in enumerate(goals):
        y = nrow - 1 - i
        texts = [f'{g["goal"]}  {g["name"]}', g["class_text"], g["basis"], g["open"]]
        widths = [29, 31, 34, 37]
        for (x, w, _), t, cw in zip(cols[:4], texts, widths):
            face = color[g["class_1"]] if x == 20 else "white"
            ax.add_patch(Rectangle((x, y), w, 1, facecolor=face, edgecolor="#999999", linewidth=0.6))
            ax.text(x + 0.6, y + 0.5, wrap(t, cw), ha="left", va="center", fontsize=9.2, linespacing=1.2)
    for lo, hi, txt, face in ((1, 9, "1–9\nin effect\nreached", "#f3f8f3"),
                              (10, 12, "10–12\ndirection\nin sight", "#f6f1fb"),
                              (13, 17, "13–17\nnot\nin sight", "#f4f4f4")):
        y1, y0 = nrow - (lo - 1), nrow - hi
        ax.add_patch(Rectangle((89, y0), 11, y1 - y0, facecolor=face, edgecolor="#666666", linewidth=0.8))
        ax.text(94.5, (y0 + y1) / 2, txt, ha="center", va="center", fontsize=11, linespacing=1.5)
    lx = 0
    for k, lab in (("Derived", "Derived: the formula holds once the premises are set"),
                   ("Constructed", "Constructed: an example was made numerically or as a model"),
                   ("Reading", "Reading: a physical name was given to a formula that holds"),
                   ("Hypothesis", "Hypothesis: the paper itself labels it a hypothesis"),
                   ("Not yet", "Not yet: no value and no mechanism")):
        ax.add_patch(Rectangle((lx, -1.25), 1.6, 0.5, facecolor=color[k], edgecolor="#666666",
                               linewidth=0.6, clip_on=False))
        ax.text(lx + 2.0, -1.0, wrap(lab, 31), ha="left", va="center", fontsize=8.8, linespacing=1.2)
        lx += 20.3
    fig.suptitle('Figure 5  Class of the 17 research goals and where the basis is. '
                 '"Derived" says nothing about whether the premises themselves are right',
                 fontsize=13, y=0.965)
    save(fig, "figure_5_the_17_research_goals_class_and_where_the_basis_is_with_the_authors_own_view_en")


def main():
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(LOGS, exist_ok=True)
    t0 = dt.datetime.now()
    log(f"started {t0:%Y-%m-%d %H:%M:%S}; program sha256 {sha256(os.path.abspath(__file__))}")
    log(f"python {sys.version.split()[0]}, matplotlib {matplotlib.__version__}")
    setup()
    figure_1()
    figure_2()
    figure_3()
    figure_4()
    figure_5()
    log(f"finished {dt.datetime.now():%Y-%m-%d %H:%M:%S}: ok")
    with open(os.path.join(LOGS, "run_log_en.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(LOG_LINES) + "\n")
    rows = []
    for root, _, files in os.walk(HERE):
        if "__pycache__" in root:
            continue
        for name in sorted(files):
            if name in ("sha256.tsv", ".DS_Store"):
                continue
            p = os.path.join(root, name)
            rows.append((os.path.relpath(p, HERE), os.path.getsize(p), sha256(p)))
    rows.sort()
    with open(os.path.join(HERE, "sha256.tsv"), "w", encoding="utf-8") as f:
        f.write("path\tbytes\tsha256\n")
        for r in rows:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\n")
    print("written sha256.tsv", len(rows), "files")


if __name__ == "__main__":
    main()
