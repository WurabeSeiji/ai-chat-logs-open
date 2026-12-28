#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Make the 5 new figures of the thought-experiment paper (2026-12-28), Japanese, PNG and SVG.

  figure 1  panel: motive, insight, 3 hypotheses, what to reconsider, direction        (text only)
  figure 2  timeline April to December 2026: 7 threads of the same subject + corrections
  figure 3  the same triple (a^2 - b^2, 2ab, a^2 + b^2) in separate systems
  figure 4  what the sum, the conjugate and the normalization drop begins at second order
  figure 5  the 17 research goals: class and where the basis is

Inputs: data/*.tsv of this folder (written first by write_the_data_tables_..._v1_20261228.py)
        and two formulas (figure 4), one exact integer example (figure 3).
No engine, no state files, no random numbers.

Checks made before drawing (the program stops if one fails):
  figure 3: z = 2+i, 1+2i, 2-2i  ->  sum of z^2 is 0 (integers), sum of |z|^2 is 18
  figure 4: vertex angle of the geodesic square with side 1: R = 3 -> 91.62 deg, R = 1 -> 107.36 deg
            (the two values printed in figure C of paper 0 of 2026-06-21)

Run:  python3 <this file>
Output: figures/*.png, figures/*.svg, logs/run_log.txt, sha256.tsv
"""
import csv
import datetime as dt
import hashlib
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIG = os.path.join(HERE, "figures")
LOGS = os.path.join(HERE, "logs")
LOG_LINES = []


def log(s):
    print(s)
    LOG_LINES.append(s)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(name):
    path = os.path.join(DATA, name)
    with open(path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    log(f"read data/{name}: {len(rows)} rows, sha256 {sha256(path)}")
    return rows


def char_width(c):
    """Width of one character in units of a full-width character."""
    return 0.55 if ord(c) < 0x2000 else 1.0


def wrap(text, width):
    """Wrap Japanese text to `width` full-width characters.
    A run of half-width characters without a space is kept together.
    A line does not begin with a closing mark."""
    no_head = "、。）」・"
    out = []
    for para in text.split("\n"):
        tokens = []
        run = ""
        for c in para:
            if ord(c) < 0x2000 and c != " ":
                run += c
            else:
                if run:
                    tokens.append(run)
                    run = ""
                tokens.append(c)
        if run:
            tokens.append(run)
        line, w = "", 0.0
        for t in tokens:
            tw = sum(char_width(c) for c in t)
            if w + tw > width and line and t not in no_head:
                out.append(line.rstrip())
                line, w = "", 0.0
                if t == " ":
                    continue
            line += t
            w += tw
        out.append(line.rstrip())
    return "\n".join(out)


def save(fig, stem):
    for ext in ("png", "svg"):
        path = os.path.join(FIG, f"{stem}.{ext}")
        fig.savefig(path, dpi=150)
        log(f"   written figures/{stem}.{ext}")
    plt.close(fig)


def setup():
    plt.rcParams["font.family"] = ["Hiragino Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["svg.fonttype"] = "path"
    plt.rcParams["mathtext.fontset"] = "dejavusans"


# ------------------------------------------------------------------ figure 1
def figure_1():
    log("figure 1: panel")
    rows = {r["box"]: r for r in read_tsv("figure_1_panel_text_ja.tsv")}
    fig = plt.figure(figsize=(16, 6.6))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 66)
    ax.axis("off")
    ax.text(50, 63.2, "図 1　本稿の動機・気づき・仮説・今後の方針（仮説・検討論文。証明の論文でも実験の論文でもない）",
            ha="center", va="center", fontsize=15)

    def box(key, x, y, w, h, face, edge, chars, title_color="black", ls="-"):
        r = rows[key]
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=0.6",
                                    facecolor=face, edgecolor=edge, linewidth=1.6, linestyle=ls))
        ax.text(x + 1.4, y + h - 2.6, r["title"], ha="left", va="center", fontsize=14,
                fontweight="bold", color=title_color)
        ax.text(x + 1.4, y + h - 5.6, wrap(r["body"], chars), ha="left", va="top", fontsize=12.2,
                linespacing=1.55)

    # top row: motive (wide), insight
    box("motive", 2, 42, 56, 18, "#f2f5fa", "#2c6fb0", 50)
    box("insight", 60, 42, 38, 18, "#fff1dc", "#d95f02", 33, title_color="#b34d00")
    # middle row: 3 hypotheses
    w = 30.67
    for i, k in enumerate(("hyp1", "hyp2", "hyp3")):
        box(k, 2 + i * (w + 2), 20.5, w, 18, "#eef7ee", "#2e7d32", 27, title_color="#1b5e20")
    ax.text(2, 39.9, "【著者の仮説。検証が必要である】", fontsize=10.5, color="#1b5e20", va="center")
    # bottom row
    box("review", 2, 2, 47, 15.5, "#f4f4f4", "#666666", 42, ls="--")
    box("direction", 51, 2, 47, 15.5, "#f3eefa", "#6a3d9a", 42, title_color="#4a2a7a")
    save(fig, "figure_1_panel_motive_insight_3_hypotheses_what_to_reconsider_and_direction_ja")


# ------------------------------------------------------------------ figure 2
def figure_2():
    log("figure 2: timeline")
    periods = read_tsv("figure_2_periods.tsv")
    threads = read_tsv("figure_2_threads.tsv")
    events = read_tsv("figure_2_timeline_events.tsv")
    d = lambda s: dt.datetime.strptime(s, "%Y-%m-%d")
    fig, ax = plt.subplots(figsize=(16, 8.6))
    fig.subplots_adjust(left=0.30, right=0.985, top=0.84, bottom=0.07)
    n = len(threads)
    ypos = {t["thread"]: n - 1 - i for i, t in enumerate(threads)}
    colors = {"a": "#1f77b4", "b": "#2ca02c", "c": "#d95f02", "d": "#9467bd",
              "e": "#17a2b8", "f": "#8c564b", "g": "#e377c2", "h": "#444444"}
    for t in threads:
        y = ypos[t["thread"]]
        ax.axhline(y, color="#cccccc", linewidth=0.8, zorder=1)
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
    ax.set_yticklabels([t["label"] for t in threads], fontsize=11)
    ax.set_ylim(-0.6, n - 1 + 0.75)
    ax.set_xlim(d("2026-04-01"), d("2027-01-08"))
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%-m 月"))
    ax.tick_params(axis="x", labelsize=11)
    for m in range(4, 13):
        ax.axvline(dt.datetime(2026, m, 1), color="#e3e3e3", linewidth=0.8, zorder=0)
    # band of the 8 periods above the axes
    band_y0, band_h = 1.015, 0.10
    shades = ["#e8eef7", "#f4f4f4"]
    for i, p in enumerate(periods):
        x0, x1 = mdates.date2num(d(p["start"])), mdates.date2num(d(p["end"])) + 1
        tr = ax.get_xaxis_transform()
        ax.add_patch(Rectangle((x0, band_y0), x1 - x0, band_h, transform=tr, clip_on=False,
                               facecolor=shades[i % 2], edgecolor="#888888", linewidth=0.8))
        ax.text((x0 + x1) / 2, band_y0 + band_h / 2, p["label"], transform=tr, ha="center",
                va="center", fontsize=8.6, clip_on=False, linespacing=1.35)
    fig.suptitle("図 2　2026 年 4 月〜12 月。同じ主題の 7 本の糸に、記事の日付を置く（丸）。四角は訂正とやり直し",
                 fontsize=14, y=0.975)
    save(fig, "figure_2_timeline_april_to_december_2026_7_threads_of_the_same_subject_and_corrections_ja")


# ------------------------------------------------------------------ figure 3
def figure_3():
    log("figure 3: the same triple")
    table = read_tsv("figure_3_triple_table.tsv")
    # exact check of the example of panel (c)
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
    fig.suptitle(r"図 3　同じ 3 つ組  $(a^2-b^2,\ 2ab,\ a^2+b^2)$  が、別々の系で出ている。"
                 r"$(a^2-b^2)^2+(2ab)^2=(a^2+b^2)^2$", fontsize=14.5, y=0.975)
    gs = fig.add_gridspec(2, 3, left=0.05, right=0.97, top=0.90, bottom=0.05, hspace=0.30, wspace=0.25,
                          height_ratios=[1.0, 0.72])
    # (a) state plane
    ax = fig.add_subplot(gs[0, 0])
    ax.set_title("(a) 状態の平面 (a, b)。法則は線形", fontsize=12)
    ax.axhline(0, color="#999999", linewidth=0.8)
    ax.axvline(0, color="#999999", linewidth=0.8)
    th = [i * math.pi / 180 for i in range(361)]
    rr = math.sqrt(5)
    ax.plot([rr * math.cos(t) for t in th], [rr * math.sin(t) for t in th], color="#bbbbbb", linewidth=1)
    ax.plot([0, a0], [0, b0], color="#1f77b4", linewidth=2)
    ax.plot([a0], [b0], "o", color="#1f77b4", markersize=9)
    ax.annotate("(a, b) = (2, 1)", (a0, b0), xytext=(-6, 12), textcoords="offset points", fontsize=11, ha="right")
    ang = math.degrees(math.atan2(b0, a0))
    ax.text(0.9, 0.12, f"角 {ang:.2f}°", fontsize=10, color="#1f77b4")
    ax.set_xlim(-3, 3); ax.set_ylim(-3, 3); ax.set_aspect("equal")
    ax.set_xlabel("a"); ax.set_ylabel("b"); ax.grid(True, linewidth=0.3)
    # (b) readout plane
    ax = fig.add_subplot(gs[0, 1])
    ax.set_title(r"(b) 読出しの平面。$x=a^2-b^2,\ y=2ab,\ r=a^2+b^2$", fontsize=12)
    ax.axhline(0, color="#999999", linewidth=0.8)
    ax.axvline(0, color="#999999", linewidth=0.8)
    ax.plot([r0 * math.cos(t) for t in th], [r0 * math.sin(t) for t in th], color="#bbbbbb", linewidth=1)
    ax.add_patch(Polygon([(0, 0), (x0, 0), (x0, y0)], closed=True, facecolor="#fff1dc",
                         edgecolor="#d95f02", linewidth=2))
    ax.plot([x0], [y0], "o", color="#d95f02", markersize=9)
    ax.text(x0 / 2, -0.55, r"$a^2-b^2=3$", ha="center", fontsize=11)
    ax.text(x0 + 0.2, y0 / 2, r"$2ab=4$" + "\n（交差項）", ha="left", va="center", fontsize=11)
    ax.text(x0 / 2 - 0.55, y0 / 2 + 0.45, r"$a^2+b^2=5$", ha="center", va="center", fontsize=11, rotation=53.13,
            rotation_mode="anchor")
    ax.text(-5.6, -5.4, f"角 {2 * ang:.2f}°（状態の角の 2 倍）", fontsize=10, color="#d95f02")
    ax.set_xlim(-6, 6); ax.set_ylim(-6, 6); ax.set_aspect("equal")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.grid(True, linewidth=0.3)
    # (c) sum of z^2 = 0
    ax = fig.add_subplot(gs[0, 2])
    ax.set_title(r"(c) $\Sigma z_n^2=0$ の例（整数で厳密）。$z_n^2$ をつなぐと閉じる", fontsize=12)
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
            + r"$\Sigma\,2ab=4+4-8=0$" + "（交差項の和がゼロ）\n"
            + r"$\Sigma(a^2+b^2)=5+5+8=18$" + "（残る）", fontsize=11, va="top", linespacing=1.7)
    ax.set_xlim(-7.5, 7.5); ax.set_ylim(-5, 9.5); ax.set_aspect("equal")
    ax.set_xlabel("実部"); ax.set_ylabel("虚部"); ax.grid(True, linewidth=0.3)
    # (d) table
    ax = fig.add_subplot(gs[1, :])
    ax.axis("off")
    ax.set_title("(d) 5 本の論文での対応（2026 年）。交差項 2ab の読みは、8/2 が電荷の文法、10/15 が質量で、決まっていない（併記）",
                 fontsize=12)
    head = ["日付", "論文", r"$a^2-b^2$", r"$2ab$（交差項）", r"$a^2+b^2$"]
    cells = [[r["date"], r["paper"], r["a2_minus_b2"], r["two_ab"], r["a2_plus_b2"]] for r in table]
    tb = ax.table(cellText=cells, colLabels=head, loc="center", cellLoc="center",
                  colWidths=[0.07, 0.16, 0.24, 0.24, 0.27])
    tb.auto_set_font_size(False)
    tb.set_fontsize(11.5)
    tb.scale(1, 2.05)
    for (r, c), cell in tb.get_celld().items():
        cell.set_linewidth(0.6)
        if r == 0:
            cell.set_facecolor("#e8eef7")
        elif c == 3:
            cell.set_facecolor("#fff1dc")
    save(fig, "figure_3_the_same_triple_state_plane_readout_plane_sum_of_squares_zero_and_table_of_5_papers_ja")


# ------------------------------------------------------------------ figure 4
def square_angle(s_over_r):
    """Vertex angle (radian) of the geodesic square with side s on the sphere of radius R."""
    return 2 * math.asin(math.cos(math.pi / 4) / math.cos(s_over_r / 2))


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
    xs = [10 ** (-3 + 3.0 * i / (n - 1)) for i in range(n)]          # 1e-3 .. 1
    y_cosh = [math.cosh(x) - 1 for x in xs]
    y_sq = [square_angle(x) - math.pi / 2 for x in xs]
    for x in (0.001, 0.01, 0.1, 1.0):
        log(f"   x = {x:g}: cosh(x) - 1 = {math.cosh(x) - 1:.6e} (x^2/2 = {x * x / 2:.6e}); "
            f"angle - pi/2 = {square_angle(x) - math.pi / 2:.6e} rad (x^2/4 = {x * x / 4:.6e})")
    fig, ax = plt.subplots(figsize=(11, 7.6))
    fig.subplots_adjust(left=0.10, right=0.97, top=0.86, bottom=0.11)
    ax.loglog(xs, y_cosh, color="#d95f02", linewidth=2.4,
              label=r"正規化が捨てる量：$\cosh\varphi-1$　（横軸は $\varphi$。大きさの比の対数）")
    ax.loglog(xs, y_sq, color="#1f77b4", linewidth=2.4,
              label=r"測地正方形の頂点の角のずれ：$\theta-\pi/2$（ラジアン）　（横軸は $s/R$。辺の長さ ÷ 曲率半径）")
    ax.loglog(xs, [x * x / 2 for x in xs], color="#d95f02", linewidth=0.9, linestyle=":",
              label=r"$\varphi^2/2$")
    ax.loglog(xs, [x * x / 4 for x in xs], color="#1f77b4", linewidth=0.9, linestyle=":",
              label=r"$(s/R)^2/4$")
    ax.loglog(xs, xs, color="#888888", linewidth=1.0, linestyle="--", label="目安：1 次（傾き 1）")
    for R, want in checks:
        x = 1.0 / R
        ax.plot([x], [square_angle(x) - math.pi / 2], "o", color="#1f77b4", markersize=8, zorder=5)
        off, ha = ((-30, -78), "left") if R > 1 else ((-10, -74), "right")
        ax.annotate(f"論文 0 の図 C\nR = {R:g}、{want}°", (x, square_angle(x) - math.pi / 2),
                    xytext=off, textcoords="offset points", ha=ha, va="center", fontsize=10,
                    color="#1f77b4", arrowprops=dict(arrowstyle="-", color="#1f77b4", linewidth=0.7))
    ax.set_xlabel(r"小さい量（$\varphi$ または $s/R$）", fontsize=12)
    ax.set_ylabel("1 次の読出しからのずれ", fontsize=12)
    ax.set_xlim(1e-3, 1.0)
    ax.set_ylim(1e-7, 2.0)
    ax.grid(True, which="both", linewidth=0.3)
    ax.legend(fontsize=10.5, loc="upper left", framealpha=1.0)
    ax.text(0.985, 0.04, "測地正方形の辺の長さそのものは歪まない（ずれ 0。対数の軸には描けない）。\n"
            "どちらのずれも 1 次の項を持たず、2 次（面積）から始まる。",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.5,
            bbox=dict(facecolor="white", edgecolor="#888888", linewidth=0.6))
    fig.suptitle("図 4　和・共役・正規化が捨てるものは、2 次から始まる。\n"
                 "別々の 2 つの系（10/23 の複素数の読出し、6/21 の球面の測地正方形）で、同じ傾き 2",
                 fontsize=13.5, y=0.965)
    save(fig, "figure_4_what_is_dropped_begins_at_second_order_cosh_minus_1_and_angle_of_the_geodesic_square_ja")


# ------------------------------------------------------------------ figure 5
def figure_5():
    log("figure 5: the 17 goals")
    goals = read_tsv("figure_5_goals.tsv")
    assert [int(g["goal"]) for g in goals] == list(range(1, 18))
    color = {"導出": "#cfe8cf", "構成": "#d6e6f7", "読み": "#fdebc8", "仮説": "#ead9f5", "未": "#ececec"}
    cnt = {}
    for g in goals:
        cnt[g["class_1"]] = cnt.get(g["class_1"], 0) + 1
    log("   goals by first class: " + ", ".join(f"{k}: {v}" for k, v in cnt.items()))
    fig = plt.figure(figsize=(16, 11))
    ax = fig.add_axes([0.02, 0.06, 0.96, 0.86])
    ax.set_xlim(0, 100)
    nrow = 17
    ax.set_ylim(-1.5, nrow + 1.2)
    ax.axis("off")
    cols = [(0, 20, "研究目標"), (20, 21, "判定"), (41, 23, "根拠の置き場所（2026 年の日付）"),
            (64, 25, "残っている課題"), (89, 11, "著者の見立て")]
    for x, w, name in cols:
        ax.add_patch(Rectangle((x, nrow), w, 1, facecolor="#e8eef7", edgecolor="#666666", linewidth=0.8))
        ax.text(x + w / 2, nrow + 0.5, name, ha="center", va="center", fontsize=11.5, fontweight="bold")
    for i, g in enumerate(goals):
        y = nrow - 1 - i
        texts = [f'{g["goal"]}　{g["name"]}', g["class_text"], g["basis"], g["open"]]
        widths = [15.0, 16.0, 18.0, 19.5]
        for (x, w, _), t, cw in zip(cols[:4], texts, widths):
            face = color[g["class_1"]] if x == 20 else "white"
            ax.add_patch(Rectangle((x, y), w, 1, facecolor=face, edgecolor="#999999", linewidth=0.6))
            ax.text(x + 0.6, y + 0.5, wrap(t, cw), ha="left", va="center", fontsize=9.6, linespacing=1.25)
    # the author's own view: 1-9, 10-12, 13-17
    for lo, hi, txt, face in ((1, 9, "1〜9\n事実上、\n届いている", "#f3f8f3"),
                              (10, 12, "10〜12\n方針が\n見えている", "#f6f1fb"),
                              (13, 17, "13〜17\n見えて\nいない", "#f4f4f4")):
        y1, y0 = nrow - (lo - 1), nrow - hi
        ax.add_patch(Rectangle((89, y0), 11, y1 - y0, facecolor=face, edgecolor="#666666", linewidth=0.8))
        ax.text(94.5, (y0 + y1) / 2, txt, ha="center", va="center", fontsize=11, linespacing=1.5)
    # legend of the classes
    lx = 0
    for k, lab in (("導出", "導出：前提を置いた上で式が成り立つ"), ("構成", "構成：数値や模型で例を作った"),
                   ("読み", "読み：成り立つ式に物理の名前を当てた"), ("仮説", "仮説：論文が自分で仮説と表示"),
                   ("未", "未：値や機構が無い")):
        ax.add_patch(Rectangle((lx, -1.15), 1.6, 0.5, facecolor=color[k], edgecolor="#666666",
                               linewidth=0.6, clip_on=False))
        ax.text(lx + 2.0, -0.9, lab, ha="left", va="center", fontsize=9.4)
        lx += 20.3
    fig.suptitle("図 5　研究目標 17 項目の判定と、根拠の置き場所。「導出」は、前提そのものの正しさを言っていない",
                 fontsize=14, y=0.965)
    save(fig, "figure_5_the_17_research_goals_class_and_where_the_basis_is_with_the_authors_own_view_ja")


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
    with open(os.path.join(LOGS, "run_log.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(LOG_LINES) + "\n")
    # list of the files of this folder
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
