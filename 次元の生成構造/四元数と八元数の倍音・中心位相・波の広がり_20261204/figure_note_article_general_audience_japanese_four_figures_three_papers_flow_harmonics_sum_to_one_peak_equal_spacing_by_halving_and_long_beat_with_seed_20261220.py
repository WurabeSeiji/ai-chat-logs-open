#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""note 記事（一般向け・日本語）の図 4 枚。2026-12-20

図 1: 12/16・12/17・12/20 の 3 本の論文の流れ（説明図）。
図 2: 配列 1（2×2×2、±1）の 64 対（自分自身との対を含む）を複素数 T_a + i T_b と読んだ位相から、0〜7 次の重みを
      整数で数え、重みつきの余弦波の和を描く。そのままの読み（奇数次）と、和と差で読む双対な読み（偶数次）。
      論文 3.1〜3.3 節と同じ計算で、このプログラムの中で数え直している。
図 3: 1 周を、区別できない 2 つに分けることを繰り返すと中心位相が等間隔になる、という説明図（論文 5.2 節、式 (13)）。
図 4: 種を入れた N = 8 の長い走行の、マス (2,3,4) のずれの偶数歩の値（読出し 12/19 の .tsv。同じ種 1/16・1/32・1/64）。
      各線は、0 に戻る歩 T の 1.12 倍まで描く。種なしは 0。割り算・正規化は入れていない。乱数は使わない。
出力: results/<このファイル名>_fig1.png … _fig4.png と .txt（実行記録）
"""
import csv, hashlib, math, pathlib, time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Wedge

plt.rcParams["font.family"] = "Hiragino Sans"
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


# ---------------------------------------------------------------- 図 1
def fig1():
    fig, ax = plt.subplots(figsize=(16, 9)); blank(ax); ax.set_xlim(0, 16); ax.set_ylim(0, 9)
    ax.text(0.4, 8.35, "3 本の論文の流れ", fontsize=30, color=INK, weight="bold")
    ax.text(0.4, 7.7, "「背景の時空を置かずに、状態どうしの関係だけから時空を読み出す」ための足場づくり", fontsize=18, color=INK2)
    boxes = [
        (0.4, "#fbeee4", RED, "12 月 16 日", "種を入れ続けると\nどうなるか",
         ["小さな種を毎回足し続けた。", "すると、状態がつぶれて", "しまう現象は止まった。", "", "ただし、最初に置いた", "八元数の構造は残らず、", "2×2×2 の小さな空間に", "入っていった。"]),
        (5.6, "#e8f1f8", BLUE, "12 月 17 日", "種なしで崩れない\n出発点を見つけた",
         ["＋1 と −1 だけでできた", "2×2×2 の配列を並べると、", "種を入れなくても", "4 万回まったく崩れない。", "", "ただし固すぎて、", "距離も向きも読めない。"]),
        (10.8, "#e9f5ee", GREEN, "12 月 20 日（今回）", "固い状態の中に\n目盛りの材料があった",
         ["同じ配列を全部に詰めると、", "・倍音の構造", "・基準になる波（ベース波）", "・等間隔の目盛り", "が、種なしで読める。", "", "種を入れると、", "長い周期のうなりが現れる。"]),
    ]
    for x, bg, col, date, head, lines in boxes:
        ax.add_patch(FancyBboxPatch((x, 0.5), 4.7, 6.6, boxstyle="round,pad=0.02,rounding_size=0.18", fc=bg, ec=col, lw=2.5))
        ax.text(x + 0.3, 6.55, date, fontsize=17, color=col, weight="bold")
        ax.text(x + 0.3, 5.45, head, fontsize=23, color=INK, weight="bold", linespacing=1.25)
        for n, s in enumerate(lines):
            ax.text(x + 0.3, 4.35 - 0.47 * n, s, fontsize=17, color=INK)
    for x in (5.12, 10.32):
        ax.add_patch(FancyArrowPatch((x, 3.8), (x + 0.46, 3.8), arrowstyle="-|>", mutation_scale=34, color=GREY, lw=3))
    fig.subplots_adjust(0, 0, 1, 1); fig.savefig(str(OUT) + "_fig1.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- 図 2
def fig2():
    sigma = [+1, +1, +1, -1, -1, -1, +1, -1]                     # 配列 1（添字 4x+2y+z）
    w = [0] * 8
    for a in range(8):
        for b in range(8):                                       # 順序つきの 64 対（自分自身との対を含む）
            m = {(1, 1): 1, (-1, 1): 3, (-1, -1): 5, (1, -1): 7}[(sigma[a], sigma[b])]   # 位相 ÷ 45°（そのままの読み）
            w[m] += 1; w[m - 1] += 1                              # 双対な読みは次数 m − 1
    pts = [round(sum(w[k] * math.cos(math.radians(45 * k * j)) for k in range(8)), 9) for j in range(8)]
    REC.append(f"fig2: weights of harmonics 0..7 from the 64 ordered pairs of array 1 = {w}; linear sum on the 8 points = {pts}")
    xs = [x / 4 for x in range(-720, 721)]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(16, 9), gridspec_kw={"height_ratios": [1, 1.5]})
    cols = [GREY, SKY, BLUE, GREEN, ORANGE, RED, "#CC79A7", INK]
    for k in range(8):
        a1.plot(xs, [math.cos(math.radians(k * x)) for x in xs], color=cols[k], lw=1.8, alpha=0.9)
    a1.set_title("8 本の波（0 次〜7 次の倍音）。重みは 8 本とも同じ 16", fontsize=20, loc="left", color=INK, pad=10)
    a1.set_xlim(-180, 180); a1.set_xticks([]); a1.set_yticks([-1, 0, 1]); clean(a1)
    a2.plot(xs, [sum(w[k] * math.cos(math.radians(k * x)) for k in range(8)) for x in xs], color=BLUE, lw=3.2)
    a2.plot([45 * j if j <= 4 else 45 * j - 360 for j in range(8)], pts, "o", color=RED, ms=13, mec="white", mew=2, zorder=5)
    a2.axhline(0, color=EDGE, lw=1)
    a2.annotate("ここだけに山が立つ（値 128）", (0, 128), (38, 112), fontsize=20, color=INK, arrowprops=dict(arrowstyle="-", color=GREY))
    a2.annotate("ほかの 7 点は、ちょうど 0", (-90, 0), (-176, 52), fontsize=20, color=INK, arrowprops=dict(arrowstyle="-", color=GREY))
    a2.set_title("8 本を足し合わせると、円周の 8 点のうち 1 点だけに山が立つ", fontsize=20, loc="left", color=INK, pad=10)
    a2.set_xlim(-180, 180); a2.set_xticks(range(-180, 181, 45)); a2.set_xlabel("円周の上の位置（度）", fontsize=16, color=INK2); clean(a2)
    fig.suptitle("区別のつかない状態の中に、1 点に集まる倍音の構造がある", fontsize=27, color=INK, x=0.02, ha="left", weight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(str(OUT) + "_fig2.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- 図 3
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
        ax.text(0, 0, "1 周" if N == 1 else f"{N} 個", fontsize=24, color=INK, ha="center", va="center", weight="bold")
        ax.text(0, -1.55, {1: "全体を 1 周の\n位相と読む", 2: "区別できない\n2 つに分ける", 4: "それぞれを\nまた 2 つに", 8: "中心は\n45° おきに並ぶ"}[N],
                fontsize=18, color=INK, ha="center", va="center", linespacing=1.3)
    for ax in axs[:-1]:
        ax.annotate("", xy=(1.62, 0), xytext=(1.28, 0), xycoords="data", annotation_clip=False, arrowprops=dict(arrowstyle="-|>", color=GREY, lw=3, mutation_scale=28))
    fig.suptitle("区別できないから、等間隔になる", fontsize=27, color=INK, x=0.02, ha="left", weight="bold")
    fig.text(0.02, 0.86, "分けた 2 つの幅が違えば、それが 2 つを見分ける目印になってしまう。目印が無いのだから、幅は等しい。赤い点が中心の位相。",
             fontsize=17, color=INK2)
    fig.subplots_adjust(0.01, 0.02, 0.99, 0.84, wspace=0.12); fig.savefig(str(OUT) + "_fig3.png", dpi=110); plt.close(fig)


# ---------------------------------------------------------------- 図 4
def fig4():
    rows = list(csv.DictReader(open(SRC, encoding="utf-8"), delimiter="\t"))
    runs = [("equal_eps_1over16_on_i_j_k", "種の強さ 1/16", RED), ("equal_eps_1over32_on_i_j_k", "種の強さ 1/32", ORANGE), ("equal_eps_1over64_on_i_j_k", "種の強さ 1/64", GREEN)]
    fig, ax = plt.subplots(figsize=(16, 9))
    for name, label, col in runs:
        R = [r for r in rows if r["run"] == name]
        tau = [int(r["tau_even"]) for r in R]; ue = [float(r["u(2,3,4)_even"]) for r in R]
        turns = [k for k in range(1, len(tau) - 1) if (ue[k] - ue[k - 1]) * (ue[k + 1] - ue[k]) < 0]
        kp, kr = turns[0], turns[1]                               # 山と、0 に戻る歩（12/19 の図と同じ読み方）
        n = max(i for i, t in enumerate(tau) if t <= 1.12 * tau[kr])
        ax.plot(tau[:n + 1], [u * 1e5 for u in ue[:n + 1]], color=col, lw=3.2)
        ax.plot([tau[kp]], [ue[kp] * 1e5], "o", color=col, ms=12, mec="white", mew=2, zorder=5)
        ax.text(tau[kp] + 130, ue[kp] * 1e5 + 0.1, f"{label}\n山は {tau[kp]:,} 回目、0 に戻るのは {tau[kr]:,} 回目", fontsize=16, color=INK, ha="left", va="bottom", linespacing=1.3)
        REC.append(f"fig4: {name}: peak tau {tau[kp]}, peak value {ue[kp]:.6e}, return tau {tau[kr]}, value at return {ue[kr]:.3e}")
    ax.axhline(0, color=BLUE, lw=3.2)
    ax.text(5200, -0.12, "種なし：ずっと 0", fontsize=18, color=BLUE, ha="left", va="top")
    ax.set_xlim(0, 8700); ax.set_ylim(-0.7, 3.5); clean(ax)
    ax.set_xlabel("計算を繰り返した回数", fontsize=17, color=INK2); ax.set_ylabel("基準からのずれ（10 万分の 1 を 1 として）", fontsize=17, color=INK2)
    fig.suptitle("種を入れたときにだけ、長い周期のうなりが現れる", fontsize=27, color=INK, x=0.02, ha="left", weight="bold")
    fig.text(0.02, 0.875, "種を半分にすると、山の高さは半分に、周期は 2 倍になる（8×8×8 の計算、マス (2,3,4) のずれ、偶数回目の値）", fontsize=17, color=INK2)
    fig.tight_layout(rect=(0, 0, 1, 0.86)); fig.savefig(str(OUT) + "_fig4.png", dpi=110); plt.close(fig)


if __name__ == "__main__":
    t0 = time.time()
    fig1(); fig2(); fig3(); fig4()
    sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
    REC += ["", "program sha256: " + sha(__file__), f"source sha256: {sha(SRC)}  {SRC.name}", time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(REC) + "\n", encoding="utf-8")
    print("\n".join(REC))
