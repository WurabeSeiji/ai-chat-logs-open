#!/usr/bin/env python3
"""Figures added for the numerical experiment paper, twelfth version (for v1.1 of the paper).

Made from the v11 program by one change (v11 is kept): in figure 1, claim 6, "In all 6 runs" is now "In the 6 tilted
runs" and "With a seed" is now "In 1 of the 4 seeded runs" (Japanese likewise). Section 7 of the paper has 12 octonion
runs; the 6 runs that keep all 512 cells non-zero are the 6 tilted ones, and the stopped angles are those of one of
the 4 seeded runs (remark 1 and 3 of the AI review by Reviewer3 on XSci, 2026-12-28).
Figures A7 and A8 are drawn again unchanged. Outputs go to figures_v12/ and logs/run_log_v12.txt.

Text of the v11 header:
Figures added for the numerical experiment paper, eleventh version.

Made from the v10 program by one change (v10 is kept): in figure 1, claim 6, "the phase moves at every step" is now
"the direction of every cell moves at every step", the wording of the paper after the count of 2026-12-28 over all
steps and all 512 cells of the 6 runs (count_smallest_angle_between_successive_directions_..._v1_20261228).
Figures A7 and A8 are drawn again unchanged. Outputs go to figures_v11/ and logs/run_log_v11.txt.

Text of the v10 header:
Figures added for the numerical experiment paper, tenth version.

Made from the v9 program by one change (v9 is kept): in the English figure A7 the title of the table on the left ran
out of the page on the left in v2 to v9. The English title of the table is now on 3 lines (same words). The Japanese
figures and the other English figures are drawn again unchanged.
Outputs go to figures_v10/ and logs/run_log_v10.txt.

Text of the v9 header:
Figures added for the numerical experiment paper, ninth version.

Made from the v8 program by one change (v8 is kept): in the English figure 1 the title ran out of the page on both
sides in v8. The English title is now in a smaller size (same words). The Japanese figures are drawn again unchanged.
Outputs go to figures_v9/ and logs/run_log_v9.txt. Figures A7 and A8 are drawn again unchanged.

Text of the v8 header:
Figures added for the numerical experiment paper, eighth version.

Made from the v7 program by one change (v7 is kept): in figure 1 the second line of the reading ran out of the frame
on the right in v7. The text of the reading is now on 4 lines (same words), in a slightly smaller size.
Outputs go to figures_v8/ and logs/run_log_v8.txt. Figures A7 and A8 are drawn again unchanged.

Text of the v7 header:

Figures added for the numerical experiment paper, seventh version.

Made from the v6 program by these changes only (v6 is kept): the wording of figure 1 follows the paper after the
third review of 2026-12-28. The reading names three cases (repeats, becomes all zero, or the ratio of sizes opens),
and the text says what the enumeration saw: the states that could be followed repeat or become zero; the others
passed a ratio of 2^30 at step 3 or 4 and were not followed. Outputs go to figures_v7/ and logs/run_log_v7.txt.
Figures A7 and A8 are drawn again unchanged.

Text of the v6 header:

Figures added for the numerical experiment paper, sixth version.

Made from the v5 program by these changes only (v5 is kept): the wording of figure 1 follows the paper after the
second review of 2026-12-28. The reading says "repeats, or the ratio of sizes opens" in place of "does not change"
(the enumeration of 2x2x2 has 8,576 and 1,692 states that stay in the form while the ratio of sizes grows). Claim 5
gives the three outcomes. Claim 4 separates the loss of the form (13-20 steps) from what comes after. Outputs go to
figures_v6/ and logs/run_log_v6.txt. Figures A7 and A8 are drawn again unchanged.

Text of the v5 header:

Figures added for the numerical experiment paper, fifth version.

Made from the v4 program by these changes only (v4 is kept): the wording of figure 1 follows the paper after the
review of 2026-12-28. The reading of the author is stated without the number of bits of one run (states written with
a fixed length do not change their shape; states that change need about 3 times the length at every step). Claims 2
to 4 are marked as results of the old engine, not yet taken again, and drawn in a different colour. Claim 1 says that
the check follows the same rounding rule. Claim 7 has a new title. Outputs go to figures_v5/ and logs/run_log_v5.txt.
Figures A7 and A8 are drawn again unchanged.

Text of the v4 header:

Figures added for the numerical experiment paper, fourth version.

Made from the v3 program by one change (v3 is kept): in figure 1 the Japanese wrapping no longer breaks inside a
number or a run of half-width characters (v3 broke "6,000" and "5,631"). Outputs go to figures_v4/ and
logs/run_log_v4.txt. Figures A7 and A8 are drawn again unchanged.

Text of the v3 header:

Made from the v2 program by these changes only (v2 is kept):
  figure 1: Japanese text wrapped by character width (v2 wrapped only at spaces), powers of 2 written with ^ (the
            superscript minus sign has no glyph in the font), larger text
  figure A8: legends placed inside the frame of the figure (v2 cut them off at the bottom)
  figure A7: unchanged
  outputs go to figures_v3/ and logs/run_log_v3.txt


Definition (fixed before this program was written):
  定義_数値実験論文のために足す図_第2版_図A7のラベルの直し_図A8種の閉じ込め_図1主張のパネル_20261228.md

No new computation. Reads saved tables only:
  figure A7 (v2): data/a7_*.tsv of the v1 folder of added figures
  figure A8     : results/ of the exact integer check of the seed confinement
  figure 1      : text only (the wording of the claims is written in this file)

Usage: python3 <this file> [--detached]
"""
import csv
import datetime
import glob
import hashlib
import os
import sys
import textwrap
from pathlib import Path

HERE = Path(__file__).resolve().parent
F = HERE.parent
FIG = HERE / "figures_v12"
LOGS = HERE / "logs"


def one(pattern):
    hits = sorted(glob.glob(str(F / pattern)))
    if len(hits) != 1:
        raise SystemExit(f"expected exactly one match for {pattern}, found {len(hits)}")
    return Path(hits[0])


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.patches import FancyBboxPatch, Patch

    FIG.mkdir(exist_ok=True)
    LOGS.mkdir(exist_ok=True)
    log = open(LOGS / "run_log_v12.txt", "a")

    def say(s=""):
        log.write(s + "\n"); log.flush(); print(s, flush=True)

    say(f"start {datetime.datetime.now():%Y-%m-%d %H:%M:%S}; python {sys.version.split()[0]}; matplotlib {matplotlib.__version__}")
    say(f"program sha256 {sha(__file__)}")

    def read_tsv(p):
        say(f"   read {Path(p).relative_to(F)} sha256 {sha(p)}")
        with open(p, newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def set_lang(lang):
        plt.rcParams["font.family"] = ["Hiragino Sans"] if lang == "ja" else ["DejaVu Sans"]
        plt.rcParams["axes.unicode_minus"] = False
        plt.rcParams["svg.fonttype"] = "path"

    def save(fig, stem, lang):
        for ext in ("png", "svg"):
            p = FIG / f"{stem}_{lang}.{ext}"
            fig.savefig(p, dpi=150)
            say(f"   written {FIG.name}/{p.name}")
        plt.close(fig)

    COL = ["#1f77b4", "#d95f02", "#7f7f7f"]

    def wrap_ja(text, width):
        """Wrap Japanese text by width: a full-width character counts 2, others 1. No break before closing punctuation."""
        import re
        tokens = re.findall(r"[!-~]+(?: [!-~]+)*|.", text)   # a run of half-width characters (with single spaces inside) is one token
        lines, cur, w = [], "", 0
        for tok in tokens:
            tw = sum(2 if ord(ch) > 0x2E7F else 1 for ch in tok)
            if w + tw > width and tok not in "。、）」・" and cur:
                lines.append(cur.rstrip()); cur, w = "", 0
                tok = tok.lstrip(); tw = sum(2 if ord(ch) > 0x2E7F else 1 for ch in tok)
            cur += tok; w += tw
        if cur:
            lines.append(cur)
        return "\n".join(lines)

    # ------------------------------------------------------------------ figure A7, second version
    say("\nfigure A7 (second version)")
    V1 = one("figures_added_for_the_numerical_experiment_paper_from_saved_data_*_v1_20261228")
    ang = read_tsv(V1 / "data" / "a7_stopped_angles_by_plate_set_2.tsv")
    first = read_tsv(V1 / "data" / "a7_first_step_of_the_stop_set_2.tsv")
    rk = read_tsv(V1 / "data" / "a7_multiplier_test_r_k.tsv")
    by_plate = {}
    for r in ang:
        by_plate.setdefault(int(r["plate_j"]), []).append((float(r["stopped_angle_degrees_rounded_to_6_decimals"]), int(r["cells"])))
    n_stopped = sum(n for v in by_plate.values() for _, n in v)
    say(f"   plates with stopped angles: {sorted(by_plate)}; cells stopped {n_stopped}; kinds of angle {sum(len(v) for v in by_plate.values())}")
    KS = ["-3", "-2", "-1", "+1", "+2", "+3"]
    groups = []
    for r in rk:
        if r["cells"] not in groups:
            groups.append(r["cells"])
    for lang in ("ja", "en"):
        set_lang(lang); J = lang == "ja"
        fig, ax = plt.subplots(1, 3, figsize=(15, 5), gridspec_kw={"width_ratios": [1.25, 1, 1]})
        a = ax[0]; a.axis("off")
        plates = sorted(by_plate)
        rows = max(len(v) for v in by_plate.values())
        cell = [[""] * len(plates) for _ in range(rows)]
        for c, j in enumerate(plates):
            for rr, (deg, n) in enumerate(sorted(by_plate[j])):
                cell[rr][c] = f"{deg:.6f}\n× {n}"
        tb = a.table(cellText=cell, colLabels=[(f"板 {j}" if J else f"plate {j}") for j in plates], loc="center", cellLoc="center")
        tb.auto_set_font_size(False); tb.set_fontsize(8.5); tb.scale(1, 3.0)
        a.set_title((f"set_2：止まったセル {n_stopped} / 512。止まった角（度）とセルの数\n板 0・1 の 128 セルは止まらない" if J else
                     f"set_2: cells stopped {n_stopped} of 512.\nStopped angles (degrees) and number of cells\nthe 128 cells of plates 0 and 1 do not stop"), fontsize=10)
        xs = [int(r["first_step_of_the_stop"]) for r in first]; ys = [int(r["cells"]) for r in first]
        ax[1].bar(xs, ys, width=1.0, color=COL[0])
        for x, y in zip(xs, ys):
            ax[1].text(x, y, str(x), ha="center", va="bottom", fontsize=7, rotation=90)
        ax[1].set_ylim(0, max(ys) * 1.2)
        ax[1].set_xlabel("止まった歩（幅が 1e-6 度より小さくなった最初の歩）" if J else "first step of the stop (width below 1e-6 degrees)")
        ax[1].set_ylabel("セルの数" if J else "cells"); ax[1].grid(True, axis="y", linewidth=0.3); ax[1].set_title("set_2", fontsize=10)
        x = np.arange(len(KS)); w = 0.38
        labs = [("set_2 の板 0・1" if J else "set_2, plates 0 and 1"), ("set_1 の角のあるセル全部" if J else "set_1, all cells with an angle")]
        for k, g in enumerate(groups):
            d = {r["k"]: r for r in rk if r["cells"] == g}
            med = [float(d[q]["median"]) for q in KS]
            lo = [float(d[q]["median"]) - float(d[q]["min"]) for q in KS]; hi = [float(d[q]["max"]) - float(d[q]["median"]) for q in KS]
            ax[2].bar(x + (k - 0.5) * w, med, w, color=COL[k], yerr=[lo, hi], capsize=2, error_kw={"linewidth": 0.7},
                      label=f"{labs[k]} ({d[KS[0]]['number_of_cells']})")
        ax[2].set_xticks(x); ax[2].set_xticklabels(KS); ax[2].set_ylim(0, 1.05); ax[2].grid(True, axis="y", linewidth=0.3)
        ax[2].set_xlabel("倍率 k（角(τ+1) − k × 角(τ) が一定かを見る）" if J else "multiplier k (is angle(τ+1) - k × angle(τ) constant?)")
        ax[2].set_ylabel("一致の度合い R_k（中央値。ひげは最小と最大）" if J else "R_k (median; whiskers: min and max)")
        ax[2].legend(fontsize=8)
        fig.suptitle("図 A7　実数部に種を 1 セル入れた八元数の走行 2 本（N = 8、1,000 歩）。止まった角の値と、動いている角の倍率（歩 300〜999）" if J else
                     "Fig. A7  The 2 octonion runs with a seed in the real part of one cell (N = 8, 1,000 steps). Values of the angles that stopped, and the multiplier of the moving angles (steps 300 to 999)", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.94))
        save(fig, "figure_a7_v2_angles_that_stopped_by_plate_as_a_table_first_step_of_the_stop_and_multiplier_of_the_angle", lang)

    # ------------------------------------------------------------------ figure A8
    say("\nfigure A8")
    X = one("exact_integer_check_of_the_seed_confinement_of_20261208_*_v1_20261228")
    counts = read_tsv(X / "results" / "counts_per_step.tsv")

    def grid(case, step, N):
        g = np.zeros((N, N))
        for r in read_tsv(X / "results" / f"cells_{case}_step_{step:02d}.tsv"):
            if r["d"] == "1":
                g[int(r["i"]), int(r["j"])] = 2
        for r in read_tsv(X / "results" / f"reached_but_sum_zero_{case}_step_{step:02d}.tsv"):
            if r["d"] == "1":
                g[int(r["i"]), int(r["j"])] = 1
        return g

    g8 = grid("n8_O8", 2, 8)
    g64 = grid("n64_O8xO8", 3, 64)
    say(f"   N = 8 step 2, d = 1: not zero {int((g8 == 2).sum())}, reached but sum zero {int((g8 == 1).sum())}, not reached {int((g8 == 0).sum())}")
    say(f"   N = 64 step 3, d = 1: not zero {int((g64 == 2).sum())}, reached but sum zero {int((g64 == 1).sum())}, not reached {int((g64 == 0).sum())}")
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#ffffff", "#c8c8c8", COL[0]])
    for lang in ("ja", "en"):
        set_lang(lang); J = lang == "ja"
        fig, ax = plt.subplots(1, 3, figsize=(16, 6.6))
        for a, g, N, ttl in ((ax[0], g8, 8, ("N = 8、2 歩目。d = 1 のセル (i, j)。k = i⊕j⊕1" if J else "N = 8, step 2. Cells (i, j) with d = 1; k = i xor j xor 1")),
                             (ax[1], g64, 64, ("N = 64、3 歩目。d = 1 のセル (i, j)" if J else "N = 64, step 3. Cells (i, j) with d = 1"))):
            a.imshow(g, cmap=cmap, vmin=0, vmax=2, origin="upper", interpolation="nearest")
            step = 2 if N == 8 else 8
            for t in range(0, N + 1, step):
                a.axhline(t - 0.5, color="k", linewidth=0.5 if N == 8 else 0.4); a.axvline(t - 0.5, color="k", linewidth=0.5 if N == 8 else 0.4)
            a.set_xticks(range(0, N, 1 if N == 8 else 8)); a.set_yticks(range(0, N, 1 if N == 8 else 8))
            a.set_xlabel("j"); a.set_ylabel("i"); a.set_title(ttl, fontsize=10)
        ax[0].legend(handles=[Patch(facecolor=COL[0], label=(f"ゼロでない（{int((g8 == 2).sum())}）" if J else f"not zero ({int((g8 == 2).sum())})")),
                              Patch(facecolor="#c8c8c8", label=(f"項は届くが和がちょうど 0（{int((g8 == 1).sum())}）" if J else f"terms arrive, the sum is exactly 0 ({int((g8 == 1).sum())})"))],
                     fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=1)
        ax[1].legend(handles=[Patch(facecolor=COL[0], label=(f"ゼロでない（{int((g64 == 2).sum()):,}）" if J else f"not zero ({int((g64 == 2).sum()):,})")),
                              Patch(facecolor="#c8c8c8", label=(f"項は届くが和がちょうど 0（{int((g64 == 1).sum()):,}）" if J else f"terms arrive, the sum is exactly 0 ({int((g64 == 1).sum()):,})"))],
                     fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=1)
        a = ax[2]
        for k, (case, lab) in enumerate((("n8_O8", "N = 8"), ("n64_O8xO8", "N = 64"))):
            rows = [r for r in counts if r["case"] == case]
            st = [int(r["step"]) for r in rows]
            a.plot(st, [int(r["d0"]) for r in rows], "-o", color=COL[k], markersize=4, label=f"{lab}, d = 0")
            a.plot(st, [int(r["d1"]) for r in rows], "--s", color=COL[k], markersize=4, label=f"{lab}, d = 1")
            a.text(st[-1] + 0.15, int(rows[-1]["d0"]), f"{int(rows[-1]['d0']):,}", fontsize=8, va="center")
            a.text(st[-1] + 0.15, int(rows[-1]["d1"]), f"{int(rows[-1]['d1']):,}", fontsize=8, va="center")
        a.set_yscale("log"); a.set_xlim(-0.5, 13); a.set_ylim(0.7, 20000); a.grid(True, linewidth=0.3)
        a.set_xlabel("歩" if J else "step"); a.set_ylabel("ゼロでないセルの数" if J else "cells not zero")
        nbad = sum(int(r["d_2_or_more"]) for r in counts)
        a.set_title((f"歩ごとのセルの数。d が 2 以上のセルは全部の歩の合計で {nbad} 個" if J else f"Cells at every step. Cells with d of 2 or more, all steps together: {nbad}"), fontsize=10)
        a.legend(fontsize=8, loc="lower right")
        fig.suptitle("図 A8　種の閉じ込め。八元数の積表とその直積に種 (0, 1, 0) = 1/10000 を足した初期値の、整数による厳密計算（d = i⊕j⊕k）" if J else
                     "Fig. A8  Confinement by the seed. Exact integer computation from the octonion table and its direct product plus the seed (0, 1, 0) = 1/10000 (d = i xor j xor k)", fontsize=10)
        fig.tight_layout(rect=(0, 0.10, 1, 0.94))
        save(fig, "figure_a8_seed_confinement_cells_with_d_1_n8_step_2_n64_step_3_and_number_of_cells_at_every_step", lang)

    # ------------------------------------------------------------------ figure 1, panel of the claims
    say("\nfigure 1 (panel of the claims; text only)")
    HEAD = {
        "ja": ("本稿が言いたいこと【著者の読み。仮説であり、検証が必要】",
               "三角形ループ積の演算の形の中で、決まった長さで書き続けられる状態は、形が繰り返すか、全部 0 になるか、大きさの比が開くだけで、それ以外の変わり方をする状態は、書くのに要る長さが毎歩約 3 倍になる。\n和が 1 項にまとまる状態は指数だけで書ける。追えた状態の形は周期 1 か 2 で繰り返すか、全部 0 になる（比が 2^30 を超えた状態は、その先を追っていない）。\n新しい関係を作るには和が要り、そのあとは掛け算が長さを 3 倍にする。\n状態から x, y, z, t を読む読み方は、本稿の実験からは見つからなかった（仮説の反証ではない）。"),
        "en": ("What this paper says [the author's reading; a hypothesis that needs verification]",
               "Within the form of the triangle loop product, a state that can be written with a fixed length only repeats its shape, becomes all zero, or lets the ratio of sizes open, and a state that changes in any other way needs about 3 times the length at every step.\nStates whose sums collapse to one term are written by exponents only. The states that could be followed repeat with period 1 or 2 or become all zero (states whose ratio of sizes passed 2^30 were not followed further).\nA new relation needs the sum; after that the products triple the length.\nNo way of reading x, y, z, t from the state was found in these experiments (this is not a refutation of the hypothesis)."),
    }
    CLAIMS = {
        "ja": [
            ("主張 1　走行系の誤りと影響", "厳密計算・走行", "掛ける順番が式と違っていた。実数・複素数では値は同じで、違いは丸めだけ。作り直した走行系は、同じ丸めの規則を整数でなぞった計算と 30 走行 × 1,000 歩の全歩で一致。古い走行系との差は 30 本中 21 本で育ち、9 本は育たない。"),
            ("主張 2　正規化", "!古い走行系での結果。取り直し前", "5 通りのうち、種ありの 2×2×2 を 4 万歩保つのは「三角形ごと」だけ。しかし動きも止め、粒は 1 歩で壊す。正規化なしの粒は 6,000 歩、位相が動き続けた。"),
            ("主張 3　粒 1 つ", "!古い走行系での結果。取り直し前", "四元数の単位を付けた粒（N = 12）は、外の乱れ 2^-14・2^-10 で 6,000 歩、形を保ち位相が動く。中と外に 2^-10 を入れると 5,631〜5,640 歩で形を失う。位置は動かない。"),
            ("主張 4　回転を増やす", "!古い走行系での結果。取り直し前（固有値は厳密計算）", "複素数で回転の段 1 つは乱れても 240 歩保つ。段 2〜4 つは 15〜17 歩で 1 つに減る。四元数は 13〜20 歩で形が崩れ、そのあと 1 つに減る。四元数の積表は 64 本中 16 本の向きで乱れを毎歩 3 倍に育てる。"),
            ("主張 5　指数だけで書ける複素数の状態", "厳密計算・走行", "2×2×2 の 16,777,216 通りと 64,000,000 通りを全部数えた。追えた状態は、周期 1 か 2 で繰り返すか、全マス 0 になる。比が 2^30 を超えた状態は追っていない。7 本の走行は与えた形のまま動かず、仮数部は 1 ビットのまま。"),
            ("主張 6　八元数のセル", "走行", "傾斜を付けた 6 本は 1,000 歩、512 セルに値が残る。全セルの向きは毎歩動くが、回り続ける動きは無い。種を入れた 4 本のうち 1 本は 384 セルの角が 184〜231 歩で止まる（12 種類）。"),
            ("主張 7　和がまとまらないと長さが毎歩 3 倍", "走行・厳密計算", "和が 1 項にまとまる初期値は 1,000 歩、仮数部が 1 ビットのまま。種を 1 セルに入れると 1、17、39、125、367 ビットと増え、5 歩目に精度 576 ビットに届く。整数の計算でも 14、43、130、393 ビットと増える。"),
            ("主張 8　種の閉じ込め", "厳密計算", "成分は d = i⊕j⊕k が 0 か 1 のセルから出ない。1 歩目は 3N − 2 個。N = 8 は 2 歩目から 104 個、N = 64 は 3 歩目から 6,992 個で増えない。残りは和がちょうど 0。"),
        ],
        "en": [
            ("Claim 1  Error of the engine and its effect", "exact, runs", "The order of the product differed from the formula. For real and complex cells the values are the same; only rounding differs. The rebuilt engine agrees with integer arithmetic that follows the same rounding rule at all steps of 30 runs x 1,000 steps. The difference from the old engine grows in 21 of 30 runs."),
            ("Claim 2  Normalization", "!old engine, not yet taken again", "Of 5 ways, only 'per triangle' keeps the seeded 2x2x2 for 40,000 steps; it also stops the motion and breaks the grain in 1 step. Without normalization the grain kept its phase moving for 6,000 steps."),
            ("Claim 3  One grain", "!old engine, not yet taken again", "A grain with quaternion units (N = 12) keeps its shape and a moving phase for 6,000 steps under outside disturbance 2^-14, 2^-10. With 2^-10 inside and outside it loses its shape at steps 5,631-5,640. Its position does not move."),
            ("Claim 4  More rotations", "!old engine, not yet taken again; eigenvalues exact", "One complex rotating level survives disturbance for 240 steps. With 2-4 levels only one remains after 15-17 steps. With quaternion directions the form breaks at 13-20 steps and then only one remains. The quaternion table multiplies disturbances by 3 per step in 16 of 64 directions."),
            ("Claim 5  Exact complex states", "exact, runs", "All 16,777,216 and 64,000,000 states of 2x2x2 were counted. The states that could be followed repeat with period 1 or 2 or become all zero; states whose ratio passed 2^30 were not followed. The 7 runs keep the given shape; the mantissa stays at 1 bit."),
            ("Claim 6  Octonion cells", "runs", "In the 6 tilted runs the 512 cells stay non-zero for 1,000 steps. The direction of every cell moves at every step but does not keep turning. In 1 of the 4 seeded runs, the angles of 384 cells stop at steps 184-231 (12 values)."),
            ("Claim 7  Without collapse the length triples", "runs, exact", "Initial values whose sum collapses to one term stay at 1 bit for 1,000 steps. With a seed in one cell the mantissa grows 1, 17, 39, 125, 367 bits and reaches the precision of 576 bits at step 5. Exact integers grow 14, 43, 130, 393 bits."),
            ("Claim 8  Confinement by the seed", "exact", "Components never leave the cells with d = i xor j xor k equal to 0 or 1. Step 1: 3N - 2 cells. N = 8: 104 cells from step 2; N = 64: 6,992 cells from step 3, no more. In the other cells the sum is exactly 0."),
        ],
    }
    for lang in ("ja", "en"):
        set_lang(lang); J = lang == "ja"
        fig = plt.figure(figsize=(16, 10.5))
        a = fig.add_axes([0, 0, 1, 1]); a.axis("off"); a.set_xlim(0, 16); a.set_ylim(0, 10.5)
        a.text(8, 10.15, ("図 1　本稿の主張（数値実験。N = 8 が中心。主張 2〜4 は古い走行系 v0_7 での結果で、取り直し前。著者の読みの根拠には数えない）" if J else
                         "Fig. 1  Claims of this paper (numerical experiments, mainly N = 8; claims 2 to 4 are results of the old engine v0_7, not yet taken again, and are not counted as grounds of the reading)"), ha="center", va="center", fontsize=13 if J else 9.6)
        a.add_patch(FancyBboxPatch((0.3, 7.95), 15.4, 1.85, boxstyle="round,pad=0.05", facecolor="#fff4e0", edgecolor=COL[1], linewidth=1.5))
        a.text(0.55, 9.52, HEAD[lang][0], fontsize=11.5, va="center", color=COL[1], weight="bold")
        a.text(0.55, 8.6, HEAD[lang][1], fontsize=10 if J else 8.6, va="center", linespacing=1.5)
        W, H = 3.7, 3.55
        for n, (title, kind, body) in enumerate(CLAIMS[lang]):
            c, r = n % 4, n // 4
            x0 = 0.3 + c * (W + 0.2); y0 = 4.1 - r * (H + 0.25)
            a.add_patch(FancyBboxPatch((x0, y0), W, H, boxstyle="round,pad=0.04", facecolor=("#eeeeee" if kind.startswith("!") else "#f3f6fa"), edgecolor=("#888888" if kind.startswith("!") else COL[0]), linewidth=1.0, linestyle=("--" if kind.startswith("!") else "-")))
            a.text(x0 + 0.15, y0 + H - 0.3, title, fontsize=10.5 if J else 9.5, va="center", weight="bold")
            a.text(x0 + 0.15, y0 + H - 0.68, (("【" + kind[1:] + "】") if kind.startswith("!") else ("【" + kind + "で確かめた事実】")) if J else (f"[{kind[1:]}]" if kind.startswith("!") else f"[{kind}]"), fontsize=8.5, va="center", color=COL[2])
            wrapped = wrap_ja(body, 30) if J else "\n".join(textwrap.wrap(body, 40))
            a.text(x0 + 0.15, y0 + H - 0.98, wrapped, fontsize=11 if J else 9.5, va="top", linespacing=1.6)
        save(fig, "figure_1_panel_of_the_claims_the_authors_reading_and_claims_1_to_8", lang)

    say(f"\nfinished {datetime.datetime.now():%Y-%m-%d %H:%M:%S}: ok")
    log.close()
    with open(HERE / "sha256.tsv", "w") as f:
        f.write("sha256\tfile\n")
        for p in sorted(HERE.rglob("*")):
            if p.is_file() and p.name != "sha256.tsv" and "__pycache__" not in p.parts:
                f.write(f"{sha(p)}\t{p.relative_to(HERE)}\n")


if __name__ == "__main__":
    if "--detached" in sys.argv:
        LOGS.mkdir(exist_ok=True)
        if os.fork() > 0:
            sys.exit(0)
        os.setsid()
        if os.fork() > 0:
            os._exit(0)
        fd = os.open(str(LOGS / "stdout_and_stderr_v12.txt"), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
        os.dup2(fd, 1); os.dup2(fd, 2); os.close(0)
    main()
