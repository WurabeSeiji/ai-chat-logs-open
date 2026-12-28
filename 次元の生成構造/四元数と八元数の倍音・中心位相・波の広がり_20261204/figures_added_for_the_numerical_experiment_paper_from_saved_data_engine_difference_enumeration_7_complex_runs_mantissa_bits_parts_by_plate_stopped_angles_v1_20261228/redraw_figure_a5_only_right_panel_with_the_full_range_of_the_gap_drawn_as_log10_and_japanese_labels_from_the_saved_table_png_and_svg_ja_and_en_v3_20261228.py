#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure A5 (figure 15 of the paper) drawn again, third version. 2026-12-28.

Third version: the second version (kept) stopped with OverflowError before writing a figure, because the gap of one
run at step 1000 is an integer of about 300 digits and cannot be a float. Here the right panel shows log10 of the
gap (computed from the integer with math.log10) on a linear axis. Nothing else is changed.
The first start of this third version stopped with SyntaxError (quotes inside an f-string) before anything ran;
that one line was corrected and the program was started again. No output of the failed start exists.

Text of the header of the second version:

Why: in the first version (figures/figure_a5_..., made by the v1 program of this folder, kept) the right panel had a
vertical axis from 1 to 10 and the lines left the frame after a few steps, so the gap could not be read.
Changes only in the drawing: the vertical axis of the right panel covers the whole range of the saved values
(logarithmic), the labels of the runs are in Japanese in the Japanese figure, the title carries the figure number of
the paper. No number is changed: this program reads data/a5_mantissa_bits_and_gap_seeded_runs.tsv and
data/a5_runs_without_seed_steps_with_mantissa_not_1_bit.tsv written by the v1 program and nothing else.
No Tri is computed, no engine is run, no state file is read.
Outputs: figures_v3/ (PNG and SVG, _ja and _en), logs/run_log_a5_v3.txt, sha256_a5_v3.tsv
Run once, detached:  python3 <this file> --detached
"""
import sys, os, csv, hashlib, datetime, collections, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
FIG = HERE / "figures_v3"; DATA = HERE / "data"; LOGS = HERE / "logs"
if "--detached" in sys.argv:
    if os.fork() > 0: sys.exit(0)
    os.setsid()
    if os.fork() > 0: os._exit(0)
    out = open(LOGS / "stdout_and_stderr_a5_v3.txt", "w")
    os.dup2(out.fileno(), 1); os.dup2(out.fileno(), 2); os.dup2(os.open(os.devnull, os.O_RDONLY), 0)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
FIG.mkdir(exist_ok=True)
LOG = open(LOGS / "run_log_a5_v3.txt", "w")
def say(s=""):
    print(s); LOG.write(s + "\n"); LOG.flush()
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
say(f"started {datetime.datetime.now():%Y-%m-%d %H:%M:%S}; program sha256 {sha(__file__)}")
COL = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf"]
src1 = DATA / "a5_mantissa_bits_and_gap_seeded_runs.tsv"; src2 = DATA / "a5_runs_without_seed_steps_with_mantissa_not_1_bit.tsv"
say(f"read {src1.name} sha256 {sha(src1)}"); say(f"read {src2.name} sha256 {sha(src2)}")
seed = collections.OrderedDict()
for r in csv.DictReader(open(src1, encoding="utf-8"), delimiter="\t"):
    seed.setdefault(r["run"], []).append((int(r["tau"]), int(r["largest_mantissa_bits"]), int(r["gap_in_bits_between_the_largest_and_the_smallest_cell"])))
noseed = [(r["set"], int(r["steps"]), int(r["steps_with_a_cell_whose_mantissa_is_not_1_bit"])) for r in csv.DictReader(open(src2, encoding="utf-8"), delimiter="\t")]
NAME = {"ja": {"set_1_seed_real_part": "set_1、実数部の種", "set_1_seed_part_1": "set_1、e1 の種", "set_2_seed_real_part": "set_2、実数部の種", "set_2_seed_part_1": "set_2、e1 の種"},
        "en": {"set_1_seed_real_part": "set_1, seed in the real part", "set_1_seed_part_1": "set_1, seed along e1", "set_2_seed_real_part": "set_2, seed in the real part", "set_2_seed_part_1": "set_2, seed along e1"}}
def key(run): return run.replace("_plus_2_to_the_minus_8_in_cell_0_1_1", "")
gmax = max(g for v in seed.values() for t, b, g in v)
for run, v in seed.items():
    zeros = [t for t, b, g in v if g == 0]
    say(f"   {key(run)}: steps {len(v)}; gap at steps 0..7 {[g for t, b, g in v[:8]]}; gap at step 100 {v[100][2]}; at step 1000 {v[-1][2] if v[-1][2] < 10**30 else 'an integer of ' + str(len(str(v[-1][2]))) + ' decimal digits'}; steps with gap 0 (not drawn on the logarithmic axis): {zeros}")
say(f"   largest gap in the table: an integer of {len(str(gmax))} decimal digits (bits)")
for lang in ("ja", "en"):
    J = lang == "ja"
    plt.rcParams["font.family"] = ["Hiragino Sans"] if J else ["DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False; plt.rcParams["svg.fonttype"] = "path"
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
    for ci, (run, v) in enumerate(seed.items()):
        lab = NAME[lang][key(run)]
        ax[0].plot([t for t, b, g in v[:13]], [b for t, b, g in v[:13]], "o-", color=COL[ci], linewidth=1.2, markersize=4, label=lab)
        tg = [(t, math.log10(g)) for t, b, g in v if g > 0]
        ax[1].plot([max(t, 0.7) for t, g in tg], [g for t, g in tg], color=COL[ci], linewidth=1.1, label=lab)
    for k, (s, n, bad) in enumerate(noseed):
        if bad == 0:
            ax[0].plot(range(13), [1] * 13, "s--", color=COL[4 + k], linewidth=1.0, markersize=3, label=("種なし " if J else "no seed ") + s[:5])
    ax[0].axhline(576, color="k", linewidth=0.7); ax[0].text(12, 576, " 576", va="bottom", ha="right", fontsize=8)
    ax[0].set_yscale("log", base=2); ax[0].set_ylim(0.7, 1200); ax[0].set_xticks(range(13)); ax[0].grid(True, linewidth=0.3)
    ax[0].set_xlabel("歩 τ" if J else "step τ"); ax[0].set_ylabel("いちばん長い仮数部のビット数" if J else "largest number of mantissa bits"); ax[0].legend(fontsize=8)
    ax[1].set_xscale("log"); ax[1].set_xlim(0.7, 1000); ax[1].set_ylim(-0.2, math.log10(gmax) * 1.05); ax[1].grid(True, linewidth=0.3)
    ax[1].axhline(math.log10(576), color="k", linewidth=0.7); ax[1].text(900, math.log10(576), "576 " + ("ビット" if J else "bits"), va="bottom", ha="right", fontsize=8)
    ax[1].set_xlabel("歩 τ（対数。0 歩目は左端に描く）" if J else "step τ (logarithmic; step 0 drawn at the left edge)")
    ax[1].set_ylabel("最大のセルと最小のセルの大きさの開き（ビット数の常用対数）" if J else "gap between the largest and the smallest cell (log10 of the number of bits)"); ax[1].legend(fontsize=8, loc="upper left")
    fig.suptitle("図 15　八元数のセル、N = 8、精度 576 ビット。左：和が 1 項にまとまる初期値（種なし）は 1 ビットのまま、種を 1 セルに入れると 5 歩目で 576 ビットを使い切る。\n右：最大のセルと最小のセルの大きさの開き。縦軸はビット数の常用対数（2 が 100 ビット、300 が 10 の 300 乗ビット。開きが 0 の歩は描いていない）" if J else
                 "Fig. 15  Octonion cells, N = 8, precision 576 bits. Left: initial values whose sum collapses to one term (no seed) stay at 1 bit; with a seed in one cell all 576 bits are used at step 5.\nRight: gap between the largest and the smallest cell; the vertical axis is log10 of the number of bits (2 is 100 bits; steps with gap 0 are not drawn)", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    for ext in ("png", "svg"):
        p = FIG / f"figure_15_mantissa_bits_per_step_and_gap_between_the_largest_and_the_smallest_cell_full_range_{lang}.{ext}"
        fig.savefig(p, dpi=150); say(f"   written figures_v3/{p.name}")
    plt.close(fig)
with open(HERE / "sha256_a5_v3.tsv", "w") as f:
    f.write("sha256\tfile\n")
    for p in sorted(FIG.iterdir()): f.write(f"{sha(p)}\tfigures_v3/{p.name}\n")
    f.write(f"{sha(__file__)}\t{Path(__file__).name}\n")
say(f"finished {datetime.datetime.now():%Y-%m-%d %H:%M:%S}: ok")
