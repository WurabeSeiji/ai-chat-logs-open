#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
English figures A1 (figure 2 of the paper) and 15 drawn again, fourth version. 2026-12-28.

Why: in the English figure A1 (figures/, made by the v1 program, kept) the one-line title was wider than the figure and
was cut on the left and on the right. In the English figure 15 (figures_v3/, made by the v3 program, kept) the label of
the vertical axis of the right panel was longer than the panel and ran into the title.
Changes only in the drawing of the English figures: the title of A1 is on two lines, the label of the vertical axis of
the right panel of figure 15 is on two lines. The Japanese figures are not drawn again (they have no such defect).
No number is changed: this program reads data/a1_difference_new_minus_old.tsv (column value_drawn),
data/a5_mantissa_bits_and_gap_seeded_runs.tsv and data/a5_runs_without_seed_steps_with_mantissa_not_1_bit.tsv,
written by the v1 program, and nothing else. No Tri is computed, no engine is run, no state file is read.
Everything else in the drawing is copied from the v1 program (A1) and the v3 program (figure 15).
Outputs: figures_v4/ (PNG and SVG, _en), logs/run_log_v4.txt, sha256_v4.tsv
Run once, detached:  python3 <this file> --detached
"""
import sys, os, csv, hashlib, datetime, collections, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
FIG = HERE / "figures_v4"; DATA = HERE / "data"; LOGS = HERE / "logs"
if "--detached" in sys.argv:
    if os.fork() > 0: sys.exit(0)
    os.setsid()
    if os.fork() > 0: os._exit(0)
    out = open(LOGS / "stdout_and_stderr_v4.txt", "w")
    os.dup2(out.fileno(), 1); os.dup2(out.fileno(), 2); os.dup2(os.open(os.devnull, os.O_RDONLY), 0)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
FIG.mkdir(exist_ok=True)
LOG = open(LOGS / "run_log_v4.txt", "w")
def say(s=""):
    print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
say(f"started {datetime.datetime.now():%Y-%m-%d %H:%M:%S}; program sha256 {sha(__file__)}; pid {os.getpid()}, parent {os.getppid()}")
say(f"matplotlib {matplotlib.__version__}")
plt.rcParams["font.family"] = ["DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False; plt.rcParams["svg.fonttype"] = "path"

# ------------------------------------------------------------------ A1 (English)
COL1 = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf", "#7f7f7f", "#8c564b"]
NORMS = ["none", "whole", "block8", "cell", "triangle"]; VARS = ["im0", "re0", "c1pi"]; INITS = ["none", "c14"]
YLO, YHI = -600.0, 20.0
src = DATA / "a1_difference_new_minus_old.tsv"
say(f"read {src.name} sha256 {sha(src)}")
a1 = collections.defaultdict(lambda: ([], []))
for r in csv.DictReader(open(src, encoding="utf-8"), delimiter="\t"):
    k = (r["initial_value"], r["normalize"], r["variant"])
    a1[k][0].append(int(r["tau"])); a1[k][1].append(float(r["value_drawn"]))
say(f"   series {len(a1)}; points per series {sorted(set(len(v[0]) for v in a1.values()))}")
assert len(a1) == 30
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
for a, init in zip(ax, INITS):
    for ci, nm in enumerate(NORMS):
        for v, ls in zip(VARS, ["-", "--", ":"]):
            tau, y = a1[(init, nm, v)]
            a.plot(tau, y, ls, color=COL1[ci], linewidth=1.1, label=f"{nm} / {v}")
    a.axhline(-256, color="k", linewidth=0.6); a.axhline(-3, color="k", linewidth=0.6)
    a.text(1000, -256, " -256", va="center", fontsize=8); a.text(1000, -3, " -3", va="center", fontsize=8)
    a.set_ylim(YLO - 10, YHI + 10); a.set_xlim(0, 1000); a.grid(True, linewidth=0.3)
    a.set_xlabel("step τ")
    a.set_title("initial value without disturbance" if init == "none" else "initial value with disturbance c14", fontsize=11)
ax[0].set_ylabel("log2 (largest new - old / largest old)")
ax[1].legend(fontsize=7, ncol=3, loc="lower right", title="normalization / variant", title_fontsize=8)
fig.suptitle("Fig. A1  Difference between the rebuilt engine bitexact_v1_0 and the old engine v0_8. N = 8, 30 runs, every step.\n"
             f"Values above {YHI:g} are placed at {YHI:g}; steps with exactly zero difference at {YLO:g}", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.95))
for ext in ("png", "svg"):
    p = FIG / f"figure_a1_difference_between_the_rebuilt_engine_and_the_old_engine_n8_30_runs_title_on_two_lines_en.{ext}"
    fig.savefig(p, dpi=150); say(f"   written figures_v4/{p.name}")
plt.close(fig)

# ------------------------------------------------------------------ figure 15 (English)
COL = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf"]
src1 = DATA / "a5_mantissa_bits_and_gap_seeded_runs.tsv"; src2 = DATA / "a5_runs_without_seed_steps_with_mantissa_not_1_bit.tsv"
say(f"read {src1.name} sha256 {sha(src1)}"); say(f"read {src2.name} sha256 {sha(src2)}")
seed = collections.OrderedDict()
for r in csv.DictReader(open(src1, encoding="utf-8"), delimiter="\t"):
    seed.setdefault(r["run"], []).append((int(r["tau"]), int(r["largest_mantissa_bits"]), int(r["gap_in_bits_between_the_largest_and_the_smallest_cell"])))
noseed = [(r["set"], int(r["steps"]), int(r["steps_with_a_cell_whose_mantissa_is_not_1_bit"])) for r in csv.DictReader(open(src2, encoding="utf-8"), delimiter="\t")]
NAME = {"set_1_seed_real_part": "set_1, seed in the real part", "set_1_seed_part_1": "set_1, seed along e1", "set_2_seed_real_part": "set_2, seed in the real part", "set_2_seed_part_1": "set_2, seed along e1"}
def key(run): return run.replace("_plus_2_to_the_minus_8_in_cell_0_1_1", "")
gmax = max(g for v in seed.values() for t, b, g in v)
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
for ci, (run, v) in enumerate(seed.items()):
    lab = NAME[key(run)]
    ax[0].plot([t for t, b, g in v[:13]], [b for t, b, g in v[:13]], "o-", color=COL[ci], linewidth=1.2, markersize=4, label=lab)
    tg = [(t, math.log10(g)) for t, b, g in v if g > 0]
    ax[1].plot([max(t, 0.7) for t, g in tg], [g for t, g in tg], color=COL[ci], linewidth=1.1, label=lab)
for k, (s, n, bad) in enumerate(noseed):
    if bad == 0:
        ax[0].plot(range(13), [1] * 13, "s--", color=COL[4 + k], linewidth=1.0, markersize=3, label="no seed " + s[:5])
ax[0].axhline(576, color="k", linewidth=0.7); ax[0].text(12, 576, " 576", va="bottom", ha="right", fontsize=8)
ax[0].set_yscale("log", base=2); ax[0].set_ylim(0.7, 1200); ax[0].set_xticks(range(13)); ax[0].grid(True, linewidth=0.3)
ax[0].set_xlabel("step τ"); ax[0].set_ylabel("largest number of mantissa bits"); ax[0].legend(fontsize=8)
ax[1].set_xscale("log"); ax[1].set_xlim(0.7, 1000); ax[1].set_ylim(-0.2, math.log10(gmax) * 1.05); ax[1].grid(True, linewidth=0.3)
ax[1].axhline(math.log10(576), color="k", linewidth=0.7); ax[1].text(900, math.log10(576), "576 bits", va="bottom", ha="right", fontsize=8)
ax[1].set_xlabel("step τ (logarithmic; step 0 drawn at the left edge)")
ax[1].set_ylabel("gap between the largest and the smallest cell\n(log10 of the number of bits)"); ax[1].legend(fontsize=8, loc="upper left")
fig.suptitle("Fig. 15  Octonion cells, N = 8, precision 576 bits. Left: initial values whose sum collapses to one term (no seed) stay at 1 bit; with a seed in one cell all 576 bits are used at step 5.\nRight: gap between the largest and the smallest cell; the vertical axis is log10 of the number of bits (2 is 100 bits; steps with gap 0 are not drawn)", fontsize=9.5)
fig.tight_layout(rect=(0, 0, 1, 0.92))
for ext in ("png", "svg"):
    p = FIG / f"figure_15_mantissa_bits_per_step_and_gap_between_the_largest_and_the_smallest_cell_full_range_axis_label_on_two_lines_en.{ext}"
    fig.savefig(p, dpi=150); say(f"   written figures_v4/{p.name}")
plt.close(fig)
with open(HERE / "sha256_v4.tsv", "w") as f:
    f.write("sha256\tfile\n")
    for p in sorted(FIG.iterdir()): f.write(f"{sha(p)}\tfigures_v4/{p.name}\n")
    f.write(f"{sha(__file__)}\t{Path(__file__).name}\n")
say(f"finished {datetime.datetime.now():%Y-%m-%d %H:%M:%S}: ok")
