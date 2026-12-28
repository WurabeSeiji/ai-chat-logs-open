#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
English figures 7 and 8 of the paper (figures 14 and 15 of 2026-12-25) drawn again. 2026-12-28.

Why: in the English figures made on 2026-12-25 by
  unified_engine_v2/bigexp_v0_7_normalization_by_parameter/figure_14_15_rotating_levels_complex_version_and_quaternion_version_what_a_disturbance_does_20261225.py
(kept, not changed) the one-line titles were wider than the figure and were cut on the right.
Changes only in the drawing of the English figures: each title is on two lines. The Japanese figures are not drawn
again (their titles fit). No number is changed: this program reads the two tables that the program of 2026-12-25 wrote,
  runs/packed_rotating_levels_20261225/tables/figure_14_lines.tsv
  runs/quaternion_level_20261225/tables/figure_15_lines.tsv
and nothing else. No Tri is computed, no engine is run, no state file and no readout file is read.
Everything else in the drawing is copied from the program of 2026-12-25 (English branch).
Outputs: figures_v5/ (PNG and SVG, _en), logs/run_log_v5.txt, sha256_v5.tsv
Run once, detached:  python3 <this file> --detached
"""
import sys, os, csv, hashlib, datetime, collections
from pathlib import Path
HERE = Path(__file__).resolve().parent
V7 = HERE.parent / "unified_engine_v2" / "bigexp_v0_7_normalization_by_parameter"
FIG = HERE / "figures_v5"; LOGS = HERE / "logs"
if "--detached" in sys.argv:
    if os.fork() > 0: sys.exit(0)
    os.setsid()
    if os.fork() > 0: os._exit(0)
    out = open(LOGS / "stdout_and_stderr_v5.txt", "w")
    os.dup2(out.fileno(), 1); os.dup2(out.fileno(), 2); os.dup2(os.open(os.devnull, os.O_RDONLY), 0)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
FIG.mkdir(exist_ok=True)
LOG = open(LOGS / "run_log_v5.txt", "w")
def say(s=""):
    print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
say(f"started {datetime.datetime.now():%Y-%m-%d %H:%M:%S}; program sha256 {sha(__file__)}; pid {os.getpid()}, parent {os.getppid()}")
say(f"matplotlib {matplotlib.__version__}")
plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["svg.fonttype"] = "path"
INK, SUB, GRID = "#222222", "#666666", "#e8e8e8"; COL = {"1": "#0072B2", "2": "#E69F00", "3": "#009E73", "4": "#D55E00", "HE": "#0072B2", "HS": "#D55E00", "HL": "#009E73"}
def num(s): return float("nan") if s in ("none", "-inf", "nan") else float(s)
def style(x):
    x.grid(color=GRID, lw=.7); x.tick_params(labelsize=9, colors=SUB); [x.spines[z].set_visible(False) for z in ("top", "right")]; [x.spines[z].set_color("#bbbbbb") for z in ("left", "bottom")]; x.set_xlabel("step", fontsize=10, color=SUB)

t14 = V7 / "runs" / "packed_rotating_levels_20261225" / "tables" / "figure_14_lines.tsv"
t15 = V7 / "runs" / "quaternion_level_20261225" / "tables" / "figure_15_lines.tsv"
say(f"read {t14.name} sha256 {sha(t14)}"); say(f"read {t15.name} sha256 {sha(t15)}")
A = collections.OrderedDict()
for r in csv.DictReader(open(t14, encoding="utf-8"), delimiter="\t"):
    A.setdefault(r["rotating_levels"], ([], []))
    A[r["rotating_levels"]][0].append(int(r["tau"])); A[r["rotating_levels"]][1].append(num(r["log2_share_outside_the_product"]))
B = collections.OrderedDict()
for r in csv.DictReader(open(t15, encoding="utf-8"), delimiter="\t"):
    k = (r["state"], r["disturbance"]); B.setdefault(k, ([], [], []))
    B[k][0].append(int(r["tau"])); B[k][1].append(num(r["x1"])); B[k][2].append(num(r["log2_off_left_multiplication"]))
say(f"   figure 14 table: series {list(A)}; points {[len(v[0]) for v in A.values()]}")
say(f"   figure 15 table: series {list(B)}; points {[len(v[0]) for v in B.values()]}")
assert list(A) == ["1", "2", "3", "4"] and len(B) == 6

def save(fig, stem):
    for ext in ("png", "svg"):
        p = FIG / f"{stem}.{ext}"; fig.savefig(p, dpi=160); say(f"   written figures_v5/{p.name}")
    plt.close(fig)

fig, x = plt.subplots(figsize=(9, 4.8))
for k in "1234":
    T, V = A[k]; x.plot(T, V, color=COL[k], lw=2, label=f"{k} rotating level" + ("s" if k != "1" else "")); x.annotate(k, (T[-1], V[-1]), xytext=(6, {"1": 0, "2": -9, "3": 0, "4": 7}[k]), textcoords="offset points", fontsize=10, color=INK, va="center")
style(x); x.set_xlim(0, 240); x.set_ylim(-50, 3); x.set_ylabel("log2 of the share outside the product of levels", fontsize=10, color=SUB); x.legend(frameon=False, fontsize=9.5, loc="center right")
x.set_title("Complex-number version, N = 32, disturbance 2⁻¹⁴:\none rotating level keeps the form, two or more lose it in 15–17 steps", loc="left", fontsize=11.5, color=INK)
x.text(238, -3.5, "0.5, 0.75, 0.887", fontsize=9, color=SUB, ha="right"); fig.tight_layout()
save(fig, "figure_14_complex_version_share_outside_the_product_of_levels_20261225_title_on_two_lines_en")

fig, (u, v) = plt.subplots(2, 1, figsize=(9, 7.6)); nm = {"HE": "no offset", "HS": "small offset", "HL": "large offset"}
for s in ("HE", "HS", "HL"):
    for d in ("none", "c14"):
        T, X, O = B[(s, d)]; ls = "-" if d == "c14" else (0, (2, 2)); lab = f"{nm[s]}, " + ("disturbed" if d == "c14" else "not disturbed")
        u.plot(T, X, color=COL[s], lw=2 if d == "c14" else 1.4, ls=ls, label=lab)
        if d == "c14":
            v.plot(T, O, color=COL[s], lw=2, label=nm[s])
for a in (u, v):
    style(a)
u.set_xlim(0, 240); v.set_xlim(0, 60); v.set_ylim(-34, 3); v.legend(frameon=False, fontsize=9, loc="lower right"); u.set_ylim(0.4, 1.01); u.set_ylabel("largest share of the eigenvalues", fontsize=10, color=SUB); u.legend(frameon=False, fontsize=9, loc="lower right", ncol=2)
v.set_ylabel("log2 of the distance from the left-multiplication form", fontsize=10, color=SUB)
u.set_title("Quaternion version, N = 16: with a disturbance of 2⁻¹⁴\nthe four plates become multiples of one matrix within 20 to 40 steps", loc="left", fontsize=11.5, color=INK)
v.set_title("Disturbed runs, first 60 steps: the distance from the form of left multiplication\ngrows about 3 bits a step and the form is lost at steps 13 to 20", loc="left", fontsize=10.5, color=INK)
fig.tight_layout()
save(fig, "figure_15_quaternion_version_largest_share_and_left_multiplication_form_20261225_titles_on_two_lines_en")
with open(HERE / "sha256_v5.tsv", "w") as f:
    f.write("sha256\tfile\n")
    for p in sorted(FIG.iterdir()): f.write(f"{sha(p)}\tfigures_v5/{p.name}\n")
    f.write(f"{sha(__file__)}\t{Path(__file__).name}\n")
say(f"finished {datetime.datetime.now():%Y-%m-%d %H:%M:%S}: ok")
