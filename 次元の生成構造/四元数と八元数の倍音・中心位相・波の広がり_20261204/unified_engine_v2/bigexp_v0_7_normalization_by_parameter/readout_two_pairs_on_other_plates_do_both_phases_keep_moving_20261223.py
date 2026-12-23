#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：同じ 2 つの位置に、板 0..3 と板 4..7 で置いた粒 2 つ（none__two_pairs。引数 two_pairs_no_disturbance で乱れなしの対照）。状態は変えない。2026-12-23
粒ごとに（行きと帰りの塊の場所は 1 歩ごとに入れ替わるので、大きいほうを読む）:
  main  : 行き（単位 1）× 帰り（単位 j を外す）の積の、大きい固有値 2 つの角の絶対値（度）。大きいほうの 1e-6 倍より小さい固有値は使わない（塊が 1 方向になると角は 0 か 180 だけになる）
  sv    : 行きの塊の特異値の二乗の割合
  share : 二乗和の割合（全体を 1 とする）
  low   : 位相が動いているかの判定用。2 歩前との差 |main(t) − main(t−2)|
2 つの間:
  diff  : 帰りの塊どうしの積 C1 C2ᵀ の、大きい固有値 2 つの角（始めは arccos(3/5·5/13 + 4/5·12/13)）
  g     : log2(|Tri(T)|/|T|³)（trajectory.tsv）
出力: runs/one_pair_3_controls_6000_steps_20261223/readout_two_pairs.tsv、readout_two_pairs.txt
"""
import csv, importlib, sys
import numpy as np
R6 = importlib.import_module("readout_6_one_pair_form_phase_strength_outside_20261222"); B = R6.RUN.HERE / "runs" / "one_pair_3_controls_6000_steps_20261223"; NAME = sys.argv[1] if len(sys.argv) > 1 else "two_pairs"; d = B / f"none__{NAME}"; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def ang(A):
    v = np.linalg.eigvals(A); v = v[np.argsort(-np.abs(v))][:2]; v = v[np.abs(v) > 1e-6 * np.abs(v[0])]; return float(np.degrees(np.abs(np.angle(v))).max())


q = list(csv.DictReader(open(d / "trajectory.tsv"), delimiter="\t")); k, n = (np.array([float(x[a]) for x in q]) for a in ("k_tri", "norm_log2")); g = k[1:] + n[1:] - 3 * n[:-1]
D, rows = {}, ["tau\tshare1\tshare2\toutside\tmain1\tmain2\tdiff\t" + "\t".join(f"sv{p}_{i}" for p in (1, 2) for i in range(4))]
for t in sorted(int(p.stem[-6:]) for p in (d / "states").glob("*.tri2")):
    M = R6.st(d, t); f, b = M[:8, 0:4, 4:8], M[:8, 4:8, 0:4]; m, sh, sv, C = [], [], [], []
    for o in (0, 4):
        x, y = (f, b) if np.linalg.norm(f[o]) > np.linalg.norm(b[o]) else (b, f); m.append(ang(x[o] @ y[o + 2] @ R6.E2.T)); C.append(y[o + 2]); w = np.linalg.svd(x[o], compute_uv=False) ** 2; sv.append(w / w.sum()); sh.append(sum((z[o + p] ** 2).sum() for p, z in enumerate((x, x, y, y))))
    D[t] = (sh, 1 - sum(sh), m, ang(C[0] @ C[1].T), sv); rows.append(f"{t}\t" + "\t".join(f"{x:.9g}" for x in (*sh, 1 - sum(sh), *m, D[t][3], *sv[0], *sv[1])))
T = sorted(D)
for t in T:
    if t in (0, 1, 2, 5, 10, 15, 20, 30, 40, 50, 60, 70, 80, 90, 100, 101) or (t > 101 and t % 250 < 2 and t < 5901) or t > 5994:
        s, o, m, df, sv = D[t]; say(f"  {t:5d}: share {s[0]:.4f} {s[1]:.4f} outside {o:.1e}  main {m[0]:8.3f} {m[1]:8.3f}  diff {df:8.3f}  sv1 " + " ".join(f"{x:.3f}" for x in sv[0]) + "  sv2 " + " ".join(f"{x:.3f}" for x in sv[1]) + (f"  log2g {g[t]:.5f}" if t < len(g) else ""))
z = [t for t in T if t >= 5900]
for p in (0, 1):
    a = np.array([D[t][2][p] for t in z]); say(f"  pair {p + 1}, last 100 steps: angle {a.min():.4f}..{a.max():.4f}, distinct (0.01 deg) {len(set(np.round(a, 2)))} of {len(a)}, change in 1 step (mean) {np.abs(np.diff(a)).mean():.3g}, in 2 steps (mean, max) {np.abs(a[2:] - a[:-2]).mean():.3g} {np.abs(a[2:] - a[:-2]).max():.3g}")
def dist(a, b):
    X, Y = R6.st(d, a), R6.st(d, b); return 2 * np.degrees(np.arcsin(min(1, min(np.linalg.norm(X - Y), np.linalg.norm(X + Y)) / 2)))


say("  angle of the whole state (sign and size removed, deg) to the state 1 and 2 steps before: " + ", ".join(f"step {t}: {dist(t, t - 1):.2e} / {dist(t, t - 2):.2e}" for t in (100, 5902, 6000)) + f"; step 250 to 6000: {dist(250, 6000):.2e}")
say(f"  log2 g leaves -3.022..-3.024 by 0.01 at step {next((t for t in range(len(g)) if abs(g[t] + 3.0229) > .011), None)}, by 0.5 at step {next((t for t in range(len(g)) if abs(g[t] + 3.0229) > .5), None)}; within 1e-6 of its last value from step {max([t for t in range(len(g)) if abs(g[t] - g[-1]) > 1e-6] or [-1]) + 1}")
say("  number of directions of the whole state larger than 1e-9 (i, j, k): " + "; ".join(f"step {t}: " + ",".join(str(int((lambda w: (w > 1e-9 * w[0]).sum())(np.linalg.svd(np.moveaxis(R6.st(d, t), x, 0).reshape(12, -1), compute_uv=False)))) for x in (1, 0, 2)) for t in (0, 100, 250, 6000)))
(B / f"readout_{NAME}.tsv").write_text("\n".join(rows) + "\n"); (B / f"readout_{NAME}.txt").write_text("\n".join(TXT) + "\n")
