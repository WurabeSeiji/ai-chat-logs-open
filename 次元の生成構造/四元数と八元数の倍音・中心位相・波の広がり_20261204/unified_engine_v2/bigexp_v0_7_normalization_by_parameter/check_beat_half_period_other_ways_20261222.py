#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""確認：うなりの半周期を、山谷の探し方によらない方法でも読む。readout.tsv だけを読む。2026-12-22
a. 山谷の判定の幅を ±60, ±100, ±150, ±200 歩に変える（平均の幅 20 歩）  b. 粒の外の割合（対数、20 歩平均）のフーリエ変換の強い周期
c. 最初の山の位置を、2^-14 と 2^-10 で比べる。乱れの 1 次に反比例するなら 16 倍、2 次なら 256 倍
出力: runs/one_pair_none_6000_steps_20261222/check_beat.txt"""
import csv, importlib, numpy as np
M = importlib.import_module("readout_2_one_pair_6000_steps_beat_half_period_and_growth_of_the_whole_size_20261222"); R = list(csv.DictReader(open(M.OUT / "readout.tsv"), delimiter="\t")); out, first = [], {}
for nm in ("2p14", "2p10"):
    t, o = (np.array([float(r[k]) for r in R if r["run"].endswith(nm)]) for k in ("tau", "outside")); b = np.arange(100, 6000, 20); y = np.array([np.log(o[(t >= a) & (t < a + 20)]).mean() for a in b]); x = b + 10.
    for w in (60, 100, 150, 200):
        k = [i for i in range(len(x)) if x[0] + w <= x[i] <= x[-1] - w]; near = lambda i: np.abs(x - x[i]) <= w; P = []
        for i in k:
            q = "peak" if y[i] == y[near(i)].max() else "valley" if y[i] == y[near(i)].min() else None
            if q and P and P[-1][1] == q:
                if (y[i] > P[-1][2]) == (q == "peak"): P[-1] = (x[i], q, y[i])
            elif q and (not P or abs(y[i] - P[-1][2]) > .05): P.append((x[i], q, y[i]))
        d = np.diff([p[0] for p in P]); out.append(f"{nm} window {w}: {len(P)} turns, first {P[0][1] + ' ' + str(int(P[0][0])) if P else '-'}, half periods median {np.median(d) if len(d) else '-'} : {[int(v) for v in d]}")
        if w == 100 and P: first[nm] = next(p[0] for p in P if p[1] == "peak")
    z = np.abs(np.fft.rfft((y - np.polyval(np.polyfit(x, y, 1), x)) * np.hanning(len(y)))) ** 2; f = np.fft.rfftfreq(len(y), 20); i = np.argsort(z[1:])[::-1][:8] + 1; out.append(f"{nm} strongest periods (steps): " + ", ".join(f"{1 / f[j]:.0f} ({z[j] / z[1:].sum():.2f})" for j in i))
out.append(f"first peak: {first}; ratio {first['2p14'] / first['2p10']:.2f} (16 = inversely proportional to the disturbance)")
print("\n".join(out)); (M.OUT / "check_beat.txt").write_text("\n".join(out) + "\n")
