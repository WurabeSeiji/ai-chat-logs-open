#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：正規化なしの粒 2 本（6,000 歩）。発展方向の長いうなりと、全体の大きさ R の発散。状態は変えない。2026-12-22
1. 保存した歩ごと: 粒の外の割合、形の崩れ、板の強さ、位相の角 Ω（readout_6_… の one をそのまま使う）
2. 全部の歩: log2 g(τ) = k_tri(τ+1) + norm_log2(τ+1) − 3 norm_log2(τ)（trajectory.tsv。g = |Tri(T)|/|T|³。無傷の粒は −3）。1 歩の発散の速さのうち、形だけで決まる分
3. R の発散: log2 R(τ+1) = 3 log2 R(τ) + log2 g(τ)。つり合い（log2 R = −log2 g / 2）からのずれは毎歩 3 倍。E_bitlen（2^E の E の桁数）の伸びから 1 歩の倍率を読む
4. うなり: 粒の外の割合（50 歩ごとの平均、対数）の山と谷。山 = 前後 150 歩でいちばん大きい所、谷 = 同じくいちばん小さい所で、隣の山谷との差が 5 % を超えるもの。半周期 = 山と谷の間隔
出力: runs/one_pair_none_6000_steps_20261222/readout.tsv、readout_g_every_step.tsv、readout_summary.txt、figures/figure_2_one_pair_6000_steps_20261222.png（英語 _en）
"""
import csv, importlib, multiprocessing as mpx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
R6 = importlib.import_module("readout_6_one_pair_form_phase_strength_outside_20261222"); H = R6.RUN.HERE; OUT = H / "runs" / "one_pair_none_6000_steps_20261222"; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def turns(t, y):
    k = [i for i in range(len(y)) if t[i] >= 150 and t[i] <= t[-1] - 150]; w = lambda i: np.abs(t - t[i]) <= 150
    c = [(t[i], y[i], "peak") for i in k if y[i] == y[w(i)].max()] + [(t[i], y[i], "valley") for i in k if y[i] == y[w(i)].min()]; out = []
    for p in sorted(c):
        if out and out[-1][2] == p[2]:
            if (p[1] > out[-1][1]) == (p[2] == "peak"):
                out[-1] = p
        elif not out or abs(np.log(p[1] / out[-1][1])) > .05:
            out.append(p)
    return out


def main():
    A, rows, gr = {}, ["run\ttau\toutside\tshape\tplate_min\tplate_max\tOmega_deg\tstep2_deg"], ["run\ttau\tlog2_g\tE_bitlen"]
    with mpx.Pool(7) as p:
        for nm in ("2p14", "2p10"):
            d = OUT / f"none__{nm}"; ts = sorted(int(x.stem[-6:]) for x in (d / "states").glob("*.tri2")); S = set(ts); R = p.map(R6.one, [(d, t, t - 2 in S) for t in ts], chunksize=8); rows += [d.name + "\t" + "\t".join(f"{x:.9g}" for x in r[:7]) for r in R]
            q = list(csv.DictReader(open(d / "trajectory.tsv"), delimiter="\t")); k, n, e = (np.array([float(x[c]) for x in q]) for c in ("k_tri", "norm_log2", "E_bitlen")); g = k[1:] + n[1:] - 3 * n[:-1]; gr += [f"{d.name}\t{t}\t{x:.12g}\t{int(y)}" for t, (x, y) in enumerate(zip(g, e))]
            t, o, sh = (np.array([r[c] for r in R]) for c in (0, 1, 2)); b = np.arange(100, 6000, 50); f = lambda y: np.array([y[(t >= a) & (t < a + 50)].mean() for a in b]); tb, ob, sb = b + 25., f(o), f(sh); gb = np.array([g[a:a + 50].mean() for a in b]); A[nm] = (t, o, sh, tb, ob, sb, gb, g)
            say(f"\n{d.name}"); om = np.array([r[5] for r in R]); z = t > 5900; say(f"  last 100 steps: Omega {om[z].min():.2f}..{om[z].max():.2f}, mean change in 1 step {np.abs(np.diff(om[z])).mean():.1f}; outside {o[z].max():.2e}; shape {sh[z].max():.2e}; plates {min(r[3] for r in R):.5f}..{max(r[4] for r in R):.5f} over the run")
            say("  outside / shape / log2 g + 3 (means of 50 steps from): " + "  ".join(f"{int(b[i])}: {ob[i]:.2e} / {sb[i]:.1e} / {gb[i] + 3:.1e}" for i in range(0, len(b), 6)))
            T = turns(tb, ob); say("  peaks and valleys of outside: " + (", ".join(f"{a[2]} {a[0]:.0f} ({a[1]:.2e})" for a in T) or "none")); say("  half periods: " + (", ".join(f"{y[0] - x[0]:.0f}" for x, y in zip(T, T[1:])) or "not seen"))
            s = np.polyfit(np.arange(1000, len(e)), e[1000:], 1)[0]; say(f"  R: digits of E grow by {s:.6f} bits per step (log2 3 = {np.log2(3):.6f}); log2 g + 3 over all steps {g.min() + 3:.2e}..{g.max() + 3:.2e}; correlation of log(outside) and log2 g (means of 50 steps) {np.corrcoef(np.log(ob), gb)[0, 1]:.3f}")
    (OUT / "readout.tsv").write_text("\n".join(rows) + "\n"); (OUT / "readout_g_every_step.tsv").write_text("\n".join(gr) + "\n"); (OUT / "readout_summary.txt").write_text("\n".join(TXT) + "\n")
    plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False
    for en in (False, True):
        fig, ax = plt.subplots(3, 2, figsize=(13, 8.5), sharex=True)
        for c, nm in enumerate(("2p14", "2p10")):
            t, o, sh, tb, ob, sb, gb, g = A[nm]; ex = "2⁻¹⁴" if nm == "2p14" else "2⁻¹⁰"
            for r, (y, yb, l) in enumerate(((o, ob, "share outside the pair" if en else "粒の外の割合"), (sh, sb, "distortion of the blocks" if en else "形の崩れ"), (g + 3, gb + 3, "log2 g + 3 (0 = intact)" if en else "1 歩の伸び log2 g + 3（0 = 無傷の粒）"))):
                a = ax[r, c]; x = t if r < 2 else np.arange(len(g)); a.plot(x, y, color="#b9d3f3", lw=.7); a.plot(tb, yb, color="#257de0", lw=2); a.set_title(l, loc="left", fontsize=10.5, color="#191919"); a.grid(color="#e8e8e8", lw=.7); a.tick_params(labelsize=9, colors="#666666"); a.set_xlim(0, 6000); a.yaxis.set_major_formatter(lambda v, _: f"{v:.3g}")
                lo, hi = np.percentile(y[100:], [0, 100]); a.set_ylim(lo - .05 * (hi - lo), hi + .05 * (hi - lo))
                for s, v in a.spines.items():
                    v.set_visible(s in ("left", "bottom")); v.set_color("#bbbbbb")
            ax[0, c].text(0, 1.2, ("disturbance outside " if en else "粒の外に乱れ ") + ex, transform=ax[0, c].transAxes, fontsize=12.5, fontweight="bold", color="#191919"); ax[2, c].set_xlabel("step τ" if en else "歩 τ", color="#666666")
        fig.tight_layout(); p = H / "figures" / f"figure_2_one_pair_6000_steps_20261222{'_en' if en else ''}.png"; fig.savefig(p, dpi=130, facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    main()
