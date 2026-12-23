#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ、塊の中と外の両方に乱れを入れた 4 本（2^-14, 2^-12, 2^-11, 2^-10）を同じ測り方で並べて読む。状態は変えない。2026-12-24
測り方は前の 2 つのプログラムの関数をそのまま使う:
  rest    : 合わない残り（analysis_one_pair_second_order_… の rest_of_run。720 席の全体）
  broken, outside, Omega, plate : readout_one_pair_disturbance_inside_and_outside_against_… の one
式（2 次のゆっくりした式）は c → s c, n → n / s で変わらない。だから「残り ÷ 乱れの強さ」を「歩 × 乱れの強さ」で描くと、式の線は 1 本になる。走行がこの線から外れるところが、3 次以上の効き。
山の定義: 保存した歩の前後 25 歩の平均について、前の谷から 1.2 倍以上に上がり、そのあと 1.2 倍以上下がった最大。粒の形を失ったあとは数えない。
0・1 歩目は、1 歩で 0 になる 480 の向きの分が残っているので、山と式との比較には入れない（analysis_one_pair_second_order_… と同じ）。
失った歩: broken が測れない（nan）最初の歩。
出力: runs/one_pair_inside_and_outside_2p12_2p11_6000_steps_20261224/readout.tsv, readout_summary.txt、figures/figure_8_one_pair_four_strengths_20261224.png（英語 _en）
引数 test: 保存した歩を 40 おきに読み、書き出さない。
"""
import importlib, multiprocessing as mpx, sys
import numpy as np
B = importlib.import_module("readout_one_pair_disturbance_inside_and_outside_against_outside_only_broken_part_phase_6000_steps_20261224"); A = importlib.import_module("analysis_one_pair_second_order_averaged_over_the_phase_slow_equation_against_the_runs_20261224")
H = B.H; NEW, OLD = H / "runs/one_pair_inside_and_outside_2p12_2p11_6000_steps_20261224", H / "runs/one_pair_inside_and_outside_6000_steps_20261224"; RUNS = {-14: OLD / "none__2p14", -12: NEW / "none__2p12", -11: NEW / "none__2p11", -10: OLD / "none__2p10"}; TXT = []; UP = 1.2


def say(s):
    TXT.append(s); print(s, flush=True)


def one(a):
    r = B.one(a); return (*r, A.rest_of_run(a[:2])[1])


def peaks(t, y):
    """(谷の歩, 谷の値, 山の歩, 山の値)。最後の、下がりきっていない上がりは open"""
    out, lo, hi = [], 0, None
    for i in range(len(y)):
        if hi is None:
            if y[i] < y[lo]:
                lo = i
            elif y[i] > UP * y[lo]:
                hi = i
        elif y[i] > y[hi]:
            hi = i
        elif y[i] < y[hi] / UP:
            out.append((t[lo], y[lo], t[hi], y[hi])); lo, hi = i, None
    return out, None if hi is None else (t[lo], y[lo], t[hi], y[hi])


def main(test=False):
    z = np.load(A.OUT / "coefficients.npz"); sec = A.first_order(); U, ls, _ = A.split(sec); assert (ls == z["ls"]).all()
    Q, W = z["Q"], z["W"]; c = A.start(sec, U, ls, -10, True); eq = np.array(A.solve(Q, W, c, 6000, 1.25)); eq2 = np.array(A.solve(Q, W, c, 6000, 2.5)); m = min(len(eq) // 2, len(eq2)); say(f"slow equation (for 2^-10; other strengths by scaling): last step {eq[-1, 0]:g}; two step sizes differ by {np.abs(eq[:2 * m:2, 1] / eq2[:m, 1] - 1).max():.1e}")
    pe, oe = peaks(eq[:, 0], eq[:, 1]); s = 2. ** -10; say("  its peaks, step x strength (rest / strength): " + "  ".join(f"{p[2] * s:.3f} ({p[3] / s:.1f})" for p in pe)); rows, D = ["strength_log2\ttau\toutside\tshape\tplate_min\tplate_max\tOmega_deg\tstep2_deg\tbroken\tfit_rest\trest"], {}
    with mpx.Pool(7) as pool:
        for e, d in RUNS.items():
            assert (d / "done.json").exists(); ts = sorted(int(x.stem[-6:]) for x in (d / "states").glob("*.tri2")); S = set(ts); ts = ts[::40] if test else ts
            r = np.array(pool.map(one, [(d, t, t - 2 in S) for t in ts], chunksize=8), float); s = 2. ** e; rows += [f"{e}\t" + "\t".join(f"{x:.9g}" for x in q) for q in r]; t, o, om, br, rs = r[:, 0], r[:, 1], r[:, 5], r[:, 7], r[:, 9]; bad = np.isnan(br); lost = int(t[bad][0]) if bad.any() else None; ok = t < (lost or 1e9); ok &= np.isfinite(rs) & (t > 1); tt = t[ok]; mean = lambda y: np.array([y[ok][np.abs(tt - x) <= 25].mean() for x in tt]); ms, mo = mean(rs), mean(np.sqrt(o)); D[e] = (r, tt, ms, lost)
            say(f"\n2^{e}: {len(ts)} saved steps to {ts[-1]}; largest part left to fit {np.nanmax(r[:, 8]):.1e}; steps without a pair near: {int(bad.sum())}; rest not measured before the loss: {int((np.isnan(rs) & (t < (lost or 1e9))).sum())}")
            say(f"  broken: step 0 {br[0]:.3e}, largest {np.nanmax(br):.3e} at {int(t[np.nanargmax(br)])}, last {br[-1]:.3e}; outside share: step 0 {o[0]:.3e}, largest before the loss {o[ok].max():.3e} at {int(tt[o[ok].argmax()])}, last {o[-1]:.3e}; rest: step 0 {rs[0]:.3e}, largest {rs[ok].max():.3e} at {int(tt[rs[ok].argmax()])}, last {rs[-1]:.3e}; plates before the loss {r[ok, 3].min():.4f}..{r[ok, 4].max():.4f}")
            for nm, y in (("rest", ms), ("size outside", mo)):
                p, last = peaks(tt, y); say(f"  peaks of {nm} (mean of 50 steps) that came back: step (height; low before; step x strength; height / strength): " + "  ".join(f"{int(q[2])} ({q[3]:.4f}; {q[1]:.4f}; {q[2] * s:.3f}; {q[3] / s:.1f})" for q in p) + (f"; not come back by the end: from {int(last[0])} ({last[1]:.4f}) to {int(last[2])} ({last[3]:.4f})" if last else ""))
            q = np.interp(tt * s, eq[:, 0] * 2. ** -10, eq[:, 1] * 2. ** 10); w = tt * s <= eq[-1, 0] * 2. ** -10; dev = np.abs(ms / s / q - 1); say("  largest relative difference from the slow equation, to step x strength: " + "  ".join(f"{x}: {dev[w & (tt * s <= x)].max():.3f}" for x in (.1, .3, .5, 1, 1.4, 2, 2.9, 5.8) if x < tt[-1] * s + .1))
            nx = np.diff(t) == 1; dq = np.abs(np.diff(om))[nx]; t1 = t[:-1][nx]; say(f"  mean change of Omega per step in the last 100 steps {dq[t1 >= ts[-1] - 100].mean() if (t1 >= ts[-1] - 100).any() else float('nan'):.2f} deg; Omega there {om[t >= ts[-1] - 100].min():.2f}..{om[t >= ts[-1] - 100].max():.2f}")
            if lost:
                k = int(np.flatnonzero(bad)[0]); say(f"  THE PAIR IS LOST between {int(t[k - 1])} and {lost}. step / broken / outside / rest / Omega: " + "; ".join(f"{int(x[0])} / {x[7]:.3g} / {x[1]:.2e} / {x[9]:.3g} / {x[5]:.2f}" for x in r[max(0, k - 24):k + 12])); say("  1 / sqrt(outside) before it: " + "; ".join(f"{int(t[i])}: {1 / np.sqrt(o[i]):.2f}" for i in range(max(0, k - 30), k, 2)))
                for g in ts[-2:]:
                    T = B.R6.st(d, g); say(f"  step {g}: angle to the state 2 steps before {r[ts.index(g), 6]:.3g} deg; singular values above 1e-6 on each plate: " + "; ".join(f"{j}: " + " ".join(f"{v:.5f}" for v in np.linalg.svd(T[j], compute_uv=False) if v > 1e-6) for j in range(12) if np.abs(T[j]).max() > 1e-6))
    if test:
        return
    (NEW / "readout.tsv").write_text("\n".join(rows) + "\n"); (NEW / "readout_summary.txt").write_text("\n".join(TXT) + "\n"); figure(D, eq)


def figure(D, eq):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False; col, nm = {-14: "#2a78d6", -12: "#eb6834", -11: "#1baf7a", -10: "#4a3aa7"}, {-14: "2⁻¹⁴", -12: "2⁻¹²", -11: "2⁻¹¹", -10: "2⁻¹⁰"}
    for en in (False, True):
        fig, ax = plt.subplots(2, 1, figsize=(12, 8.5))
        for e, (r, t, m, lost) in D.items():
            s = 2. ** e; ax[0].plot(t, m, color=col[e], lw=1.6, label=nm[e]); ax[1].plot(t * s, m / s, color=col[e], lw=1.6, label=nm[e])
            if lost:
                ax[0].plot(t[-1], m[-1], "x", color=col[e], ms=9, mew=2); ax[0].annotate("form lost" if en else "形を失う", (t[-1], m[-1]), xytext=(-8, 6), textcoords="offset points", ha="right", fontsize=9.5, color="#444444")
        ax[1].plot(eq[:, 0] * 2. ** -10, eq[:, 1] * 2. ** 10, color="#191919", lw=1, ls=(0, (4, 3)), label="slow equation (2nd order)" if en else "ゆっくりした式（2 次）"); ax[0].set_xlim(0, 6000)
        for a, ti, xl in ((ax[0], "rest that no pair fits (pair = 1, mean of 50 steps)" if en else "合わない残り（粒の大きさ = 1、50 歩の平均）", "step τ" if en else "歩 τ"), (ax[1], "the same, divided by the strength" if en else "同じ量を、乱れの強さで割ったもの", "step × strength" if en else "歩 × 乱れの強さ")):
            a.set_yscale("log"); a.set_title(ti, loc="left", fontsize=11); a.set_xlabel(xl, color="#666666"); a.grid(color="#e8e8e8", lw=.7); a.tick_params(labelsize=9, colors="#666666"); a.legend(frameon=False, fontsize=9.5, ncol=5, loc="upper center", bbox_to_anchor=(.7, 1.13))
            for k, v in a.spines.items():
                v.set_visible(k in ("left", "bottom")); v.set_color("#bbbbbb")
        ax[1].set_xlim(0, 5.9); fig.tight_layout(); fig.savefig(H / "figures" / f"figure_8_one_pair_four_strengths_20261224{'_en' if en else ''}.png", dpi=130, facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    main("test" in sys.argv[1:])
