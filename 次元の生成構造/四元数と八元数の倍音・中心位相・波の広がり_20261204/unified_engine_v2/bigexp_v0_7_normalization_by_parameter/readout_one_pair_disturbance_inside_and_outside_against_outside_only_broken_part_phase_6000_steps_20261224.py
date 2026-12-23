#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つ、乱れを塊の中と外の両方に入れた 2 本（2^-14、2^-10）と、外だけに入れた 12/22 の 2 本を並べて読む。状態は変えない。2026-12-24
保存した歩ごと（倍精度。乱れは 1e-5 以上なので桁は足りる）:
  outside : 粒の塊の外の、二乗和の割合（readout_6_… の one をそのまま使う）
  shape   : 塊 1 つずつが「回転の定数倍」から外れる最大（同上。添字の基底の取り替えだけでも 0 でなくなる）
  broken  : 崩れ。塊の中の値を、いちばん近い粒の形（z, w は自由な四元数）、添字 i, k の基底の取り替え、板の組替えで合わせられるだけ合わせた残り。行き・帰りそれぞれ粒の大きさで割り、二乗和の平方根。
            合わせ方は、V（analysis_growth_… の「崩れでない向き」）への射影を、残りが V に直交するまで繰り返す。fit_rest は、最後に残った V の成分（0 に近ければ合っている）。合わせる計算が収まらない歩は nan（近くに粒の形が無い）
  Omega   : 行きと帰りの塊の積の回転角（度）
  plate   : 板 4 枚の強さの割合の最小と最大
比べること: broken は 1 次の計算では 1 歩でも変わらない。0 歩目と比べた比を書く。
出力: runs/one_pair_inside_and_outside_6000_steps_20261224/readout.tsv、readout_summary.txt、figures/figure_7_one_pair_inside_and_outside_20261224.png（英語 _en）
"""
import importlib, multiprocessing as mpx, sys
import numpy as np
R6 = importlib.import_module("readout_6_one_pair_form_phase_strength_outside_20261222"); G = importlib.import_module("analysis_growth_of_a_small_disturbance_inside_the_blocks_of_one_pair_and_two_pairs_first_order_proof_and_check_against_the_engine_20261224")
H = R6.RUN.HERE; NEW, OLD = H / "runs/one_pair_inside_and_outside_6000_steps_20261224", H / "runs/one_pair_none_6000_steps_20261222"; RUNS = {"outside_only__2p14": OLD / "none__2p14", "inside_and_outside__2p14": NEW / "none__2p14", "outside_only__2p10": OLD / "none__2p10", "inside_and_outside__2p10": NEW / "none__2p10"}; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def expm(X):
    Y, Z = np.eye(4), np.eye(4)
    for k in range(1, 30):
        Z = Z @ X / k; Y = Y + Z
    return Y


def broken(M, t):
    """M: 板ごとの 12×12。戻り値: 崩れ、最後に残った V の成分"""
    f, b = ((slice(0, 4), slice(4, 8)), (slice(4, 8), slice(0, 4)))[:: 1 if t % 2 == 0 else -1]; A, B = [M[p][f] for p in (0, 1)], [M[p][b] for p in (2, 3)]; s0 = 1 if t % 2 == 0 else -1; L, R = G.L, G.R
    c = lambda X, a: np.array([(L[a].dot(R[n]) * X).sum() / 4 for n in range(4)]); z, w = (s0 * c(A[0], 0) + c(A[1], 1)) / 2, (c(B[0], 2) + c(B[1], 3)) / 2; g = np.linalg.norm
    for _ in range(40):
        if not (np.isfinite(z).all() and np.isfinite(w).all() and min(g(z), g(w)) > 1e-3 and max(np.abs(np.array(A + B)).max(), 1) < 1e3):
            return float("nan"), float("nan")          # 近くに粒の形が無い
        PA, PB = G.blocks([z], [w], s0); a, b_ = g(z), g(w); W = np.concatenate([np.full(32, 1 / a), np.full(32, 1 / b_)]); r = np.concatenate([(x - y).ravel() for x, y in zip(A + B, PA + PB)]) * W; V = G.tangent(PA, PB, s0) * W[:, None]; q = np.linalg.lstsq(V, r, rcond=1e-10)[0]; rest = g(V @ q)
        if rest < 1e-13:
            break
        # tangent の列の順: z と w の 4 成分が交互、(X, Y) が交互、行きの板の回転、帰りの板の回転
        z, w = z + q[0:8:2], w + q[1:8:2]; X, Y = q[8:40:2].reshape(4, 4), q[9:40:2].reshape(4, 4); u, v = q[40], q[41]; rot = lambda S, h: [np.cos(h) * S[0] + np.sin(h) * S[1], np.cos(h) * S[1] - np.sin(h) * S[0]]
        A, B = rot(A, u), rot(B, v); A, B = [expm(-X) @ x @ expm(Y) for x in A], [expm(-Y) @ x @ expm(X) for x in B]
    return (g(r - V @ q), rest) if rest < 1e-9 else (float("nan"), float("nan"))


def one(a):
    d, t, prev = a; r = R6.one(a); x, rest = broken(R6.st(d, t), t); return (*r[:7], x, rest)


def main(test=False):
    rows, A = ["run\ttau\toutside\tshape\tplate_min\tplate_max\tOmega_deg\tstep2_deg\tbroken\tfit_rest"], {}
    with mpx.Pool(2 if test else 7) as p:
        for nm, d in RUNS.items():
            if not test and not (d / "done.json").exists():
                raise SystemExit(f"{nm}: not finished")
            ts = sorted(int(x.stem[-6:]) for x in (d / "states").glob("*.tri2")) if (d / "states").exists() else []; ts = ts[:-2][::40] if test else ts; S = set(ts)
            if not ts:
                continue
            R = np.array(p.map(one, [(d, t, t - 2 in S) for t in ts], chunksize=8), float); A[nm] = R; rows += [nm + "\t" + "\t".join(f"{x:.9g}" for x in r) for r in R]; t, o, sh, om, br = (R[:, c] for c in (0, 1, 2, 5, 7)); nx = np.diff(t) == 1; tn = np.abs(np.diff(om))[nx]; t1 = t[:-1][nx]; w = lambda y, a, tt=t: y[(tt >= a) & (tt < a + 100)]
            say(f"\n{nm}: {len(ts)} saved steps to {ts[-1]}; largest part left to fit {np.nanmax(R[:, 8]):.1e}; steps where no pair is near: {int(np.isnan(br).sum())}"); say(f"  broken part: step 0 {br[0]:.4e}; largest {np.nanmax(br):.4e} at step {int(t[np.nanargmax(br)])}, last {br[-1]:.4e}" + (f"; against step 0: smallest {np.nanmin(br) / br[0]:.4g}, largest {np.nanmax(br) / br[0]:.4g}, last {br[-1] / br[0]:.4g}" if br[0] > 1e-12 else ""))
            if np.isnan(br).any():
                k = int(np.flatnonzero(np.isnan(br))[0]); say(f"  THE PAIR IS LOST: last step with a pair near {int(t[k - 1])}, first without {int(t[k])}. Steps around it: step / broken / outside / Omega / plates: " + "; ".join(f"{int(x[0])} / {x[7]:.3g} / {x[1]:.2e} / {x[5]:.2f} / {x[3]:.4f}..{x[4]:.4f}" for x in R[max(0, k - 16):k + 14]))
                y = 1 / np.sqrt(o); say("  size of the outside against the whole, 1 / sqrt(outside), and its change per step (a straight line down to 0 means growth in proportion to the square of the size): " + "; ".join(f"{int(t[i])}: {y[i]:.2f}" + (f" ({(y[i] - y[i - 2]) / (t[i] - t[i - 2]):+.3f})") for i in range(k - 21, k, 2)))
                for q in (ts[-3], ts[-2], ts[-1]):
                    T = R6.st(d, q); big = np.argwhere(np.abs(T) > 1e-6); say(f"  step {q}: places with |value| > 1e-6 (size 1 for the whole): {len(big)} on plates {sorted(set(big[:, 0].tolist()))}; angle to the state 2 steps before {R[-1, 6] if q == ts[-1] else R[ts.index(q), 6]:.3g} deg; singular values of each plate (12x12, above 1e-6): " + "; ".join(f"{j}: " + " ".join(f"{v:.5f}" for v in np.linalg.svd(T[j], compute_uv=False) if v > 1e-6) for j in range(12) if np.abs(T[j]).max() > 1e-6))
            if not test:
                say("  from step: broken (mean of 100 steps) / outside / shape (largest) / mean change of Omega in 1 step: " + "  ".join(f"{a}: {w(br, a).mean():.3e} / {w(o, a).mean():.2e} / {w(sh, a).max():.1e} / {w(tn, a, t1).mean():.1f}" for a in (0, 100, 500, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000, 5500, 5900)))
                say(f"  plates {R[:, 3].min():.5f}..{R[:, 4].max():.5f}; Omega in the last 100 steps {w(om, 5900).min():.2f}..{w(om, 5900).max():.2f}")
    if test:
        return
    (NEW / "readout.tsv").write_text("\n".join(rows) + "\n"); (NEW / "readout_summary.txt").write_text("\n".join(TXT) + "\n"); figure(A)


def figure(A):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["Hiragino Sans", "DejaVu Sans"]; plt.rcParams["axes.unicode_minus"] = False
    for en in (False, True):
        fig, ax = plt.subplots(3, 2, figsize=(13, 9), sharex=True)
        for c, e in enumerate(("2p14", "2p10")):
            for r, (k, l) in enumerate(((7, "broken part of the blocks" if en else "塊の崩れ"), (1, "share outside the pair" if en else "粒の外の割合"), (5, "phase, last 100 steps of each 500 (deg)" if en else "位相（度）"))):
                a = ax[r, c]
                for nm, col, lab in ((f"outside_only__{e}", "#eb6834", "disturbance outside only" if en else "乱れは外だけ（12/22）"), (f"inside_and_outside__{e}", "#2a78d6", "inside and outside" if en else "乱れは中と外")):
                    R = A[nm]; a.plot(R[:, 0], R[:, k], color=col, lw=1.6 if r < 2 else 0, marker="." if r == 2 else None, ms=2.5, label=lab)
                if r == 2:
                    a.set_title("phase (deg)" if en else l, loc="left", fontsize=10.5)
                else:
                    a.set_yscale("log"); a.set_title(l, loc="left", fontsize=10.5)
                a.grid(color="#e8e8e8", lw=.7); a.tick_params(labelsize=9, colors="#666666"); a.set_xlim(0, 6000)
                for s, v in a.spines.items():
                    v.set_visible(s in ("left", "bottom")); v.set_color("#bbbbbb")
            ax[0, c].text(0, 1.17, ("disturbance " if en else "乱れ ") + ("2⁻¹⁴" if e == "2p14" else "2⁻¹⁰"), transform=ax[0, c].transAxes, fontsize=12.5, fontweight="bold", color="#191919"); ax[0, c].legend(frameon=False, fontsize=9.5); ax[2, c].set_xlabel("step τ" if en else "歩 τ", color="#666666")
        fig.tight_layout(); fig.savefig(H / "figures" / f"figure_7_one_pair_inside_and_outside_20261224{'_en' if en else ''}.png", dpi=130, facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    main("test" in sys.argv[1:])
