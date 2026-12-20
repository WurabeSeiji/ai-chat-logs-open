#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析と作図：ギチギチ 8×8×8（振幅 1/2）の種あり走行の上の段（偶数番・奇数番で分けた 8 組の和 V_p）を、3 本の添字について和と差を取って 7 つの成分に分け、
保存歩ごとに、動かない成分・入れ替わる成分・伸びる成分を出す。2026-12-20

入力: 読出し「…two_levels_upper_2x2x2_of_the_8_sums…」の _equal_eps.tsv と _different_eps.tsv（列 V_000 … V_111。p = (i mod 2, j mod 2, k mod 2)）。
私が置いた定義（申告）:
  大きさ |V_p| を使う（符号は配列 1 の並びで、Tri のたびに入れ替わる分。ここでは大きさの違いだけを見る）。
  成分 c_S = Σ_p χ_S(p) |V_p| / Σ_p |V_p|。S は添字の組（i, j, k, ij, jk, ik, ijk）、χ_S(p) は S に入る添字のうち p で奇数番のものが偶数個なら +1、奇数個なら −1。
  これは 2×2×2 の双対な読み方（和と差）を 3 本の添字に順に当てたもので、長さ 2 の和と差。8×8×8 の添字方向のフーリエ変換ではない。
  割り算は Σ|V_p| で割る 1 か所（読出しの中だけ）。乱数は使わない。
出すもの:
  偶数歩・奇数歩それぞれの c_S の表（抜き出した歩）、全歩の表（tsv）。
  切り替わり前の範囲で、各成分の最小・最大、7 成分の 2 乗和の最小・最大、c_ik が 0 を横切る歩（直線補間）、c_i が最小になる歩。
  発散の歩の見積もり: 切り替わり直前の偶数歩 3 点の 1/c_i を直線で延ばして 0 になる歩。
  1 歩ごとに符号が変わる成分（偶数歩と次の奇数歩の比較）。
図: 横軸 τ（偶数歩、切り替わりの手前まで）、縦軸 c_S × 10⁴。上が同じ種、下が違う種。
出力: results/<このファイル名>.txt、_equal_eps.tsv、_different_eps.tsv、.png / .svg、_portrait_for_phone.png / .svg
使い方: python3 このファイル
"""
import glob, hashlib, itertools, pathlib, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
SRC = "readout_n8_packed_8x8x8_amplitude_1over2_runs_two_levels_upper_2x2x2_of_the_8_sums_over_64_cells_of_equal_parity_and_lower_level_inside_each_64_pair_phases_and_deviation_at_every_saved_step_20261220"
P = list(itertools.product(range(2), repeat=3))
S = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1), (1, 1, 1)]
NAMES = ["i", "j", "k", "ij", "jk", "ik", "ijk"]
H = np.array([[(-1) ** sum(a * b for a, b in zip(s, p)) for p in P] for s in S])
COL = dict(zip(NAMES, ["#0072B2", "#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#666666"]))
INK, INK2, EDGE = "#191919", "#666666", "#c8c8c8"
SWITCH = {"equal_eps": 3841, "different_eps": 8261}   # 読出しの「下の段の 2 乗和が 1 未満の最後の保存歩」
PICK = [0, 2, 20, 200, 400, 800, 1000, 1400, 2000, 2400, 2800, 3000, 3200, 3400, 3600, 3700, 3800, 3840, 4000, 5000, 6000, 7000, 7600, 8000, 8200, 8240, 8260, 9000]


def load(run):
    src = HERE / "results" / f"{SRC}_{run}.tsv"
    d = np.loadtxt(src, skiprows=1)
    tau = d[:, 0].astype(int); V = np.abs(d[:, 1:9])
    return src, tau, (H @ V.T).T / V.sum(axis=1)[:, None]


def crossing(t, y):
    k = np.where(np.sign(y[:-1]) * np.sign(y[1:]) < 0)[0]
    return [float(t[a] - y[a] * (t[a + 1] - t[a]) / (y[a + 1] - y[a])) for a in k]


def main():
    t0 = time.time(); txt = []; data = {}
    for run in ("equal_eps", "different_eps"):
        src, tau, c = load(run); data[run] = (tau, c)
        with open(str(OUT) + f"_{run}.tsv", "w") as f:
            f.write("tau\t" + "\t".join("c_" + n for n in NAMES) + "\tsum_of_squares\n")
            for t, row in zip(tau, c):
                f.write(f"{t}\t" + "\t".join(f"{x:.12e}" for x in row) + f"\t{(row ** 2).sum():.12e}\n")
        txt += [f"== {run}   (components c_S x 1e4; switch after tau = {SWITCH[run]})", "    tau | " + " ".join(f"{n:>10s}" for n in NAMES) + " | sum of squares (x1e8)"]
        for par, label in ((0, "even steps"), (1, "odd steps")):
            txt.append(f"  {label}:")
            for t in PICK:
                i = np.where(tau == t + par)[0]
                if len(i):
                    row = c[i[0]] * 1e4
                    txt.append(f"  {t + par:5d} | " + " ".join(f"{x:10.4f}" for x in row) + f" | {(row ** 2).sum():14.4f}")
        ev = (tau % 2 == 0) & (tau <= SWITCH[run] - 1); te, ce = tau[ev], c[ev] * 1e4
        txt.append("  before the switch, even steps: minimum and maximum of each component (x1e4), and the step where it is smallest / largest")
        for n, col in zip(NAMES, ce.T):
            txt.append(f"     c_{n:3s}: min {col.min():10.4f} at tau = {te[col.argmin()]:5d}   max {col.max():10.4f} at tau = {te[col.argmax()]:5d}")
        q = (ce ** 2).sum(axis=1)
        txt.append(f"     sum of squares of the 7 components (x1e8): at tau = 0: {q[0]:.4f}; minimum {q.min():.4f} at tau = {te[q.argmin()]}")
        within = te[np.abs(q / q[0] - 1) <= 0.05]
        txt.append(f"     sum of squares stays within 5 percent of its value at tau = 0 up to tau = {within.max()} (even steps counted from 0 without a break: {bool(np.all(np.abs(q[:np.where(te == within.max())[0][0] + 1] / q[0] - 1) <= 0.05))})")
        txt.append(f"     c_ik crosses zero at tau = {[round(x, 1) for x in crossing(te, ce[:, 5])]}")
        txt.append(f"     c_ij crosses zero at tau = {[round(x, 1) for x in crossing(te, ce[:, 3])]};  c_jk crosses zero at tau = {[round(x, 1) for x in crossing(te, ce[:, 4])]};  c_i crosses zero at tau = {[round(x, 1) for x in crossing(te, ce[:, 0])]}")
        last = np.where(ev)[0][-3:]
        a, b = np.polyfit(tau[last], 1.0 / c[last, 0], 1)
        txt.append(f"     1/c_i at the last three even steps before the switch (tau = {tau[last].tolist()}): {[float(f'{1 / x:.6g}') for x in c[last, 0]]}; straight line reaches 0 at tau = {-b / a:.1f}")
        for name, k in (("c_k", 2), ("c_ik", 5)):
            a, b = np.polyfit(tau[last], 1.0 / c[last, k], 1)
            txt.append(f"     same for 1/{name}: straight line reaches 0 at tau = {-b / a:.1f}")
        i0 = np.where(tau == 2000)[0][0]; i1 = np.where(tau == 2001)[0][0]
        flips = [n for n, x, y in zip(NAMES, c[i0], c[i1]) if x * y < 0]
        txt.append(f"     components whose sign differs between tau = 2000 and tau = 2001: {flips}")
        i_end = np.where(tau == 40000)[0][0]
        txt.append("     after the switch (tau = 40000): " + " ".join(f"c_{n} = {x:.6f}" for n, x in zip(NAMES, c[i_end])))
        txt.append("     source sha256: " + hashlib.sha256(src.read_bytes()).hexdigest()); txt.append("")
    for portrait in (False, True):
        fs = 13 if portrait else 12
        fig, axs = plt.subplots(2, 1, figsize=(7.5, 13) if portrait else (14, 9.5))
        for ax, run, title in zip(axs, ("equal_eps", "different_eps"), ("equal seed (three neighbours of cell 000 times 17/16)", "different seed (times 17/16, 33/32, 65/64 along i, j, k)")):
            tau, c = data[run]; ev = (tau % 2 == 0) & (tau <= SWITCH[run] - 1); lim = 6.5
            ax.axhline(0, color=EDGE, lw=0.8)
            for n, col in zip(NAMES, (c[ev] * 1e4).T):
                ax.plot(tau[ev], col, color=COL[n], lw=2.0, label="c_" + n)
            ax.set_ylim(-lim, lim); ax.set_xlim(0, SWITCH[run])
            ax.set_title(title + f" — even steps up to the switch (tau = {SWITCH[run]})", fontsize=fs, color=INK, loc="left")
            ax.set_ylabel("component × 10⁴", fontsize=fs - 1, color=INK2); ax.tick_params(labelsize=fs - 2, colors=INK2, length=3)
            for sp in ("top", "right"): ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"): ax.spines[sp].set_color(EDGE)
            ax.legend(ncol=7 if not portrait else 4, fontsize=fs - 2, frameon=False, loc="upper left")
        axs[1].set_xlabel("step τ (label of the saved state)", fontsize=fs - 1, color=INK2)
        fig.suptitle("Packed 8×8×8, amplitude 1/2, seeded runs: the upper level (8 sums over cells of equal parity)\nsplit by sum and difference along the three indices into 7 components" if not portrait else
                     "Packed 8×8×8, seeded runs: the upper level\n(8 sums over cells of equal parity)\nsplit into 7 components by sum and difference", fontsize=fs + 2, color=INK, x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.93))
        suf = "_portrait_for_phone" if portrait else ""
        fig.savefig(str(OUT) + suf + ".png", dpi=150); fig.savefig(str(OUT) + suf + ".svg"); plt.close(fig)
    txt += ["program sha256: " + hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(), time.strftime("run at %Y-%m-%d %H:%M:%S") + f", {time.time() - t0:.1f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n"); print("\n".join(l for l in txt if l.startswith("     ") or l.startswith("==")))


if __name__ == "__main__":
    main()
