#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""図：びっちり詰めた 8×8×8 で 3 つの隣を g 倍にしたときの、g の次数ごとの重み（偶数・奇数）と円周上の形。τ = 1〜5。2026-12-20

入力（計算はしない。次の解析の出力を読んで描くだけ）:
  results/analysis_n8_packed_8x8x8_three_neighbours_of_cell_000_times_g_every_cell_as_exact_polynomial_in_the_seed_factor_g_
          powers_present_even_and_odd_parts_and_profile_on_the_circle_g_exp_i_theta_20261220_coefficients.tsv / _profile.tsv / _cells.tsv
描くもの（歩 τ ごとに 2 枚）:
  上: マス (1,0,0)（種を置いたマスの 1 つ）と物差しのマス (7,7,7) の、次数 k ごとの重み b_k / x(1)。k = 0〜10 だけ表示
      （出ている次数の範囲と、表示した範囲の重みの合計は枠の上に書く）。偶数と奇数で色を分ける。
  下: 円周上の形 |x(e^{iθ})| / |x(1)|、θ = −180°〜180°。同じ 2 マス。半分の高さに線。
出力: results/<このファイル名>.png / .svg（横長）、_portrait_for_phone.png / .svg（縦長）、.txt（実行記録）
使い方: python3 このファイル
"""
import collections, csv, hashlib, pathlib, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "results" / "analysis_n8_packed_8x8x8_three_neighbours_of_cell_000_times_g_every_cell_as_exact_polynomial_in_the_seed_factor_g_powers_present_even_and_odd_parts_and_profile_on_the_circle_g_exp_i_theta_20261220"
OUT = HERE / "results" / pathlib.Path(__file__).stem
CELLS = ((1, 0, 0), (7, 7, 7))
NAMES = {(1, 0, 0): "cell (1,0,0), seeded", (7, 7, 7): "cell (7,7,7), ruler"}
EVEN, ODD = "#257de0", "#f47230"
LINE = {(1, 0, 0): "#1b1b1b", (7, 7, 7): "#00a383"}
INK, GRID = "#333333", "#dddddd"
KMAX = 10


def read(suffix):
    with open(str(SRC) + suffix, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    coef, prof, info = collections.defaultdict(dict), collections.defaultdict(list), {}
    for r in read("_coefficients.tsv"):
        coef[(int(r["tau"]), (int(r["i"]), int(r["j"]), int(r["k"])))][int(r["power"])] = float(r["b_over_x1"])
    for r in read("_profile.tsv"):
        prof[(int(r["tau"]), (int(r["i"]), int(r["j"]), int(r["k"])))].append((float(r["theta_deg"]), float(r["abs_x_over_abs_x1"])))
    for r in read("_cells.tsv"):
        info[(int(r["tau"]), (int(r["i"]), int(r["j"]), int(r["k"])))] = r
    taus = sorted({t for t, _ in coef})
    log = [f"input: {SRC.name}_coefficients.tsv / _profile.tsv / _cells.tsv"]
    for suffix in ("_coefficients.tsv", "_profile.tsv", "_cells.tsv"):
        log.append(f"  sha256 {suffix}: {hashlib.sha256(pathlib.Path(str(SRC) + suffix).read_bytes()).hexdigest()}")
    for portrait in (False, True):
        if portrait:
            fig, axes = plt.subplots(len(taus), 2, figsize=(7.2, 2.5 * len(taus) + 1.3))
            pairs = [(axes[n][0], axes[n][1]) for n in range(len(taus))]
        else:
            fig, axes = plt.subplots(2, len(taus), figsize=(3.3 * len(taus), 6.6))
            pairs = [(axes[0][n], axes[1][n]) for n in range(len(taus))]
        for (top, bot), tau in zip(pairs, taus):
            w = 0.4
            for n, c in enumerate(CELLS):
                co = coef[(tau, c)]
                ks = [k for k in range(KMAX + 1) if k in co]
                top.bar([k + (n - 0.5) * w for k in ks], [co[k] for k in ks], width=w * 0.9,
                        color=[EVEN if k % 2 == 0 else ODD for k in ks], alpha=1.0 if n == 0 else 0.45, linewidth=0)
                if not portrait or c == CELLS[0]:
                    pass
                shown = sum(co.get(k, 0.0) for k in range(KMAX + 1))
                if portrait is False:
                    log.append(f"tau {tau} {c}: powers {info[(tau, c)]['lowest_power']}..{info[(tau, c)]['highest_power']}, weight shown in k = 0..{KMAX}: {shown:.12g}, odd side {info[(tau, c)]['odd_side_O_over_E_plus_O']}, |x(-1)|/|x(1)| {info[(tau, c)]['abs_x_at_minus_1_over_abs_x_at_1']}")
                pts = sorted(((th - 360.0 if th > 180.0 else th), v) for th, v in prof[(tau, c)])
                pts.append((180.0, pts[0][1]) if pts[0][0] == -179.5 else pts[-1])
                bot.plot([p[0] for p in pts], [p[1] for p in pts], color=LINE[c], linewidth=2, label=NAMES[c])
            i0 = info[(tau, CELLS[0])]
            top.set_title(f"tau = {tau}   powers 0..{i0['highest_power']} present\nodd side O/(E+O) = {float(i0['odd_side_O_over_E_plus_O']):.3f}", fontsize=10, color=INK)
            top.set_xlim(-0.7, KMAX + 0.7); top.set_ylim(0, 1.0)
            top.set_xticks(range(0, KMAX + 1, 2))
            top.set_xlabel("power k of g  (shown: 0..%d)" % KMAX, fontsize=9, color=INK)
            bot.axhline(0.5, color="#999999", linewidth=1, linestyle=(0, (4, 3)))
            bot.set_xlim(-180, 180); bot.set_ylim(0, 1.05)
            bot.set_xticks([-180, -90, 0, 90, 180])
            bot.set_xlabel("theta (deg),  g = exp(i theta)", fontsize=9, color=INK)
            bot.set_title(f"tau = {tau}   value half a turn away = {float(i0['abs_x_at_minus_1_over_abs_x_at_1']):.3f}", fontsize=10, color=INK)
            for ax in (top, bot):
                ax.grid(axis="y", color=GRID, linewidth=0.8); ax.set_axisbelow(True)
                ax.tick_params(colors=INK, labelsize=8)
                for s in ("top", "right"):
                    ax.spines[s].set_visible(False)
                for s in ("left", "bottom"):
                    ax.spines[s].set_color("#999999")
        pairs[0][0].set_ylabel("weight  b_k / x(1)", fontsize=9, color=INK)
        pairs[0][1].set_ylabel("|x(g)| / |x(1)|", fontsize=9, color=INK)
        handles = [plt.Rectangle((0, 0), 1, 1, color=EVEN), plt.Rectangle((0, 0), 1, 1, color=ODD),
                   plt.Rectangle((0, 0), 1, 1, color="#888888"), plt.Rectangle((0, 0), 1, 1, color="#888888", alpha=0.45),
                   plt.Line2D([0], [0], color=LINE[CELLS[0]], linewidth=2), plt.Line2D([0], [0], color=LINE[CELLS[1]], linewidth=2)]
        labels = ["even power", "odd power", "bars: cell (1,0,0), seeded", "bars (pale): cell (7,7,7), ruler", "line: cell (1,0,0)", "line: cell (7,7,7)"]
        fig.legend(handles, labels, loc="lower center", ncol=3 if portrait else 6, fontsize=8.5, frameon=False, labelcolor=INK)
        title = "N = 8 packed with array 1, three neighbours of cell (0,0,0) times g: every cell is an exact polynomial in g"
        sub = "weight of each power of g (even / odd), and the shape on the circle g = exp(i theta); dashed line = half height"
        if portrait:
            fig.suptitle("N = 8 packed, three neighbours of (0,0,0) times g:\nevery cell as an exact polynomial in g.  Left: weight of each power.\nRight: shape on the circle g = exp(i theta); dashed = half height", fontsize=10, color=INK)
            fig.tight_layout(rect=(0, 0.045, 1, 0.94))
        else:
            fig.suptitle(title + "\n" + sub, fontsize=11, color=INK)
            fig.tight_layout(rect=(0, 0.05, 1, 0.93))
        name = str(OUT) + ("_portrait_for_phone" if portrait else "")
        fig.savefig(name + ".png", dpi=170); fig.savefig(name + ".svg")
        plt.close(fig)
        log.append(f"written: {pathlib.Path(name).name}.png / .svg")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log))


if __name__ == "__main__":
    main()
