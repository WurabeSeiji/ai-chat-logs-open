#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""図：指数を位相として読んだときの、マスの回転数・その場の倍音の番号・cos の波・512 マスの足し合わせ。τ = 1〜5。2026-12-20

入力（計算はしない。次の解析の出力を読んで描くだけ）:
  results/analysis_n8_packed_8x8x8_three_neighbours_times_g_exponent_read_as_phase_turns_of_every_cell_per_turn_of_the_seed_exponent_
          local_harmonic_number_and_sum_over_the_512_cells_20261220_curves.tsv
横軸は全部、種の指数 φ = log2 g（0〜1。φ が 1 増えると種のマスの位相が 1 回転）。縦の点線は走行の種 g = 17/16。
  1 段目: マスの位相 Φ（回転数）。帯は 512 マスの最小〜最大、線はマス (1,0,0) と (7,7,7)。
  2 段目: その場の倍音の番号 n = dΦ/dφ。同じ帯と線。
  3 段目: 実数の波 cos(2πΦ)（マス (7,7,7)）と、512 マスの足し合わせ C = |Σ e^{2πiΦ}|/512。
出力: results/<このファイル名>.png / .svg（横長）、_portrait_for_phone.png / .svg（縦長）、.txt（実行記録）
使い方: python3 このファイル
"""
import collections, csv, hashlib, math, pathlib, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "results" / "analysis_n8_packed_8x8x8_three_neighbours_times_g_exponent_read_as_phase_turns_of_every_cell_per_turn_of_the_seed_exponent_local_harmonic_number_and_sum_over_the_512_cells_20261220_curves.tsv"
OUT = HERE / "results" / pathlib.Path(__file__).stem
SEED, RULER, BAND, SUM = "#1b1b1b", "#00a383", "#9ec5f4", "#f47230"
INK, GRID = "#333333", "#dddddd"
PHI0 = math.log2(17 / 16)


def main():
    d = collections.defaultdict(lambda: collections.defaultdict(list))
    with open(SRC, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for k, v in r.items():
                if k != "tau":
                    d[int(r["tau"])][k].append(float(v))
    taus = sorted(d)
    log = [f"input: {SRC.name}", f"  sha256: {hashlib.sha256(SRC.read_bytes()).hexdigest()}"]
    for portrait in (False, True):
        if portrait:
            fig, axes = plt.subplots(len(taus), 3, figsize=(9.0, 2.5 * len(taus) + 1.6))
            cols = [[axes[n][m] for m in range(3)] for n in range(len(taus))]
        else:
            fig, axes = plt.subplots(3, len(taus), figsize=(3.3 * len(taus), 9.2))
            cols = [[axes[m][n] for m in range(3)] for n in range(len(taus))]
        for (a, b, c), tau in zip(cols, taus):
            q = d[tau]; x = q["phi"]
            a.fill_between(x, q["Phi_min_over_cells"], q["Phi_max_over_cells"], color=BAND, linewidth=0)
            a.plot(x, q["Phi_1_0_0"], color=SEED, linewidth=2); a.plot(x, q["Phi_7_7_7"], color=RULER, linewidth=2)
            a.set_title(f"tau = {tau}\nturns at phi = 1: {q['Phi_min_over_cells'][-1]:.3f} .. {q['Phi_max_over_cells'][-1]:.3f}\n(every cell times g: {3 ** tau})", fontsize=9, color=INK)
            b.fill_between(x, q["n_min_over_cells"], q["n_max_over_cells"], color=BAND, linewidth=0)
            b.plot(x, q["n_1_0_0"], color=SEED, linewidth=2); b.plot(x, q["n_7_7_7"], color=RULER, linewidth=2)
            b.set_title(f"tau = {tau}   n at phi -> 0: {q['n_min_over_cells'][0]:.4f} .. {q['n_max_over_cells'][0]:.4f}", fontsize=9, color=INK)
            c.plot(x, q["cos_2pi_Phi_7_7_7"], color=RULER, linewidth=2)
            c.plot(x, q["C_sum_over_512_cells"], color=SUM, linewidth=2)
            c.set_ylim(-1.08, 1.08)
            c.set_title(f"tau = {tau}   sum over cells at phi = 1: {q['C_sum_over_512_cells'][-1]:.4f}", fontsize=9, color=INK)
            a.set_ylim(bottom=min(0, min(q["Phi_min_over_cells"])) - 0.01); b.set_ylim(bottom=min(0, min(q["n_min_over_cells"])) - 0.01)
            for ax in (a, b, c):
                ax.axvline(PHI0, color="#999999", linewidth=1, linestyle=(0, (4, 3)))
                ax.set_xlim(0, 1); ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
                ax.set_xlabel("seed exponent phi = log2 g", fontsize=8.5, color=INK)
                ax.grid(axis="y", color=GRID, linewidth=0.8); ax.set_axisbelow(True)
                ax.tick_params(colors=INK, labelsize=8)
                for s in ("top", "right"):
                    ax.spines[s].set_visible(False)
                for s in ("left", "bottom"):
                    ax.spines[s].set_color("#999999")
            log.append(f"tau {tau}: Phi(1) {q['Phi_min_over_cells'][-1]:.9g}..{q['Phi_max_over_cells'][-1]:.9g}; n(0) {q['n_min_over_cells'][0]:.9g}..{q['n_max_over_cells'][0]:.9g}; n(1) {q['n_min_over_cells'][-1]:.9g}..{q['n_max_over_cells'][-1]:.9g}; C(1) {q['C_sum_over_512_cells'][-1]:.9g}") if not portrait else None
        for ax, lab in zip(cols[0], ("phase of the cell  Phi  (turns)", "local harmonic number  n = dPhi/dphi", "cos(2 pi Phi)  and  sum over cells")):
            ax.set_ylabel(lab, fontsize=8.5, color=INK)
        handles = [plt.Line2D([0], [0], color=SEED, linewidth=2), plt.Line2D([0], [0], color=RULER, linewidth=2), plt.Rectangle((0, 0), 1, 1, color=BAND),
                   plt.Line2D([0], [0], color=SUM, linewidth=2), plt.Line2D([0], [0], color="#999999", linewidth=1, linestyle=(0, (4, 3)))]
        labels = ["cell (1,0,0), seeded", "cell (7,7,7), ruler (also its cos wave)", "range over the 512 cells", "sum over the 512 cells  |sum exp(2 pi i Phi)| / 512", "seed of the saved runs, g = 17/16"]
        fig.legend(handles, labels, loc="lower center", ncol=2 if portrait else 5, fontsize=8.5, frameon=False, labelcolor=INK)
        if portrait:
            fig.suptitle("N = 8 packed, three neighbours of (0,0,0) times g = 2^phi.  Exponent read as phase:\nphase of a cell = log2|x| measured from the state without seed (1 turn = factor 2)", fontsize=10, color=INK)
            fig.tight_layout(rect=(0, 0.04, 1, 0.955))
        else:
            fig.suptitle("N = 8 packed with array 1, three neighbours of cell (0,0,0) times g = 2^phi.  Exponent read as phase: phase of a cell = log2|x| measured from the state without seed (1 turn = factor 2)", fontsize=11, color=INK)
            fig.tight_layout(rect=(0, 0.035, 1, 0.965))
        name = str(OUT) + ("_portrait_for_phone" if portrait else "")
        fig.savefig(name + ".png", dpi=170); fig.savefig(name + ".svg"); plt.close(fig)
        log.append(f"written: {pathlib.Path(name).name}.png / .svg")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log))


if __name__ == "__main__":
    main()
