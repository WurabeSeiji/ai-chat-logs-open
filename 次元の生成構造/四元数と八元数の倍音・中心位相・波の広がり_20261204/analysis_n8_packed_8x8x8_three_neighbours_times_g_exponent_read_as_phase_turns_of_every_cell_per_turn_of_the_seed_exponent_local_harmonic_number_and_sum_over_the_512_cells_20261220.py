#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：指数を位相として読む。びっちり詰めた 8×8×8、マス (0,0,0) の 3 つの隣を g 倍。2026-12-20

経緯: 同日の解析（…every_cell_as_exact_polynomial_in_the_seed_factor_g…）では g を e^{iθ} に置き換えた角度 θ を位相と呼んだが、
  θ は系の中に無い補助変数だった（本人の問い「何を位相と呼んだのか」）。ここでは系の中にある量だけで読み直す。
読み方（この解析での定義）:
  マスの値 x = ±2^L の指数 L = log2|x| を位相として読む。L の整数部分が巻数、小数部分が位相（1 回転 = L が 1 増える）。
  種の指数 φ = log2 g（種のマスの大きさを 2^φ 倍にする）。φ が 1 増えると種のマスの位相が 1 回転する。
  τ 歩後のマス c の位相（種なしの状態から測った回転数）:
      Φ_c(τ; φ) = log2|x_c(τ; 2^φ)| − log2|x_c(τ; 1)| = log2| Σ_k w_{c,k} 2^{kφ} |,   w_{c,k} = b_{c,k} / x_c(τ; 1)
  その場の倍音の番号（種の位相が 1 回転するあいだにマスの位相が何回転するか）:
      n_c(τ; φ) = dΦ_c/dφ = Σ_k k w_{c,k} 2^{kφ} / Σ_k w_{c,k} 2^{kφ}
  全マスを g 倍にした場合は Φ = 3^τ φ、n = 3^τ（1 本だけ）。
  実数の波としての読み: cos(2πΦ_c)。
  512 マスの足し合わせ（マスを区別しない読み。ここで初めて入れる操作）: C(τ; φ) = | Σ_c e^{2πiΦ_c(τ;φ)} | / 512。
    マスの符号は Φ に入れていない（φ = 0 での自分の値から測るため）。x_c(τ; 2^φ) の符号が φ の途中で変わるマスがあれば数を書く。
計算:
  係数 b_{c,k} は同日の解析スクリプトの関数（initial・tri・coefficients・bits_needed）で整数のまま計算し直す（全 512 マス、τ = 1〜5）。
  w と 2^{kφ} の和、log2、cos、割り算は倍精度の浮動小数（この解析の出力の中だけ）。φ は 0〜1 を 1/400 刻み。乱数なし。
照合: 走行の種 g = 17/16（φ0 = log2(17/16)）での物差しのマスの Φ を書く。同日の読出し（振幅 1/16 の対照の走行）の
  L − L(基準) = 0, 0, 0.0035, 0.013, 0.042, 0.13（τ = 0〜5）と同じ量。
出力: results/<このファイル名>.txt、_curves.tsv（φ ごとの値）、_cells.tsv（全マスの n と Φ）
使い方: python3 このファイル [steps=5]
"""
import importlib.util, math, pathlib, sys
from fractions import Fraction
import numpy as np

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("poly", HERE / "analysis_n8_packed_8x8x8_three_neighbours_of_cell_000_times_g_every_cell_as_exact_polynomial_in_the_seed_factor_g_powers_present_even_and_odd_parts_and_profile_on_the_circle_g_exp_i_theta_20261220.py")
P = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(P)
OUT = HERE / "results" / pathlib.Path(__file__).stem
CELLS = ((1, 0, 0), (7, 7, 7))
NPHI = 400
PHI0 = math.log2(17 / 16)


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    B = P.bits_needed(steps)
    T = P.initial(B, "neighbours")
    phi = np.arange(NPHI + 1) / NPHI
    txt = [f"N = 8 packed with array 1, cells {P.NEIGHBOURS} times g = 2^phi.  phase of a cell = its exponent log2|x| (turns), measured from the state without seed",
           f"phi = 0 .. 1 in steps of 1/{NPHI};  seed of the saved runs: g = 17/16, phi0 = {PHI0:.12g}", ""]
    curves, cellrows = [], []
    cells = list(np.ndindex(P.N, P.N, P.N))
    for tau in range(1, steps + 1):
        T = P.tri(T)
        W = np.zeros((len(cells), 3 ** tau + 1))
        for n, c in enumerate(cells):
            co = P.coefficients(int(T[c]), B)
            x1 = sum(co)
            W[n, :len(co)] = [float(Fraction(b, x1)) for b in co]
        k = np.arange(3 ** tau + 1)

        def at(ph):
            pw = np.exp2(np.outer(np.atleast_1d(ph), k))          # (phi, k)
            s = pw @ W.T                                           # (phi, cell)
            return s, (pw * k) @ W.T / s
        s, n_loc = at(phi)
        flips = int((s <= 0).any(axis=0).sum())
        Phi = np.log2(np.abs(s))
        C = np.abs(np.exp(2j * np.pi * Phi).mean(axis=1))
        s0, n0 = at(np.array([0.0, PHI0]))
        Phi0 = np.log2(np.abs(s0))
        r = cells.index(P.RULER)
        txt += [f"=== tau = {tau}   (every cell times g would give Phi = {3 ** tau} phi, n = {3 ** tau})",
                f"  cells whose value changes sign somewhere in phi = 0..1: {flips} of 512",
                f"  harmonic number n at phi -> 0 (= mean power): min {n0[0].min():.9g}  max {n0[0].max():.9g}  ruler cell {n0[0][r]:.9g}",
                f"  harmonic number n at the seed of the runs (phi0): min {n0[1].min():.9g}  max {n0[1].max():.9g}  ruler cell {n0[1][r]:.9g}",
                f"  harmonic number n at phi = 1 (g = 2): min {n_loc[-1].min():.9g}  max {n_loc[-1].max():.9g}  ruler cell {n_loc[-1][r]:.9g}",
                f"  turns of the cell while the seed makes one turn, Phi(phi = 1): min {Phi[-1].min():.9g}  max {Phi[-1].max():.9g}  ruler cell {Phi[-1][r]:.9g}",
                f"  check: Phi of the ruler cell at phi0 = {Phi0[1][r]:.9g}   (readout of the saved control run, L - L(reference))",
                f"  sum over the 512 cells C(phi): at phi0 {abs(np.exp(2j * np.pi * Phi0[1]).mean()):.9g};  smallest value in phi = 0..1: {C.min():.6g} at phi = {phi[C.argmin()]:.4f};  at phi = 1: {C[-1]:.6g}", ""]
        idx = [cells.index(c) for c in CELLS]
        for m, ph in enumerate(phi):
            row = [tau, f"{ph:.4f}"]
            for i in idx:
                row += [f"{Phi[m, i]:.10g}", f"{n_loc[m, i]:.10g}", f"{math.cos(2 * math.pi * Phi[m, i]):.10g}"]
            row += [f"{Phi[m].min():.10g}", f"{Phi[m].max():.10g}", f"{n_loc[m].min():.10g}", f"{n_loc[m].max():.10g}", f"{C[m]:.10g}"]
            curves.append(row)
        for n, c in enumerate(cells):
            cellrows.append([tau, *c, P.Q.cls(c), f"{n0[0][n]:.12g}", f"{n0[1][n]:.12g}", f"{n_loc[-1][n]:.12g}", f"{Phi0[1][n]:.12g}", f"{Phi[-1][n]:.12g}", int((s[:, n] <= 0).any())])
        print("\n".join(txt[-9:]), flush=True)
    head = ["tau", "phi"]
    for c in CELLS:
        t = "_".join(map(str, c))
        head += [f"Phi_{t}", f"n_{t}", f"cos_2pi_Phi_{t}"]
    head += ["Phi_min_over_cells", "Phi_max_over_cells", "n_min_over_cells", "n_max_over_cells", "C_sum_over_512_cells"]
    for suffix, h, rows in (("_curves.tsv", head, curves),
                            ("_cells.tsv", ["tau", "i", "j", "k", "class", "n_at_phi_0", "n_at_phi0_of_the_runs", "n_at_phi_1", "Phi_at_phi0_of_the_runs", "Phi_at_phi_1", "sign_change_in_phi_0_to_1"], cellrows)):
        with open(str(OUT) + suffix, "w", encoding="utf-8") as f:
            f.write("\t".join(h) + "\n")
            for r_ in rows:
                f.write("\t".join(str(x) for x in r_) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
