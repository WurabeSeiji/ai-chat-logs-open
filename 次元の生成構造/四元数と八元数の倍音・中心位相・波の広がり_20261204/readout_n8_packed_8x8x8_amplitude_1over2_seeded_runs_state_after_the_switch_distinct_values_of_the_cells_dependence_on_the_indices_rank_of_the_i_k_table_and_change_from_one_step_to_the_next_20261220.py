#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：ギチギチ 8×8×8（振幅 1/2）の種ありの 2 本が切り替わった後の状態そのものを読む。値が何種類あるか、どの添字に依存するか、1 歩でどう変わるか。2026-12-20

走行（読むだけ）: …/runs/n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_…_long_run_to_40000_steps_20261220/amplitude_1over2/ の種ありの 2 本。
切り替わりの歩: 同日の読出し（…wavenumbers_along_the_indices…）の tsv の abs_r_max が初めて 1000 を超える保存済みの歩 t0 を使う。
読む量（1 歩分の 512 マス。r_c = x_c / x_r、物差しのマス r = (7,7,7)、1024 ビット。12/18 の読出しの load() と同じ）:
  1. 値の種類：r_c を並べ、相対差 1e-30 以内を同じ値として数えた種類の数と、各種類の値・マスの数・マスの添字の偶奇 (i mod 2, j mod 2, k mod 2) の組。
  2. 添字への依存：j だけを変えたときの相対的な幅の最大（j に依存しないか）、(i mod 2, k mod 2) が同じマスの中の相対的な幅の最大。
  3. (i mod 2, k mod 2) の 2×2 の表 M（各組の代表値）と、その行列式を 4 要素の積の平方根で割った量（0 なら階数 1 = 1 本の縦ベクトルと 1 本の横ベクトルの積）。
  4. 1 歩での変化：保存済みの連続する 2 歩 τ, τ+1 で、r_c の相対差の最大（比として同じ状態か）、物差しのマスの大きさ L = log2|x_r| と L(τ+1) − 3 L(τ)。
  6. 3 本の添字の配列として階数 1 か：r_ijk × r_000² と r_i00 × r_0j0 × r_00k の相対差の最大（0 なら T_ijk = a_i b_j c_k の形）。3 本の因子も出す。
     階数 1 の配列では Tri(a⊗b⊗c) = (b·b)(a·c)² a⊗b⊗c なので、比としては 1 歩で変わらない（[Hex] の階数 1 の結晶）。
  5. j に依存しない状態では Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk = 8 × (B³)_ik（B_ik = T_i·k を 8×8 の行列と見た 3 乗）になるはず、という式の確認：
     τ の状態の r から作った B³ の比と、τ+1 の状態の r の比の相対差の最大。
  割り算・log2・行列式はこの読出しの中だけ。乱数は使わない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import csv, importlib.util, itertools, pathlib, sys
import mpmath
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
ROOT = Q.RUNS_DIR / "n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220" / "amplitude_1over2"
PREV = "readout_n8_packed_8x8x8_amplitude_1over2_runs_to_40000_wavenumbers_along_the_indices_of_the_deviation_from_the_reference_run_and_phases_of_all_262144_pairs_of_cells_sum_on_the_8_lattice_points_at_every_saved_step_20261220"
RUNS = {"equal_eps_1over16_on_i_j_k": "equal_eps", "different_eps_i_1over16__j_1over32__k_1over64": "different_eps"}
N = 8
CELLS = list(itertools.product(range(N), repeat=3))
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
TOL = mpmath.mpf(10) ** -30
ns = lambda x, n=12: mpmath.nstr(x, n)


def load(name, tau):
    r, E, (m, e) = Q.load(ROOT / name / "states" / f"state_tau_{tau:06d}.tri2")
    assert len(r) == N ** 3
    return r, mpmath.log(abs(m), 2) + e + E


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b))


def classes(r):
    out = []
    for c in sorted(CELLS, key=lambda c: r[c]):
        if out and rel(out[-1][0], r[c]) < TOL:
            out[-1][1].append(c)
        else:
            out.append([r[c], [c]])
    return out


def describe(name, tau, saved, txt):
    r, L = load(name, tau)
    cl = classes(r)
    txt.append(f"  tau = {tau}:  distinct values of r_c: {len(cl)}   L = log2|x_r| = {ns(L, 15)}")
    for v, cs in cl[:4]:
        par = sorted({(c[0] % 2, c[1] % 2, c[2] % 2) for c in cs})
        txt.append(f"     value {ns(v, 15):>24s}   cells {len(cs):3d}   (i mod 2, j mod 2, k mod 2): {par}")
    if len(cl) > 4:
        txt.append(f"     ... ({len(cl) - 4} more values)")
    sj = max(rel(r[(i, j, k)], r[(i, 0, k)]) for i, j, k in CELLS)
    sp = max(rel(r[(i, j, k)], r[(i % 2, 0, k % 2)]) for i, j, k in CELLS)
    M = [[r[(a, 0, b)] for b in (0, 1)] for a in (0, 1)]
    det = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) / mpmath.sqrt(abs(M[0][0] * M[0][1] * M[1][0] * M[1][1]))
    txt += [f"     largest relative spread when only j changes: {ns(sj, 5)}   within the same (i mod 2, k mod 2): {ns(sp, 5)}",
            f"     table M[i mod 2][k mod 2] = [[{ns(M[0][0])}, {ns(M[0][1])}], [{ns(M[1][0])}, {ns(M[1][1])}]]   det / sqrt|product of the 4| = {ns(det, 5)}"]
    r1k = max(rel(r[(i, j, k)] * r[(0, 0, 0)] ** 2, r[(i, 0, 0)] * r[(0, j, 0)] * r[(0, 0, k)]) for i, j, k in CELLS)
    txt.append(f"     rank 1 as a three-index array: largest relative difference between r_ijk r_000^2 and r_i00 r_0j0 r_00k over all 512 cells: {ns(r1k, 5)}")
    for d, nm in enumerate("ijk"):
        line = [r[tuple(x if q == d else 0 for q in range(3))] / r[(0, 0, 0)] for x in range(N)]
        txt.append(f"        factor along {nm} (r with the other two indices 0, divided by r_000), index 0..7: " + "  ".join(ns(v, 9) for v in line))
    if tau + 1 in saved:
        r1, L1 = load(name, tau + 1)
        same = max(rel(r1[c], r[c]) for c in CELLS)
        B = mpmath.matrix(N, N)
        for i in range(N):
            for k in range(N):
                B[i, k] = r[(i, 0, k)]
        B3 = B * B * B
        pred = max(rel(B3[i, k] / B3[7, 7], r1[(i, j, k)]) for i, j, k in CELLS)
        txt.append(f"     next step tau + 1: largest relative change of r_c: {ns(same, 5)}   L(tau+1) - 3 L(tau) = {ns(L1 - 3 * L, 15)}   "
                   f"largest relative difference between r(tau+1) and the ratios of B^3: {ns(pred, 5)}")


def main():
    txt = []
    for name, short in RUNS.items():
        rows = list(csv.DictReader(open(HERE / "results" / f"{PREV}_{short}.tsv"), delimiter="\t"))
        saved = [int(x["tau"]) for x in rows]
        t0 = next(int(x["tau"]) for x in rows if float(x["abs_r_max"]) > 1000)
        before = saved[saved.index(t0) - 1]
        txt += [f"== {name}", f"  first saved step with max |r_c| > 1000: t0 = {t0} (saved step before: {before})"]
        picks = [before - 1 if before - 1 in saved else before, t0, t0 + 20, t0 + 140, t0 + 1140, 20000, 39980, 40000]
        for tau in [t for t in dict.fromkeys(picks) if t in saved]:
            describe(name, tau, set(saved), txt)
        txt.append("")
        print(name, "done", flush=True)
    OUT.write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(l for l in txt if "rank 1" in l or "factor along" in l or l.startswith(("==", "  tau")) or "next step" in l))


if __name__ == "__main__":
    main()
