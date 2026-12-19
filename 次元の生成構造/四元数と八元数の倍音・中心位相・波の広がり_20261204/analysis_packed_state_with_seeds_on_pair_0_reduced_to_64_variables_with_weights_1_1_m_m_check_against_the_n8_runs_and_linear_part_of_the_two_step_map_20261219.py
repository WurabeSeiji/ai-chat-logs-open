#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：びっちり詰めた状態で対 0 のマスだけを変えたとき、状態は 64 個の数で決まる。その 64 変数の写像を作り、N = 8 の走行と照合し、2 歩の写像の 1 次の部分を調べる。2026-12-19

縮約（対称性から。割り算なし）:
  添字の値を 4 つの類に分ける： 0 → 類 0、1 → 類 1、ほかの対の偶の位置（2,4,6,…）→ 類 2、奇の位置（3,5,7,…）→ 類 3。
  びっちり詰めた状態は対の入れ替えで変わらず、変更は対 0 の中だけなので、対 1 以降の入れ替え（1・3 番目の添字に同じ入れ替え、
  2 番目に別の入れ替え）で状態は変わらない。Tri はこの入れ替えと交換するので、どの歩でも値は類だけで決まる。
      y[a][b][c] （a, b, c = 0..3、64 個）
      Tri(y)[a][b][c] = Σ_{p,q,r} w_p w_q w_r y[a][p][q] y[q][b][r] y[r][p][c]、 w = (1, 1, m, m)、 m = N/2 − 1
  N = 8 で m = 3、N = 64 で m = 31、N = 512 で m = 255。
A. 照合：N = 8 の保存済みの走行（12/18 の基準、12/19 の本番・対照の 100 歩、4 万歩の走行の途中の歩）と、
   x_c / x_r（物差しのマス r = (7,7,7)）を全 512 マスで比べる。64 変数の側は mpmath 700 ビットで、毎歩、物差しの類 (3,3,3) の値で
   全体を割る（Tri は 3 次の同次式なので、マスどうしの比は変わらない。割り算はこの解析の中だけ）。
B. 2 歩の写像の 1 次の部分：変位 u（y = y0 (1 + u)、物差しの類で u = 0）について、u → 2 歩後の u のヤコビ行列（63×63）を
   中心差分（刻み 1e-30、80 桁）で作り、固有値を書く。m = 3, 31, 255。
乱数は使わない。
出力: results/<このファイル名>.txt、_jacobian_m<m>.tsv
使い方: python3 このファイル
"""
import importlib.util, itertools, pathlib, sys
from fractions import Fraction
import mpmath
import numpy as np

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
OUT = HERE / "results" / pathlib.Path(__file__).stem
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R4 = range(4)
IDX = list(itertools.product(R4, R4, R4))
RULER = (3, 3, 3)
PAR = (0, 1, 0, 1)


def cls(v):
    return v if v < 2 else 2 + (v % 2)


def tri(y, m):
    w = (1, 1, m, m)
    # s[a][p][r] = Σ_q w_q y[a][p][q] y[q][b][r] depends on b; do the direct sum (64 * 64 terms)
    out = {}
    for a, b, c in IDX:
        tot = 0
        for q in R4:
            for r in R4:
                yqbr = y[(q, b, r)]
                inner = 0
                for p in R4:
                    inner += w[p] * y[(a, p, q)] * y[(r, p, c)]
                tot += w[q] * w[r] * yqbr * inner
        out[(a, b, c)] = tot
    return out


def base():
    return {(a, b, c): ARRAY1[4 * PAR[a] + 2 * PAR[b] + PAR[c]] for a, b, c in IDX}


def seeded(eps):
    y = {k: mpmath.mpf(v) for k, v in base().items()}
    for axis, cell in (("i", (1, 0, 0)), ("j", (0, 1, 0)), ("k", (0, 0, 1))):
        if axis in eps:
            y[cell] = y[cell] * (1 + mpmath.mpf(eps[axis].numerator) / eps[axis].denominator)
    return y


def norm(y):
    r = y[RULER]
    return {k: v / r for k, v in y.items()}


def compare(y, path):
    st, _, _ = Q.load(path)
    worst = mpmath.mpf(0)
    for (i, j, k), v in st.items():
        worst = max(worst, abs(v - y[(cls(i), cls(j), cls(k))]) / abs(v))
    return worst


def part_a(txt):
    mpmath.mp.prec = 700
    R = Q.RUNS_DIR
    d19 = R / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219"
    long1 = R / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219"
    E = {"reference": {}, "different": {"i": Fraction(1, 16), "j": Fraction(1, 32), "k": Fraction(1, 64)}, "equal": {"i": Fraction(1, 16), "j": Fraction(1, 16), "k": Fraction(1, 16)}}
    short = {"reference": Q.REF, "different": d19 / "different_eps_i_1over16__j_1over32__k_1over64" / "states", "equal": d19 / "equal_eps_1over16_on_i_j_k" / "states"}
    lng = {"reference": long1 / "reference_no_change" / "states", "different": long1 / "different_eps_i_1over16__j_1over32__k_1over64" / "states", "equal": long1 / "equal_eps_1over16_on_i_j_k" / "states"}
    txt.append("A. reduced 64-variable map (m = 3) against the saved N = 8 runs: largest relative difference of x_c / x_r over the 512 cells")
    for name, eps in E.items():
        y = norm(seeded(eps))
        worst100, at = mpmath.mpf(0), {}
        for tau in range(0, 4001):
            if tau <= 100:
                w = compare(y, short[name] / f"state_tau_{tau:06d}.tri2")
                worst100 = max(worst100, w)
            if tau in (200, 1000, 1920, 2440, 3000, 3800, 4000):
                at[tau] = compare(y, lng[name] / f"state_tau_{tau:06d}.tri2")
            y = norm(tri(y, 3))
        txt.append(f"  {name:10s} tau 0..100 (every step): {mpmath.nstr(worst100, 3)}   later steps: " + "  ".join(f"{t}: {mpmath.nstr(v, 3)}" for t, v in at.items()))
        print(txt[-1], flush=True)


def two_step_u(u, y0, m):
    y = {k: y0[k] * (1 + u[k]) for k in IDX}
    y = norm(tri(norm(tri(y, m)), m))
    return {k: y[k] / y0[k] - 1 for k in IDX}


def part_b(txt):
    mpmath.mp.dps = 80
    free = [k for k in IDX if k != RULER]
    h = mpmath.mpf(10) ** -30
    for m in (3, 31, 255):
        y0 = norm({k: mpmath.mpf(v) for k, v in base().items()})
        z = two_step_u({k: mpmath.mpf(0) for k in IDX}, y0, m)
        back = max(abs(v) for v in z.values())
        J = np.zeros((63, 63))
        for n, k in enumerate(free):
            up = {q: mpmath.mpf(0) for q in IDX}; up[k] = h
            dn = {q: mpmath.mpf(0) for q in IDX}; dn[k] = -h
            fu, fd = two_step_u(up, y0, m), two_step_u(dn, y0, m)
            for r, q in enumerate(free):
                J[r, n] = float((fu[q] - fd[q]) / (2 * h))
        with open(str(OUT) + f"_jacobian_m{m}.tsv", "w", encoding="utf-8") as f:
            f.write("row\\col\t" + "\t".join("".join(map(str, k)) for k in free) + "\n")
            for r, q in enumerate(free):
                f.write("".join(map(str, q)) + "\t" + "\t".join(repr(x) for x in J[r]) + "\n")
        ev = np.linalg.eigvals(J)
        ev = sorted(ev, key=lambda v: (-abs(v), -v.real))
        cnt = {}
        for v in ev:
            key = (round(v.real, 6), round(abs(v.imag), 6))
            cnt[key] = cnt.get(key, 0) + 1
        rank1 = np.linalg.matrix_rank(J - np.eye(63), tol=1e-9)
        txt.append(f"B. m = {m} (N = {2 * (m + 1)}): base state returns after 2 steps (largest |u| after 2 steps from u = 0: {mpmath.nstr(back, 3)})")
        txt.append("   eigenvalues of the Jacobian of the two-step map on u (value (re, |im|) x multiplicity): " + ", ".join(f"({a}, {b}) x{n}" for (a, b), n in sorted(cnt.items(), key=lambda kv: -abs(complex(*kv[0])))))
        txt.append(f"   rank of (J - 1): {rank1}  -> dimension of the space of u unchanged by the linear part: {63 - rank1};  largest |J - 1| entry: {np.abs(J - np.eye(63)).max():.6g}")
        print("\n".join(txt[-3:]), flush=True)


def main():
    txt = []
    part_a(txt)
    part_b(txt)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
