#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：びっちり詰めた 8×8×8 で、マス (0,0,0) の 3 つの隣を g 倍にしたとき、各マスを g の多項式として厳密に書く。2026-12-20

問い（本人、12/20）: Tri は 3 次の同次式なので、全体の振幅については 3 のべきの倍音（1, 3, 9, 27…）しか出ない。
  これでは局在が表せない。偶数と奇数の倍音が両方ある読出しに直す必要があるのではないか。
ここで作る読出し:
  全体の振幅ではなく、種の倍率 g（走行では g = 1 + ε）を変数にする。τ 歩後の各マスは g の多項式
      x_c(τ; g) = Σ_k b_{c,k}(τ) g^k        （k = 0 … 3^τ、係数は整数）
  になる。g を円周上の点 e^{iθ} と読めば k がそのまま倍音の番号、g を実数の 2cos θ と読んでも g^k は k, k−2, … の
  倍音だけを含むので、k の偶奇が倍音の偶奇である。
  ・偶数側 E_c = Σ_{k 偶数} b_k、奇数側 O_c = Σ_{k 奇数} b_k。x_c(1) = E + O（種なしの値）、x_c(−1) = E − O。
  ・円周上の形 |x_c(e^{iθ})| / |x_c(1)|。全部の項がそろう θ = 0 に山が立つか、その幅、θ = π での高さ。
  ・比較：全マスを g 倍にした場合（全体の振幅）は g^(3^τ) の 1 項だけになることも同じ計算で確かめる。
計算:
  初期値は 12/19 の対照の走行（3 つの隣とも同じ倍率）と同じ配置で、振幅 1 の整数、倍率だけ変数 g。乱数なし。
  多項式は g = 2^B を代入した 1 個の整数として持つ（クロネッカーの置き換え。係数は符号つきで B ビットに収まる）。
  Tri(T)_ijk = Σ_pqr T_ipq T_qjr T_rpk を整数のまま計算する。割り算は無い。
  規格化（x_c(1) で割る）と円周上の値の計算は、この解析の出力の中だけ。
照合:
  g = 17/16 を代入した x_c / x_r（物差しのマス r = (7,7,7)）を、12/19 の保存済みの走行
  equal_eps_1over16_on_i_j_k（振幅 1、512 ビット）の τ = 1 … の状態と全 512 マスで比べる。
出力: results/<このファイル名>.txt、_cells.tsv（全マス・全歩の要約）、_coefficients.tsv（代表のマスの係数）、
      _profile.tsv（代表のマスの円周上の形）
使い方: python3 このファイル [steps=5]
"""
import importlib.util, pathlib, sys, time
from fractions import Fraction
import numpy as np
import mpmath

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
SAVED = Q.RUNS_DIR / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219" / "equal_eps_1over16_on_i_j_k" / "states"
OUT = HERE / "results" / pathlib.Path(__file__).stem
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
NEIGHBOURS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
RULER = (7, 7, 7)
CELLS = ((7, 7, 7), (0, 0, 0), (1, 0, 0), (1, 1, 1), (2, 3, 4), (0, 3, 4))
N = 8
NTHETA = 720
mpmath.mp.prec = 400


def bits_needed(steps):
    """bound on log2 of the sum of |coefficients| : 0 -> 9 + 3*(previous)  (512 terms per cell), plus 2 spare bits"""
    b = 0
    for _ in range(steps):
        b = 3 * b + 9
    return b + 2


def initial(B, which):
    g = 1 << B
    T = np.empty((N, N, N), dtype=object)
    for i in range(N):
        for j in range(N):
            for k in range(N):
                T[i, j, k] = ARRAY1[4 * (i % 2) + 2 * (j % 2) + (k % 2)] * (g if which == "all" else 1)
    if which == "neighbours":
        for c in NEIGHBOURS:
            T[c] = T[c] * g
    return T


def tri(T):
    K = np.tensordot(T, T, axes=([1], [1]))                 # K[i,q,r,k] = sum_p T[i,p,q] T[r,p,k]
    return np.tensordot(K, T, axes=([1, 2], [0, 2])).transpose(0, 2, 1)   # sum_qr K[i,q,r,k] T[q,j,r]


def coefficients(v, B):
    out, half, mask = [], 1 << (B - 1), (1 << B) - 1
    while v != 0:
        r = v & mask
        if r >= half:
            r -= 1 << B
        out.append(r)
        v = (v - r) >> B
    return out


def value(co, g):
    s = Fraction(0)
    for b in reversed(co):
        s = s * g + b
    return s


def on_circle(co, x1):
    """|x(e^{i theta})| / |x(1)| on NTHETA points, theta = 2 pi n / NTHETA"""
    w = [mpmath.mpf(b) / x1 for b in co]
    out = []
    for n in range(NTHETA):
        z = mpmath.expjpi(mpmath.mpf(2 * n) / NTHETA)
        s = mpmath.mpc(0)
        for b in reversed(w):
            s = s * z + b
        out.append(float(abs(s)))
    return out


def half_width(prof):
    """full width in theta (degrees) of the part around theta = 0 where the profile stays above half of its value at 0"""
    n = 0
    while n < NTHETA // 2 and prof[n] >= 0.5:
        n += 1
    m = 0
    while m < NTHETA // 2 and prof[-m - 1] >= 0.5:
        m += 1
    return (n + m) * 360.0 / NTHETA


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    B = bits_needed(steps)
    txt = [f"N = {N}, packed with array 1, amplitude 1 (integers).  Seed: the cells {NEIGHBOURS} times g.  steps = {steps},  B = {B} bits per coefficient", ""]
    # --- every cell times g : one power only
    T = initial(B, "all")
    for tau in range(1, min(steps, 3) + 1):
        T = tri(T)
        degs = {tuple(k for k, b in enumerate(coefficients(int(T[c]), B)) if b) for c in np.ndindex(N, N, N)}
        txt.append(f"every cell times g, tau = {tau}: sets of powers present over the 512 cells: {sorted(degs)}")
        assert degs == {(3 ** tau,)}
    txt.append("")
    # --- three neighbours times g
    T = initial(B, "neighbours")
    cellrows, coefrows, profrows = [], [], []
    for tau in range(1, steps + 1):
        t0 = time.time()
        T = tri(T)
        co = {c: coefficients(int(T[c]), B) for c in np.ndindex(N, N, N)}
        x1 = {c: sum(v) for c, v in co.items()}
        L = mpmath.log(abs(x1[RULER]), 2)
        txt.append(f"=== tau = {tau}   ({time.time() - t0:.1f} s)   value without seed (g = 1): |x| = 2^{mpmath.nstr(L, 12)} for the ruler cell; all cells equal in size: {len({abs(v) for v in x1.values()}) == 1}")
        # check against the saved run
        st = SAVED / f"state_tau_{tau:06d}.tri2"
        if st.exists():
            g = Fraction(17, 16)
            val = {c: value(v, g) for c, v in co.items()}
            rat, _, _ = Q.load(st)
            d = max(abs(mpmath.mpf(val[c].numerator) / val[c].denominator / (mpmath.mpf(val[RULER].numerator) / val[RULER].denominator) - rat[c]) for c in co)
            txt.append(f"  check at g = 17/16 against the saved run (12/19, equal seeds 1/16): largest |x_c/x_r (polynomial) - x_c/x_r (saved)| over 512 cells = {mpmath.nstr(d, 5)}")
        # powers present
        present = sorted({k for v in co.values() for k, b in enumerate(v) if b})
        missing = [k for k in range(3 ** tau + 1) if k not in present]
        txt.append(f"  powers of g present over all cells: {len(present)} values from {present[0]} to {present[-1]} (3^tau = {3 ** tau});  missing: {missing if len(missing) <= 20 else str(len(missing)) + ' values'}")
        kinds = {"constant (no g)": 0, "even powers only": 0, "odd powers only": 0, "both": 0}
        aligned, ratios_pi, shares = 0, [], []
        for c, v in co.items():
            ks = [k for k, b in enumerate(v) if b]
            ev, od = sum(b for k, b in enumerate(v) if k % 2 == 0), sum(b for k, b in enumerate(v) if k % 2)
            kind = "constant (no g)" if ks == [0] else "even powers only" if all(k % 2 == 0 for k in ks) else "odd powers only" if all(k % 2 for k in ks) else "both"
            kinds[kind] += 1
            same_sign = all(b * x1[c] >= 0 for b in v)
            aligned += same_sign
            share = Fraction(od, x1[c])
            rpi = abs(Fraction(ev - od, x1[c]))
            sabs = Fraction(sum(abs(b) for b in v), abs(x1[c]))
            mean_k = Fraction(sum(k * b for k, b in enumerate(v)), x1[c])
            shares.append(share); ratios_pi.append(rpi)
            cellrows.append([tau, *c, Q.cls(c), kind, ks[0], ks[-1], len(ks), int(same_sign), f"{float(share):.12g}", f"{float(rpi):.12g}", f"{float(sabs):.12g}", f"{float(mean_k):.12g}"])
        txt.append("  cells by the powers they contain: " + ";  ".join(f"{k}: {n}" for k, n in kinds.items()))
        txt.append(f"  cells whose coefficients all have the sign of x(1) (all terms add up at theta = 0): {aligned} of 512")
        txt.append(f"  odd side O / (E + O) over the 512 cells: min {float(min(shares)):.6g}  max {float(max(shares)):.6g};   |x(-1)| / |x(1)| = |E - O| / |E + O|: min {float(min(ratios_pi)):.6g}  max {float(max(ratios_pi)):.6g}")
        txt.append("  representative cells:  cell | powers (first..last, how many) | odd side O/(E+O) | |x(-1)|/|x(1)| | sum|b|/|x(1)| | mean power | full width at half height around theta = 0 (deg) | smallest value on the circle")
        for c in CELLS:
            v = co[c]
            ks = [k for k, b in enumerate(v) if b]
            prof = on_circle(v, mpmath.mpf(x1[c]))
            row = next(r for r in reversed(cellrows) if tuple(r[1:4]) == c and r[0] == tau)
            txt.append(f"    {c} | {ks[0]}..{ks[-1]}, {len(ks)} | {row[10]} | {row[11]} | {row[12]} | {row[13]} | {half_width(prof):.1f} | {min(prof):.6g}")
            for k, b in enumerate(v):
                coefrows.append([tau, *c, k, f"{float(Fraction(b, x1[c])):.15g}"])
            for n, p in enumerate(prof):
                profrows.append([tau, *c, f"{n * 360.0 / NTHETA:.1f}", f"{p:.10g}"])
        txt.append("")
        print("\n".join(txt[-12:]), flush=True)
    for suffix, head, rows in (("_cells.tsv", ["tau", "i", "j", "k", "class", "powers", "lowest_power", "highest_power", "number_of_powers", "all_coefficients_have_the_sign_of_x1", "odd_side_O_over_E_plus_O", "abs_x_at_minus_1_over_abs_x_at_1", "sum_abs_b_over_abs_x1", "mean_power"], cellrows),
                               ("_coefficients.tsv", ["tau", "i", "j", "k", "power", "b_over_x1"], coefrows),
                               ("_profile.tsv", ["tau", "i", "j", "k", "theta_deg", "abs_x_over_abs_x1"], profrows)):
        with open(str(OUT) + suffix, "w", encoding="utf-8") as f:
            f.write("\t".join(head) + "\n")
            for r in rows:
                f.write("\t".join(str(x) for x in r) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
