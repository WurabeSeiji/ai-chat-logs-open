#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：ギチギチ 8×8×8（振幅 1/2、4 万歩）の保存済みの状態から、(A) 添字方向の波数ごとの大きさと (B) 全マスの対の位相を、保存した全ての歩で読む。2026-12-20

走行（読むだけ。走行はしない）: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/runs/
  n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_…_long_run_to_40000_steps_20261220/amplitude_1over2/ の 3 本
  （基準 reference_no_change、3 つの隣を 17/16 倍 equal_eps_1over16_on_i_j_k、17/16・33/32・65/64 倍 different_eps_…）。
  保存した歩は τ = 0〜200 の全部と、その後 τ mod 20 ∈ {0, 1}（4181 個）。
読む量（どれも 1 歩分の 512 マスから作る。回数 τ は表の行の名前としてだけ使う）:
  r_c = x_c / x_r：物差しのマス r = (7,7,7) との比（12/18 の読出しの load() と同じ。1024 ビット）。種ありの走行は全体の大きさが歩ごとに変わるので比で読む。
  (A) ずれ d_c = r_c（種あり）− r_c（同じ歩の基準）を 1024 ビットで引いてから倍精度にし、3 本の添字をそれぞれ長さ 8 の 1 周期として離散フーリエ変換する。
      P_d(k) = 添字 d の波数 k について、ほかの 2 本の波数で |F|² を足した量（d = i, j, k、k = 0〜7）。基準の成分（波数 0 と 4 だけ）は別に確かめる。
  (B) 向きつきの対 (a, b)（自分自身との対も含む 262144 通り）の位相 φ = arg(r_a + i r_b) と、双対な読み方の位相 φ − 45°。
      刻みは入れない。S(j) = Σ_対 [cos(j φ) + cos(j (φ − 45°))]、j = 0〜7（種なしでは 8 本の倍音の重みの線形和を格子点 x = 45°×j で見た値に等しく、S = (524288, 0, …, 0)）。
      位相の格子からのずれ δ = φ − 45°×（最も近い奇数）の絶対値の最大と平均（度）。|r_c| の最小と最大。
      (B) は倍精度で計算する（r_c を倍精度にしてから）。
  割り算（物差しのマスとの比）、フーリエ変換、2 乗和、角度はこの読出しの中だけで使う。状態には何も入れない。乱数は使わない。
使い方:
  python3 このファイル test   基準の走行を全ての歩で読み、種なしの厳密な結果（|r_c| = 1、波数は 0 と 4 の 4 成分だけ、S = (524288, 0, …, 0)）が再現するかを確かめる。
                              種ありの 2 本は τ = 0 だけ読み、初期値を式から作ったものと照合する。出力: results/<このファイル名>_test.txt
  python3 このファイル run    3 本を全ての歩で読む。出力: results/<このファイル名>_equal_eps.tsv、_different_eps.tsv と results/<このファイル名>.txt
"""
import importlib.util, itertools, pathlib, sys, time
from fractions import Fraction
import mpmath
import numpy as np
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
ROOT = Q.RUNS_DIR / "n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220" / "amplitude_1over2"
REF = "reference_no_change"
SEEDED = {"equal_eps_1over16_on_i_j_k": {(1, 0, 0): Fraction(1, 16), (0, 1, 0): Fraction(1, 16), (0, 0, 1): Fraction(1, 16)},
          "different_eps_i_1over16__j_1over32__k_1over64": {(1, 0, 0): Fraction(1, 16), (0, 1, 0): Fraction(1, 32), (0, 0, 1): Fraction(1, 64)}}
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
N = 8
CELLS = list(itertools.product(range(N), repeat=3))
OUT = HERE / "results" / pathlib.Path(__file__).stem
ROT = np.exp(-1j * np.pi / 4)
SHORT = {"equal_eps_1over16_on_i_j_k": "equal_eps", "different_eps_i_1over16__j_1over32__k_1over64": "different_eps"}   # 出力ファイル名用（名前が長すぎるため）


def ratios(name, tau):
    r, _, _ = Q.load(ROOT / name / "states" / f"state_tau_{tau:06d}.tri2")
    assert len(r) == N ** 3
    return r


def taus_saved(name):
    return sorted(int(p.stem.split("_")[-1]) for p in (ROOT / name / "states").glob("state_tau_*.tri2"))


def to_array(d):
    X = np.empty((N, N, N))
    for c in CELLS:
        X[c] = float(d[c])
    return X


def power(X):
    """(A) P_d(k) と、ゼロでない成分の数（|F|² が最大の成分の 1e-24 倍より大きいもの。全部 0 なら 0）。"""
    F2 = np.abs(np.fft.fftn(X)) ** 2
    top = F2.max()
    return {"i": F2.sum(axis=(1, 2)), "j": F2.sum(axis=(0, 2)), "k": F2.sum(axis=(0, 1))}, (int((F2 > top * 1e-24).sum()) if top > 0 else 0), F2


def pairs(R):
    """(B) S(j)、位相の格子からのずれ（度）の最大と平均。R は倍精度の r_c（512 個）。"""
    v = R.ravel()
    z = v[:, None] + 1j * v[None, :]
    z = z / np.abs(z)
    S = [float((z ** j).real.sum() + ((z * ROT) ** j).real.sum()) for j in range(8)]
    phi = np.degrees(np.angle(z))
    delta = phi - (np.round((phi - 45.0) / 90.0) * 90.0 + 45.0)
    return S, float(np.abs(delta).max()), float(np.abs(delta).mean())


def expected_initial(eps):
    """種ありの初期値を式から作る：r_c = 配列 1 のマス × (1 + eps_c) ÷ 物差しのマス。"""
    val = lambda c: Fraction(ARRAY1[4 * (c[0] % 2) + 2 * (c[1] % 2) + (c[2] % 2)]) * (1 + eps.get(c, 0))
    return {c: val(c) / val(Q.RULER) for c in CELLS}


def test():
    t0 = time.time()
    taus = taus_saved(REF)
    txt = [f"TEST 1: reference run without seed, all saved steps ({len(taus)} steps, tau = {taus[0]}..{taus[-1]})"]
    worst_abs, bad_nz, bad_S, worst_S, worst_delta, triples = mpmath.mpf(0), 0, 0, 0.0, 0.0, set()
    for tau in taus:
        r = ratios(REF, tau)
        worst_abs = max(worst_abs, max(abs(abs(v) - 1) for v in r.values()))
        X = to_array(r)
        _, nz, F2 = power(X)
        tr = tuple(sorted(map(tuple, np.argwhere(F2 > F2.max() * 1e-24).tolist()))); triples.add(tr)
        bad_nz += nz != 4
        S, dmax, _ = pairs(X)
        worst_S = max(worst_S, abs(S[0] - 524288), max(abs(s) for s in S[1:])); bad_S += not (abs(S[0] - 524288) < 1e-6 and max(abs(s) for s in S[1:]) < 1e-6)
        worst_delta = max(worst_delta, dmax)
    txt += [f"   largest | |r_c| - 1 | over all cells and steps (1024-bit): {mpmath.nstr(worst_abs, 5)}",
            f"   steps where the number of nonzero Fourier components is not 4: {bad_nz}",
            "   sets of wavenumber triples (ki, kj, kk) with nonzero component that occur: " + "; ".join(str(list(t)) for t in sorted(triples)),
            f"   steps where S differs from (524288, 0, ..., 0) by more than 1e-6: {bad_S}   largest difference: {worst_S:.3g}",
            f"   largest distance of a pair phase from the 45-degree lattice (degrees): {worst_delta:.3g}", ""]
    ok1 = bad_nz == 0 and bad_S == 0 and worst_abs < mpmath.mpf(10) ** -100
    ref0 = ratios(REF, 0)
    ok2 = True
    txt.append("TEST 2: seeded runs at tau = 0 against the initial state built from the formula")
    for name, eps in SEEDED.items():
        r = ratios(name, 0); exp = expected_initial(eps)
        diff = max(abs(r[c] - mpmath.mpf(exp[c].numerator) / exp[c].denominator) for c in CELLS)
        d = {c: r[c] - ref0[c] for c in CELLS}
        nzc = sorted(c for c in CELLS if d[c] != 0)
        P, nz, F2 = power(to_array(d))
        d_exp = np.zeros((N, N, N))
        for c in CELLS:
            d_exp[c] = float(exp[c] - Fraction(ARRAY1[4 * (c[0] % 2) + 2 * (c[1] % 2) + (c[2] % 2)], ARRAY1[7]))
        P_exp, nz_exp, _ = power(d_exp)
        same = all(np.allclose(P[k], P_exp[k], rtol=1e-12, atol=0) for k in "ijk")
        parseval = abs(F2.sum() - 512 * sum(float(v) ** 2 for v in d.values())) / F2.sum()
        S, dmax, dmean = pairs(to_array(r))
        ok2 = ok2 and diff < mpmath.mpf(10) ** -100 and same and nzc == sorted(eps)
        txt += [f"   {name}",
                f"      largest |r_c (file) - r_c (formula)|: {mpmath.nstr(diff, 5)}   cells with nonzero deviation from the reference: {nzc}",
                f"      P_d(k) equals the one computed from the formula: {same}   nonzero components: {nz} of 512 (formula: {nz_exp})   Parseval relative error: {parseval:.2g}",
                "      P_i(k), k = 0..7: " + "  ".join(f"{v:.6g}" for v in P["i"]),
                "      P_j(k), k = 0..7: " + "  ".join(f"{v:.6g}" for v in P["j"]),
                "      P_k(k), k = 0..7: " + "  ".join(f"{v:.6g}" for v in P["k"]),
                "      S(j), j = 0..7: " + "  ".join(f"{s:.6g}" for s in S),
                f"      distance of the pair phases from the lattice (degrees): max {dmax:.6g}, mean {dmean:.6g}"]
    txt += ["", "TEST 1 passed: " + str(bool(ok1)), "TEST 2 passed: " + str(bool(ok2)), f"elapsed: {time.time() - t0:.0f} s"]
    pathlib.Path(str(OUT) + "_test.txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


def run():
    t0 = time.time()
    taus = taus_saved(REF)
    txt = [f"saved steps read: {len(taus)} (tau = {taus[0]}..{taus[-1]})", ""]
    head = ["tau"] + [f"P_{d}_{k}" for d in "ijk" for k in range(8)] + ["nonzero_components", "sum_d_squared"] + [f"S_{j}" for j in range(8)] + ["delta_max_deg", "delta_mean_deg", "abs_r_min", "abs_r_max"]
    files = {name: open(str(OUT) + "_" + SHORT[name] + ".tsv", "w", encoding="utf-8") for name in SEEDED}
    for f in files.values():
        f.write("\t".join(head) + "\n")
    for n, tau in enumerate(taus):
        ref = ratios(REF, tau)
        for name in SEEDED:
            r = ratios(name, tau)
            d = {c: r[c] - ref[c] for c in CELLS}
            P, nz, F2 = power(to_array(d))
            X = to_array(r)
            S, dmax, dmean = pairs(X)
            row = [tau] + [f"{P[k][q]:.12e}" for k in "ijk" for q in range(8)] + [nz, f"{F2.sum() / 512:.12e}"] + [f"{s:.9e}" for s in S] + [f"{dmax:.9e}", f"{dmean:.9e}", f"{np.abs(X).min():.9e}", f"{np.abs(X).max():.9e}"]
            files[name].write("\t".join(str(x) for x in row) + "\n")
        if n % 500 == 0:
            print(f"tau {tau}  {time.time() - t0:.0f} s", flush=True)
    for f in files.values():
        f.close()
    txt += ["columns: " + ", ".join(head), "files: " + ", ".join(pathlib.Path(str(OUT) + "_" + SHORT[name] + ".tsv").name + " = " + name for name in SEEDED), f"elapsed: {time.time() - t0:.0f} s"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    {"test": test, "run": run}[sys.argv[1]]()
