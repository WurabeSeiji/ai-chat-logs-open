#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：N = 64 の『基点』の状態（スカスカ）と N = 64 のびっちり詰めた状態に、同じ 64 変数の縮約が当てはまるかを保存済みの走行で確かめ、発散の歩を式の側から出す。2026-12-19

前段（そのまま読み込んで使う）:
  analysis_packed_state_with_seeds_on_pair_0_reduced_to_64_variables_with_weights_1_1_m_m_…_20261219.py（64 変数の写像 tri、norm、base）
  analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_…_20261219.py（J、19 方向の基底 E、2 次の係数 B を作る build）
見方:
  『基点』の状態は T[8a+6+x][8b+y][8c+6+z] = 配列 1[4x+2y+z]（a, b, c = 0..7）。0 でないマスだけを見ると、1・3 番目の添字は
  16 個の値（区画 8 個 × 中の位置 2 個）、2 番目も 16 個の値を使い、Tri の和はこの 16 個ずつの中で閉じる。
  つまり「対が 8 個のびっちり詰めた 16×16×16」と同じ式で、区画 (0,0,0) が対 0、ほかの 7 区画がほかの対。重みは m = 7。
  N = 64 のびっちり詰めた状態は対が 32 個で m = 31。
  添字の類： 対 0（区画 0）の位置 0 → 類 0、位置 1 → 類 1、ほかの対の位置 0 → 類 2、位置 1 → 類 3。
A. 照合（マスどうしの比 x_c / x_r、r は類 (3,3,3) のマス。64 変数の側は 700 ビットで毎歩 r の類の値で割る。割り算はこの解析の中だけ）:
   A1 『基点』＋隣 3 マス（12/19、本番・対照、5,000 歩の保存した歩）
   A2 『基点』＋ 1 マス (6,0,6) を (1+1/16) 倍（12/18、10 万歩の走行の保存した歩のうち τ ≤ 15,000、再走行の τ = 15,300〜15,400）
   A3 びっちり詰めた N = 64 ＋マス (0,0,0) を (1+1/16) 倍（12/18、τ = 0, 1, 2, 3, 10, 50, 100、全 262,144 マス）
B. 遅い流れ dA/ds = J Q(A) の発散の s*（|A| の最大が 1e6 を超える s）と、歩に直した 2 s*/ε。種の向き：1 マス (0,0,0)、隣 3 マス同じ、隣 3 マス 1 : 1/2 : 1/4。
   m = 3, 7, 31。比べる相手：『基点』＋ 1 マス 1/16 の走行で c が −2 → 0 に変わった歩 τ = 15,414〜15,423（12/18 の分析記録）。
乱数は使わない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
from fractions import Fraction
import mpmath
import numpy as np
from scipy.integrate import solve_ivp

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent


def load(name, stem):
    spec = importlib.util.spec_from_file_location(name, HERE / stem)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


RED = load("reduced", "analysis_packed_state_with_seeds_on_pair_0_reduced_to_64_variables_with_weights_1_1_m_m_check_against_the_n8_runs_and_linear_part_of_the_two_step_map_20261219.py")
SLOW = load("slow", "analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_of_the_two_step_map_on_the_19_unchanged_directions_predicted_beat_period_and_blow_up_for_m_3_31_255_20261219.py")
RD = load("readout_first_ten", "readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_magnitudes_by_block_class_and_invariants_20261218.py")
RUNS = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
OUT = HERE / "results" / pathlib.Path(__file__).stem
TXT = []


def say(s):
    TXT.append(s)
    print(s, flush=True)


def cls_base(i, j, k):          # 『基点』：1・3 番目は中の位置 6, 7、2 番目は 0, 1
    assert i % 8 in (6, 7) and j % 8 in (0, 1) and k % 8 in (6, 7)
    f = lambda block, pos: pos if block == 0 else 2 + pos
    return (f(i // 8, i % 8 - 6), f(j // 8, j % 8), f(k // 8, k % 8 - 6))


def cls_packed(i, j, k):
    f = lambda v: v if v < 2 else 2 + v % 2
    return (f(i), f(j), f(k))


def seeded(cells):
    y = {k: mpmath.mpf(v) for k, v in RED.base().items()}
    for cell, e in cells.items():
        y[cell] = y[cell] * (1 + mpmath.mpf(e.numerator) / e.denominator)
    return RED.norm(y)


def compare(y, path, cls, ncells):
    st = RD.read_state(path)
    assert len(st) == ncells, (len(st), ncells)
    ref = next(v for idx, v in st.items() if cls(*idx) == (3, 3, 3))
    worst = mpmath.mpf(0)
    for idx, v in st.items():
        worst = max(worst, abs(v / ref - y[cls(*idx)]) / abs(v / ref))
    return worst


def check(label, m, seed, sdir, taus, cls, ncells):
    y, out, tau = seeded(seed), {}, 0
    for t in sorted(taus):
        while tau < t:
            y = RED.norm(RED.tri(y, m))
            tau += 1
        out[t] = compare(y, sdir / f"state_tau_{t:06d}.tri2", cls, ncells)
    say(f"  {label}: largest relative difference over the {ncells} cells = {mpmath.nstr(max(out.values()), 3)}  (steps compared: {len(out)}, last {max(out)})")
    say("      " + "  ".join(f"{t}: {mpmath.nstr(v, 3)}" for t, v in list(out.items())[:: max(1, len(out) // 10)]))


def saved(sdir, lo, hi):
    return [t for t in sorted(int(p.stem.split("_")[-1]) for p in sdir.glob("state_tau_*.tri2")) if lo <= t <= hi]


def part_a():
    mpmath.mp.prec = 700
    F = Fraction
    say("A. the 64-variable map against saved N = 64 runs")
    d = RUNS / "n64_base_point_state_with_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_20261219"
    for name, e in (("different_eps_i_1over16__j_1over32__k_1over64", (F(1, 16), F(1, 32), F(1, 64))), ("equal_eps_1over16_on_i_j_k", (F(1, 16),) * 3)):
        s = d / name / "states"
        check(f"A1 base point (m = 7), three neighbours, {name}", 7, dict(zip(((1, 0, 0), (0, 1, 0), (0, 0, 1)), e)), s, saved(s, 0, 5000), cls_base, 4096)
    s = RUNS / "n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218" / "block_000_one_cell_606_times_1_plus_1over16" / "states"
    check("A2 base point (m = 7), one cell (6,0,6) times 1+1/16, long run", 7, {(0, 0, 0): F(1, 16)}, s, saved(s, 0, 15000), cls_base, 4096)
    s = RUNS / "n64_base_point_state_with_one_cell_times_1_plus_1over16_rerun_to_16000_every_step_saved_from_15000_to_16000_20261218" / "block_000_one_cell_606_times_1_plus_1over16" / "states"
    check("A2 same, rerun, steps 15300..15400 every 20", 7, {(0, 0, 0): F(1, 16)}, s, [t for t in saved(s, 15300, 15400) if t % 20 == 0], cls_base, 4096)
    s = RUNS / "n64_all_32768_positions_filled_reference_and_cell_000_times_1_plus_eps_to_100_steps_20261218" / "cell_000_times_1_plus_1over16" / "states"
    check("A3 packed N = 64 (m = 31), cell (0,0,0) times 1+1/16", 31, {(0, 0, 0): F(1, 16)}, s, [0, 1, 2, 3, 10, 50, 100], cls_packed, 262144)


def part_b():
    say("B. slow flow dA/ds = J Q(A): blow-up s* (max |A| > 1e6) and the step 2 s* / eps")
    dirs = {"one cell (0,0,0)": {(0, 0, 0): 1.0}, "three neighbours equal": {(1, 0, 0): 1.0, (0, 1, 0): 1.0, (0, 0, 1): 1.0},
            "three neighbours 1 : 1/2 : 1/4": {(1, 0, 0): 1.0, (0, 1, 0): 0.5, (0, 0, 1): 0.25}}
    for m in (3, 7, 31):
        J, E, B, rank = SLOW.build(m)
        say(f"  m = {m}: rank of J = {rank}, largest |J² - J| = {np.abs(J @ J - J).max():.2e}")
        for name, cells in dirs.items():
            v = np.zeros(63)
            for c, val in cells.items():
                v[SLOW.POS[c]] = val
            a0 = E.T @ (J @ v)
            s_max = 4000.0 * (m / 3) ** 3
            big = lambda s, a: np.abs(a).max() - 1e6
            big.terminal = True
            sol = solve_ivp(lambda s, a: np.einsum("kij,i,j->k", B, a, a), (0, s_max), a0, method="DOP853", rtol=1e-11, atol=1e-16, events=big, dense_output=True, max_step=s_max / 16000)
            ss = np.linspace(0, sol.t[-1], 40001)
            w = (E @ sol.sol(ss))[SLOW.POS[(2, 3, 2)]]
            turn = [ss[n] for n in range(1, len(ss) - 1) if (w[n] - w[n - 1]) * (w[n + 1] - w[n]) < 0]
            how = "blow-up" if sol.status == 1 else "integration ended (status %d)" % sol.status
            say(f"     {name:32s} {how} at s* = {sol.t[-1]:.4f}  -> step 2 s*/eps = {2 * sol.t[-1]:.3f}/eps  (eps = 1/16: {32 * sol.t[-1]:.1f});  turning points of class (2,3,2): {[round(t, 3) for t in turn[:3]]}")


def main():
    part_b()
    part_a()
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(TXT) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
