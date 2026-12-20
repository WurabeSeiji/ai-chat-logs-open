#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：切り替わり後の状態（階数 1）を初期値にして、基準と、同じ種（(0,0,0) の 3 つの隣を 17/16 倍）をもう一度入れた走行を、全ての歩で読む。2026-12-20

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/run_n8_rank_1_state_reached_after_the_switch_…_again_to_200_steps_20261220.py（200 歩、毎歩保存、2 本）。
読む量（r_c = x_c / x_r、物差しのマス r = (7,7,7)、1024 ビット。12/18 の読出しの load() と同じ）:
  1. 階数 1 からの外れ：r_ijk × r_000² と r_i00 × r_0j0 × r_00k の相対差の、全 512 マスでの最大。
  2. 1 歩での変化：r_c(τ) と r_c(τ−1) の相対差の最大。
  3. 基準との違い：r_c（種あり）と r_c（基準、同じ歩）の相対差の最大。
  4. 3 本の因子（ほかの 2 本の添字を 0 にした r を r_000 で割ったもの、添字 0〜7）。初期・1 歩後・最後の歩で出す。
  割り算はこの読出しの中だけ。乱数は使わない。
出力: results/<このファイル名>.txt、.tsv（歩ごと）
使い方: python3 このファイル
"""
import importlib.util, itertools, pathlib, sys
import mpmath
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
ROOT = Q.RUNS_DIR / "n8_rank_1_state_after_the_switch_as_initial_value_reference_and_three_neighbours_of_cell_000_times_17over16_again_to_200_steps_20261220"
REF, SEED = "reference_no_change", "three_neighbours_of_cell_000_times_17over16"
CELLS = list(itertools.product(range(8), repeat=3))
OUT = HERE / "results" / pathlib.Path(__file__).stem
ns = lambda x, n=6: mpmath.nstr(x, n)
rel = lambda a, b: abs(a - b) / max(abs(a), abs(b)) if a != b else mpmath.mpf(0)


def load(name, tau):
    r, _, _ = Q.load(ROOT / name / "states" / f"state_tau_{tau:06d}.tri2")
    assert len(r) == 512
    return r


def rank1(r):
    return max(rel(r[(i, j, k)] * r[(0, 0, 0)] ** 2, r[(i, 0, 0)] * r[(0, j, 0)] * r[(0, 0, k)]) for i, j, k in CELLS)


def factors(r):
    return {nm: [r[tuple(x if q == d else 0 for q in range(3))] / r[(0, 0, 0)] for x in range(8)] for d, nm in enumerate("ijk")}


def main():
    taus = sorted(int(p.stem.split("_")[-1]) for p in (ROOT / REF / "states").glob("state_tau_*.tri2"))
    rows, prev, fac = [], {REF: None, SEED: None}, {}
    for tau in taus:
        cur = {n: load(n, tau) for n in (REF, SEED)}
        row = [tau]
        for n in (REF, SEED):
            row += [ns(rank1(cur[n])), ns(max(rel(cur[n][c], prev[n][c]) for c in CELLS)) if prev[n] else "-"]
            if tau in (0, 1, 2, taus[-1]):
                fac[(n, tau)] = factors(cur[n])
        row.append(ns(max(rel(cur[SEED][c], cur[REF][c]) for c in CELLS)))
        rows.append(row); prev = cur
    head = ["tau", "rank1_residual_reference", "change_from_previous_step_reference", "rank1_residual_seeded", "change_from_previous_step_seeded", "max_relative_difference_seeded_vs_reference"]
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(head) + "\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    txt = [f"steps read: {len(taus)} (tau = {taus[0]}..{taus[-1]})", "", "  ".join(head)]
    txt += ["  ".join(map(str, r)) for r in rows if r[0] <= 12 or r[0] in (20, 50, 100, 150, 200)]
    for (n, tau), fa in fac.items():
        txt += ["", f"factors, {n}, tau = {tau} (index 0..7):"] + [f"   {nm}: " + "  ".join(ns(v, 10) for v in fa[nm]) for nm in "ijk"]
    txt += ["", "relative change of each factor entry, seeded run at the last step against the reference at the last step:"]
    a, b = fac[(SEED, taus[-1])], fac[(REF, taus[-1])]
    txt += [f"   {nm}: " + "  ".join(ns(a[nm][x] / b[nm][x] - 1, 6) for x in range(8)) for nm in "ijk"]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
