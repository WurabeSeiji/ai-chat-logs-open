#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：びっちり詰めた 8×8×8 の全マスを 1/2 倍・1/16 倍にして走らせた 4 万歩の走行を、振幅 1 の走行（12/19）と比べる。2026-12-20

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n8_…_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_long_run_to_40000_steps_20261220.py
  （振幅 1/2・1/16 のそれぞれで、基準・本番（1/16, 1/32, 1/64）・対照（3 つとも 1/16））
  run_n8_…_reference_and_three_neighbours_…_long_run_to_40000_steps_20261219.py（振幅 1 の同じ 3 本）
問い: Tri は 3 次の同次式なので、全マスを同じ数で掛けてもマスどうしの比は変わらないはず。変位 u とうなりは振幅によらないか。
読むもの:
  1. 変位 u（12/18 の読出しと同じ。物差しのマス (7,7,7)、u_c = [x_c/x_r]（変更）÷[x_c/x_r]（基準）− 1。基準は同じ振幅の基準走行）を
     全 512 マスについて、振幅 1 の走行の u と比べる。歩は τ = 0..200 の全部と、τ mod 20 ∈ {0, 1}。差の絶対値の最大と、その歩。
     基準どうし（振幅 a の基準と振幅 1 の基準）も、物差しのマスとの比 x_c/x_r を全マスで比べる。
  2. 物差しのマスの大きさ L = log2|x_r|。状態ファイルの仮数 m・指数 e と、ヘッダの E から L = log2|m| + e + E。
     この式は、振幅 1 の基準で L = 0, 8, 32, 104（L → 3L + 8）が出ることをこの読出しの中で確かめてから使う。
     基準: 最初の 8 歩と、4 万歩までの最小・最大。種あり: 基準との差 L − L(基準) の最初の 12 歩と、1 歩ごとの比。
  割り算と log2 はこの読出しの中だけ。乱数は使わない。
出力: results/<このファイル名>.txt、.tsv（歩ごとの差の最大）
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
import mpmath
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
OLD = Q.RUNS_DIR / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219"
NEW = Q.RUNS_DIR / "n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220"
AMPS = ("amplitude_1over2", "amplitude_1over16")
SEEDED = ("different_eps_i_1over16__j_1over32__k_1over64", "equal_eps_1over16_on_i_j_k")
REF = "reference_no_change"
OUT = HERE / "results" / pathlib.Path(__file__).stem


def state(root, name, tau):
    """ratios x_c / x_r of all cells, and L = log2|x_r|"""
    rat, E, (m, e) = Q.load(root / name / "states" / f"state_tau_{tau:06d}.tri2")
    return rat, mpmath.log(abs(m), 2) + e + E


def main():
    taus = sorted(int(p.stem.split("_")[-1]) for p in (OLD / REF / "states").glob("state_tau_*.tri2"))
    txt, rows = [f"saved steps compared: {len(taus)} (tau = 0..200 and tau mod 20 in {{0,1}} up to {taus[-1]})", ""], []
    L_old = [state(OLD, REF, t)[1] for t in range(5)]
    txt.append("check of L = log2|m| + e + E on the reference with amplitude 1, tau = 0..4: " + ", ".join(mpmath.nstr(x, 15) for x in L_old))
    assert [int(mpmath.nint(x)) for x in L_old[:4]] == [0, 8, 32, 104], L_old
    for amp in AMPS:
        root = NEW / amp
        txt += ["", f"=== {amp}"]
        worst_ref, worst = (mpmath.mpf(0), None), {s: (mpmath.mpf(0), None, None) for s in SEEDED}
        Lref, Lseed, maxu = {}, {s: {} for s in SEEDED}, {s: mpmath.mpf(0) for s in SEEDED}
        for tau in taus:
            r_old, _ = state(OLD, REF, tau)
            r_new, Lref[tau] = state(root, REF, tau)
            assert set(r_old) == set(r_new)
            d = max(abs(r_new[c] - r_old[c]) for c in r_old)
            if d > worst_ref[0]:
                worst_ref = (d, tau)
            line = [amp, tau, mpmath.nstr(Lref[tau], 20), mpmath.nstr(d, 5)]
            for s in SEEDED:
                c_old, _ = state(OLD, s, tau)
                c_new, Lseed[s][tau] = state(root, s, tau)
                same = set(c_old) == set(c_new) == set(r_old)
                u_old = {c: c_old[c] / r_old[c] - 1 for c in r_old if c in c_old}
                u_new = {c: c_new[c] / r_new[c] - 1 for c in r_new if c in c_new}
                du, cell = max((abs(u_new[c] - u_old[c]), c) for c in u_old if c in u_new)
                maxu[s] = max(maxu[s], max(abs(v) for v in u_old.values()))
                if du > worst[s][0]:
                    worst[s] = (du, tau, cell)
                line += [int(same), mpmath.nstr(du, 5), mpmath.nstr(max(abs(v) for v in u_old.values()), 8), mpmath.nstr(Lseed[s][tau] - Lref[tau], 12)]
            rows.append(line)
        txt.append(f"  reference: largest |x_c/x_r (this amplitude) - x_c/x_r (amplitude 1)| over all cells and saved steps: {mpmath.nstr(worst_ref[0], 5)} (tau = {worst_ref[1]})")
        for s in SEEDED:
            txt.append(f"  {s}: largest |u (this amplitude) - u (amplitude 1)| over all cells and saved steps: {mpmath.nstr(worst[s][0], 5)} (tau = {worst[s][1]}, cell {worst[s][2]});  largest |u| itself: {mpmath.nstr(maxu[s], 6)}")
        txt.append("  L = log2|x_r| of the reference, tau = 0..8: " + ", ".join(mpmath.nstr(Lref[t], 12) for t in range(9)))
        vals = [Lref[t] for t in taus]
        txt.append(f"     over all saved steps: min {mpmath.nstr(min(vals), 20)}  max {mpmath.nstr(max(vals), 20)};  at tau = {taus[-1]}: {mpmath.nstr(vals[-1], 20)}")
        for s in SEEDED:
            dl = [Lseed[s][t] - Lref[t] for t in range(13)]
            txt.append(f"  {s}: L - L(reference), tau = 0..12: " + ", ".join(mpmath.nstr(x, 8) for x in dl))
            txt.append("     ratio to the step before: " + ", ".join(mpmath.nstr(dl[t] / dl[t - 1], 8) if dl[t - 1] != 0 else "-" for t in range(1, 13)))
        print(amp, "done", flush=True)
    head = ["amplitude", "tau", "L_reference", "max_diff_reference_ratios"]
    for s in SEEDED:
        head += [f"same_cells__{s}", f"max_diff_u__{s}", f"max_abs_u_amplitude_1__{s}", f"L_minus_L_reference__{s}"]
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(head) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
