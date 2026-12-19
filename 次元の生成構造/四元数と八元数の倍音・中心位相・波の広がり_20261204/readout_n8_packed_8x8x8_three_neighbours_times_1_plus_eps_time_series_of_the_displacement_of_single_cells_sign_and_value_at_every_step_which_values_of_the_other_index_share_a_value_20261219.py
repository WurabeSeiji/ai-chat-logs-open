#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：びっちり詰めた 8×8×8、隣 3 マスを (1+ε) 倍にした走行（本番 1/16・1/32・1/64）の、個々のマスの変位 u の全歩の時系列。2026-12-19

問い：変位は歩ごとにどう振動しているか（符号の並び・周期）。添字 1 本だけが別の値（2〜7）の 6 マスが 2 種類の値に
      分かれるとき、どの値がどちらに入るか。
変位の定義・load は 12/18 の読出し（…displacement_of_every_cell_from_the_reference_run…_20261218.py）と同じ。
      u_c(τ) = [x_c / x_r]（変更）÷ [x_c / x_r]（基準）− 1、物差しのマス (7,7,7)。割り算はこの読出しの中だけ。乱数は使わない。
出力: results/<このファイル名>.tsv（マス × 歩の u を 20 桁）、.txt（要約）
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
import mpmath
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
RUN = Q.RUNS_DIR / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219" / "different_eps_i_1over16__j_1over32__k_1over64"
OUT = HERE / "results" / pathlib.Path(__file__).stem
CELLS = [(v, 0, 0) for v in range(8)] + [(0, v, 0) for v in range(1, 8)] + [(0, 0, v) for v in range(1, 8)] + [(2, 2, 2), (2, 3, 4), (3, 3, 3), (6, 6, 6), (7, 7, 6)]

def main():
    series = {c: [] for c in CELLS}
    for tau in range(101):
        ref, _, _ = Q.load(Q.REF / f"state_tau_{tau:06d}.tri2")
        ch, _, _ = Q.load(RUN / "states" / f"state_tau_{tau:06d}.tri2")
        for c in CELLS:
            series[c].append(ch[c] / ref[c] - 1)
    txt = []
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("cell\ttau\tu\n")
        for c in CELLS:
            for tau, v in enumerate(series[c]):
                f.write(f"{c}\t{tau}\t{mpmath.nstr(v, 20)}\n")
    for c in CELLS:
        s = series[c]
        signs = "".join("+" if v > 0 else "-" if v < 0 else "0" for v in s[:24])
        txt.append(f"{c}  signs tau 0-23: {signs}")
        txt.append("     u tau 2..9: " + "  ".join(mpmath.nstr(v, 9) for v in s[2:10]))
        txt.append("     u tau 96..100: " + "  ".join(mpmath.nstr(v, 9) for v in s[96:101]))
        txt.append("     u(tau+2)-u(tau) at tau 2,3,50,51,98: " + "  ".join(mpmath.nstr(s[t + 2] - s[t], 6) for t in (2, 3, 50, 51, 98)))
    for name, cs in (("i", [(v, 0, 0) for v in range(2, 8)]), ("j", [(0, v, 0) for v in range(2, 8)]), ("k", [(0, 0, v) for v in range(2, 8)])):
        for tau in (2, 3, 100):
            groups = {}
            for c in cs:
                groups.setdefault(mpmath.nstr(series[c][tau], 40), []).append(c[{"i": 0, "j": 1, "k": 2}[name]])
            txt.append(f"index {name} other values, tau {tau}: " + " | ".join(f"values {g} u={k[:14]}" for k, g in groups.items()))
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))

main()
