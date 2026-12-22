#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""走行と読出し：スカスカの背景の間隔 L を 4・8・16 に変え、空いたマスに長さ 32 の巡回を置く。N = 64、200 歩。2026-12-22
予想（走行の前に書いた）: 巡回の対の差は「L で割った余り」だけが残り、毎歩 3 倍（mod L）で動く。L = 4、8 は 2 歩の往復（1→3→1）、L = 16 は 4 歩で一巡（1→3→9→11→1）。
背景: i・j・k の対がどれも L の倍数の位置に配列 1（1 軸に P = 32/L 個）。巡回: i の対 a、k の対 a+1、j の対 1（背景が使わない）。大きさ r = 64 R、R = P^(3/2)。
計算は同日の run_n64_32_cycle_of_2x2x2_arrays_placed_in_the_empty_cells_… の tri と cyc を読み込んで使う（倍精度、毎歩 2 のべき乗でそろえる。乱数・種なし）。
読出し（毎歩）: 巡回の j の対の 2 枚で、塊の二乗和を対の差 c−a（0..31）ごとに足し、L で割った余りごとの割合にする。
  最大の余り、その割合、その余りの中の 32/L 個の差のそろい方（最小÷最大。1 なら細かい差の区別が無い）、
  背景の塊の大きさ ÷ 巡回の j の対の塊の大きさ（最大どうし）、巡回の j の対にも背景の位置にも無い成分の割合、
  1 − |cos(T, Tri^n T)|（n = 2, 4）。
出力: results/<このファイル名>.txt、.tsv
"""
import importlib.util, pathlib, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
sp = importlib.util.spec_from_file_location("prev", HERE / "run_n64_32_cycle_of_2x2x2_arrays_placed_in_the_empty_cells_of_the_sparse_state_or_replacing_cells_of_the_packed_state_size_ratio_equal_or_balanced_24_steps_20261222.py")
R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
NP, STEPS, J = 32, 200, 1


def scale(T):
    return np.ldexp(T, -int(np.frexp(np.abs(T).max())[1]))


def main():
    txt, rows = [], ["L\ttau\tpredicted\tresidue\tshare\tevenness\tbackground_over_cycle_block\tshare_elsewhere\t1-cos2\t1-cos4"]
    D = (np.arange(NP)[None, :] - np.arange(NP)[:, None]) % NP
    for L in (4, 8, 16):
        P = NP // L; r = 64 * P ** 1.5
        g = range(0, NP, L)
        T = r * R.cyc(1, J, R.A1) + R.place([(a, b, c) for a in g for b in g for c in g], R.A1)
        hist = [T]
        for _ in range(STEPS + 4):
            hist.append(scale(R.tri(hist[-1])))
        cos = lambda a, b: 1 - abs((a * b).sum()) / np.sqrt((a * a).sum() * (b * b).sum())
        txt.append(f"spacing L = {L} (background {P}^3 = {P**3} arrays), r = {r:.6g}")
        pred, ok = 1, 0
        for tau in range(STEPS + 1):
            T = hist[tau]
            b2 = (T.reshape(NP, 2, NP, 2, NP, 2) ** 2).sum(axis=(1, 3, 5))
            s = np.array([b2[:, J][D == d].sum() for d in range(NP)])
            cl = np.array([s[k::L].sum() for k in range(L)]); k = int(cl.argmax()); fine = s[k::L]
            bgmax = b2[np.ix_(list(g), list(g), list(g))].max()
            other = [q for q in range(NP) if q != J]
            tot = b2.sum(); inbg = b2[np.ix_(list(g), list(g), list(g))].sum()
            row = (cl[k] / s.sum() if s.sum() else 0, fine.min() / fine.max() if fine.max() else 0, np.sqrt(bgmax / b2[:, J].max()) if b2[:, J].max() else float("inf"),
                   (b2[:, other].sum() - inbg) / tot, cos(T, hist[tau + 2]), cos(T, hist[tau + 4]))
            ok += k == pred
            rows.append(f"{L}\t{tau}\t{pred}\t{k}\t" + "\t".join(f"{x:.6e}" for x in row))
            if tau in (0, 1, 2, 3, 4, 8, 16, 20, 24, 28, 32, 40, 60, 100, 150) or tau >= STEPS - 4:
                txt.append(f"   tau {tau:3d}: residue of the shift mod L = {k:2d} (predicted {pred:2d}), share {row[0]:.6f}, evenness {row[1]:.6f}; background/cycle block size {row[2]:.5e}; elsewhere {row[3]:.3e}; 1-|cos| with 2 steps later {row[4]:.2e}, 4 steps later {row[5]:.2e}")
            pred = pred * 3 % L
        txt.append(f"   residue as predicted at {ok} of {STEPS + 1} steps")
    print("\n".join(txt))
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    pathlib.Path(str(OUT) + ".tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
