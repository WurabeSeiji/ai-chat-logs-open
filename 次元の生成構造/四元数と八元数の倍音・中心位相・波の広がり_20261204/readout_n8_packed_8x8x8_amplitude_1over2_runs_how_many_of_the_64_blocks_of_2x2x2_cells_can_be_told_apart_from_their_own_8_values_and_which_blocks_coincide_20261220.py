#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：ギチギチ 8×8×8（振幅 1/2）の 64 個の塊（2×2×2）のうち、塊自身の 8 個の値で互いに区別できるものがいくつあるか。2026-12-20

問い（木原さん、12/20）：8×8×8 の全部で中心位相が異なって読めるのか。中心位相が 3 組読めないと位置が読めたとは言えない。
ここで確かめること：位置が塊ごとに読めるための前提として、64 個の塊が中身（8 個の値の組）で互いに区別できるか。
  塊 (A, B, C)（A, B, C = 0〜3）の中身 = r_c（c = (2A+x, 2B+y, 2C+z)、x, y, z = 0, 1）の 8 個の組。r_c = x_c / x_r（物差しのマス (7,7,7) との比、1024 ビット）。
  2 つの塊は、8 個の値が全部、相対差 1e-30 以内で一致するとき「区別できない」と数える。
  区別できる塊の種類の数と、各種類に入る塊の一覧を出す。添字ごとに、塊の番号 A（または B、C）のどれとどれが入れ替えても同じかも出す。
走行: 種なしの基準、同じ種（3 つの隣を 17/16 倍）、違う種（17/16, 33/32, 65/64 倍）。歩は τ = 0, 1, 2, 1000, 2000, 3000 と、切り替わりの後の 1 つ（同じ種 4000、違う種 9000、基準 4000）。
割り算はこの読出しの中だけ。乱数は使わない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import importlib.util, itertools, pathlib, sys
import mpmath
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
ROOT = Q.RUNS_DIR / "n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220" / "amplitude_1over2"
RUNS = {"reference_no_change": (0, 1, 2, 1000, 2000, 3000, 4000), "equal_eps_1over16_on_i_j_k": (0, 1, 2, 1000, 2000, 3000, 4000),
        "different_eps_i_1over16__j_1over32__k_1over64": (0, 1, 2, 1000, 2000, 3000, 9000)}
BLOCKS = list(itertools.product(range(4), repeat=3))
IN = list(itertools.product(range(2), repeat=3))
TOL = mpmath.mpf(10) ** -30
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")


def same(u, v):
    return all(abs(a - b) <= TOL * max(abs(a), abs(b)) for a, b in zip(u, v))


def content(r, blk):
    return [r[(2 * blk[0] + x, 2 * blk[1] + y, 2 * blk[2] + z)] for x, y, z in IN]


def main():
    txt = []
    for name, taus in RUNS.items():
        txt.append(f"== {name}")
        for tau in taus:
            r, _, _ = Q.load(ROOT / name / "states" / f"state_tau_{tau:06d}.tri2")
            kinds = []
            for b in BLOCKS:
                cb = content(r, b)
                for k in kinds:
                    if same(k[0], cb):
                        k[1].append(b); break
                else:
                    kinds.append([cb, [b]])
            line = f"  tau = {tau}: kinds of blocks that can be told apart: {len(kinds)} of 64   sizes: {sorted(len(k[1]) for k in kinds)}"
            per = []
            for d, nm in enumerate("ijk"):
                groups = []
                for a in range(4):
                    for g in groups:
                        swap = lambda b, a=a, g0=g[0]: tuple((g0 if q == a else a if q == g0 else q) if i == d else q for i, q in enumerate(b))
                        if all(same(content(r, b), content(r, swap(b))) for b in BLOCKS):
                            g.append(a); break
                    else:
                        groups.append([a])
                per.append(f"{nm}: {groups}")
            txt += [line, "     block numbers along each index that can be exchanged without any change: " + "   ".join(per)]
            if 1 < len(kinds) <= 8 and tau in (2000,):
                txt += [f"        kind with {len(k[1])} blocks: {k[1][:6]}{' ...' if len(k[1]) > 6 else ''}" for k in sorted(kinds, key=lambda k: len(k[1]))]
        txt.append("")
        print(name, "done", flush=True)
    OUT.write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
