#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 64 基点の状態で 1 マスを (1+1/16) 倍した 10 万歩の走行の、転移（τ = 15414〜15423）の前と後の状態の中身。2026-12-18

読む状態: 保存してある τ = 14000、15000（転移の前）、16000、17000、100000（転移の後）。走行はしない。
読むもの（状態ファイルの仮数部と 2 のべきを mpmath 1024 ビットで読む。倍精度に直すのは最後に対数を書くときだけ）:
  A. 区画の中の位置（内側の添字 i,k ∈ {6,7}、j ∈ {0,1} の 8 通り）ごとに、512 区画にわたって
     符号の数（＋と−）、大きさの log2（全体の最大に対する値）の最大と最小。
  B. 積の形 u_i v_j w_k との比べ方: 一番大きいマス (i0,j0,k0) を軸にして
       u_i = T[i,j0,k0]、v_j = T[i0,j,k0]、w_k = T[i0,j0,k]、 予想 = u_i v_j w_k / T[i0,j0,k0]²
     とし、全 4096 マスで |T − 予想| の最大を全体の最大に対する log2 で書く。
     u、v、w の成分（各 16 個）の符号と log2（軸のマスに対する値）も書く。
  割り算はこの読出しの中だけ（走行には入っていない）。乱数は使わない。添字や区画の番号は場所ではない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import importlib.util
import pathlib
import sys

import mpmath

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    "readout_first_ten",
    HERE / "readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_magnitudes_by_block_class_and_invariants_20261218.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)
RUN = (HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
       / "n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218"
       / "block_000_one_cell_606_times_1_plus_1over16")
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
TAUS = (14000, 15000, 16000, 17000, 100000)


def lg(x):
    return "-inf" if x == 0 else "%.4f" % float(mpmath.log(abs(x), 2))


def main():
    out = []
    for tau in TAUS:
        cells = R.read_state(RUN / "states" / ("state_tau_%06d.tri2" % tau))
        gmax = max(abs(v) for v in cells.values())
        out.append(f"== tau {tau}   nonzero cells {len(cells)}")
        out.append("  A. per inner position (i%8, j%8, k%8): cells, +, -, log2 max, log2 min (relative to the global max)")
        by = {}
        for (i, j, k), v in cells.items():
            by.setdefault((i % 8, j % 8, k % 8), []).append(v)
        for pos in sorted(by):
            v = by[pos]
            out.append("     %s  %4d  + %4d  - %4d   %s  %s" % (
                pos, len(v), sum(1 for x in v if x > 0), sum(1 for x in v if x < 0),
                lg(max(abs(x) for x in v) / gmax), lg(min(abs(x) for x in v) / gmax)))
        (i0, j0, k0), t0 = max(cells.items(), key=lambda kv: abs(kv[1]))
        I = sorted({i for i, _, _ in cells}); J = sorted({j for _, j, _ in cells}); K = sorted({k for _, _, k in cells})
        u = {i: cells.get((i, j0, k0), mpmath.mpf(0)) for i in I}
        v = {j: cells.get((i0, j, k0), mpmath.mpf(0)) for j in J}
        w = {k: cells.get((i0, j0, k), mpmath.mpf(0)) for k in K}
        res = max(abs(cells.get((i, j, k), mpmath.mpf(0)) - u[i] * v[j] * w[k] / (t0 * t0)) for i in I for j in J for k in K)
        out.append(f"  B. pivot cell {(i0, j0, k0)}; max |T - u v w / T0^2| over {len(I) * len(J) * len(K)} cells: log2 = {lg(res / gmax)} (relative to the global max)")
        for name, d in (("u (index i)", u), ("v (index j)", v), ("w (index k)", w)):
            out.append("     %s: " % name + "  ".join("%d:%s%s" % (a, "+" if x > 0 else "-", lg(x / t0)) for a, x in d.items()))
        print(out[-4], flush=True)
    OUT.write_text("\n".join(out) + "\n", encoding="utf-8")
    print("wrote", OUT.name)


if __name__ == "__main__":
    main()
