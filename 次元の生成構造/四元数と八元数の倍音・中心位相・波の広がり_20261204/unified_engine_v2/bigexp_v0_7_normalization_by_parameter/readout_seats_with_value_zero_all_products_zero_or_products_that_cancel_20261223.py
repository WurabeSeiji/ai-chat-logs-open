#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：値が 0 の席の中身。積が全部 0 なのか、0 でない積が打ち消し合って和が 0 なのか。状態は変えない（保存した状態だけを使う）。2026-12-23
保存した状態 T から、次の歩の席ごとに、N³ 個の積 x = T_ipq T_qjr T_rpk について次を作る（正規化なしの Tri の和）。
  S = Σ x（席の値）、A = Σ |x|、P = Σ x²、n = 0 でない積の数
席の分類（倍精度。状態の値は上位 13 桁（16 進））:
  empty  : n = 0（積が全部 0。値は 0）
  cancel : n > 0 で |S| ≤ 1e-12 × A（打ち消し合いで 0。1e-12 は倍精度の丸めより上に置いた線）
  small  : それ以外で |S| ≤ 1e-9 × 最大の |S|（値はあるが見えない。これまでの 1e-9 の線と同じ）
  seen   : 残り
読む量:
  hidden = cancel の席の P の合計 ÷ 全部の席の P の合計（打ち消し合った席に隠れた、積の二乗和の割合）
  open   = seen の席の |S| / A の最小と最大（1 なら打ち消しなし）
確認: 0 歩目の種なしの状態（値が全部同じ大きさ）は、符号だけの整数で厳密に数え直し、倍精度の分類と一致するかを見る。
注意: 席ごとの 0 は、添字の読み方（基底）で変わる。ここでは保存したままの添字で読む。
出力: runs/readout_zero_seats_20261223/table.tsv、summary.txt
"""
import importlib
import numpy as np
RO = importlib.import_module("readout_five_ways_what_is_left_and_is_it_at_rest_20261222"); OUT = RO.HERE / "runs" / "readout_zero_seats_20261223"; F5 = RO.OUT; O6 = RO.HERE / "runs" / "one_pair_6_runs_20261222"
CASES = [("2x2x2 sparse N=8, no seed", F5 / "none/sparse_n8__noseed"), ("2x2x2 packed N=8, no seed", F5 / "none/packed_n8__noseed"), ("2x2x2 sparse N=64, no seed", F5 / "none/sparse_n64__noseed"), ("one pair, no disturbance", O6 / "none__none"),
         ("2x2x2 sparse N=8, seed, none", F5 / "none/sparse_n8__seed"), ("2x2x2 packed N=8, seed, none", F5 / "none/packed_n8__seed"), ("2x2x2 sparse N=64, seed, none", F5 / "none/sparse_n64__seed"),
         ("2x2x2 sparse N=8, seed, triangle", F5 / "triangle/sparse_n8__seed"), ("2x2x2 packed N=8, seed, triangle", F5 / "triangle/packed_n8__seed")]


def tri(T):
    N = len(T); X = np.tensordot(T, T, axes=(2, 0)).transpose(0, 2, 1, 3).reshape(N * N, N * N)   # (i,j),(p,r)
    return (X @ T.transpose(1, 0, 2).reshape(N * N, N)).reshape(N, N, N)                           # T_rpk を (p,r),k に


def main():
    OUT.mkdir(parents=True, exist_ok=True); rng = np.cos(np.arange(125.) ** 2).reshape(5, 5, 5); assert np.abs(tri(rng) - np.einsum("ipq,qjr,rpk->ijk", rng, rng, rng)).max() < 1e-12
    rows, txt = ["state\ttau\tseats\tempty\tcancel\tsmall\tseen\thidden\topen_min\topen_max\tproducts_in_a_cancel_seat"], []
    for name, d in CASES:
        ts = sorted(int(p.stem[-6:]) for p in (d / "states").glob("*.tri2")); pick = [t for t in ts if t <= 20] + [ts[int(k)] for k in np.linspace(0, len(ts) - 1, 9)[1:]]; pick = sorted(set(pick)); R = []
        for t in pick:
            N, I, s, L, nt, _ = RO.load(d / "states" / f"state_tau_{t:06d}.tri2"); T = RO.arr(N, I, s, L); nz = np.zeros((N,) * 3); nz[tuple(I.T)] = 1
            S, A, P, n = tri(T), tri(np.abs(T)), tri(T * T), np.rint(tri(nz)); e = n == 0; c = ~e & (np.abs(S) <= 1e-12 * A); m = ~e & ~c & (np.abs(S) <= 1e-9 * np.abs(S).max()); q = ~(e | c | m)
            if t == 0 and nt == 1:
                Z = tri(np.sign(T)); assert np.abs(Z - np.rint(Z)).max() == 0 and ((Z == 0) & ~e == c).all(); txt.append(f"{name}: exact integer count at step 0 agrees")
            o = np.abs(S[q]) / A[q]; r = (t, N ** 3, int(e.sum()), int(c.sum()), int(m.sum()), int(q.sum()), P[c].sum() / P.sum(), o.min(), o.max(), f"{int(n[c].min())}..{int(n[c].max())}" if c.any() else "-"); R.append(r)
            rows.append(name + "\t" + "\t".join(f"{x:.6g}" if isinstance(x, float) else str(x) for x in r))
        txt.append(f"\n{name} ({len(R)} steps read, {R[0][0]}..{R[-1][0]})"); last = None
        for r in R:
            k = (r[2:6], round(r[6], 4), round(r[7], 3), round(r[8], 3), r[9])
            if k != last:
                txt.append(f"   from step {r[0]:6d}: empty {r[2]}, cancel {r[3]}, small {r[4]}, seen {r[5]}; hidden {r[6]:.4f}; open {r[7]:.3f}..{r[8]:.3f}; products in a cancel seat {r[9]}")
            last = k
    (OUT / "table.tsv").write_text("\n".join(rows) + "\n"); (OUT / "summary.txt").write_text("\n".join(txt) + "\n"); print("\n".join(txt))


if __name__ == "__main__":
    main()
