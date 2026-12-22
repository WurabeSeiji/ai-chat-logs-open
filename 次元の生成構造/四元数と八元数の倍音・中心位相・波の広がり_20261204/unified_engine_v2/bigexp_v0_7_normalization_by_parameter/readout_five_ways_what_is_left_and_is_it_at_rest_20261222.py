#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：正規化 5 通りの 30 本。何が残り、止まっているか。2026-12-22
保存した全部の歩で読む。状態は変えない。
  kept      : 0 でないマスの集合と符号が none（種なしの基準）の同じ歩と同じで、|値| が全マスで 1 ビットも違わない歩の数（種なしだけ）
  cells     : 0 でないマスの数。cells64: 最大から 64 ビット以内のマスの数
  parts     : 位置の 8 マス配列への分かれ方を見るため、行 (i) × (j,k) の行列の特異値のうち、最大の 10^-9 より大きいものの数（i, j, k の 3 通り）。1,1,1 なら 3 本のベクトルの積
  largest   : 最大の |値| の log2（none は 2^E を除いた値なので意味が無く、書かない）
  to_none   : none の同じ歩の状態との角（全体の大きさと全体の符号を除く、度）
  spread    : 64 ビット以内のマスの、最大 ÷ 最小
値は仮数 13 桁と指数の整数の差から倍精度で作る。最大より 1,000 ビット以上小さいマスは角と特異値では 0。
出力: runs/five_ways_20261222/readout_<状態>.tsv、readout_summary.txt
"""
import math, multiprocessing as mpx, pathlib, sys
import numpy as np

sys.set_int_max_str_digits(0)
HERE = pathlib.Path(__file__).resolve().parent; OUT = HERE / "runs" / "five_ways_20261222"; MODES = ("none", "whole", "block8", "cell", "triangle")


def load(p):
    I, sg, ex, lm, tok, N = [], [], [], [], set(), None
    for l in open(p, encoding="ascii"):
        if l[0] == "#":
            continue
        if l[0].isalpha():
            k, _, v = l.partition(" "); N = int(v) if k == "N" else N; continue
        a = l.split(); m, _, x = a[3].lstrip("-").partition("@"); h = m[2:15]
        I.append((int(a[0]), int(a[1]), int(a[2]))); sg.append(-1. if a[3][0] == "-" else 1.); ex.append(4 * int(x) + int(a[4])); lm.append(math.log2(int(h, 16)) - 4 * len(h)); tok.add((m, x, a[4]))
    if not I:
        return N, np.zeros((0, 3), int), np.zeros(0), np.zeros(0), 0, 0.
    t = max(ex); L = np.array([float(max(e - t, -10 ** 9)) for e in ex]) + np.array(lm); big = float(t) if t < 10 ** 300 else math.inf
    return N, np.array(I), np.array(sg), L - L.max(), len(tok), big + L.max()


def arr(N, I, s, L):
    T = np.zeros((N, N, N)); T[tuple(I.T)] = np.where(L > -1000, s * np.exp2(np.maximum(L, -1000)), 0); return T


def one(a):
    name, m, t = a; f = f"state_tau_{t:06d}.tri2"; p = OUT / m / name / "states" / f
    if not p.exists():
        return None
    N, I, s, L, nt, big = load(p)
    if not len(I):
        return (m, t, 0, 0, 0, 0, "0,0,0", -math.inf, float("nan"), 0.)
    T = arr(N, I, s, L); N0, I0, s0, L0, _, _ = load(OUT / "none" / name / "states" / f); B = arr(N0, I0, s0, L0); c = abs((T * B).sum()) / np.linalg.norm(T) / np.linalg.norm(B)
    a, b = T / np.linalg.norm(T), B / np.linalg.norm(B); ang = 2 * math.degrees(math.asin(min(1, min(np.linalg.norm(a - b), np.linalg.norm(a + b)) / 2)))
    pr = []
    for x in range(3):
        w = np.linalg.svd(np.moveaxis(T, x, 0).reshape(N, -1), compute_uv=False); pr.append(int((w > 1e-9 * w[0]).sum()))
    same = len(I) == len(I0) and (I == I0).all() and (s == s0).all() and nt == 1; q = L > -64
    return (m, t, int(same), nt, len(I), int(q.sum()), ",".join(map(str, pr)), big, ang, float(np.exp2(-L[q].min())))


def main():
    out = []
    for name in ("sparse_n8__noseed", "packed_n8__noseed", "sparse_n64__noseed", "sparse_n8__seed", "packed_n8__seed", "sparse_n64__seed"):
        if not all((OUT / m / name / "done.json").exists() for m in MODES):
            out.append(f"{name}: not finished"); continue
        ts = sorted(int(p.stem[-6:]) for p in (OUT / "none" / name / "states").glob("*.tri2"))
        with mpx.Pool(7) as pool:
            R = [r for r in pool.map(one, [(name, m, t) for m in MODES for t in ts], chunksize=8) if r]
        (OUT / f"readout_{name}.tsv").write_text("normalize\ttau\tsame_as_none_and_one_size\tdistinct_sizes\tcells\tcells64\tparts_i_j_k\tlog2_largest\tangle_to_none_deg\tspread\n" + "\n".join("\t".join(f"{x:.6g}" if isinstance(x, float) else str(x) for x in r) for r in R) + "\n", encoding="utf-8")
        out.append(f"\n{name} ({len(ts)} saved steps to {ts[-1]})")
        for m in MODES:
            q = [r for r in R if r[0] == m]; e = q[-1]; n = next((r[1] for r in q if r[8] > 1), None)
            last = [r for r in q[-6:]]; out.append(f"  {m:8s}: " + (f"kept at {sum(r[2] for r in q)} of {len(q)} steps; " if "noseed" in name else "") + f"last saved step {e[1]}: cells {e[4]}, within 64 bits {e[5]}, parts {e[6]}, spread {e[9]:.4g}, angle to none {e[8]:.4g} deg (largest {np.nanmax([r[8] for r in q]):.4g}, first over 1 deg at {n}), log2 largest {e[7]:.4g}")
    print("\n".join(out)); (OUT / "readout_summary.txt").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
