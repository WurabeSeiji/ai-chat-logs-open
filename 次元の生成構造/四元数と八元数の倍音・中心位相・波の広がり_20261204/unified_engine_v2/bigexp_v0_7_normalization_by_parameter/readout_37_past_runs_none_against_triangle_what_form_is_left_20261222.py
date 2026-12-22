#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：発見前の過去の走行 37 本で、正規化なし（過去の記録）と三角形ごとの正規化で、最後に何が残ったか。2026-12-22
状態は変えない。読み込みと配列化は readout_five_ways_…py の load・arr をそのまま使う（仮数 13 桁の倍精度）。何度でも走らせられ、終わっていない走行は飛ばす。
  cells / cells64 : 0 でないマスの数 / 最大から 64 ビット以内のマスの数
  parts           : i, j, k の 3 通りの行列の特異値のうち、最大の 10^-9 倍より大きいものの数。1,1,1 = 3 本のベクトルの積（1 方向だけの形）、2,2,2 = 2×2×2 の形
  sizes           : 64 ビット以内のマスの |値| の種類の数（相対 1e-9 で同じと見る）。spread: 最大 ÷ 最小
  step1, step2    : 最後の状態と、1 歩前・2 歩前の状態の角（度、全体の大きさは除く、符号は残す）
  half            : 最後の状態と、歩数が半分以下でいちばん近い、偶奇が同じ保存した状態との角（度、大きさと全体の符号は除く）
  start           : 最後の状態と 0 歩目の角（度、同上）
出力: runs/past_37_runs_triangle_20261222/readout_none_against_triangle.tsv
"""
import importlib, json, math, multiprocessing as mpx, pathlib
import numpy as np

RO = importlib.import_module("readout_five_ways_what_is_left_and_is_it_at_rest_20261222"); RUN = importlib.import_module("run_37_past_runs_before_the_2x2x2_was_found_same_length_normalize_triangle_20261222")
f = lambda d, t: d / "states" / f"state_tau_{t:06d}.tri2"


def st(d, t):
    N, I, s, L, _, _ = RO.load(f(d, t)); T = RO.arr(N, I, s, L) if len(I) else np.zeros((N,) * 3); return T, I, L


def ang(a, b, sign):
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b); m = np.linalg.norm(a - b); m = m if sign else min(m, np.linalg.norm(a + b)); return 2 * math.degrees(math.asin(min(1, m / 2)))


def look(d):
    ts = sorted(int(p.stem[-6:]) for p in (d / "states").glob("*.tri2")); e = ts[-1]; T, I, L = st(d, e)
    if not len(I):
        return dict(tau=e, cells=0, cells64=0, parts="0,0,0", sizes=0, spread="-", step1="-", step2="-", half="-", start="-")
    pr = []
    for x in range(3):
        w = np.linalg.svd(np.moveaxis(T, x, 0).reshape(len(T), -1), compute_uv=False); pr.append(int((w > 1e-9 * w[0]).sum()))
    q = np.sort(np.exp2(L[L > -64])); h = [t for t in ts if 0 < t <= e // 2 and (e - t) % 2 == 0]; g = lambda t, s: f"{ang(T, st(d, t)[0], s):.3g}" if t in ts else "-"
    return dict(tau=e, cells=len(I), cells64=len(q), parts=",".join(map(str, pr)), sizes=int(1 + (np.diff(q) > 1e-9 * q[1:]).sum()), spread=f"{q[-1] / q[0]:.6g}", step1=g(e - 1, True), step2=g(e - 2, True), half=g(h[-1], False) if h else "-", start=g(0, False))


def one(a):
    n, old = a; d = RUN.OUT / n; m = json.loads((old / "run_meta.json").read_text()); return n, m["N"], m["prec_bits_requested"], look(old), look(d)


def main():
    J = [(n, o) for n, o in RUN.jobs() if (RUN.OUT / n / "done.json").exists()]
    with mpx.Pool(4) as p:
        R = p.map(one, J, chunksize=1)
    k = list(R[0][3]); out = ["run\tN\tprec\t" + "\t".join(f"none_{x}" for x in k) + "\t" + "\t".join(f"triangle_{x}" for x in k)]
    for n, N, pr, a, b in R:
        out.append("\t".join(map(str, [n, N, pr, *a.values(), *b.values()]))); s = lambda z: " ".join(f"{x}={z[x]}" for x in k)
        print(f"{n} (N={N}, {pr} bit)\n    none     {s(a)}\n    triangle {s(b)}")
    (RUN.OUT / "readout_none_against_triangle.tsv").write_text("\n".join(out) + "\n", encoding="utf-8"); print(len(R), "of 37")


if __name__ == "__main__":
    main()
