#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：対照走行（過去の代表的な走行 12 通り）の、系 0（Tri のまま）と系 R（板ごとに大きさ 1）の違い。2026-12-22
入力: runs/control_past_runs_20261222/。系 0 の状態は、バイト一致を確かめた過去の走行の状態ファイルを読む。
読む量（保存した歩ごと）。状態は変えない:
  cells64  : その歩の最大の |値| から 64 ビット以内にあるマスの数（両方の系）。cells_all: 0 でないマスの数
  plates64 : 大きさが、一番大きい板から 64 ビット以内にある板の数（系 0。系 R は 0 でない板が全部 1）
  g        : log2( |Tri(T)| / |T|^3 )。1 歩ごとの全体の伸び。形だけで決まる。
             系 0 は軌跡から k_tri + norm_log2(τ) − 3 norm_log2(τ−1)。系 R は割った量から (1/2) log2 Σ_j r_j² − (3/2) log2（0 でない板の数）
  angle    : 系 0 の状態を板ごとに大きさ 1 にそろえたものと、系 R の状態の間の角（度。符号込み）。0 なら、2 つの系の違いは板の大きさだけ
  angle_plate_max : 板ごとに測った同じ角の最大
値は仮数 13 桁（16 進）と指数の整数の差から倍精度で作る（読出しだけの丸め）。最大より 1,000 ビット以上小さいマスは角の計算では 0 とする。
出力: runs/control_past_runs_20261222/readout_<名前>.tsv、readout_summary.txt
"""
import csv, importlib.util, json, math, multiprocessing as mpx, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.dont_write_bytecode = True
src = (HERE / "run_control_past_representative_runs_in_system_0_and_system_R_20261222.py").read_text(encoding="utf-8").rsplit("\nmain()", 1)[0]
G = {"__name__": "c", "__file__": str(HERE / "x.py")}; exec(compile(src, "c", "exec"), G)
CASES, OUT = G["CASES"], G["OUT"]


def load(p):
    idx, sg, ex, lm, N = [], [], [], [], None
    with open(p, encoding="ascii") as f:
        for line in f:
            if line[0] == "#":
                continue
            if line[0].isalpha():
                k, _, v = line.partition(" ")
                N = int(v) if k == "N" else N; continue
            a, b, c, tok, e2 = line.split(); neg = tok[0] == "-"; m, _, e16 = tok.lstrip("-").partition("@"); hx = m[2:15]; v = int(hx, 16)
            idx.append((int(a) * N + int(b)) * N + int(c)); sg.append(-1.0 if neg else 1.0); ex.append(4 * int(e16) + int(e2)); lm.append(math.log2(v) - 4 * len(hx))
    top = max(ex); l = np.array([max(float(e - top), -1e30) if top - e < 10 ** 30 else -1e30 for e in ex]) + np.array(lm)
    l -= l.max(); return N, np.array(idx), np.array(sg), l


def dense(N, i, s, l):
    """板ごとに一番大きいマスを基準にして大きさ 1 にそろえた配列（(N, N·N)：板 j、(i,k)）"""
    j = (i // N) % N; T = np.zeros((N, N * N)); top = np.full(N, -np.inf); np.maximum.at(top, j, l)
    d = l - top[j]; T[j, (i // (N * N)) * N + i % N] = np.where(d > -1000, s * np.exp2(np.maximum(d, -1000)), 0)
    n = np.sqrt((T ** 2).sum(axis=1)); size = np.where(n > 0, top + np.log2(np.where(n > 0, n, 1)), -np.inf)
    return T / np.where(n > 0, n, 1)[:, None], size


def one(a):
    name, t, p0, pR = a; N, i0, s0, l0 = load(p0); _, iR, sR, lR = load(pR)
    A, z0 = dense(N, i0, s0, l0); B, zR = dense(N, iR, sR, lR); c = (A * B).sum(axis=1); ok = (z0 > -np.inf) & (zR > -np.inf)
    ang = lambda x: math.degrees(math.acos(max(-1, min(1, x))))
    # 角の精度：1 − cos で 1e-16 なので約 1e-6 度。小さい角は差のノルムから
    dif = lambda x, y: 2 * math.degrees(math.asin(min(1, np.linalg.norm(x - y) / 2)))
    pl = [dif(A[j], B[j]) for j in range(N) if ok[j]]; k = max(int(ok.sum()), 1)
    return (t, int((l0 > -64).sum()), int((lR > -64).sum()), len(l0), len(lR), int((z0 > z0.max() - 64).sum()), int((zR > -np.inf).sum()),
            2 * math.degrees(math.asin(min(1, np.linalg.norm(A - B) / 2 / math.sqrt(k)))), max(pl) if pl else float("nan"), float(z0[z0 > -np.inf].min() - z0.max()))


def growth(name):
    r = list(csv.DictReader(open(OUT / "system_0" / name / "trajectory.tsv"), delimiter="\t")); nl = [float(x["norm_log2"]) for x in r]
    g0 = {int(r[i]["tau"]): int(r[i]["k_tri"]) + nl[i] - 3 * nl[i - 1] for i in range(1, len(r))}
    d = {}
    for x in csv.DictReader(open(OUT / "system_R" / name / "divided_sizes.tsv"), delimiter="\t"):
        d.setdefault(int(x["tau"]), []).append(float(x["log2_size"]))
    gR = {}
    for t in sorted(d):
        if t and t - 1 in d:
            v = np.array(d[t]); m = v.max(); gR[t] = .5 * (2 * m + np.log2(np.exp2(2 * (v - m)).sum())) - 1.5 * math.log2(len(d[t - 1]))
    return g0, gR


def main():
    out = []; names = [n for n in CASES if (OUT / "system_R" / n / "done.json").exists()]
    for name in names:
        old = CASES[name][0]; js = [(name, int(p.stem[-6:]), old / "states" / p.name, p) for p in sorted((OUT / "system_R" / name / "states").glob("*.tri2"))]
        with mpx.Pool(6) as pool:
            rows = pool.map(one, js, chunksize=4)
        g0, gR = growth(name)
        with open(OUT / f"readout_{name}.tsv", "w", encoding="utf-8") as f:
            f.write("tau\tcells64_system0\tcells64_systemR\tcells_system0\tcells_systemR\tplates64_system0\tplates_systemR\tangle_deg\tangle_plate_max_deg\tsmallest_plate_log2_system0\tg_system0\tg_systemR\n")
            for r in rows:
                f.write("\t".join(f"{x:.6g}" if isinstance(x, float) else str(x) for x in r) + f"\t{g0.get(r[0], float('nan')):.6f}\t{gR.get(r[0], float('nan')):.6f}\n")
        n = [r for r in rows if r[7] > 1]; e = rows[-1]
        out.append(f"{name}: {len(rows)} steps to {e[0]}\n   first saved step with angle > 1 deg: {n[0][0] if n else 'none'}; largest angle {max(r[7] for r in rows):.4g} deg\n   last step: cells within 64 bits {e[1]} (system 0) {e[2]} (system R); nonzero cells {e[3]} {e[4]}; plates within 64 bits {e[5]} (system 0) of {e[6]}; angle {e[7]:.4g} deg; g {g0[e[0]]:.4f} {gR[e[0]]:.4f}")
        print(out[-1], flush=True)
    (OUT / "readout_summary.txt").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
