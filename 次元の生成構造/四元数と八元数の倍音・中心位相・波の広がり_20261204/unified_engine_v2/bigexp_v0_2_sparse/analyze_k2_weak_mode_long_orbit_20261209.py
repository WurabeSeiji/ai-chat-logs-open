#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""K = 2 の非一様部分の弱い成長（1.05 前後）を長い軌道で追い、どの成分に乗っているかを読む（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (e-1)」（精度は相談のうえ 1024 bit に変更）による。
  - 背景: N = 8、O8 + ε_unif·E(0,1,0)、欠陥なし。1024 bit と 512 bit の両方で τ = 501 まで毎歩保存。
  - 精度の比較: 各 τ で、二乗和の平方根を 1 にそろえた 1024 bit と 512 bit の状態の差の最大（倍精度で読む）を記録し、
    差が 10^-9、10^-6、10^-3 を初めて超える τ を出す。線形化には 1024 bit の軌道を使う。
  - 線形化と QR は analyze_nonuniform_subspace_growth_20261209.py と同じ関数（K2_N: K = 2 の非一様部分）。
    上位 6 本を τ = 30 から 500 まで運び、1 歩ごとの伸びを記録。100 歩ごと・50 歩ごとの幾何平均を出す。
  - τ = 500 の上位 2 本について、外側の型（A0,B1,B2,B3,Phi）の重みと、
    内側の区分の重みを出す。内側の区分は 1024 bit の軌道の τ = 100 の状態で決める:
      dom48 = 最大成分の 10^-6 より大きい 48 マス、pureC8 = 添字がすべて {0,1} の 8 マス、other = 残り 456 マス
      （other のうち、N = 8 の走行で非ゼロになる 72 マス〔other72〕とそれ以外〔zero384〕も分けて出す）。
  - 上位 2 本の内側のマスごとの重みを top_mode_inner_weights.tsv に書く（2026-12-09 追加。他の出力は変えていない）。
出力: runs/k2_weak_mode_long_orbit_20261209/
"""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_nonuniform_subspace_growth_20261209 as ns  # noqa: E402

L, cp = ns.L, ns.cp
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "k2_weak_mode_long_orbit_20261209"
T0, T1 = 30, 500
KVEC = 6


def orbit_dir(prec: int) -> pathlib.Path:
    rd = OUT / f"n8_orbit_p{prec}"
    if not (rd / "states" / f"state_tau_{T1 + 1:06d}.tri2").exists():
        rd.mkdir(parents=True, exist_ok=True)
        eps = cp.runb.eps_unif_string()
        cmd = [str(ENGINE), "--init", "O8", "--seed", f"0,1,0,{eps}", "--prec", str(prec), "--steps", str(T1 + 1),
               "--threads", "1", "--save-every", "1", "--out-dir", str(rd)]
        (rd / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
        subprocess.run(cmd, stdout=open(rd / "stdout.txt", "w"), stderr=open(rd / "stderr.txt", "w"), check=True)
    return rd


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d1024, d512 = orbit_dir(1024), orbit_dir(512)
    G = {}
    first = {"1e-9": None, "1e-6": None, "1e-3": None}
    with open(OUT / "precision_compare.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\tmax_abs_diff_1024_vs_512\tn_cells_gt_1e-6_p1024\tmax_abs_outside_dom48_p1024\n")
        dom_mask = None
        for t in range(0, T1 + 2):
            a = cp.load(d1024 / "states" / f"state_tau_{t:06d}.tri2")
            a = a / np.linalg.norm(a)
            b = cp.load(d512 / "states" / f"state_tau_{t:06d}.tri2")
            b = b / np.linalg.norm(b)
            G[t] = a
            if t == 100:
                dom_mask = np.abs(a) > 1e-6 * np.abs(a).max()
            diff = float(np.abs(a - b).max())
            n = int((np.abs(a) > 1e-6 * np.abs(a).max()).sum())
            outside = float(np.abs(a[~dom_mask]).max()) if dom_mask is not None else float("nan")
            f.write(f"{t}\t{diff:.3e}\t{n}\t{outside:.3e}\n")
            for k, th in (("1e-9", 1e-9), ("1e-6", 1e-6), ("1e-3", 1e-3)):
                if first[k] is None and diff > th:
                    first[k] = t
    print("first tau where 1024 vs 512 differ by more than:", first, flush=True)

    # 内側の区分
    nz_ever = np.zeros((8, 8, 8), dtype=bool)
    for t in range(0, T1 + 2):
        nz_ever |= (G[t] != 0)
    pure = np.zeros((8, 8, 8), dtype=bool)
    pure[:2, :2, :2] = True
    cls = {"dom48": dom_mask, "pureC8": pure, "other72": nz_ever & ~dom_mask & ~pure, "zero384": ~nz_ever}
    counts = {k: int(m.sum()) for k, m in cls.items()}

    out = L.Outer()
    Lin, cs = {}, {}
    max_err = 0.0
    for t in range(T0, T1 + 1):
        T = L.tri(G[t])
        cs[t] = float(np.linalg.norm(T))
        max_err = max(max_err, float(min(np.abs(T / cs[t] - G[t + 1]).max(), np.abs(T / cs[t] + G[t + 1]).max())))
        Lin[t] = L.inner_L(G[t])
    v = ns.proj(L.start_vectors((5, 512), KVEC), "K2_N", out.u[T0 % 2])
    v, _ = L.qr(v)
    logs = []
    with open(OUT / "qr_growth.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau_from\ttau_to\t" + "\t".join(f"r{j + 1}" for j in range(KVEC)) + "\n")
        for t in range(T0, T1):
            v = L.step(v, 2, out, t % 2, Lin[t], cs[t])
            v = ns.proj(v, "K2_N", out.u[(t + 1) % 2])
            v, r = L.qr(v)
            logs.append(np.log(r))
            f.write(f"{t}\t{t + 1}\t" + "\t".join(f"{x:.6f}" for x in r) + "\n")
    logs = np.array(logs)

    def gm(a, b):
        return np.exp(logs[a - T0:b - T0].mean(axis=0)).tolist()

    win100 = {f"{a}->{a + 100}": gm(a, a + 100) for a in (100, 200, 300, 400)}
    win50 = {f"{a}->{a + 50}": gm(a, a + 50) for a in range(50, 500, 50)}
    comp = []
    for j in (0, 1):
        x = v[..., j]
        wo = (x ** 2).sum(axis=1)
        wi = (x ** 2).sum(axis=0).reshape(8, 8, 8)
        comp.append({"rank": j + 1, "outer_types": dict(zip(L.TYPES, (wo / wo.sum()).tolist())),
                     "inner_classes": {k: float(wi[m].sum() / wi.sum()) for k, m in cls.items()}})
    # 上位 2 本の内側のマスごとの重み（作業 (f-1) の欠陥の位置を選ぶのに使う）
    cname = np.full((8, 8, 8), "", dtype=object)
    for k, m in cls.items():
        cname[m] = k
    with open(OUT / "top_mode_inner_weights.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("a1\ta2\ta3\tclass\tweight_rank1\tweight_rank2\n")
        ws = []
        for j in (0, 1):
            wi = (v[..., j] ** 2).sum(axis=0).reshape(8, 8, 8)
            ws.append(wi / wi.sum())
        for a in range(8):
            for b in range(8):
                for c in range(8):
                    f.write(f"{a}\t{b}\t{c}\t{cname[a, b, c]}\t{ws[0][a, b, c]:.6e}\t{ws[1][a, b, c]:.6e}\n")
    summary = {"script": pathlib.Path(__file__).name, "eps_unif_str": cp.runb.eps_unif_string(), "tau_range": [T0, T1], "kvec": KVEC,
               "first_tau_1024_vs_512_diff_gt": first, "max_orbit_err_tri_vs_next_state": max_err,
               "inner_class_counts": counts, "growth_by_100": win100, "growth_by_50": win50, "top2_composition_at_tau500": comp}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    for k, x in win100.items():
        print(k, np.round(x, 4).tolist(), flush=True)
    for k, x in win50.items():
        print("  ", k, np.round(x[:3], 4).tolist(), flush=True)
    print("class counts", counts)
    for c in comp:
        print(c, flush=True)


if __name__ == "__main__":
    main()
