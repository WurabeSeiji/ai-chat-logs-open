#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""非一様な部分空間ごとの上位の成長率（K = 2 と K = 3）（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (d-1)」による。
  目的: (c-1') で K = 2 の欠陥が育たなかったのが、その欠陥に限った話か、
        K = 2 の非一様部分空間に 1 を超える率が無いのかを確かめる。
  方法: analyze_linearization_along_c3_orbit_20261209.py の線形化（同じ関数）を使い、
        k 本のベクトルを QR で直交化しながら運んで 1 歩ごとの伸びを記録する。
  背景の軌道: N = 8、O8 + ε_unif·E(0,1,0)、欠陥なし。平均をとる区間を長くするため、
        512 bit で τ = 200 まで走らせた毎歩の状態を使う（256 bit では丸めの残りが τ = 150 で 2^-47 まで育つため）。
  部分空間（u は外側の一様な方向。毎歩、行き先の歩の u で射影する）:
    K2_N  : K = 2 の非一様部分（外側が u に直交）
    K3_UN : K = 3、外側が一様・中間が非一様
    K3_NU : K = 3、外側が非一様・中間が一様
    K3_NN : K = 3、外側も中間も非一様
  外側が一様な部分空間 u ⊗ (…) は不変で、その上の力学は K = 2 の力学と同じ式になる
  （K3_UN は K2_N と同じ値になるはず。検算を兼ねる）。
  出発ベクトルは乱数ではなく cos の式（start_vectors）を各部分空間に射影して直交化したもの。
  記録: 1 歩ごとの伸び（qr_growth.tsv）、区間ごとの幾何平均、τ = 100→200 の平均。
出力: runs/nonuniform_subspace_growth_20261209/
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
import analyze_linearization_along_c3_orbit_20261209 as L  # noqa: E402

cp = L.cp
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "nonuniform_subspace_growth_20261209"
T0, T1 = 30, 200
KVEC = 12
PREC = 512


def proj(v, mode, u):
    """mode: 'K2_N', 'K3_UN', 'K3_NU', 'K3_NN'"""
    if mode == "K2_N":
        return v - np.einsum("a,ck->ack", u, np.einsum("a,ack->ck", u, v))
    pu1 = lambda x: np.einsum("a,eck->aeck", u, np.einsum("a,aeck->eck", u, x))      # 外側を u へ
    pu2 = lambda x: np.einsum("e,ack->aeck", u, np.einsum("e,aeck->ack", u, x))      # 中間を u へ
    if mode == "K3_UN":
        y = pu1(v)
        return y - pu2(y)
    if mode == "K3_NU":
        y = pu2(v)
        return y - pu1(y)
    y = v - pu1(v)
    return y - pu2(y)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    eps = cp.runb.eps_unif_string()
    rd = OUT / "n8_orbit_p512"
    if not (rd / "states" / f"state_tau_{T1 + 1:06d}.tri2").exists():
        rd.mkdir(parents=True, exist_ok=True)
        cmd = [str(ENGINE), "--init", "O8", "--seed", f"0,1,0,{eps}", "--prec", str(PREC), "--steps", str(T1 + 1),
               "--threads", "1", "--save-every", "1", "--out-dir", str(rd)]
        (rd / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
        subprocess.run(cmd, stdout=open(rd / "stdout.txt", "w"), stderr=open(rd / "stderr.txt", "w"), check=True)
    out = L.Outer()
    G, Lin, cs = {}, {}, {}
    for t in range(T0, T1 + 2):
        a = cp.load(rd / "states" / f"state_tau_{t:06d}.tri2")
        G[t] = a / np.linalg.norm(a)
    max_err = 0.0
    n_cells = set()
    for t in range(T0, T1 + 1):
        T = L.tri(G[t])
        cs[t] = float(np.linalg.norm(T))
        max_err = max(max_err, float(min(np.abs(T / cs[t] - G[t + 1]).max(), np.abs(T / cs[t] + G[t + 1]).max())))
        Lin[t] = L.inner_L(G[t])
        n_cells.add(int((np.abs(G[t]) > 1e-6 * np.abs(G[t]).max()).sum()))
    summary = {"script": pathlib.Path(__file__).name, "eps_unif_str": eps, "prec_bits_orbit": PREC, "tau_range": [T0, T1],
               "kvec": KVEC, "max_orbit_err_tri_vs_next_state": max_err, "n_cells_gt_1e-6_set": sorted(n_cells), "subspaces": {}}
    f = open(OUT / "qr_growth.tsv", "w", encoding="utf-8", newline="\n")
    f.write("subspace\ttau_from\ttau_to\t" + "\t".join(f"r{j + 1}" for j in range(KVEC)) + "\n")
    for mode in ("K2_N", "K3_UN", "K3_NU", "K3_NN"):
        K = 2 if mode == "K2_N" else 3
        shape = (5, 512) if K == 2 else (5, 5, 512)
        v = proj(L.start_vectors(shape, KVEC), mode, out.u[T0 % 2])
        v, _ = L.qr(v)
        logs = []
        for t in range(T0, T1):
            v = L.step(v, K, out, t % 2, Lin[t], cs[t])
            v = proj(v, mode, out.u[(t + 1) % 2])
            v, r = L.qr(v)
            logs.append(np.log(r))
            f.write(f"{mode}\t{t}\t{t + 1}\t" + "\t".join(f"{x:.6f}" for x in r) + "\n")
        logs = np.array(logs)
        win = {f"{T0 + 10 * n}->{T0 + 10 * n + 10}": np.exp(logs[10 * n:10 * n + 10].mean(axis=0)).tolist() for n in range((T1 - T0) // 10)}
        late = np.exp(logs[100 - T0:].mean(axis=0))
        half1 = np.exp(logs[100 - T0:150 - T0].mean(axis=0))
        half2 = np.exp(logs[150 - T0:].mean(axis=0))
        top = v[..., 0]
        w = (top ** 2).sum(axis=-1)
        w = w / w.sum()
        summary["subspaces"][mode] = {"mean_per_step_growth_tau100_200": late.tolist(), "tau100_150": half1.tolist(),
                                      "tau150_200": half2.tolist(), "by_window": win, "top_vector_type_weights": w.tolist()}
        print(f"{mode}: mean per-step growth tau 100->200: {np.round(late, 4).tolist()}", flush=True)
        print(f"    tau 100->150: {np.round(half1[:6], 4).tolist()}   tau 150->200: {np.round(half2[:6], 4).tolist()}", flush=True)
    f.close()
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
