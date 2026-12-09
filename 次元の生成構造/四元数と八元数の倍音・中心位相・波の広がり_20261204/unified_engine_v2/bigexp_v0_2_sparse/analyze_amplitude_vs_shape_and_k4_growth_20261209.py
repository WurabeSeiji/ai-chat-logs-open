#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""11/9 で育つ向きは「ブロックの大きさだけ」か「形も」か、段を増やすと率はどうなるか（2026-12-09）。

木原さんの問い（局所の正規化で何を捨てることになるか、N = 4096 以上でも同じか）を受け、
主任代行（Web の Gemini 4 Neon）と Claude Code が先に測ると提案した 2 点。線形化の式・関数・外側の G2 不変 5 次元基底は
analyze_linearization_along_c3_orbit_20261209.py と同じ。背景の N = 8 軌道は作業 (e-1) の 1024 bit のもの。

言葉の定義:
  「大きさだけの向き」= 乱れが δ = W ⊗ Ĝ_τ の形（W は外側の段の係数、Ĝ_τ は背景の内側の状態）。
     各ブロックが背景と同じ内側の状態のまま、ブロックごとの定数倍だけが違う。
  「形の向き」= 内側の成分が Ĝ_τ に直交する部分。
  「全段非一様」= 外側のどの段でも、背景の向き u に直交する部分（K = 3 なら前段の K3_NN）。

(1) 大きさだけの向きの力学（厳密な構造）:
    L^(m)_{Ĝ}(Ĝ) = Tri(Ĝ)（m = 1,2,3 のどれでも）なので、δ = W ⊗ Ĝ_τ は 1 歩で
      δ' = [ Σ_m (Lo^m ⊗ … ⊗ Lo^m) W ] ⊗ Ĝ_{τ+1} / 6^(K-1)
    になる（相対の大きさ。Lo^m は外側 O8／Õ8 の 5×5 の行列）。つまり大きさだけの向きは不変な部分空間で、
    その力学は内側の状態に依らず、外側の代数だけで決まる。
    外側の段の数 n = K−1 = 1,2,3,4 について、2 歩ぶんの行列 M(Õ8)·M(O8) を全段非一様の部分に制限し、
    固有値の絶対値の平方根（1 歩あたりの率）を出す。→ amplitude_sector_rates.tsv
    確認: 上の式を、内側も含めた step（K = 2, 3）の結果と比べる（τ = 100）。
(2) K = 3 の全段非一様の部分で、24 本を QR で τ = 30→200 運び、各ベクトルと張る空間について
    「大きさだけの向き」の割合（Σ (v·Ĝ_τ)^2 / ||v||^2）を τ = 100, 150, 200 で出す。張る空間については、
    大きさだけの部分空間への射影の特異値の二乗（最大・最小）も出す。→ k3_amplitude_fraction.tsv
    あわせて「形の向き」だけに制限した力学（毎歩 Ĝ 成分を落とす。大きさだけの向きが不変なので商の力学になる）の
    上位 12 本の率も出す。→ k3_shape_only_growth.tsv
(3) K = 4（N = 4096 に当たる）の全段非一様の部分（5^3 × 512 次元から）で 8 本を QR で τ = 30→150 運び、
    1 歩ごとの伸びを記録。τ = 100→150 の幾何平均と、大きさだけの向きの割合を出す。→ k4_qr_growth.tsv
出発ベクトルは cos の式（乱数ではない）。出力: runs/amplitude_vs_shape_and_k4_growth_20261209/
"""
from __future__ import annotations

import functools
import json
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_linearization_along_c3_orbit_20261209 as L  # noqa: E402

cp = L.cp
ORBIT = HERE / "runs" / "k2_weak_mode_long_orbit_20261209" / "n8_orbit_p1024" / "states"
OUT = HERE / "runs" / "amplitude_vs_shape_and_k4_growth_20261209"
T0, T1, T1_K4 = 30, 200, 150


def step_any(v, n_outer, out, par, Li, c):
    """v: (5,)*n_outer + (512, k)。1 歩ぶんの線形化（相対の大きさ）。"""
    Lo = out.L[par]
    res = 0.0
    for m in range(3):
        w = np.moveaxis(np.tensordot(Li[m], v, axes=([1], [n_outer])), 0, n_outer)
        for ax in range(n_outer):
            w = np.moveaxis(np.tensordot(Lo[m], w, axes=([1], [ax])), 0, ax)
        res = res + w
    return res / (6.0 ** n_outer * c)


def proj_all_nonuniform(v, n_outer, u):
    for ax in range(n_outer):
        comp = np.tensordot(u, v, axes=([0], [ax]))
        v = v - np.moveaxis(np.multiply.outer(u, comp), 0, ax)
    return v


def remove_background_inner(v, n_outer, g):
    comp = np.tensordot(v, g, axes=([n_outer], [0]))            # (5,..,k)
    return v - np.moveaxis(np.multiply.outer(comp, g), -1, n_outer)


def amp_fraction(v, n_outer, g):
    """各ベクトルの大きさだけの割合と、張る空間の射影の特異値の二乗。"""
    comp = np.tensordot(v, g, axes=([n_outer], [0]))            # (5,..,k)
    P = comp.reshape(-1, comp.shape[-1])
    per = (P ** 2).sum(axis=0) / (v.reshape(-1, v.shape[-1]) ** 2).sum(axis=0)
    s = np.linalg.svd(P, compute_uv=False) ** 2
    return per, s


def amplitude_matrix(out, n_outer, par):
    return functools.reduce(lambda a, b: a + b,
                            [functools.reduce(np.kron, [out.L[par][m]] * n_outer) for m in range(3)]) / 6.0 ** n_outer


def nonuniform_projector(out, n_outer, par):
    u = out.u[par]
    Q1 = np.eye(5) - np.outer(u, u)
    return functools.reduce(np.kron, [Q1] * n_outer)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    out = L.Outer()
    G, Lin, cs = {}, {}, {}
    for t in range(T0, T1 + 2):
        a = cp.load(ORBIT / f"state_tau_{t:06d}.tri2")
        G[t] = a / np.linalg.norm(a)
    for t in range(T0, T1 + 1):
        cs[t] = float(np.linalg.norm(L.tri(G[t])))
        Lin[t] = L.inner_L(G[t])
    summary = {"script": pathlib.Path(__file__).name, "orbit": str(ORBIT.relative_to(HERE)), "tau_range": [T0, T1]}

    # (1) 大きさだけの向き
    rates = {}
    with open(OUT / "amplitude_sector_rates.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("n_outer_levels\tK\tN\tdim_all_nonuniform\trank\trate_per_step\n")
        for n in (1, 2, 3, 4):
            M2 = amplitude_matrix(out, n, 1) @ amplitude_matrix(out, n, 0)
            Q0 = nonuniform_projector(out, n, 0)
            ev = np.linalg.eigvals(Q0 @ M2 @ Q0)
            r = np.sort(np.sqrt(np.abs(ev)))[::-1]
            r = r[: 4 ** n]
            rates[n] = r.tolist()
            for j, x in enumerate(r):
                f.write(f"{n}\t{n + 1}\t{8 ** (n + 1)}\t{4 ** n}\t{j + 1}\t{x:.10f}\n")
            # 不変性の確認: 全段非一様の部分が M で全段非一様の部分へ写るか
            Q1 = nonuniform_projector(out, n, 1)
            leak = float(np.abs((np.eye(5 ** n) - Q1) @ amplitude_matrix(out, n, 0) @ Q0).max())
            print(f"amplitude sector n_outer={n} (K={n + 1}): top rates {np.round(r[:8], 6).tolist()}  leak={leak:.2e}", flush=True)
            summary[f"amplitude_sector_K{n + 1}"] = {"rates_per_step": r.tolist(), "leak_out_of_all_nonuniform": leak}
    # 確認: 式と step の一致（τ = 100）
    chk = {}
    for n in (1, 2):
        t = 100
        W = L.start_vectors((5,) * n, 3)                         # (5,..,3)
        v = np.moveaxis(np.multiply.outer(W, G[t].reshape(-1)), -1, n)   # (5,..,512,3)
        y = step_any(v, n, out, t % 2, Lin[t], cs[t])
        Wn = (amplitude_matrix(out, n, t % 2) @ W.reshape(-1, 3)).reshape(W.shape)
        y_pred = np.moveaxis(np.multiply.outer(Wn, G[t + 1].reshape(-1)), -1, n)
        d = float(min(np.abs(y - y_pred).max(), np.abs(y + y_pred).max()))
        chk[f"K{n + 1}"] = d
    print("check formula vs step (max abs diff, tau=100):", chk, flush=True)
    summary["check_amplitude_formula_vs_step_tau100"] = chk

    # (2) K = 3 の全段非一様
    k = 24
    v = proj_all_nonuniform(L.start_vectors((5, 5, 512), k), 2, out.u[T0 % 2])
    v, _ = L.qr(v)
    logs = []
    frac = {}
    for t in range(T0, T1):
        v = step_any(v, 2, out, t % 2, Lin[t], cs[t])
        v = proj_all_nonuniform(v, 2, out.u[(t + 1) % 2])
        v, r = L.qr(v)
        logs.append(np.log(r))
        if t + 1 in (100, 150, 200):
            per, s = amp_fraction(v, 2, G[t + 1].reshape(-1))
            frac[t + 1] = {"per_vector": per.tolist(), "span_sv2": s.tolist()}
    logs = np.array(logs)
    g3 = np.exp(logs[100 - T0:].mean(axis=0))
    with open(OUT / "k3_amplitude_fraction.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("rank\trate_tau100_200\tamp_frac_tau100\tamp_frac_tau150\tamp_frac_tau200\n")
        for j in range(k):
            f.write(f"{j + 1}\t{g3[j]:.6f}\t" + "\t".join(f"{frac[t]['per_vector'][j]:.6f}" for t in (100, 150, 200)) + "\n")
    print("K=3 all-nonuniform, 24 vectors, rates tau100->200:", np.round(g3, 4).tolist(), flush=True)
    for t in (100, 150, 200):
        print(f"  tau={t} amp fraction per vector:", np.round(frac[t]["per_vector"], 4).tolist(), flush=True)
        print(f"  tau={t} span projection sv^2:", np.round(frac[t]["span_sv2"], 4).tolist(), flush=True)
    summary["k3_all_nonuniform"] = {"rates_tau100_200": g3.tolist(), "amp_fraction": frac}

    # 形の向きだけ
    k = 12
    v = proj_all_nonuniform(L.start_vectors((5, 5, 512), k), 2, out.u[T0 % 2])
    v = remove_background_inner(v, 2, G[T0].reshape(-1))
    v, _ = L.qr(v)
    logs = []
    with open(OUT / "k3_shape_only_growth.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau_from\ttau_to\t" + "\t".join(f"r{j + 1}" for j in range(k)) + "\n")
        for t in range(T0, T1):
            v = step_any(v, 2, out, t % 2, Lin[t], cs[t])
            v = proj_all_nonuniform(v, 2, out.u[(t + 1) % 2])
            v = remove_background_inner(v, 2, G[t + 1].reshape(-1))
            v, r = L.qr(v)
            logs.append(np.log(r))
            f.write(f"{t}\t{t + 1}\t" + "\t".join(f"{x:.6f}" for x in r) + "\n")
    logs = np.array(logs)
    sh = {"100->150": np.exp(logs[70:120].mean(axis=0)).tolist(), "150->200": np.exp(logs[120:170].mean(axis=0)).tolist(),
          "100->200": np.exp(logs[70:170].mean(axis=0)).tolist()}
    for kk, x in sh.items():
        print("K=3 shape-only rates", kk, np.round(x, 4).tolist(), flush=True)
    summary["k3_shape_only_rates"] = sh

    # (3) K = 4
    k = 8
    v = proj_all_nonuniform(L.start_vectors((5, 5, 5, 512), k), 3, out.u[T0 % 2])
    v, _ = L.qr(v)
    logs = []
    with open(OUT / "k4_qr_growth.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau_from\ttau_to\t" + "\t".join(f"r{j + 1}" for j in range(k)) + "\n")
        for t in range(T0, T1_K4):
            v = step_any(v, 3, out, t % 2, Lin[t], cs[t])
            v = proj_all_nonuniform(v, 3, out.u[(t + 1) % 2])
            v, r = L.qr(v)
            logs.append(np.log(r))
            f.write(f"{t}\t{t + 1}\t" + "\t".join(f"{x:.6f}" for x in r) + "\n")
    logs = np.array(logs)
    g4 = np.exp(logs[100 - T0:].mean(axis=0))
    per, s = amp_fraction(v, 3, G[T1_K4].reshape(-1))
    print("K=4 all-nonuniform, 8 vectors, rates tau100->150:", np.round(g4, 4).tolist(), flush=True)
    print("  amp fraction per vector at tau=150:", np.round(per, 4).tolist(), " span sv^2:", np.round(s, 4).tolist(), flush=True)
    summary["k4_all_nonuniform"] = {"rates_tau100_150": g4.tolist(), "amp_fraction_tau150": per.tolist(), "span_sv2_tau150": s.tolist()}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
