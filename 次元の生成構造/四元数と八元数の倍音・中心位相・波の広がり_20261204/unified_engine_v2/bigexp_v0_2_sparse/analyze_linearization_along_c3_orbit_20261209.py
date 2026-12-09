#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""欠陥なしの N = 8 軌道に沿った線形化で、外側の非一様モードの成長率を求める（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (c-1')」による。

背景: X_τ = O_τ^{⊗(K-1)} ⊗ G_τ。
  G_τ は N = 8 の O8 + ε_unif·E(0,1,0) の軌道（欠陥なし、256 bit、
  runs/n8_c3_final_state_periodicity_20261209/n8_run/states/ の毎歩の状態を倍精度に読む）。
  O_τ は τ が偶数なら O8、奇数なら Õ8（Tri(O8) = 6·Õ8、Tri(Õ8) = 6·O8）。
線形化: δ_{τ+1} = Σ_{m=1,2,3} L^(m)_{X_τ}(δ_τ)。L^(m) はテンソル積で分解する（Antigravity の
  analyze_o8_kron_jacobian_20261209.py と同じ式・同じ外側の G2 不変 5 次元基底 A0,B1,B2,B3,Phi を使う）。
  内側は 8^3 = 512 次元の全空間をとる（部分空間を選ばない）。
背景に対する相対的な大きさで読むため、1 歩ごとに 6^(K-1)·c_τ で割る。
  c_τ = ||Tri(Ĝ_τ)||（Ĝ_τ は G_τ を二乗和の平方根で割ったもの）。
  これは線形化を読むための定数倍で、走行には関係しない。背景の方向 X̂_τ 自身は毎歩ちょうど 3 倍になる（確認を出力）。
一様 / 非一様: 外側（K = 3 では外側と中間）の座標が O_τ の方向 u_τ であるものが一様。
  一様な部分空間は不変なので、毎歩 u_{τ+1}（K = 3 では u⊗u）の成分を落とすと非一様部分の力学になる。

計算するもの:
  (A) 欠陥の線形予測（K = 2, 3）: τ = 0 で δ_0 = ε_def·E(0,0,0)[⊗E(0,0,0)]⊗E(0,1,0)、ε_def = 1/10000 を置き、
      τ = 100 まで運ぶ（一様な成分は毎歩落とす。理由は run_defect の注記）。各 τ で、非一様部分の相対的な大きさ a_τ = ||非一様部分|| / ||X_τ||、
      1 歩ごとの倍率、非一様部分の型の重み（K = 3 は外側と中間の型の組 5×5）を出す。
  (B) 非一様部分の上位の成長率（K = 2, 3）: τ = 30 から 100 まで、k 本のベクトルを QR で直交化しながら運び、
      1 歩ごとの伸び（R の対角）を記録する。出発ベクトルは乱数ではなく、
      v_j[n] = cos(π (n + 1/2)(j + 1) / D)（D は全次元、j = 0..k-1）を非一様部分に射影して直交化したもの。
  (C) 検算: G_τ の代わりに O8 / Õ8 を入れた K = 2, 3 で (B) を行い、Antigravity の 2 歩ヤコビアンの
      非一様モードの率（11/9 = 1.2222、1.1031、29/27 = 1.0741、1.0122）が出るかを見る。
出力: runs/linearization_along_c3_orbit_20261209/
"""
from __future__ import annotations

import json
import math
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_o8_kron_jacobian_20261209 as aj  # noqa: E402
import check_n8_c3_final_state_periodicity_20261209 as cp  # noqa: E402

OUT = HERE / "runs" / "linearization_along_c3_orbit_20261209"
STATES = cp.OUT / "n8_run" / "states"
TYPES = ["A0", "B1", "B2", "B3", "Phi"]
EPS_DEF = 1e-4
TAU_END = 100
QR_START = 30
KVEC = 10


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def inner_L(T):
    """512x512 の L^(1), L^(2), L^(3)（T のまわり）。添字は (i,j,k) -> 64 i + 8 j + k。"""
    I = np.eye(8)
    G = np.einsum("qjr,rpk->qjpk", T, T)
    A1 = np.einsum("ix,qjpk->ijkxpq", I, G).reshape(512, 512)
    H = np.einsum("ipq,rpk->iqrk", T, T)
    A2 = np.einsum("jy,iqrk->ijkqyr", I, H).reshape(512, 512)
    S = np.einsum("ipq,qjr->ijpr", T, T)
    A3 = np.einsum("kz,ijpr->ijkrpz", I, S).reshape(512, 512)
    return [A1, A2, A3]


def load_orbit(n_last):
    G = {}
    for t in range(0, n_last + 1):
        a = cp.load(STATES / f"state_tau_{t:06d}.tri2")
        G[t] = a / np.linalg.norm(a)
    return G


class Outer:
    def __init__(self):
        O8, Ot = aj.build_o8_and_tilde()
        self.O8, self.Ot = O8, Ot
        _, B = aj.build_g2_outer_basis(O8)
        self.B = B
        self.L = {0: [aj.restrict_Lm(O8, B, m)[0] for m in (1, 2, 3)],
                  1: [aj.restrict_Lm(Ot, B, m)[0] for m in (1, 2, 3)]}
        u0 = B.T @ O8.reshape(-1)
        u1 = B.T @ Ot.reshape(-1)
        self.u = {0: u0 / np.linalg.norm(u0), 1: u1 / np.linalg.norm(u1)}


def step(v, K, out, par, Li, c):
    """v: K=2 -> (5,512,k), K=3 -> (5,5,512,k)。1 歩ぶんの線形化（相対の大きさ）。"""
    Lo = out.L[par]
    if K == 1:
        return sum(Li[m] @ v for m in range(3)) / c
    res = 0.0
    for m in range(3):
        w = np.tensordot(Li[m], v, axes=([1], [K - 1]))          # 内側: (512, 外側..., k)
        w = np.moveaxis(w, 0, K - 1)
        w = np.tensordot(Lo[m], w, axes=([1], [0]))              # 外側（第 1 軸）
        if K == 3:
            w = np.moveaxis(np.tensordot(Lo[m], w, axes=([1], [1])), 0, 1)   # 中間（第 2 軸）
        res = res + w
    return res / (6.0 ** (K - 1) * c)


def project_nonuniform(v, K, u):
    if K == 2:
        return v - np.einsum("a,ck->ack", u, np.einsum("a,ack->ck", u, v))
    return v - np.einsum("a,e,ck->aeck", u, u, np.einsum("a,e,aeck->ck", u, u, v))


def type_weights(v, K):
    """非一様部分 v（1 本、k 軸なし）の型の重み。K=2: 5 個。K=3: 5x5。"""
    w = (v ** 2).sum(axis=-1)
    return w / w.sum()


def start_vectors(shape, k):
    D = int(np.prod(shape))
    n = np.arange(D)
    V = np.stack([np.cos(math.pi * (n + 0.5) * (j + 1) / D) for j in range(k)], axis=1)
    return V.reshape(*shape, k)


def qr(v):
    sh = v.shape
    Q, R = np.linalg.qr(v.reshape(-1, sh[-1]))
    return Q.reshape(sh), np.abs(np.diag(R))


def run_defect(K, out, G, Lin, cs, f):
    A0 = np.zeros(5)
    A0[0] = 1.0
    e010 = np.zeros(512)
    e010[8] = 1.0                      # (0,1,0) -> 64*0 + 8*1 + 0
    # 相対の大きさ: 背景は O8^{K-1} ⊗ G_0。O8 の大きさは 8、G_0（規格化前）の大きさ g0。
    g0 = math.sqrt(64 + 0.0)           # ||O8 + ε E|| ≒ 8（ε^2 を無視しない値は下で上書き）
    amp = EPS_DEF / (8.0 ** (K - 1) * cs["g0"])
    if K == 2:
        d = amp * np.einsum("a,c->ac", A0, e010)[..., None]
    else:
        d = amp * np.einsum("a,e,c->aec", A0, A0, e010)[..., None]
    rows = []
    prev = None
    for t in range(0, TAU_END + 1):
        par = t % 2
        dn = project_nonuniform(d, K, out.u[par])[..., 0]
        a = float(np.linalg.norm(dn))
        tot = float(np.linalg.norm(d))   # τ = 0 だけ一様成分を含む。以後は毎歩落としているので a と同じ
        w = type_weights(dn, K)
        if K == 2:
            wtxt = "\t".join(f"{x:.6f}" for x in w)
        else:
            wo, wm = w.sum(axis=1), w.sum(axis=0)
            pairs = {"A0xA0": w[0, 0], "A0xB2": w[0, 2], "B2xA0": w[2, 0], "B2xB2": w[2, 2], "B1xB3": w[1, 3], "B3xB1": w[3, 1],
                     "A0xPhi": w[0, 4], "PhixA0": w[4, 0]}
            wtxt = "\t".join(f"{x:.6f}" for x in wo) + "\t" + "\t".join(f"{x:.6f}" for x in wm) + "\t" + \
                   "\t".join(f"{pairs[k]:.6f}" for k in pairs)
        fac = "" if prev is None or prev == 0 else f"{a / prev:.6f}"
        f.write(f"{K}\t{t}\t{a:.6e}\t{math.log2(a):.4f}\t{fac}\t{tot:.6e}\t{wtxt}\n")
        rows.append((t, a))
        prev = a
        if t < TAU_END:
            # 一様な成分は毎歩落とす（一様な部分空間は不変なので、非一様部分の力学は変わらない）。
            # 落とさないと、3 倍で育つ一様成分の倍精度の誤差が非一様部分に混ざる。
            d = project_nonuniform(step(d, K, out, par, Lin[t], cs[t]), K, out.u[(t + 1) % 2])
    return rows


def run_qr(K, out, Lin, cs, t0, t1, label, f, shape):
    v = start_vectors(shape, KVEC)
    v = project_nonuniform(v, K, out.u[t0 % 2])
    v, _ = qr(v)
    logs = []
    for t in range(t0, t1):
        par = t % 2
        v = step(v, K, out, par, Lin[t], cs[t])
        v = project_nonuniform(v, K, out.u[(t + 1) % 2])
        v, r = qr(v)
        logs.append(np.log(r))
        f.write(f"{label}\t{K}\t{t}\t{t + 1}\t" + "\t".join(f"{x:.6f}" for x in r) + "\n")
    return np.array(logs), v


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    out = Outer()
    G = load_orbit(TAU_END + 1)
    raw0 = cp.load(STATES / "state_tau_000000.tri2")
    # τ = 0 の状態は最大成分 1（O8 の ±1）にそろえて読まれるので、その二乗和の平方根が ||O8 + ε E||。
    cs = {"g0": float(np.linalg.norm(raw0))}
    Lin = {}
    max_orbit_err = 0.0
    for t in range(0, TAU_END + 1):
        T = tri(G[t])
        c = float(np.linalg.norm(T))
        cs[t] = c
        err = min(np.abs(T / c - G[t + 1]).max(), np.abs(T / c + G[t + 1]).max())
        max_orbit_err = max(max_orbit_err, float(err))
        Lin[t] = inner_L(G[t])
    summary = {"script": pathlib.Path(__file__).name, "eps_def": EPS_DEF, "tau_end": TAU_END, "qr_start": QR_START, "kvec": KVEC,
               "norm_O8_plus_eps": cs["g0"], "max_orbit_err_tri_vs_next_state": max_orbit_err}

    # 背景の方向がちょうど 3 倍になることの確認（K = 2）
    chk = []
    for t in (0, 30, 60, 99):
        x = np.einsum("a,c->ac", out.u[t % 2], G[t].reshape(-1))[..., None]
        y = step(x, 2, out, t % 2, Lin[t], cs[t])[..., 0]
        x1 = np.einsum("a,c->ac", out.u[(t + 1) % 2], G[t + 1].reshape(-1))
        chk.append({"tau": t, "norm_ratio": float(np.linalg.norm(y)), "max_dev_from_3x_next": float(min(np.abs(y - 3 * x1).max(), np.abs(y + 3 * x1).max()))})
    summary["background_direction_check_K2"] = chk
    print("background check:", chk, flush=True)

    # (A) 欠陥の線形予測
    with open(OUT / "defect_prediction.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("# K=2: 列 w1..w5 は外側の型 A0,B1,B2,B3,Phi。K=3: 外側 5 個、中間 5 個、型の組 A0xA0,A0xB2,B2xA0,B2xB2,B1xB3,B3xB1,A0xPhi,PhixA0\n")
        f.write("K\ttau\tnonuniform_rel_amp\tlog2_amp\tfactor_from_prev_step\ttotal_rel_amp\tweights...\n")
        dres = {}
        for K in (2, 3):
            rows = run_defect(K, out, G, Lin, cs, f)
            dres[K] = dict(rows)
            a = dres[K]
            fac = {f"{t}->{t + 10}": (a[t + 10] / a[t]) ** 0.1 for t in range(0, TAU_END, 10)}
            first_ge = {str(th): next((t for t in range(TAU_END + 1) if a[t] >= th), None) for th in (1e-3, 1e-2, 1e-1, 1.0)}
            summary[f"defect_K{K}"] = {"per_step_factor_by_window": fac, "first_tau_amp_ge": first_ge,
                                        "amp_at": {str(t): a[t] for t in range(0, TAU_END + 1, 10)}}
            print(f"K={K} defect per-step factor by window:", {k: round(x, 4) for k, x in fac.items()}, "first tau amp>=", first_ge, flush=True)

    # (B) 上位の成長率、(C) 検算
    with open(OUT / "qr_growth.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("label\tK\ttau_from\ttau_to\t" + "\t".join(f"r{j + 1}" for j in range(KVEC)) + "\n")
        for K, shape in ((2, (5, 512)), (3, (5, 5, 512))):
            logs, v = run_qr(K, out, Lin, cs, QR_START, TAU_END, "c3_orbit", f, shape)
            mean = np.exp(logs.mean(axis=0))
            win = {f"{QR_START + 10 * n}->{QR_START + 10 * n + 10}": np.exp(logs[10 * n:10 * n + 10].mean(axis=0)).tolist()
                   for n in range((TAU_END - QR_START) // 10)}
            top = v[..., 0]
            w = type_weights(top, K)
            summary[f"qr_K{K}"] = {"mean_per_step_growth": mean.tolist(), "by_window": win,
                                    "top_vector_type_weights_at_tau_end": w.tolist(), "types": TYPES}
            print(f"K={K} QR mean per-step growth tau {QR_START}->{TAU_END}:", np.round(mean, 4).tolist(), flush=True)
            print(f"   top vector type weights:", np.round(w, 4).tolist(), flush=True)
        # 検算: 内側も O8 / Õ8
        Lin_v = {0: inner_L(out.O8 / 8.0), 1: inner_L(out.Ot / 8.0)}
        cv = float(np.linalg.norm(tri(out.O8 / 8.0)))
        Lin_val = {t: Lin_v[t % 2] for t in range(0, 201)}
        cs_val = {t: cv for t in range(0, 201)}
        for K, shape in ((2, (5, 512)), (3, (5, 5, 512))):
            logs, _ = run_qr(K, out, Lin_val, cs_val, 0, 200, "validation_O8", f, shape)
            mean = np.exp(logs[100:].mean(axis=0))
            summary[f"validation_O8_K{K}_mean_per_step_growth_tau100_200"] = mean.tolist()
            print(f"validation O8 K={K} mean per-step growth (tau 100->200):", np.round(mean, 4).tolist(), flush=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
