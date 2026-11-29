#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
関係の φ と θ を組にした読出し v0（2026-11-29）

前段（tri_loop_relation_angle_readout_v0.py）で、方向 θ だけでは粒子が映らないことが分かった。
ここでは 10/23 の u = e^(φ + nθ) にならい、頂点 i を共有する二つの関係 v_ik, v_il について
    θ = 二つの関係の角度（n は二つの関係が張る面。関係の対そのものが決める）
    φ = ln(|v_ik| / |v_il|)（大きさの比。絶対の大きさは使わない）
を組にし、結合 k = (1 − u)/(1 + u) の大きさ
    |k|^2 = (cosh φ − cos θ) / (cosh φ + cos θ)
を読む（|k| = 1 が光円錐上、10/21・10/23）。距離の読み D = 1/|k|。

あわせて、関係の向きの非対称 a_ik = ln|v_ik| − ln|v_ki| を見る。三角形を一周した和は
    h(i,k,l) = a_ik + a_kl + a_li
で、0 でなければ関係に向き（i→k と k→i の違い）があることになる。

申告：
  - Tri(T) の更新は変えない。関係は v_ik = T[i, :, k]（真ん中の添字を関係の成分とみなす。前段で三角形が
    そろったのはこの選び方だけだった）。
  - τ は更新の回数の添字としてだけ使う。時間とは読まない。
  - step_tri の全体規格化は φ（比）にも θ にも影響しない。規格化前のノルムは記録する。
  - φ・θ・|k| は読出しの比で、状態は割っていない。cos θ ≈ −1 かつ φ ≈ 0 では |k| が発散する。
    発散は丸めずにそのまま件数を報告する（inf として数える）。
  - 関係の大きさが最大値の 1e-10 未満のものは外し、件数を記録する。
  - 添字番号はどの状態かを区別する記帳にだけ使い、t・x・y・z などの名前は貼らない。
  - 乱数なし。粒子は前段と同じ解析的プローブ P4・P_H4、ε = 0.16。
"""
import os
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "tri_loop_relation_phi_theta_readout_v0.txt")
REL_TOL = 1e-10
out = []


def log(s=""):
    print(s)
    out.append(s)


def step(U):
    P = tri_prod_fast(U)
    n = float(np.linalg.norm(P))
    return P / n, n


def probe(A_out, M8):
    P_in = np.zeros((8, 8, 8))
    P_in[:, 2:4, :] = M8[:, 0:2, :]
    P = tensor_prod_3d(A_out, P_in)
    return P / np.linalg.norm(P)


def hist(vals, nd=4, top=6):
    v = np.asarray(vals)
    fin = v[np.isfinite(v)]
    ninf = int((~np.isfinite(v)).sum())
    u, c = np.unique(np.round(fin, nd), return_counts=True)
    o = np.argsort(-c)
    s = ", ".join(f"{u[x]:.{nd}f}×{c[x]}" for x in o[:top])
    s += f"  …（全 {len(u)} 種）" if len(u) > top else f"  （全 {len(u)} 種）"
    if ninf:
        s += f"  ＋発散 {ninf} 件"
    return s


def read(U):
    V = U.transpose(0, 2, 1)
    nrm = np.linalg.norm(V, axis=2)
    ok = nrm > REL_TOL * nrm.max()
    states = [i for i in range(U.shape[0]) if ok[i].any() or ok[:, i].any()]
    L = np.where(ok, np.log(np.where(ok, nrm, 1.0)), np.nan)
    phis, thetas, ks, per_vertex = [], [], [], {}
    pairs_phi = []
    for i in states:
        kk = [k for k in states if ok[i, k]]
        if len(kk) < 2:
            continue
        Vu = V[i, kk] / nrm[i, kk][:, None]
        G = np.clip(Vu @ Vu.T, -1, 1)
        mx = 0.0
        for a in range(len(kk)):
            for b in range(a + 1, len(kk)):
                phi = L[i, kk[a]] - L[i, kk[b]]
                c = G[a, b]
                num, den = np.cosh(phi) - c, np.cosh(phi) + c
                kmag = np.sqrt(num / den) if den > 1e-14 else np.inf
                phis.append(abs(phi)); thetas.append(np.degrees(np.arccos(c))); ks.append(kmag)
                pairs_phi.append((abs(phi), i, kk[a], kk[b], np.degrees(np.arccos(c)), kmag))
                mx = max(mx, abs(phi))
        per_vertex[i] = mx
    # 向きの非対称と三角形一周
    asym = []
    for i in states:
        for k in states:
            if i < k and ok[i, k] and ok[k, i]:
                asym.append(L[i, k] - L[k, i])
    hol = []
    S = states
    for a in range(len(S)):
        for b in range(a + 1, len(S)):
            for c in range(b + 1, len(S)):
                i, k, l = S[a], S[b], S[c]
                if ok[i, k] and ok[k, l] and ok[l, i] and ok[k, i] and ok[l, k] and ok[i, l]:
                    hol.append((L[i, k] - L[k, i]) + (L[k, l] - L[l, k]) + (L[l, i] - L[i, l]))
    return dict(states=states, dropped=int(((nrm > 0) & ~ok).sum()), phi=np.array(phis),
                theta=np.array(thetas), k=np.array(ks), per_vertex=per_vertex,
                asym=np.array(asym), hol=np.array(hol), pairs=pairs_phi)


def report(r, detail=False):
    log(f"    状態 {len(r['states'])}、外した関係 {r['dropped']}")
    log(f"    |φ|：{hist(r['phi'])}")
    log(f"    θ[度]：{hist(r['theta'], 3)}")
    log(f"    |k|：{hist(r['k'])}")
    pv = r["per_vertex"]
    moved = [i for i, v in pv.items() if v > 1e-6]
    log(f"    |φ| > 1e-6 を持つ頂点：{len(moved)} / {len(pv)}  頂点ごとの最大 |φ|：{hist(list(pv.values()))}")
    if len(r["asym"]):
        log(f"    向きの非対称 |ln|v_ik| − ln|v_ki||：最大 {np.max(np.abs(r['asym'])):.3e}")
    if len(r["hol"]):
        log(f"    三角形一周の非対称 h：最大 |h| {np.max(np.abs(r['hol'])):.3e}")
    if detail:
        # φ ≠ 0 の対の (θ, |k|) の組を、θ の近さでまとめて示す
        sel = [p for p in r["pairs"] if p[0] > 1e-6]
        if sel:
            th = np.array([p[4] for p in sel]); ph = np.array([p[0] for p in sel]); kk = np.array([p[5] for p in sel])
            for lo, hi, nm in [(0, 30, "細い対（θ<30°）"), (60, 120, "直交の対（60°〜120°）"), (150, 180.1, "反平行の対（θ>150°）")]:
                m = (th >= lo) & (th < hi)
                if m.any():
                    kf = kk[m][np.isfinite(kk[m])]
                    log(f"      φ≠0 の{nm}：{m.sum()} 組、|φ| {ph[m].min():.4f}〜{ph[m].max():.4f}、"
                        f"|k| {kf.min() if len(kf) else np.nan:.4f}〜{kf.max() if len(kf) else np.nan:.4f}"
                        + (f"、発散 {int((~np.isfinite(kk[m])).sum())}" if (~np.isfinite(kk[m])).any() else ""))
            heads = sorted(set(p[1] for p in sel))
            log(f"      φ≠0 の対を見ている頂点の番号（記帳用）：{heads}")
            tgt = {}
            for p in sel:
                for q in (p[2], p[3]):
                    tgt[q] = tgt.get(q, 0) + 1
            log(f"      φ≠0 の対に現れる相手の番号と回数：{dict(sorted(tgt.items()))}")


def main():
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, normH = build_H_and_M8(O8)
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    Q4 = np.zeros((8, 8, 8))
    for a in range(4):
        for b in range(4):
            Q4[a, b, :4] = O8[a, b, :4]
    cases = [("真空 H", H), ("H + 0.16 P4（δ_000）", H + 0.16 * probe(D0, M8)),
             ("H + 0.16 P_H4（四元数部分）", H + 0.16 * probe(Q4, M8))]
    log("関係の φ と θ を組にした読出し v0")
    log("=" * 72)
    log("■ 元結晶 O8")
    report(read(O8 / np.linalg.norm(O8)))
    log("")
    for nm, U0 in cases:
        U = U0 / np.linalg.norm(U0)
        log(f"■ {nm}")
        norms = []
        for tau in range(41):
            if tau in (0, 1, 2, 3, 10, 20, 40):
                log(f"  更新 {tau} 回目")
                report(read(U), detail=True)
            if tau < 40:
                U, n = step(U)
                norms.append(n)
        log(f"  規格化前ノルム：最初 {norms[0]:.6f}、10 回目 {norms[9]:.6f}、最後 {norms[-1]:.6f}")
        log("")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
