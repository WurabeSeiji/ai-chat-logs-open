#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
関係どうしの角度による読出し v0（2026-11-29）

方針（読出しだけを検討する。Tri(T) の更新は一切変えない）：
  - 状態の「関係」を、T_ijk の 3 本の添字のうち 1 本を「関係の成分」とみなした繊維として取る。
    既定は中央の添字：v_ik = T[i, :, k]（状態 i と状態 k の関係）。
    トライアリティの見方に合わせ、どの添字を関係の成分とみなすか（3 通り）をすべて計算して比べる。
  - 一つの関係の大きさ |v| だけを読むと方向が消える（シンプレックス検算の W_ik がこれ）。
    ここでは方向を残すため、頂点を共有する二つの関係の間の角度を読む：
        cos θ^(i)_{k,l} = <v_ik, v_il> / (|v_ik| |v_il|)
    これは O(N) 不変で、固定した基底に名前を貼らない。
  - 三角形 (i, k, l) の 3 つの頂点の角度の和も読む（平坦なら π、ずれは曲率の候補）。
  - 7 通りの (1+3)+(1+3) の分け方（コードの積表の Fano 直線 L に e_0 を足した 4 成分と、残り 4 成分）
    について、関係の成分の外側八元数の添字で分け、
      (a) 4 成分側に入る割合 f_L = |v_L|^2 / |v|^2
      (b) 4 成分側だけで測った角度
    を 7 通りすべて計算し、読み方どうしの食い違い（7 通りの最大 − 最小）を見る。
    7 通りを等しく扱い、どれか一つを選ばない。

申告：
  - τ は更新の回数の添字としてだけ使う。時間とは読まない。
  - step_tri は全体ノルムで規格化する（3 次斉次なので ln A の一様シフトだけで、角度・割合には影響しない）。
    規格化前のノルムも記録する。
  - 角度と割合は読出しの比（割り算）である。状態そのものは割っていない。
  - 関係の大きさが最大値の 1e-10 未満のものは角度の計算から外す（外した数を記録する）。
  - 乱数は使わない。粒子は既存の解析的なプローブ（P4 = δ_000 ⊗ M8 片、P_H4 = 四元数部分 ⊗ M8 片）。
    ε = 0.16（第 5 速報の臨界 ε_c ≈ 0.27 未満。Neon のシンプレックス検算と同じ値）。
"""
import os
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "tri_loop_relation_angle_readout_v0.txt")
LINES = [(1, 2, 3), (1, 4, 5), (1, 6, 7), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 5, 6)]
REL_TOL = 1e-10

lines_out = []


def log(s=""):
    print(s)
    lines_out.append(s)


def step(U):
    P = tri_prod_fast(U)
    n = float(np.linalg.norm(P))
    return P / n, n


def make_probe_from_outer(A_out, M8):
    P_in = np.zeros((8, 8, 8))
    P_in[:, 2:4, :] = M8[:, 0:2, :]
    P = tensor_prod_3d(A_out, P_in)
    return P / np.linalg.norm(P)


def relations(U, slot):
    """slot = 関係の成分とみなす添字。返り値 V[s1, s2, :]（s1, s2 は残り 2 本の添字＝状態）"""
    if slot == 0:
        return np.ascontiguousarray(U.transpose(1, 2, 0))
    if slot == 1:
        return np.ascontiguousarray(U.transpose(0, 2, 1))
    return U


def hist(vals, nd=5, top=8):
    r = np.round(np.asarray(vals), nd)
    u, c = np.unique(r, return_counts=True)
    order = np.argsort(-c)
    return ", ".join(f"{u[o]:+.{nd}f}×{c[o]}" for o in order[:top]) + (f"  …（全 {len(u)} 種）" if len(u) > top else f"  （全 {len(u)} 種）")


def masks(N):
    ms = []
    for L in LINES:
        outer = np.zeros(8, bool)
        outer[[0, *L]] = True
        ms.append(outer if N == 8 else np.repeat(outer, N // 8))  # 64 = 外側 A × 内側 a、A*8+a
    return ms


def read(U, slot):
    V = relations(U, slot)
    MASKS = masks(U.shape[0])
    nrm = np.linalg.norm(V, axis=2)
    vmax = nrm.max()
    ok = nrm > REL_TOL * vmax
    states = np.where(ok.any(axis=1) | ok.any(axis=0))[0]
    comp_support = np.where(np.abs(V).reshape(-1, U.shape[0]).max(axis=0) > REL_TOL * np.abs(V).max())[0]
    res = {"n_states": len(states), "n_rel": int(ok.sum()),
           "n_dropped": int(((nrm > 0) & ~ok).sum()), "comp_support": len(comp_support),
           "states": states}
    Vu = np.where(ok[..., None], V / np.where(ok, nrm, 1.0)[..., None], 0.0)
    # 頂点 i で共有する二つの関係の角度
    cos_list = []
    for i in states:
        ks = [k for k in states if ok[i, k]]
        if len(ks) < 2:
            continue
        G = Vu[i, ks] @ Vu[i, ks].T
        iu = np.triu_indices(len(ks), 1)
        cos_list.extend(G[iu].tolist())
    res["cos"] = np.array(cos_list)
    # 三角形の角度の和（i, k, l 相異なり、6 本の関係がすべてある三角形）
    sums = []
    S = list(states)
    for a in range(len(S)):
        i = S[a]
        for b in range(a + 1, len(S)):
            k = S[b]
            for c in range(b + 1, len(S)):
                l = S[c]
                need = [(i, k), (i, l), (k, i), (k, l), (l, i), (l, k)]
                if not all(ok[p] for p in need):
                    continue
                def ang(x, y, z):
                    return np.arccos(np.clip(Vu[x, y] @ Vu[x, z], -1, 1))
                sums.append(ang(i, k, l) + ang(k, i, l) + ang(l, i, k))
    res["tri_sum"] = np.array(sums)
    # 7 通りの分け方
    if slot == 1 or True:
        idx = np.argwhere(ok)
        fr = np.zeros((len(idx), 7))
        for m, M in enumerate(MASKS):
            fr[:, m] = (V[idx[:, 0], idx[:, 1]][:, M] ** 2).sum(1) / (nrm[ok] ** 2)
        res["frac_spread"] = fr.max(1) - fr.min(1)
        res["frac_mean"] = fr.mean(1)
        # 4 成分側だけの角度（頂点共有の対）。7 通りの食い違い
        spreads = []
        for i in states:
            ks = [k for k in states if ok[i, k]]
            for x in range(len(ks)):
                for y in range(x + 1, len(ks)):
                    c7 = []
                    for M in MASKS:
                        a1 = V[i, ks[x]][M]; a2 = V[i, ks[y]][M]
                        n1, n2 = np.linalg.norm(a1), np.linalg.norm(a2)
                        if n1 < REL_TOL * vmax or n2 < REL_TOL * vmax:
                            c7.append(np.nan)
                        else:
                            c7.append(a1 @ a2 / (n1 * n2))
                    c7 = np.array(c7)
                    if np.all(np.isnan(c7)):
                        continue
                    spreads.append(np.nanmax(c7) - np.nanmin(c7))
        res["ang_split_spread"] = np.array(spreads)
    return res


def report(name, U, slot):
    r = read(U, slot)
    log(f"  [関係の添字 = {slot}] 状態 {r['n_states']}、関係 {r['n_rel']}（小さすぎて外した {r['n_dropped']}）、関係の成分の台 {r['comp_support']}")
    if len(r["cos"]):
        log(f"    頂点共有の角度 cos：{hist(r['cos'])}")
    if len(r["tri_sum"]):
        ts = r["tri_sum"] / np.pi
        log(f"    三角形の角度和/π：{hist(ts, 5, 6)}  （三角形 {len(ts)} 個）")
    else:
        log("    三角形の角度和：6 本の関係がそろう三角形なし")
    log(f"    7 通りの分け方：4 成分側の割合 平均 {hist(r['frac_mean'], 5, 4)}")
    log(f"                    割合の食い違い（7 通りの max−min）最大 {r['frac_spread'].max():.3e}")
    if len(r["ang_split_spread"]):
        log(f"                    4 成分側の角度 cos の食い違い 最大 {np.max(r['ang_split_spread']):.3e}、"
            f"中央値 {np.median(r['ang_split_spread']):.3e}")
    return r


def cos_signature(r):
    return np.sort(np.round(r["cos"], 9))


def main():
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, normH = build_H_and_M8(O8)
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    Q4 = np.zeros((8, 8, 8))
    idx4 = [0, 1, 2, 3]
    for a in idx4:
        for b in idx4:
            Q4[a, b, idx4] = O8[a, b, idx4]
    P4 = make_probe_from_outer(D0, M8)
    PH4 = make_probe_from_outer(Q4, M8)
    eps = 0.16

    log("関係どうしの角度による読出し v0")
    log("=" * 70)
    log(f"真空 H の生成（O8⊗O8 + 1e-4 欠陥、200 回更新）。規格化前ノルム {normH:.6f}")
    log("")

    log("■ 0. 元結晶 O8（N=8）")
    for s in range(3):
        report("O8", O8 / np.linalg.norm(O8), s)
    log("")

    cases = [("真空 H", H), ("H + 0.16 P4（δ_000）", H + eps * P4), ("H + 0.16 P_H4（四元数部分）", H + eps * PH4)]
    for name, U0 in cases:
        U = U0 / np.linalg.norm(U0)
        log(f"■ {name}")
        log("-" * 70)
        sigs = {}
        prev_norms = []
        for tau in range(0, 41):
            if tau in (0, 1, 2, 3, 10, 20, 39, 40):
                log(f" 更新 {tau} 回目")
                for s in range(3):
                    r = report(name, U, s)
                    if s == 1:
                        sigs[tau] = cos_signature(r)
            if tau < 40:
                U, n = step(U)
                prev_norms.append(n)
        log(f" 規格化前ノルム（最初の 5 回）：" + ", ".join(f"{x:.6f}" for x in prev_norms[:5])
            + f"  …最後 {prev_norms[-1]:.6f}")
        # 関係の添字 1 の角度の並びが、更新で変わらないか
        def d(a, b):
            if len(a) != len(b):
                return f"個数が違う（{len(a)} vs {len(b)}）"
            return f"{np.max(np.abs(a - b)):.3e}"
        log(f" 角度の並び（添字 1）の差：0→1 {d(sigs[0], sigs[1])}, 1→2 {d(sigs[1], sigs[2])}, "
            f"2→3 {d(sigs[2], sigs[3])}, 20→39 {d(sigs[20], sigs[39])}, 39→40 {d(sigs[39], sigs[40])}")
        log("")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        f.write("\n".join(lines_out) + "\n")


if __name__ == "__main__":
    main()
