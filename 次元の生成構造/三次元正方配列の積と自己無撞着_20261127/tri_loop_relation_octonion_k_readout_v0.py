#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
関係を八元数として読み、k の 8 成分を 7 通りの分け方で x,y,z / t / W に分ける読出し v0（2026-11-29、案 A）

定義（計算の前に固定する）：
  1. 関係 v_ik = T[i, :, k]（64 成分 = 外側八元数の単位 D × 内側 8）。前段の検算で、v_ik はどれも外側の
     単位ちょうど一つに乗っている（純度を毎回確かめて記録する）。
  2. 観測者を頂点 i 自身の自己関係 q_ii = v_ii、相手を q_ik = v_ik とし、10/23 のとおり u = q_ii⁻¹ q_ik。
       外側：e_C(ii)⁻¹ e_D(ik)（八元数の積表で計算。符号つきの単位 ±e_E）
       大きさ：A = |v_ik| / |v_ii|、φ = ln A
       内側：内側 8 成分どうしの cos c_in。外側が違う相手では c_in = ±1 を確かめて符号に入れる。
             外側が同じ相手（e_E = e_0）では、内側の角度が u の位相そのもの（全体の時計）なので別に記録する。
  3. k = (1 − u)/(1 + u)。外側が違う相手では u = ±e^φ e_E で
       Re k = −tanh φ（読めない実部 → t の候補）、Im k = ∓sech φ e_E（7 本の虚の単位のどれか）。|k| = 1。
  4. 7 本の虚の単位を、四元数の直線 L（3 本）とその残り（4 本）に分ける。分け方は 7 通りすべて計算し、
     どれも選ばない。
       x²+y²+z² = Σ_相手 |Im k の L 成分|²、 t² = Σ_相手 (Re k)²、 W² = Σ_相手 |Im k の残り 4 成分|²
     を頂点ごとに足す（足すのは相手についての和で、対の向きの問題は観測者を i に固定して避ける）。
  5. 確かめること：
       (a) 木原さんの読み：x²+y²+z² − t² が W² に等しいか（8 次元ヌルを 4 次元で読んだ形）
       (b) W² と x²+y²+z² − t² が 7 通りの分け方で同じか（読み方の食い違い）
       (c) 真空で頂点ごとに同じか、粒子のサイトの頂点でどう変わるか、更新でどう動くか
申告：
  - Tri の更新は変えない。τ は回数の添字のみ。乱数なし。プローブは前段と同じ（ε = 0.16）。
  - A = |v_ik|/|v_ii| と cos は読出しの比。状態は割らない。全体規格化は比に影響しない。
  - 「相手について足す」ことと「観測者を自己関係にする」ことは、この読出しで新しく置いた約束である。
"""
import os
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "tri_loop_relation_octonion_k_readout_v0.txt")
LINES = [(1, 2, 3), (1, 4, 5), (1, 6, 7), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 5, 6)]
REL_TOL = 1e-10
O8 = np.array(make_mult_table(8), dtype=np.float64)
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


def unit_inv_mul(C, D):
    """e_C⁻¹ e_D を符号つき単位 (sign, E) で返す"""
    inv = np.zeros(8); inv[C] = 1.0 if C == 0 else -1.0
    eD = np.zeros(8); eD[D] = 1.0
    prod = np.einsum("a,b,abc->c", inv, eD, O8)
    E = int(np.argmax(np.abs(prod)))
    return float(np.sign(prod[E])), E


def read(U):
    V = U.transpose(0, 2, 1).reshape(64, 64, 8, 8)  # (i, k, 外側 D, 内側 b)
    nrm = np.linalg.norm(V, axis=(2, 3))
    ok = nrm > REL_TOL * nrm.max()
    states = [i for i in range(64) if ok[i, i]]
    info = dict(purity_min=1.0, cin_dev_max=0.0, n_states=len(states), no_self=sum(1 for i in range(64) if ok[i].any() and not ok[i, i]))
    per_vertex = {}
    clock = []
    for i in states:
        outer_ii = np.linalg.norm(V[i, i], axis=1)
        C = int(np.argmax(outer_ii))
        info["purity_min"] = min(info["purity_min"], outer_ii[C] ** 2 / (outer_ii ** 2).sum())
        w_ii = V[i, i, C]
        Kvec = []  # (Re k, E, Im 係数) のリスト
        for k in states:
            if k == i or not ok[i, k]:
                continue
            outer_ik = np.linalg.norm(V[i, k], axis=1)
            D = int(np.argmax(outer_ik))
            info["purity_min"] = min(info["purity_min"], outer_ik[D] ** 2 / (outer_ik ** 2).sum())
            w_ik = V[i, k, D]
            phi = np.log(nrm[i, k] / nrm[i, i])
            cin = float(w_ii @ w_ik / (np.linalg.norm(w_ii) * np.linalg.norm(w_ik)))
            if D == C:
                # 外側が同じ：u = e^φ (cos α + n_in sin α)。内側の角度 α が位相（時計）
                kk2 = (np.cosh(phi) - cin) / (np.cosh(phi) + cin) if np.cosh(phi) + cin > 1e-14 else np.inf
                clock.append((i, k, phi, np.degrees(np.arccos(np.clip(cin, -1, 1))), np.sqrt(kk2)))
                continue
            info["cin_dev_max"] = max(info["cin_dev_max"], 1 - abs(cin))
            s, E = unit_inv_mul(C, D)
            s *= np.sign(cin)
            a = s * np.exp(phi)  # u = a e_E
            re = (1 - a * a) / (1 + a * a)
            im = -2 * a / (1 + a * a)
            Kvec.append((re, E, im, phi))
        rows = []
        for L in LINES:
            X2 = sum(im ** 2 for re, E, im, ph in Kvec if E in L)
            W2 = sum(im ** 2 for re, E, im, ph in Kvec if E not in L)
            T2 = sum(re ** 2 for re, E, im, ph in Kvec)
            rows.append((X2, T2, W2))
        # 交差項を残す読み：k を 8 成分のベクトルとして先に足し、そのあとで 2 乗する
        Ksum = np.zeros(8)
        for re, E, im, ph in Kvec:
            Ksum[0] += re
            Ksum[E] += im
        vrows = []
        for L in LINES:
            vX2 = float(sum(Ksum[e] ** 2 for e in L))
            vW2 = float(sum(Ksum[e] ** 2 for e in range(1, 8) if e not in L))
            vrows.append((vX2, Ksum[0] ** 2, vW2))
        per_vertex[i] = dict(rows=np.array(rows), vrows=np.array(vrows), Ksum=Ksum, n=len(Kvec), Kvec=Kvec, C=C)
    return info, per_vertex, clock


def summarize(name, U, detail):
    info, pv, clock = read(U)
    log(f"    状態 {info['n_states']}（自己関係のない状態 {info['no_self']}）、外側単位の純度 最小 {info['purity_min']:.12f}、"
        f"外側が違う相手の内側 |cos| の 1 からのずれ 最大 {info['cin_dev_max']:.2e}")
    allrows = np.array([v["rows"] for v in pv.values()])  # (頂点, 7, 3)
    X2, T2, W2 = allrows[..., 0], allrows[..., 1], allrows[..., 2]
    lhs = X2 - T2
    log(f"    相手の数（外側が違う相手）：{sorted(set(v['n'] for v in pv.values()))}")
    log(f"    t²（分け方によらない）：頂点ごとの値 {np.unique(np.round(T2[:, 0], 6))}")
    log(f"    x²+y²+z²：7 通り×頂点の値 {np.unique(np.round(X2, 6))}")
    log(f"    W²：      7 通り×頂点の値 {np.unique(np.round(W2, 6))}")
    log(f"    (a) x²+y²+z² − t² − W²：{np.unique(np.round(lhs - W2, 6))}")
    log(f"    (b) 7 通りの食い違い（頂点ごとの max−min の最大）：x² {np.max(X2.max(1)-X2.min(1)):.3e}、"
        f"W² {np.max(W2.max(1)-W2.min(1)):.3e}、x²−t² {np.max(lhs.max(1)-lhs.min(1)):.3e}")
    # 頂点ごとの 7 通り平均
    meanX, meanW = X2.mean(1), W2.mean(1)
    log(f"    (c) 頂点ごと（7 通り平均）：x² {np.unique(np.round(meanX, 6))}、W² {np.unique(np.round(meanW, 6))}、"
        f"x²+t²+W²（= 相手の数）{np.unique(np.round(meanX + T2[:, 0] + meanW, 6))}")
    if detail:
        vs = sorted(pv.keys())
        vals = {i: (round(pv[i]["rows"][:, 1][0], 6), round(pv[i]["rows"][:, 0].mean(), 6), round(pv[i]["rows"][:, 2].mean(), 6)) for i in vs}
        groups = {}
        for i, v in vals.items():
            groups.setdefault(v, []).append(i)
        for v, g in groups.items():
            log(f"      (t², x²平均, W²平均) = {v}：頂点 {g}")
    vr = np.array([v["vrows"] for v in pv.values()])
    vX2, vT2, vW2 = vr[..., 0], vr[..., 1], vr[..., 2]
    log(f"    【交差項を残す読み（k を先に足してから 2 乗）】")
    log(f"      t² {np.unique(np.round(vT2[:,0],6))}、x²+y²+z²（7 通り×頂点）{np.unique(np.round(vX2,6))}、W² {np.unique(np.round(vW2,6))}")
    log(f"      (a) x²+y²+z² − t² − W²：{np.unique(np.round(vX2 - vT2 - vW2, 6))}")
    log(f"      分解型のヌル |a|² − |b|²（a = 実部＋L、b = 残り 4）：{np.unique(np.round(vT2 + vX2 - vW2, 6))}")
    log(f"      (b) 7 通りの食い違い 最大：x² {np.max(vX2.max(1)-vX2.min(1)):.3e}、W² {np.max(vW2.max(1)-vW2.min(1)):.3e}")
    if detail:
        g2 = {}
        for i, v in pv.items():
            key = tuple(np.round(v["Ksum"], 5))
            g2.setdefault(key, []).append(i)
        for key, g in list(g2.items())[:6]:
            log(f"      K（実部, e1..e7）= {key}：頂点 {g}")
        if len(g2) > 6:
            log(f"      …K の種類 {len(g2)}")
    if clock:
        cl = np.array([(c[2], c[3], c[4]) for c in clock])
        log(f"    外側が同じ相手（内側の位相＝時計）：{len(clock)} 組、|φ| {np.unique(np.round(np.abs(cl[:,0]),5))}、"
            f"内側角[度] {np.unique(np.round(cl[:,1],4))}、|k| {np.unique(np.round(cl[:,2],5))}")
    return pv


def main():
    H, M8, _ = build_H_and_M8(O8)
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    Q4 = np.zeros((8, 8, 8))
    for a in range(4):
        for b in range(4):
            Q4[a, b, :4] = O8[a, b, :4]
    log("関係を八元数として読み、k を 7 通りの分け方で x,y,z / t / W に分ける読出し v0（案 A）")
    log("=" * 76)
    log("■ 元結晶 O8（8 状態。ここでは内側が無いので 8×1 として読む）")
    U8 = np.zeros((64, 64, 64))
    # O8 単独は 8 成分なので、外側 O8 ⊗ 内側 1 成分として 64 の枠に埋めて同じ関数で読む
    e = np.zeros((8, 8, 8)); e[0, 0, 0] = 1.0
    U8 = tensor_prod_3d(O8, e)
    summarize("O8", U8 / np.linalg.norm(U8), True)
    log("")
    cases = [("真空 H", H), ("H + 0.16 P4（δ_000）", H + 0.16 * probe(D0, M8)),
             ("H + 0.16 P_H4（四元数部分）", H + 0.16 * probe(Q4, M8))]
    for nm, U0 in cases:
        U = U0 / np.linalg.norm(U0)
        log(f"■ {nm}")
        for tau in range(201):
            if tau in (0, 1, 2, 3, 10, 40, 100, 200):
                log(f"  更新 {tau} 回目")
                summarize(nm, U, detail=True)
            if tau < 200:
                U, n = step(U)
        log("")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
