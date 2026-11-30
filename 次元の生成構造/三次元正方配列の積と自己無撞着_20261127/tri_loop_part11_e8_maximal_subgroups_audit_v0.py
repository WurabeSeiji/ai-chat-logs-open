#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XI 追加検証：E_8 の全ての最大階数・正則極大部分代数（Borel–de Siebenthal）に対する
E_8 結晶まわりの接空間ヤコビアン固有値

目的（Claude Code 提案の仮説の検証）：
  Part XI では SO(16) 方向が安定（14/15）、E6×SU(3) と G2×F4 方向が不安定（7/5）と出た。
  仮説「三角形ループ積は、余空間 m の中だけで閉じる三角形（m・m・m ブロック）が
  存在する分解を不安定にする」が正しければ、
    E7×SU(2)  (Z2 対称対, m・m・m = 0)       -> 安定（7/5 は出ない）
    SU(9)     (Z3 次数付け, 84^3 に不変量)    -> 不安定（7/5）
    SU(5)×SU(5) (Z5 次数付け)                 -> 不安定
  となるはずである。逆に E7×SU(2) で 7/5 が出れば仮説は誤り。

方法：
  既存 tri_loop_part11_e8_crystal_and_lock_v0.py の 248D 構造定数と
  extract_sector_closure_3d（ブロック重み T(w)=Σ w_I f^(I) の厳密 3 次閉包）をそのまま使う。
  E_8 アフィン図の各ノード i（最高ルート係数 = マーク m_i が素数）について、
  {α : n_i(α) ≡ 0 mod m_i} を部分ルート系とする（乱数なし・解析的構成）。
  区画は「部分群の各単純因子」＋「余空間（Z_p 次数 k と p-k を組にした実部分）」。
  ヤコビアンは既存 tri_loop_part11_e8_third_lock_v0.py と同じ定義：
    J_proj = P_tan · D(-tri)(1) / 15,  P_tan = I - 1 (1^T W) / Σ W
"""
import math
import time

import numpy as np

from tri_loop_part11_e8_crystal_and_lock_v0 import (
    build_e8_compact_structure_constants,
    extract_sector_closure_3d,
)


def components(root_list):
    """部分ルート系（正ルートの ridx リスト）を単純因子へ分割（直交でない関係で連結）。"""
    n = len(root_list)
    adj = [[] for _ in range(n)]
    for a in range(n):
        for b in range(a + 1, n):
            if abs(float(R[root_list[a]] @ R[root_list[b]])) > 1e-9:
                adj[a].append(b)
                adj[b].append(a)
    seen = [-1] * n
    comps = []
    for s in range(n):
        if seen[s] >= 0:
            continue
        stack = [s]
        seen[s] = len(comps)
        cur = [s]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if seen[y] < 0:
                    seen[y] = len(comps)
                    stack.append(y)
                    cur.append(y)
        comps.append([root_list[k] for k in cur])
    return comps


def rotate_cartan(F, Q8):
    R248 = np.eye(248)
    R248[:8, :8] = Q8
    G = np.tensordot(R248, F, axes=([1], [0]))
    G = np.tensordot(R248, G, axes=([1], [1])).transpose(1, 0, 2)
    G = np.tensordot(G, R248, axes=([2], [1]))
    return G


def audit(name, node, p, split_coset):
    """ノード node（0 始まり）、マーク p による Z_p 部分代数の区画閉包とヤコビアン。"""
    n_i = coords[:, node]
    sub_pos = [ridx for ridx in pos_idx if n_i[ridx] % p == 0]
    comps = components(sub_pos)
    comps.sort(key=len, reverse=True)
    dims = []
    # 各単純因子のカルタンを、その因子のルートの張る部分空間に回転
    Qs = []
    for c in comps:
        _, s, Vt = np.linalg.svd(R[c], full_matrices=False)
        rk = int(np.sum(s > 1e-9))
        Qs.append(Vt[:rk])
        dims.append(2 * len(c) + rk)
    Q8 = np.vstack(Qs)
    assert Q8.shape == (8, 8), f"rank sum {Q8.shape}"
    assert np.max(np.abs(Q8 @ Q8.T - np.eye(8))) < 1e-10

    Fr = rotate_cartan(F, Q8)
    clean_r = {(int(a), int(b), int(c)): float(Fr[a, b, c])
               for a, b, c in np.argwhere(np.abs(Fr) > 1e-11)}

    sec = np.full(248, -1, dtype=int)
    off = 0
    for fi, Qf in enumerate(Qs):
        sec[off:off + Qf.shape[0]] = fi
        off += Qf.shape[0]
    pos_m = {ridx: m for m, ridx in enumerate(pos_idx)}
    for fi, c in enumerate(comps):
        for ridx in c:
            m = pos_m[ridx]
            sec[8 + m] = fi
            sec[128 + m] = fi
    nf = len(comps)
    # 余空間：Z_p 次数 k（正ルートの n_i mod p）。実部分は k と p-k が組になる
    for ridx in pos_idx:
        k = n_i[ridx] % p
        if k == 0:
            continue
        if split_coset:
            kk = min(k, p - k)
            s_id = nf + (kk - 1)
        else:
            s_id = nf
        m = pos_m[ridx]
        sec[8 + m] = s_id
        sec[128 + m] = s_id
    assert np.all(sec >= 0)
    n_sec = int(sec.max()) + 1
    sec_dims = [int(np.sum(sec == s)) for s in range(n_sec)]

    btypes, norm2, coeff, cerr = extract_sector_closure_3d(Fr, clean_r, sec, n_sec)
    nb = len(btypes)

    def tri(w):
        return np.einsum("lijk,i,j,k->l", coeff, w, w, w)

    ones = np.ones(nb)
    lam = tri(ones)
    lam0 = float(lam[0])  # この基底の符号規約では Tri(1) = lam0·1（|lam0| = 15）
    eig_ok = float(np.max(np.abs(lam - lam0)))
    eps = 1e-6
    J = np.zeros((nb, nb))
    for j in range(nb):
        d = np.zeros(nb)
        d[j] = eps
        J[:, j] = (tri(ones + d) - tri(ones - d)) / (2 * eps)
    P = np.eye(nb) - np.outer(ones, ones * norm2) / np.sum(norm2)
    Jp = P @ J / lam0  # 既存 Part XI と同じ：Tri_hat の接空間微分（符号を固定点固有値で割って揃える）
    ev = np.linalg.eigvals(Jp)
    ev = ev[np.argsort(-np.abs(ev))]

    has_mmm = any(all(x >= nf for x in bt) for bt in btypes)
    mmm_blocks = [bt for bt in btypes if all(x >= nf for x in bt)]
    print(f"\n[{name}]  node α{node + 1}, mark p={p}, coset split={'yes' if split_coset else 'no'}")
    print(f"  factor dims        : {dims}  (positive roots per factor {[len(c) for c in comps]})")
    print(f"  sector dims        : {sec_dims}  (0..{nf - 1}=factors, {nf}..=coset)")
    print(f"  block types        : {btypes}")
    print(f"  block ||f^(I)||^2  : {[round(float(x), 4) for x in norm2]}  (sum={np.sum(norm2):.4f}, exact 7440)")
    print(f"  closure residual   : {cerr:.3e}")
    print(f"  Tri(1)=lam0·1 check: lam0 = {lam0:.6f}, max dev {eig_ok:.3e}")
    print(f"  coset-only (m·m·m) blocks: {mmm_blocks if has_mmm else 'NONE'}")
    print(f"  tangent eigenvalues: {[round(float(x.real), 6) + (0 if abs(x.imag) < 1e-9 else 1j * round(float(x.imag), 6)) for x in ev]}")
    unstable = [x for x in ev if abs(x) > 1 + 1e-9]
    print(f"  => {'UNSTABLE (|mu|>1): ' + str([round(float(x.real), 6) for x in unstable]) if unstable else 'STABLE (all |mu|<=1)'}")
    return dict(name=name, has_mmm=has_mmm, ev=ev, cerr=cerr, nf=nf)


if __name__ == "__main__":
    t0 = time.time()
    simple, A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F = np.zeros((248, 248, 248))
    for (a, b, c), v in clean.items():
        F[a, b, c] = v

    hi = max(pos_idx, key=lambda r: coords[r].sum())
    marks = coords[hi]
    print("=" * 88)
    print("E_8 maximal-rank regular subalgebras (Borel–de Siebenthal): Tri tangent spectra")
    print("=" * 88)
    print(f"Highest root marks (α1..α8): {marks.tolist()}")

    results = []
    plan = []
    for i, m in enumerate(marks):
        if m in (2, 3, 5):
            plan.append((i, int(m)))
    for i, p in plan:
        # 名前は因子次元から決める
        sub_pos = [r for r in pos_idx if coords[r, i] % p == 0]
        comps = components(sub_pos)
        sizes = sorted([len(c) for c in comps], reverse=True)
        label = {
            (56,): "SO(16)", (63, 1): "E7xSU(2)", (36,): "SU(9)",
            (36, 3): "E6xSU(3)", (10, 10): "SU(5)xSU(5)",
        }.get(tuple(sizes), f"roots{sizes}")
        results.append(audit(label, i, p, split_coset=False))
        if p == 5:
            results.append(audit(label + " [coset split k=1|2]", i, p, split_coset=True))

    print("\n" + "=" * 88)
    print("SUMMARY")
    print("  H1 (Claude 仮説): m·m·m ブロックあり <=> 不安定")
    print("  H2 (結果から読める規則): 部分代数が 2 個以上の単純因子の積 <=> 不安定")
    for r in results:
        if r["cerr"] > 1e-10:
            print(f"  {r['name']:<34} (closure {r['cerr']:.1e}: 区画閉包が厳密でないため判定から除外)")
            continue
        unst = any(abs(x) > 1 + 1e-9 for x in r["ev"])
        top = round(float(abs(r["ev"][0])), 6)
        h1 = (unst == r["has_mmm"])
        h2 = (unst == (r["nf"] >= 2))
        print(f"  {r['name']:<34} factors={r['nf']}  m·m·m={'yes' if r['has_mmm'] else 'no ':<3}  max|mu|={top:<9} "
              f"{'UNSTABLE' if unst else 'stable  '}  H1 {'OK   ' if h1 else 'FAILS'}  H2 {'OK' if h2 else 'FAILS'}  (closure {r['cerr']:.1e})")
    print(f"\nTotal elapsed: {time.time() - t0:.1f} s")
