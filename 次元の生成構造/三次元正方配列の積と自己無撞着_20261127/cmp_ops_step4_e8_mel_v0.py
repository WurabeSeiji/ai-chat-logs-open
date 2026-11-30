#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
比較実験 Step 4：E_8 結晶まわりの部分群方向スペクトルを、メロン型勾配 MEL で計算し Tri と比べる。

  ・完全反対称テンソル（リー代数の構造定数）では、三角形ループ族の全変種は ±Tri に一致し、
    四面体型勾配 TET も (1/4)∇I = Tri に一致する（4 つの頂点の寄与が反対称性で全て等しい）。
    したがって E_8 で Tri と異なり得るのは MEL のみ。
  ・部分群の作り方・区画分けは tri_loop_part11_e8_maximal_subgroups_audit_v0.py と同じ
    （Borel–de Siebenthal、マーク素数ノード、単純因子ごとのカルタン回転、余空間を Z_p 次数で区画化）。
  ・MEL はブロック重みテンソル T(w) = Σ w_L f^(L) に 248 次元のまま直接作用させ、
    ブロックへの射影係数と閉包残差を確認したうえでヤコビアン P·D(MEL)/λ を求める。
  ・あわせて Tri の結果（既存監査の値）を並べて表示する。
乱数なし。
"""
import time

import numpy as np

from tri_loop_part11_e8_crystal_and_lock_v0 import build_e8_compact_structure_constants

TRI_REF = {  # tri_loop_part11_e8_maximal_subgroups_audit_v0 の結果（接空間固有値の非ゼロ部分）
    "SO(16)": [14 / 15], "E7xSU(2)": [7 / 5, 14 / 15], "SU(9)": [14 / 15],
    "E6xSU(3)": [7 / 5, 14 / 15], "SU(5)xSU(5)": [7 / 5, 14 / 15, 14 / 15],
}


def components(R, root_list):
    n = len(root_list)
    seen = [-1] * n
    comps = []
    for s in range(n):
        if seen[s] >= 0:
            continue
        seen[s] = len(comps)
        stack, cur = [s], [s]
        while stack:
            x = stack.pop()
            for y in range(n):
                if seen[y] < 0 and abs(float(R[root_list[x]] @ R[root_list[y]])) > 1e-9:
                    seen[y] = len(comps)
                    stack.append(y)
                    cur.append(y)
        comps.append([root_list[k] for k in cur])
    return comps


def mel(T):
    N = T.shape[0]
    A0 = T.reshape(N, N * N)
    G0 = A0 @ A0.T
    A1 = T.transpose(1, 0, 2).reshape(N, N * N)
    G1 = A1 @ A1.T
    A2 = T.transpose(2, 0, 1).reshape(N, N * N)
    G2 = A2 @ A2.T
    out = np.einsum("ab,bjk->ajk", G0, T, optimize=True)
    out += np.einsum("ab,ibk->iak", G1, T, optimize=True)
    out += np.einsum("ab,ijb->ija", G2, T, optimize=True)
    return out / 3.0


def main():
    t0 = time.time()
    simple, A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F = np.zeros((248, 248, 248))
    for (a, b, c), v in clean.items():
        F[a, b, c] = v
    lamE8 = float(np.vdot(mel(F), F) / np.vdot(F, F))
    resE8 = float(np.linalg.norm(mel(F) - lamE8 * F) / np.linalg.norm(mel(F)))
    print("=" * 92)
    print("Step 4: E_8 subgroup-direction spectra, MEL (melonic gradient) vs Tri")
    print("=" * 92)
    print(f"  MEL(f_E8) = λ f_E8 : λ = {lamE8:.6f}, residual = {resE8:.2e}   (Tri: λ = -15)")

    hi = max(pos_idx, key=lambda r: coords[r].sum())
    marks = coords[hi]
    pos_m = {ridx: m for m, ridx in enumerate(pos_idx)}
    names = {(56,): "SO(16)", (63, 1): "E7xSU(2)", (36,): "SU(9)", (36, 3): "E6xSU(3)", (10, 10): "SU(5)xSU(5)"}

    for node, p in [(i, int(m)) for i, m in enumerate(marks) if m in (2, 3, 5)]:
        n_i = coords[:, node]
        comps = sorted(components(R, [r for r in pos_idx if n_i[r] % p == 0]), key=len, reverse=True)
        name = names[tuple(len(c) for c in comps)]
        Qs = []
        for c in comps:
            _, s, Vt = np.linalg.svd(R[c], full_matrices=False)
            Qs.append(Vt[:int(np.sum(s > 1e-9))])
        Q8 = np.vstack(Qs)
        Rot = np.eye(248)
        Rot[:8, :8] = Q8
        Fr = np.einsum("ai,bj,ck,ijk->abc", Rot, Rot, Rot, F, optimize=True)
        Fr[np.abs(Fr) < 1e-11] = 0.0

        sec = np.full(248, -1, dtype=int)
        off = 0
        for fi, Qf in enumerate(Qs):
            sec[off:off + Qf.shape[0]] = fi
            off += Qf.shape[0]
        for fi, c in enumerate(comps):
            for r in c:
                sec[8 + pos_m[r]] = sec[128 + pos_m[r]] = fi
        nf = len(comps)
        for r in pos_idx:
            k = n_i[r] % p
            if k:
                sid = nf + (min(k, p - k) - 1 if p == 5 else 0)
                sec[8 + pos_m[r]] = sec[128 + pos_m[r]] = sid
        S = np.sort(np.stack(np.meshgrid(sec, sec, sec, indexing="ij"), axis=-1), axis=-1)
        nz = Fr != 0
        keys = sorted(set(map(tuple, S[nz])))
        bid = np.full(Fr.shape, -1, dtype=np.int16)
        for L, key in enumerate(keys):
            bid[nz & np.all(S == np.array(key), axis=-1)] = L
        del S
        nb = len(keys)
        norm2 = np.array([float(np.sum(Fr[bid == L] ** 2)) for L in range(nb)])
        blocks = [np.where(bid == L, Fr, 0.0) for L in range(nb)]

        def T_of(w):
            return sum(w[L] * blocks[L] for L in range(nb))

        def proj(P):
            return np.array([float(np.sum(P * blocks[L])) / norm2[L] for L in range(nb)])

        ones = np.ones(nb)
        P1 = mel(T_of(ones))
        c1 = proj(P1)
        lam = float(c1[0])
        clos = float(np.linalg.norm(P1 - T_of(c1)) / np.linalg.norm(P1))
        # 3 次斉次の厳密方向微分（各ブロック方向）
        J = np.zeros((nb, nb))
        for j in range(nb):
            d = np.zeros(nb)
            d[j] = 1.0
            Pp, Pm, Pd = mel(T_of(ones + d)), mel(T_of(ones - d)), mel(T_of(d))
            J[:, j] = proj((Pp - Pm) / 2.0 - Pd)
        Pt = np.eye(nb) - np.outer(ones, ones * norm2) / np.sum(norm2)
        ev = np.linalg.eigvals(Pt @ J / lam)
        ev = sorted([round(float(x.real), 6) for x in ev], key=lambda x: -abs(x))
        nzv = [x for x in ev if abs(x) > 1e-9]
        tri = [round(x, 6) for x in TRI_REF[name]]
        print(f"\n  [{name}] blocks={nb}, MEL(1)=λ·1 with λ={lam:.6f} (max dev {np.max(np.abs(c1 - lam)):.1e}), closure {clos:.1e}")
        print(f"     MEL tangent eigenvalues (nonzero): {nzv}   ->  {'UNSTABLE' if any(abs(x) > 1 + 1e-9 for x in nzv) else 'stable'}")
        print(f"     Tri tangent eigenvalues (nonzero): {tri}   ->  {'UNSTABLE' if any(abs(x) > 1 + 1e-9 for x in tri) else 'stable'}")
        del blocks, bid, Fr
    print(f"\nTotal elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
