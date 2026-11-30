#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 2 本の公開前検算（Claude Code）

[R] E_8 の左不変計量のリッチ流を、両側不変計量 g0 のまわりで直接線形化し、
    3875 方向と 27000 方向の安定性を数値で求める（先行研究からの換算「リッチ流の閾値は C2 < h∨」の確認）。
    左不変計量 g のリッチ曲率（ユニモジュラー群, Besse 7.38）：g-正規直交基底 e_i, c_ijk = g([e_i,e_j], e_k) として
      Ric(e_k,e_l) = -1/2 Σ c_kim c_lim - 1/2 B_kl + 1/4 Σ c_ijk c_ijl,   B_kl = Σ c_kim c_lmi
    体積正規化リッチ流 dg/dt = -2 Ric + 2(scal/n) g の、トレースゼロ左不変方向 h での線形化は
      L h = -2 (DRic[h] - Λ h)   （Ric(g0) = Λ g0、トレースゼロ h では scal の 1 次変分は 0）
    よって DRic[h] = c h のとき、c < Λ なら不安定。比 c/Λ を表現ごとに求める。
    方向は E7×SU(2) の区画射影から作るトレースゼロ 2 次元空間（= 3875^H ⊕ 27000^H、各 1 次元）と、
    SO(16) の 1 次元空間（= 27000^H のみ）。
[O] 三角形ループ族 216 変種を、テンソルの脚の置換 S3（全因子と出力に同時に作用）の軌道に分け、
    Tri と同じ Hurwitz 選別をする 7 変種が Tri の軌道と一致するかを確かめる。
乱数なし。
"""
import itertools
import time

import numpy as np
from scipy.linalg import sqrtm

from cmp_ops_common_v0 import TRI_FAMILY_SPEC, cd_table, op_einsum, triangle_family
from cmp_ops_steps123_v0 import crystal_period
from cmp_ops_step4_e8_mel_v0 import components
from tri_loop_part11_e8_crystal_and_lock_v0 import build_e8_compact_structure_constants


# ------------------------------------------------------------------ [R] リッチ流
def ricci(F, G):
    """基底 e_a（g0 = I で正規直交、[e_a,e_b] = Σ F_abc e_c）上の計量 G のリッチ形式（同じ基底の成分）。"""
    A = np.real(np.linalg.inv(sqrtm(G)))            # e'_i = Σ A_ai e_a は G-正規直交
    GA = G @ A
    c = np.tensordot(A, F, axes=([0], [0]))          # (i, b, c)
    c = np.tensordot(A, c, axes=([0], [1]))          # (j, i, c)
    c = np.tensordot(c, GA, axes=([2], [0]))         # (j, i, k)
    c = c.transpose(1, 0, 2)                         # c_ijk
    n = c.shape[0]
    M1 = c.reshape(n, n * n) @ c.reshape(n, n * n).T                     # Σ_im c_kim c_lim
    B = np.einsum("kim,lmi->kl", c, c, optimize=True)                     # Killing
    c3 = c.transpose(2, 0, 1).reshape(n, n * n)
    M3 = c3 @ c3.T                                                        # Σ_ij c_ijk c_ijl
    Ric_o = -0.5 * M1 - 0.5 * B + 0.25 * M3
    Ainv = np.linalg.inv(A)
    return Ainv.T @ Ric_o @ Ainv


def part_R(log):
    simple, Acart, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F = np.zeros((248, 248, 248))
    for (a, b, c), v in clean.items():
        F[a, b, c] = v
    I = np.eye(248)
    Ric0 = ricci(F, I)
    Lam = float(np.trace(Ric0) / 248)
    log(f"[R] Ric(g0) = Λ g0 : Λ = {Lam:.6f}, max dev {np.max(np.abs(Ric0 - Lam * I)):.2e}  (expected 30/4 = 7.5)")

    hi = max(pos_idx, key=lambda r: coords[r].sum())
    marks = coords[hi]
    pos_m = {r: m for m, r in enumerate(pos_idx)}
    for target in ("E7xSU(2)", "SO(16)"):
        for node, p in [(i, int(m)) for i, m in enumerate(marks) if m == 2]:
            n_i = coords[:, node]
            comps = sorted(components(R, [r for r in pos_idx if n_i[r] % p == 0]), key=len, reverse=True)
            name = {(63, 1): "E7xSU(2)", (56,): "SO(16)"}[tuple(len(c) for c in comps)]
            if name != target:
                continue
            Qs = []
            for c in comps:
                _, s, Vt = np.linalg.svd(R[c], full_matrices=False)
                Qs.append(Vt[:int(np.sum(s > 1e-9))])
            Rot = np.eye(248)
            Rot[:8, :8] = np.vstack(Qs)
            Fr = np.einsum("ai,bj,ck,ijk->abc", Rot, Rot, Rot, F, optimize=True)
            sec = np.full(248, len(comps))
            off = 0
            for fi, Qf in enumerate(Qs):
                sec[off:off + Qf.shape[0]] = fi
                off += Qf.shape[0]
            for fi, c in enumerate(comps):
                for r in c:
                    sec[8 + pos_m[r]] = sec[128 + pos_m[r]] = fi
            ns = len(comps) + 1
            Ps = [np.diag((sec == s).astype(float)) for s in range(ns)]
            dims = [int(np.sum(sec == s)) for s in range(ns)]
            # トレースゼロ基底：P_s/dim_s - P_last/dim_last
            H = [Ps[s] / dims[s] - Ps[-1] / dims[-1] for s in range(ns - 1)]
            eps = 1e-4
            D = [(ricci(Fr, I + eps * h) - ricci(Fr, I - eps * h)) / (2 * eps) for h in H]
            Gram = np.array([[np.sum(a * b) for b in H] for a in H])
            Mat = np.linalg.solve(Gram, np.array([[np.sum(a * d) for d in D] for a in H]))
            resid = max(np.linalg.norm(D[j] - sum(Mat[i, j] * H[i] for i in range(len(H)))) / np.linalg.norm(D[j])
                        for j in range(len(H)))
            ev = np.sort(np.linalg.eigvals(Mat).real)
            log(f"\n[R] {name}: sectors {dims}, trace-free left-invariant directions = {len(H)}")
            log(f"    DRic restricted: closure residual {resid:.1e}")
            for e in ev:
                ratio = e / Lam
                log(f"    DRic eigenvalue c = {e:.6f}  ->  c/Λ = {ratio:.6f}   "
                    f"{'UNSTABLE (c < Λ)' if ratio < 1 - 1e-9 else 'stable (c ≥ Λ)'}   "
                    f"[C2/h∨ for 3875 = {48/30:.6f}, 27000 = {62/30:.6f}]")


# ------------------------------------------------------------------ [O] 軌道
def canonical(spec):
    lhs, out = spec.split("->")
    facs = lhs.split(",")
    # 出力を ijk に改名
    ren = {out[p]: "ijk"[p] for p in range(3)}
    facs = ["".join(ren.get(ch, ch) for ch in f) for f in facs]
    # 因子を i, j, k を持つ順に並べる
    facs = sorted(facs, key=lambda f: min("ijk".index(ch) for ch in f if ch in "ijk"))
    # 内側の文字を辺で改名（AB=x, BC=y, CA=z）
    def shared(f1, f2):
        return [ch for ch in f1 if ch not in "ijk" and ch in f2][0]
    edge = {shared(facs[0], facs[1]): "x", shared(facs[1], facs[2]): "y", shared(facs[2], facs[0]): "z"}
    facs = ["".join(edge.get(ch, ch) for ch in f) for f in facs]
    return ",".join(facs) + "->ijk"


def act(spec, sigma):
    lhs, out = spec.split("->")
    strs = lhs.split(",") + [out]
    strs = ["".join(s[sigma[p]] for p in range(3)) for s in strs]
    return canonical(",".join(strs[:3]) + "->" + strs[3])


def part_O(log):
    fam = [canonical(s) for s in triangle_family()]
    assert len(set(fam)) == 216
    tables = [(nm, cd_table(N)) for nm, N in [("R", 1), ("C", 2), ("H", 4), ("O", 8), ("S", 16)]]

    def pattern(spec):
        op = op_einsum(spec)
        return " ".join(f"{nm}:" + {"1": "X1", "2": "X2", "~": "~"}.get(crystal_period(op, T)[0], "0")
                        for nm, T in tables)

    pats = {s: pattern(s) for s in fam}
    tri = canonical(TRI_FAMILY_SPEC)
    tri_pat = pats[tri]
    seen, orbits = set(), []
    for s in fam:
        if s in seen:
            continue
        orb = sorted({act(s, sg) for sg in itertools.permutations(range(3))})
        seen.update(orb)
        orbits.append(orb)
    log(f"\n[O] 216 variants -> {len(orbits)} orbits under S3 (simultaneous leg permutation)")
    const = all(len({pats[s] for s in orb}) == 1 for orb in orbits)
    log(f"    Hurwitz pattern constant on every orbit: {const}")
    same = sorted(s for s in fam if pats[s] == tri_pat)
    tri_orb = [orb for orb in orbits if tri in orb][0]
    log(f"    variants with Tri's pattern ({tri_pat}): {len(same)}")
    log(f"    Tri's orbit size: {len(tri_orb)}; orbit == pattern set: {set(tri_orb) == set(same)}")
    for s in same:
        log(f"      {s}  {'(Tri)' if s == tri else ''}  {'in Tri orbit' if s in tri_orb else 'OTHER orbit'}")
    o_keep = sorted(s for s in fam if ("O:X1" in pats[s] or "O:X2" in pats[s]))
    o_orbits = [orb for orb in orbits if orb[0] in o_keep]
    log(f"    variants keeping O as crystal: {len(o_keep)} in {len(o_orbits)} orbit(s): sizes {[len(o) for o in o_orbits]}")
    for orb in o_orbits:
        log(f"      orbit {pats[orb[0]]}: {orb}")


def main():
    t0 = time.time()
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 92)
    log("Pre-publication checks (Claude Code): [O] triangle-family orbits, [R] E8 Ricci-flow stability")
    log("=" * 92)
    part_O(log)
    part_R(log)
    log(f"\nTotal elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
