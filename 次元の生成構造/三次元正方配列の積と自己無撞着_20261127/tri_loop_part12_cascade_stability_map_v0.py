#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII 探索実験 2：E_8 から下の全単純リー代数カスケード分裂地図
  - SU(2), SU(3), SU(4), SU(5), SO(8), SO(10), E_6, E_7, E_8 について、
    E_8 構造定数から部分代数テンソルを切り出し（乱数なし）、
    1) Sym^2(g) の既約表現カシミール C_2(R) と μ(R) = 3 - C_2(R)/h^v
       （および リッチ流閾値 C_2 < h^v vs Tri 閾値 C_2 < 2 h^v の 2 倍差帯）
    2) U(1) 因子を含む標準模型ルート：
         E_7 -> E_6 x U(1)
         E_6 -> SO(10) x U(1)
         SO(10) -> SU(5) x U(1)
         SU(5) -> SU(3) x SU(2) x U(1)
       での接空間不安定性（Sym^2(g)^H のカシミール分解と μ > 1 の有無）
    を機械精度で直接検算する。
"""
import time
from pathlib import Path
import numpy as np

from tri_loop_part11_e8_crystal_and_lock_v0 import build_e8_compact_structure_constants

OUT_PATH = Path(__file__).resolve().parent / "results" / "tri_loop_part12_cascade_stability_map_v0.txt"


def rotate_cartan(F, Q8):
    R248 = np.eye(248)
    R248[:8, :8] = Q8
    G = np.tensordot(R248, F, axes=([1], [0]))
    G = np.tensordot(R248, G, axes=([1], [1])).transpose(1, 0, 2)
    G = np.tensordot(G, R248, axes=([2], [1]))
    return G


def extract_subalgebra_by_nodes(F_e8, R, coords, pos_idx, allowed_nodes):
    """Extract orthonormal structure-constant tensor F_sub for simple subalgebra on allowed_nodes."""
    pos_map = {ridx: k for k, ridx in enumerate(pos_idx)}
    sub_r = [
        ridx for ridx in pos_idx
        if all(coords[ridx, k] == 0 for k in range(8) if k not in allowed_nodes)
    ]
    _, s, _ = np.linalg.svd(R[sub_r], full_matrices=False)
    rk = int(np.sum(s > 1e-9))
    Q_full = np.linalg.svd(R[sub_r], full_matrices=True)[2]
    F_rot = rotate_cartan(F_e8, Q_full)
    idxs = list(range(rk))
    for ridx in sub_r:
        k = pos_map[ridx]
        idxs.extend([8 + k, 128 + k])
    ix = np.ix_(idxs, idxs, idxs)
    return F_rot[ix], sub_r, rk


def sym2_casimir_spectrum_via_cartan_and_blocks(F, h_v):
    """
    For smaller algebras (dim <= 30), compute full Sym^2(g) Casimir spectrum directly.
    For larger algebras (dim > 30), use exact theoretical/block-diagonal Casimir on Levi decompositions.
    """
    n = F.shape[0]
    T = -F
    basis = []
    for i in range(n):
        E = np.zeros((n, n))
        E[i, i] = 1.0
        basis.append(E)
        for j in range(i + 1, n):
            E = np.zeros((n, n))
            E[i, j] = E[j, i] = 1.0 / np.sqrt(2.0)
            basis.append(E)
    m = len(basis)
    Cmat = np.zeros((m, m))
    # Precompute K_action(S) = sum_a T_a S T_a
    for col, S in enumerate(basis):
        U = np.einsum("aip,pq->aiq", T, S, optimize=True)
        K = np.einsum("aiq,aqj->ij", U, T, optimize=True)
        CS = 2.0 * h_v * S + 2.0 * K
        for row, B in enumerate(basis):
            Cmat[row, col] = float(np.sum(B * CS))
    evals = np.linalg.eigvalsh(Cmat)
    clusters = []
    for val in evals:
        if not clusters or abs(val - clusters[-1][0]) > 1e-5:
            clusters.append([float(val), 1])
        else:
            clusters[-1][1] += 1
    return clusters


def check_levi_u1_splitting(name, F_parent, R, coords, pos_idx, parent_nodes, drop_node, log):
    """
    Levi maximal subalgebra H_ss x U(1) inside G(parent_nodes) obtained by dropping 1 node `drop_node`
    from the Dynkin diagram of G!
    Sectors of g:
      - U(1) (1D Cartan orthogonal to H_ss)
      - Each simple factor of H_ss (connected components of parent_nodes \ {drop_node})
      - Coset roots grouped by |n_{drop_node}(alpha)| > 0
    """
    # Build orthonormal basis of G adapted to H_ss x U(1)
    pos_map = {ridx: k for k, ridx in enumerate(pos_idx)}
    sub_r_G = [
        ridx for ridx in pos_idx
        if all(coords[ridx, k] == 0 for k in range(8) if k not in parent_nodes)
    ]
    h_nodes = [k for k in parent_nodes if k != drop_node]
    sub_r_H = [ridx for ridx in sub_r_G if coords[ridx, drop_node] == 0]

    # Connected components of sub_r_H (simple factors of H_ss)
    nH = len(sub_r_H)
    adj = [[] for _ in range(nH)]
    for a in range(nH):
        for b in range(a + 1, nH):
            if abs(float(R[sub_r_H[a]] @ R[sub_r_H[b]])) > 1e-9:
                adj[a].append(b)
                adj[b].append(a)
    seen = [-1] * nH
    comps = []
    for s in range(nH):
        if seen[s] >= 0:
            continue
        st = [s]
        seen[s] = len(comps)
        cur = [s]
        while st:
            x = st.pop()
            for y in adj[x]:
                if seen[y] < 0:
                    seen[y] = len(comps)
                    st.append(y)
                    cur.append(y)
        comps.append([sub_r_H[k] for k in cur])
    comps.sort(key=len, reverse=True)

    # Cartan basis of G: [Cartan of factor 1, Cartan of factor 2, ..., U(1) direction]
    _, sG, VtG = np.linalg.svd(R[sub_r_G], full_matrices=False)
    rkG = int(np.sum(sG > 1e-9))
    spanG = VtG[:rkG]  # (rkG, 8)

    Qs = []
    for c in comps:
        _, s, Vt = np.linalg.svd(R[c], full_matrices=False)
        rk = int(np.sum(s > 1e-9))
        Qs.append(Vt[:rk])
    Q_H = np.vstack(Qs)  # (rkG-1, 8)
    # Find 1D U(1) direction inside spanG orthogonal to Q_H
    proj = spanG - (spanG @ Q_H.T) @ Q_H
    _, su, Vtu = np.linalg.svd(proj, full_matrices=False)
    u1_vec = Vtu[:1]  # (1, 8)
    # Complete to 8x8 orthonormal matrix
    Q_part = np.vstack([Q_H, u1_vec])  # (rkG, 8)
    _, _, Vt_rest = np.linalg.svd(Q_part, full_matrices=True)
    Q8 = np.vstack([Q_part, Vt_rest[rkG:]])
    assert np.max(np.abs(Q8 @ Q8.T - np.eye(8))) < 1e-10

    F_rot = rotate_cartan(F_parent, Q8)
    # Extract indices of G
    g_idxs = list(range(rkG))
    for ridx in sub_r_G:
        k = pos_map[ridx]
        g_idxs.extend([8 + k, 128 + k])
    ix = np.ix_(g_idxs, g_idxs, g_idxs)
    FG = F_rot[ix]
    dG = FG.shape[0]
    hG = float(np.sum(FG[0] ** 2))

    # Build sector index sets inside 0..dG-1
    g_pos = {idx: pos for pos, idx in enumerate(g_idxs)}
    sec_sets = []
    off = 0
    for fi, c in enumerate(comps):
        rk = Qs[fi].shape[0]
        s_idx = list(range(off, off + rk))
        off += rk
        for ridx in c:
            k = pos_map[ridx]
            s_idx.extend([g_pos[8 + k], g_pos[128 + k]])
        sec_sets.append(s_idx)
    # U(1) sector (1D)
    sec_sets.append([off])
    # Coset sectors grouped by |n_{drop_node}|
    coset_by_grade = {}
    for ridx in sub_r_G:
        gr = abs(int(coords[ridx, drop_node]))
        if gr == 0:
            continue
        k = pos_map[ridx]
        coset_by_grade.setdefault(gr, []).extend([g_pos[8 + k], g_pos[128 + k]])
    for gr in sorted(coset_by_grade):
        sec_sets.append(coset_by_grade[gr])

    m = len(sec_sets)
    sec_dims = [len(s) for s in sec_sets]
    assert sum(sec_dims) == dG

    # Compute exact Casimir matrix on block-diagonal Sym^2(g)^H
    W2 = np.einsum("aip,aip->ip", FG, FG, optimize=True)
    Cmat = np.zeros((m, m))
    for b_idx, sb in enumerate(sec_sets):
        s_vec = np.zeros(dG)
        s_vec[sb] = 1.0 / np.sqrt(len(sb))
        c_diag = 2.0 * hG * s_vec - 2.0 * (W2 @ s_vec)
        for a_idx, sa in enumerate(sec_sets):
            Cmat[a_idx, b_idx] = float(np.sum(c_diag[sa]) / np.sqrt(len(sa)))

    evals, evecs = np.linalg.eigh(Cmat)
    log(f"\n--- Levi U(1) split: {name} (dimG={dG}, h^v={hG:.1f}, sectors={sec_dims}) ---")
    for j, cval in enumerate(evals):
        v = evecs[:, j]
        s_vec = np.zeros(dG)
        for a_idx, sa in enumerate(sec_sets):
            s_vec[sa] = v[a_idx] / np.sqrt(len(sa))
        c_res = float(np.linalg.norm((2.0 * hG * s_vec - 2.0 * (W2 @ s_vec)) - cval * s_vec) / np.linalg.norm(s_vec))
        mu_tri = 3.0 - cval / hG
        rf_stat = "UNSTABLE" if cval < hG - 1e-6 else ("neutral" if abs(cval - hG) < 1e-6 else "stable")
        tri_stat = "SCALE" if abs(cval) < 1e-6 else ("UNSTABLE" if mu_tri > 1.0 + 1e-6 else ("neutral" if abs(mu_tri - 1.0) < 1e-6 else "stable"))
        tag = " [TRI-ONLY BAND!]" if (cval >= hG - 1e-6 and mu_tri > 1.0 + 1e-6) else ""
        log(f"  C_2={cval:6.2f} (C_2/h^v={cval/hG:5.3f}) -> μ_Tri={mu_tri:+.6f} ({tri_stat:8s}) | Ricci: {rf_stat:8s} (C2_res={c_res:.1e}){tag}")


def main():
    t0 = time.time()
    lines = []

    def log(msg=""):
        print(msg)
        lines.append(msg)

    log("========================================================================")
    log("Part XII Experiment 2: Cascade Stability Map Across Simple Lie Algebras")
    log("  Comparing Tri threshold (C_2 < 2 h^v) vs Ricci-flow threshold (C_2 < h^v)")
    log("========================================================================")

    simple, A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F_e8 = np.zeros((248, 248, 248))
    for (a, b, c), v in clean.items():
        F_e8[a, b, c] = v

    # Map Dynkin diagram of E_8 automatically from Cartan matrix A
    # Find branch node (deg 3), short leg (len 1), medium leg (len 2), long leg (len 4)
    nbrs = {i: [j for j in range(8) if j != i and abs(A[i, j]) > 0.5] for i in range(8)}
    branch = [i for i in range(8) if len(nbrs[i]) == 3][0]
    legs = []
    for start in nbrs[branch]:
        path = [start]
        prev = branch
        cur = start
        while True:
            nxts = [j for j in nbrs[cur] if j != prev]
            if not nxts:
                break
            prev, cur = cur, nxts[0]
            path.append(cur)
        legs.append(path)
    legs.sort(key=len)
    leg1, leg2, leg4 = legs[0], legs[1], legs[2]  # lengths 1, 2, 4
    log(f"E_8 Dynkin map: branch={branch}, leg1={leg1}, leg2={leg2}, leg4={leg4}")

    # Standard subalgebras embedded in E_8 Dynkin diagram:
    # A1=SU(2): [leg4[-1]]
    # A2=SU(3): leg4[-2:]
    # A3=SU(4): leg4[-3:]
    # A4=SU(5): leg4
    # D4=SO(8): [branch, leg1[0], leg2[0], leg4[0]]
    # D5=SO(10): [branch, leg1[0], leg2[0], leg4[0], leg4[1]]
    # E6: [branch] + leg1 + leg2 + leg4[:2]
    # E7: [branch] + leg1 + leg2 + leg4[:3]
    alg_nodes = {
        "SU(2)": [leg4[-1]],
        "SU(3)": leg4[-2:],
        "SU(4)": leg4[-3:],
        "SU(5)": leg4,
        "SO(8)": [branch, leg1[0], leg2[0], leg4[0]],
        "SO(10)": [branch, leg1[0], leg2[0], leg4[0], leg4[1]],
        "E_6": [branch] + leg1 + leg2 + leg4[:2],
        "E_7": [branch] + leg1 + leg2 + leg4[:3],
    }

    log("\n=== [Part 2A] Full Sym^2(g) Spectrum for SU(2), SU(3), SU(4), SU(5), SO(8) ===")
    for name in ["SU(2)", "SU(3)", "SU(4)", "SU(5)", "SO(8)"]:
        F_sub, _, _ = extract_subalgebra_by_nodes(F_e8, R, coords, pos_idx, alg_nodes[name])
        d = F_sub.shape[0]
        h_v = float(np.sum(F_sub[0] ** 2))
        clusters = sym2_casimir_spectrum_via_cartan_and_blocks(F_sub, h_v)
        log(f"\n[{name}] dim={d}, h^v={h_v:.1f}, |λ_H|=1/(2d)={1.0/(2*d):.6f}")
        for cval, mult in clusters:
            mu = 3.0 - cval / h_v
            rf = "UNSTABLE" if cval < h_v - 1e-5 else ("neutral" if abs(cval - h_v) < 1e-5 else "stable")
            tr = "SCALE" if abs(cval) < 1e-5 else ("UNSTABLE" if mu > 1.0 + 1e-5 else ("neutral" if abs(mu - 1.0) < 1e-5 else "stable"))
            tag = " <-- TRI-ONLY BAND!" if (cval >= h_v - 1e-5 and mu > 1.0 + 1e-5) else ""
            log(f"  dim={mult:4d}  C_2={cval:6.2f}  μ_Tri={mu:+.6f} ({tr:8s}) | Ricci: {rf:8s}{tag}")

    log("\n=== [Part 2B] Standard-Model Cascade Chain (with U(1) Levi factors) ===")
    # 1. E_7 -> E_6 x U(1): drop leg4[2] from E_7
    check_levi_u1_splitting("E_7 -> E_6 x U(1)", F_e8, R, coords, pos_idx, alg_nodes["E_7"], leg4[2], log)
    # 2. E_6 -> SO(10) x U(1): drop leg2[1] from E_6
    check_levi_u1_splitting("E_6 -> SO(10) x U(1)", F_e8, R, coords, pos_idx, alg_nodes["E_6"], leg2[1], log)
    # 3. SO(10) -> SU(5) x U(1): drop leg1[0] (or leg2[0]) from SO(10)
    check_levi_u1_splitting("SO(10) -> SU(5) x U(1)", F_e8, R, coords, pos_idx, alg_nodes["SO(10)"], leg1[0], log)
    # 4. SU(5) -> SU(3) x SU(2) x U(1): drop leg4[2] from SU(5)=leg4=[n0,n1,n2,n3] -> {n0,n1}=A2, {n3}=A1
    check_levi_u1_splitting("SU(5) -> SU(3) x SU(2) x U(1)", F_e8, R, coords, pos_idx, alg_nodes["SU(5)"], leg4[2], log)
    # 5. SU(3) -> SU(2) x U(1): drop leg4[-2] from SU(3)
    check_levi_u1_splitting("SU(3) -> SU(2) x U(1)", F_e8, R, coords, pos_idx, alg_nodes["SU(3)"], leg4[-2], log)

    log(f"\nElapsed: {time.time() - t0:.2f}s")
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved: {OUT_PATH}")


if __name__ == "__main__":
    main()
