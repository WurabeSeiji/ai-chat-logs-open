#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII / 速報 C 実験 3：
  1) SU(5) (24D フルテンソル) -> SU(3) x SU(2) x U(1) における
     24 表現 (μ=2.0) と 75 表現 (μ=7/5) の +ε / -ε 直接非線形反復（近似なし）
  2) SO(10) (45D フルテンソル) -> SU(5) x U(1) における
     C_2=12 (μ=3/2) モードの +ε / -ε 直接非線形反復（近似なし）
  3) SU(3) (8D フルテンソル) -> SU(2) x U(1) における
     8 表現 (μ=2.0) モードの +ε / -ε 直接非線形反復（近似なし）
  4) 248D E_8 における 3 方向（E_7xSU(2), E_6xSU(3), SU(5)xSU(5)）の
     2 次非線形自己結合 α_2 の比較と、2 作用結合 κ による共存閾値の確認。

乱数なし・完全決定論。
"""
import time
from pathlib import Path
import numpy as np

from tri_loop_part11_e8_crystal_and_lock_v0 import build_e8_compact_structure_constants

OUT_PATH = Path(__file__).resolve().parent / "results" / "tri_loop_part12_su5_sm_nonlinear_v0.txt"


def tri_full(T):
    """Exact full-tensor Tri(T)_ijk = sum_{p,q,r} T_ipq T_qjr T_rpk."""
    M = np.tensordot(T, T, axes=([2], [0]))  # (i, p, j, r)
    return np.einsum("ipjr,rpk->ijk", M, T, optimize=True)


def rotate_cartan(F, Q8):
    R248 = np.eye(248)
    R248[:8, :8] = Q8
    G = np.tensordot(R248, F, axes=([1], [0]))
    G = np.tensordot(R248, G, axes=([1], [1])).transpose(1, 0, 2)
    G = np.tensordot(G, R248, axes=([2], [1]))
    return G


def build_levi_tensor(F_e8, R, coords, pos_idx, parent_nodes, drop_node):
    """Extract orthonormal structure-constant tensor FG adapted to H_ss x U(1) sectors."""
    pos_map = {ridx: k for k, ridx in enumerate(pos_idx)}
    sub_r_G = [
        ridx for ridx in pos_idx
        if all(coords[ridx, k] == 0 for k in range(8) if k not in parent_nodes)
    ]
    sub_r_H = [ridx for ridx in sub_r_G if coords[ridx, drop_node] == 0]

    # Connected components of sub_r_H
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

    _, sG, VtG = np.linalg.svd(R[sub_r_G], full_matrices=False)
    rkG = int(np.sum(sG > 1e-9))
    spanG = VtG[:rkG]

    Qs = []
    for c in comps:
        _, s, Vt = np.linalg.svd(R[c], full_matrices=False)
        rk = int(np.sum(s > 1e-9))
        Qs.append(Vt[:rk])
    Q_H = np.vstack(Qs)
    proj = spanG - (spanG @ Q_H.T) @ Q_H
    _, _, Vtu = np.linalg.svd(proj, full_matrices=False)
    u1_vec = Vtu[:1]
    Q_part = np.vstack([Q_H, u1_vec])
    _, _, Vt_rest = np.linalg.svd(Q_part, full_matrices=True)
    Q8 = np.vstack([Q_part, Vt_rest[rkG:]])

    F_rot = rotate_cartan(F_e8, Q8)
    g_idxs = list(range(rkG))
    for ridx in sub_r_G:
        k = pos_map[ridx]
        g_idxs.extend([8 + k, 128 + k])
    ix = np.ix_(g_idxs, g_idxs, g_idxs)
    FG = F_rot[ix]
    dG = FG.shape[0]
    hG = float(np.sum(FG[0] ** 2))

    g_pos = {idx: pos for pos, idx in enumerate(g_idxs)}
    sec_sets = []
    sec_names = []
    off = 0
    for fi, c in enumerate(comps):
        rk = Qs[fi].shape[0]
        s_idx = list(range(off, off + rk))
        off += rk
        for ridx in c:
            k = pos_map[ridx]
            s_idx.extend([g_pos[8 + k], g_pos[128 + k]])
        sec_sets.append(s_idx)
        sec_names.append(f"H{fi+1}(d={len(s_idx)})")
    sec_sets.append([off])
    sec_names.append("U1(d=1)")
    coset_by_grade = {}
    for ridx in sub_r_G:
        gr = abs(int(coords[ridx, drop_node]))
        if gr == 0:
            continue
        k = pos_map[ridx]
        coset_by_grade.setdefault(gr, []).extend([g_pos[8 + k], g_pos[128 + k]])
    for gr in sorted(coset_by_grade):
        sec_sets.append(coset_by_grade[gr])
        sec_names.append(f"coset_g{gr}(d={len(coset_by_grade[gr])})")
    return FG, hG, sec_sets, sec_names


def run_full_levi_nonlinear(title, F_e8, R, coords, pos_idx, parent_nodes, drop_node, log):
    FG, hG, sec_sets, sec_names = build_levi_tensor(F_e8, R, coords, pos_idx, parent_nodes, drop_node)
    dG = FG.shape[0]
    m = len(sec_sets)
    sec_of = np.zeros(dG, dtype=int)
    for si, s_idx in enumerate(sec_sets):
        sec_of[s_idx] = si

    # Exact Casimir eigenvectors on Sym^2(g)^H
    W2 = np.einsum("aip,aip->ip", FG, FG, optimize=True)
    Cmat = np.zeros((m, m))
    for b_idx, sb in enumerate(sec_sets):
        s_vec = np.zeros(dG)
        s_vec[sb] = 1.0 / np.sqrt(len(sb))
        c_diag = 2.0 * hG * s_vec - 2.0 * (W2 @ s_vec)
        for a_idx, sa in enumerate(sec_sets):
            Cmat[a_idx, b_idx] = float(np.sum(c_diag[sa]) / np.sqrt(len(sa)))
    evals, evecs = np.linalg.eigh(Cmat)

    FG_unit = FG / np.linalg.norm(FG)
    log(f"\n========================================================================")
    log(f"[{title}] dim={dG}, h^v={hG:.1f}, sectors={sec_names}")

    eps0 = 1e-3
    for j, cval in enumerate(evals):
        mu = 3.0 - cval / hG
        if abs(cval) < 1e-6 or mu <= 1.0 + 1e-6:
            continue
        v = evecs[:, j]
        s_vec = np.zeros(dG)
        for a_idx, sa in enumerate(sec_sets):
            s_vec[sa] = v[a_idx] / np.sqrt(len(sa))
        # Normalize s_vec so max |s_vec| = 1, canonical sign s_vec[0] > 0
        s_vec = s_vec / np.max(np.abs(s_vec))
        if s_vec[sec_sets[0][0]] < 0:
            s_vec = -s_vec
        sw = [round(float(s_vec[sa[0]]), 4) for sa in sec_sets]
        log(f"  Unstable mode C_2={cval:.2f} (μ_Tri={mu:.6f}), sector weights s={sw}")

        dF = (s_vec[:, None, None] + s_vec[None, :, None] + s_vec[None, None, :]) * FG_unit
        dF = dF / np.linalg.norm(dF)

        for sign, slabel in [(+1.0, "+s"), (-1.0, "-s")]:
            U = FG_unit + sign * eps0 * dF
            U = U / np.linalg.norm(U)
            conv_step = None
            for step in range(1, 151):
                TU = tri_full(U)
                nrm = float(np.linalg.norm(TU))
                if nrm < 1e-300:
                    log(f"    [{slabel}] Collapsed to ZERO at step {step}")
                    break
                U_new = TU / nrm
                if float(np.sum(U_new * U)) < 0:
                    U_new = -U_new
                diff = float(np.linalg.norm(U_new - U))
                U = U_new
                if diff < 1e-12:
                    conv_step = step
                    break
            # Measure final eigenvalue, d_eff = 1/(2|λ|), and sector-triple energy breakdown
            TU_fin = tri_full(U)
            lam_fin = float(np.sum(TU_fin * U))
            fp_err = float(np.linalg.norm(TU_fin - lam_fin * U) / (abs(lam_fin) + 1e-30))
            d_eff = 1.0 / (2.0 * abs(lam_fin)) if abs(lam_fin) > 1e-12 else float("inf")
            # Energy per (si <= sj <= sk) unordered sector triple
            e_triples = {}
            nz = np.argwhere(np.abs(U) > 1e-6)
            for a, b, c in nz:
                key = tuple(sorted((int(sec_of[a]), int(sec_of[b]), int(sec_of[c]))))
                e_triples[key] = e_triples.get(key, 0.0) + float(U[a, b, c] ** 2)
            surv = [
                (f"({sec_names[k[0]]},{sec_names[k[1]]},{sec_names[k[2]]})", round(val, 6))
                for k, val in sorted(e_triples.items(), key=lambda kv: -kv[1])
                if val > 1e-4
            ]
            log(
                f"    [{slabel}] step={conv_step}, |λ_fin|={abs(lam_fin):.6f}, "
                f"d_eff=1/(2|λ|)={d_eff:.4f}, fp_err={fp_err:.2e}, surv={surv}"
            )


def main():
    t0 = time.time()
    lines = []

    def log(msg=""):
        print(msg)
        lines.append(msg)

    log("========================================================================")
    log("Part XII / Rapid C Experiment 3: Full-Tensor Nonlinear Evolution")
    log("  SU(3)->SU(2)xU(1), SU(5)->SU(3)xSU(2)xU(1), SO(10)->SU(5)xU(1)")
    log("========================================================================")

    simple, A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F_e8 = np.zeros((248, 248, 248))
    for (a, b, c), v in clean.items():
        F_e8[a, b, c] = v

    nbrs = {i: [j for j in range(8) if j != i and abs(A[i, j]) > 0.5] for i in range(8)}
    branch = [i for i in range(8) if len(nbrs[i]) == 3][0]
    legs = []
    for start in nbrs[branch]:
        path = [start]
        prev, cur = branch, start
        while True:
            nxts = [j for j in nbrs[cur] if j != prev]
            if not nxts:
                break
            prev, cur = cur, nxts[0]
            path.append(cur)
        legs.append(path)
    legs.sort(key=len)
    leg1, leg2, leg4 = legs[0], legs[1], legs[2]

    su3_nodes = leg4[-2:]
    su5_nodes = leg4
    so10_nodes = [branch, leg1[0], leg2[0], leg4[0], leg4[1]]

    run_full_levi_nonlinear("SU(3) -> SU(2) x U(1)", F_e8, R, coords, pos_idx, su3_nodes, leg4[-2], log)
    run_full_levi_nonlinear("SU(5) -> SU(3) x SU(2) x U(1)", F_e8, R, coords, pos_idx, su5_nodes, leg4[2], log)
    run_full_levi_nonlinear("SO(10) -> SU(5) x U(1)", F_e8, R, coords, pos_idx, so10_nodes, leg1[0], log)

    log(f"\nElapsed: {time.time() - t0:.2f}s")
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved: {OUT_PATH}")


if __name__ == "__main__":
    main()
