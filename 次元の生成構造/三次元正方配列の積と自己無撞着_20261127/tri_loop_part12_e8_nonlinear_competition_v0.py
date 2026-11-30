#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII 探索実験 1：248D E_8 結晶まわりの非線形発展・競争実験
  線形段階では E_7×SU(2), E_6×SU(3), SU(5)×SU(5)（および G_2×F_4）のすべてが
  同じ固有値 μ = 7/5 (3875 表現) で不安定になる。
  本スクリプトでは、各部分群の厳密 3 次閉包（残差 ~1e-14）上で、
  3875 固有ベクトル方向へ +ε と -ε（ε = 1e-4）の両符号の微小摂動を入れ、
  正規化反復 w(τ+1) = Tri(w(τ)) / ||Tri(w(τ))|| の非線形発展・成長速度・最終アトラクタを
  乱数なしで完全に分類する。
"""
import time
from pathlib import Path
import numpy as np

from tri_loop_part11_e8_crystal_and_lock_v0 import (
    build_e8_compact_structure_constants,
    extract_sector_closure_3d,
)

OUT_PATH = Path(__file__).resolve().parent / "results" / "tri_loop_part12_e8_nonlinear_competition_v0.txt"


def components(R, root_list):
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


def run_subgroup_nonlinear(name, F_e8, R, coords, pos_idx, node, p, split_coset, log):
    n_i = coords[:, node]
    sub_pos = [ridx for ridx in pos_idx if n_i[ridx] % p == 0]
    comps = components(R, sub_pos)
    comps.sort(key=len, reverse=True)
    Qs = []
    for c in comps:
        _, s, Vt = np.linalg.svd(R[c], full_matrices=False)
        rk = int(np.sum(s > 1e-9))
        Qs.append(Vt[:rk])
    Q8 = np.vstack(Qs)
    Fr = rotate_cartan(F_e8, Q8)
    clean_r = {
        (int(a), int(b), int(c)): float(Fr[a, b, c])
        for a, b, c in np.argwhere(np.abs(Fr) > 1e-11)
    }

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
    for ridx in pos_idx:
        k = int(n_i[ridx] % p)
        if k == 0:
            continue
        s_id = nf + (min(k, p - k) - 1) if split_coset else nf
        m = pos_m[ridx]
        sec[8 + m] = s_id
        sec[128 + m] = s_id
    n_sec = int(sec.max()) + 1
    sec_dims = [int(np.sum(sec == s)) for s in range(n_sec)]

    btypes, norm2, coeff, cerr = extract_sector_closure_3d(Fr, clean_r, sec, n_sec)
    nb = len(btypes)
    W_sqrt = np.sqrt(norm2)
    total_norm2 = float(np.sum(norm2))

    def tri(w):
        return np.einsum("lijk,i,j,k->l", coeff, w, w, w)

    def fnorm(w):
        return float(np.sqrt(np.sum(norm2 * (w ** 2))))

    # Normalize so E_8 crystal has ||U||_F = 1: w_e8 = ones / sqrt(total_norm2)
    ones = np.ones(nb)
    lam0 = float(tri(ones)[0])

    # Jacobian at ones -> find the exact 7/5 eigenvector v_75 (normalized in weighted L2 norm!)
    eps_j = 1e-6
    J = np.zeros((nb, nb))
    for j in range(nb):
        d = np.zeros(nb)
        d[j] = eps_j
        J[:, j] = (tri(ones + d) - tri(ones - d)) / (2 * eps_j)
    P = np.eye(nb) - np.outer(ones, ones * norm2) / total_norm2
    J_tan = P @ (J / lam0)
    evals, evecs = np.linalg.eig(J_tan)
    idx_75 = int(np.argmax(evals.real))
    mu_top = float(evals[idx_75].real)
    v = evecs[:, idx_75].real
    # Normalize v so weighted Frobenius norm ||v||_W = ||ones||_W (same relative amplitude)
    v = v * (fnorm(ones) / fnorm(v))
    # Fix canonical sign: make first block (largest factor h1h1h1) positive
    if v[0] < 0:
        v = -v

    log(f"\n========================================================================")
    log(f"[{name}] sectors={sec_dims}, blocks={btypes}, closure_err={cerr:.2e}")
    log(f"  top tangent eigenvalue μ = {mu_top:.8f}")
    log(f"  3875 mode v (block weights, ||v||=||1||): {[round(float(x), 5) for x in v]}")

    # Compute 2nd-order nonlinear drift coefficient along v:
    # Tri(1 + ε v) = λ_0 [1 + ε (7/5) v + ε^2 q + ε^3 c]
    # Project q onto v (weighted inner product):
    e_probe = 1e-3
    t_p = tri(ones + e_probe * v) / lam0
    t_m = tri(ones - e_probe * v) / lam0
    q_vec = (t_p + t_m - 2.0 * ones) / (2.0 * e_probe ** 2)
    q_tan = P @ q_vec
    # Weighted inner product <a, b>_W = sum(norm2 * a * b) / total_norm2
    def wip(a, b):
        return float(np.sum(norm2 * a * b) / total_norm2)
    alpha2 = wip(q_tan, v) / wip(v, v)
    log(f"  2nd-order self-coupling α_2 = <P_tan q, v>_W / <v,v>_W = {alpha2:+.6f}")
    log(f"    (α_2 > 0 accelerates +v and slows -v; α_2 < 0 accelerates -v and slows +v)")

    # Run nonlinear evolution for both +ε and -ε with ε = 1e-4
    eps0 = 1e-4
    for sign, slabel in [(+1.0, "+v (factor 1 UP)"), (-1.0, "-v (factor 1 DOWN)")]:
        w = ones + sign * eps0 * v
        w = w / fnorm(w)
        tau_half = None  # step where cosine with E_8 crystal drops below 0.9
        tau_done = None
        w_prev = w.copy()
        for step in range(1, 2001):
            tw = tri(w)
            nrm = fnorm(tw)
            if nrm < 1e-300:
                log(f"  [{slabel}] Collapsed to ZERO at step {step}")
                break
            # Preserve overall sign for readability (since Tri(f) = -15 f flips sign)
            w_new = tw / nrm
            if wip(w_new, w) < 0:
                w_new = -w_new
            cos_e8 = abs(wip(w_new, ones / fnorm(ones)))
            if tau_half is None and cos_e8 < 0.90:
                tau_half = step
            diff = fnorm(w_new - w)
            w = w_new
            if diff < 1e-13 and tau_done is None:
                tau_done = step
                break
        # Energy fractions per block
        e_frac = (norm2 * (w ** 2)) / float(np.sum(norm2 * (w ** 2)))
        # Effective eigenvalue at final fixed point
        tw_fin = tri(w)
        lam_fin = float(np.sum(norm2 * tw_fin * w) / np.sum(norm2 * (w ** 2)))
        fp_err = float(fnorm(tw_fin - lam_fin * w) / (abs(lam_fin) * fnorm(w) + 1e-30))
        # Identify surviving blocks (> 1e-4 energy)
        surv = [(btypes[i], round(float(e_frac[i]), 6)) for i in range(nb) if e_frac[i] > 1e-4]
        log(f"  [{slabel}]")
        log(f"    τ(cos<0.90) = {tau_half}, τ_converged = {tau_done}")
        log(f"    final surviving blocks (energy frac): {surv}")
        log(f"    final |λ_fin|/||U||^2 = {abs(lam_fin):.6f} (cf. E_8: {abs(lam0/total_norm2):.6f}), fp_err={fp_err:.2e}")
        # Also check ratio of final eigenvalue to pure subalgebra eigenvalue!
        # Since ||U||_F = 1, for a pure simple Lie algebra H with dim d_H and dual Coxeter h_H:
        #   ||f_H||_F^2 = d_H * h_H, and Tri(f_H) = -(h_H/2) f_H
        #   So normalized |λ_H| = (h_H / 2) / (d_H * h_H) = 1 / (2 * d_H) !!
        # Wait: let's print 1 / (2 * |λ_fin|) = effective dimension d_eff!
        d_eff = 1.0 / (2.0 * abs(lam_fin)) if abs(lam_fin) > 1e-12 else float("inf")
        log(f"    effective dimension d_eff = 1/(2|λ_fin|) = {d_eff:.4f}")


def main():
    t0 = time.time()
    lines = []

    def log(msg=""):
        print(msg)
        lines.append(msg)

    log("========================================================================")
    log("Part XII Experiment 1: E_8 Nonlinear Evolution & Competition")
    log("  Comparing +v and -v along the universal 3875 (μ=7/5) unstable mode")
    log("========================================================================")

    simple, _A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F_e8 = np.zeros((248, 248, 248))
    for (a, b, c), v in clean.items():
        F_e8[a, b, c] = v

    cases = [
        ("E_7 x SU(2)", 0, 2, False),
        ("E_6 x SU(3)", 1, 3, False),
        ("SU(5) x SU(5)", 3, 5, True),
    ]
    for name, node, p, split_coset in cases:
        run_subgroup_nonlinear(name, F_e8, R, coords, pos_idx, node, p, split_coset, log)

    log(f"\nElapsed: {time.time() - t0:.2f}s")
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved: {OUT_PATH}")


if __name__ == "__main__":
    main()
