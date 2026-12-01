#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 E 用（補足）：
(a) φ の流れの通る直線 L（x1 = x2 = −x3、F² で不変）上の中心多様体の 3 次係数 c を 80 桁で求める。
    δ_{n+1} = δ_n − c δ_n³ + …（n は F² の回数）。c = 512/21 なら d ≈ (√42/32) τ^(−1/2)。
(b) O における D(F²) の固有空間（25/9, 1, 1/9）を G2 の既約表現に分ける（G2 カシミールの固有値で同定）。
    G2 の最高ウェイト (a,b)（7 = (1,0), 14 = (0,1)）のカシミールは (a² + 3b² + 3ab + 5a + 9b)/3（7 で 2 に規格化）。
(c) G2 を破る微小な揺らぎ η·P（P_ijk = sin(1+i+2j+3k)、解析的に固定）を φ の流れに足したときの行き先。
乱数なし。
"""
import itertools

import mpmath as mp
import numpy as np

from cmp_ops_common_v0 import cd_table, op_tri, proj_dist, linearize
from cmp_ops_g2_phi_spectrum_v0 import g2_phi
from cmp_ops_phi_to_octonion_flow_E_v0 import basis_v5, reduced_coeffs

OUT = "results/cmp_ops_phi_to_octonion_rapidE_extra_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(s)


def part_a():
    mp.mp.dps = 80
    B = basis_v5()
    Cn = reduced_coeffs(B)
    exact = {1.0: mp.mpf(1), 1 / np.sqrt(7): 1 / mp.sqrt(7), 1 / 7: mp.mpf(1) / 7, 1 / 14: mp.mpf(1) / 14}
    terms = []
    for idx in zip(*np.nonzero(np.abs(Cn) > 1e-12)):
        v = Cn[idx]
        ex = [e for kk, e in exact.items() if abs(abs(v) - kk) < 1e-12]
        assert len(ex) == 1
        terms.append((tuple(int(i) for i in idx), (1 if v > 0 else -1) * ex[0]))
    log("(a) V5 cubic map: all coefficients are exactly ±1, ±1/√7, ±1/7, 1/14 "
        f"({len(terms)} nonzero terms C[a,b,c→d])")

    def F(x):
        y = [mp.mpf(0)] * 5
        for (a, b, c, d), co in terms:
            y[d] += co * x[a] * x[b] * x[c]
        n = mp.sqrt(sum(t * t for t in y))
        return [t / n for t in y]

    def F2(x):
        return F(F(x))

    xO = [mp.mpf(1) / 8, mp.sqrt(7) / 8, mp.sqrt(7) / 8, -mp.sqrt(7) / 8, mp.sqrt(42) / 8]
    log(f"    x_O = (1/8, √7/8, √7/8, −√7/8, √42/8); |F²(x_O) − x_O| = "
        f"{mp.nstr(max(abs(a - b) for a, b in zip(F2(xO), xO)), 3)}")
    E = [mp.matrix([1, 0, 0, 0, 0]), mp.matrix([0, 1, 1, -1, 0]) / mp.sqrt(3), mp.matrix([0, 0, 0, 0, 1])]
    h = mp.mpf(10) ** -30
    J = mp.matrix(3, 3)
    for j in range(3):
        xp = [xO[i] + h * E[j][i] for i in range(5)]
        xm = [xO[i] - h * E[j][i] for i in range(5)]
        dd = [(a - b) / (2 * h) for a, b in zip(F2(xp), F2(xm))]
        for i in range(3):
            J[i, j] = sum(dd[k] * E[i][k] for k in range(5))
    ev, Vr = mp.eig(J)
    log("    D(F²) restricted to the line L: " + ", ".join(mp.nstr(e.real, 12) for e in ev))
    k = [i for i in range(3) if abs(ev[i] - 1) < 1e-10][0]
    vv = sum((E[j] * Vr[j, k] for j in range(3)), mp.matrix(5, 1))
    vv = vv / mp.norm(vv)
    evl, Vl = mp.eig(J.T)
    kl = [i for i in range(3) if abs(evl[i] - 1) < 1e-10][0]
    ll = sum((E[j] * Vl[j, kl] for j in range(3)), mp.matrix(5, 1))
    ll = ll / sum(ll[i] * vv[i] for i in range(5))
    log("    neutral direction on L (unit): (" + ", ".join(mp.nstr(t.real, 10) for t in vv) + ")")
    cs = []
    for sgn in (1, -1):
        for delta in (mp.mpf("1e-6"), mp.mpf("1e-8"), mp.mpf("1e-10")):
            x = [xO[i] + sgn * delta * vv[i] for i in range(5)]
            n = mp.sqrt(sum(t * t for t in x))
            x = [t / n for t in x]
            for _ in range(90):  # 1/9 の方向を 9^-90 まで消して中心多様体に乗せる
                x = F2(x)
            d0 = sum((x[i] - xO[i]) * ll[i] for i in range(5)).real
            x1 = F2(x)
            d1 = sum((x1[i] - xO[i]) * ll[i] for i in range(5)).real
            c = (d0 - d1) / d0 ** 3
            cs.append(c)
            log(f"    side {sgn:+d}, δ ≈ {mp.nstr(delta, 2)}: (δ_n - δ_n+1)/δ_n² = {mp.nstr((d0 - d1) / d0 ** 2, 3)} "
                f"(-> 0: no quadratic term), c = (δ_n - δ_n+1)/δ_n³ = {mp.nstr(c, 22)}")
    cav = (cs[2] + cs[5]) / 2
    log(f"    average of ± at δ=1e-10: c = {mp.nstr(cav, 22)};  512/21 = {mp.nstr(mp.mpf(512) / 21, 22)}; "
        f"diff = {mp.nstr(cav - mp.mpf(512) / 21, 3)}")
    # 偶数ステップは L 上、奇数ステップは別の直線 L' 上（F は L を L' に写す）
    xl = [xO[i] + mp.mpf("0.01") * vv[i] for i in range(5)]
    nn = mp.sqrt(sum(t * t for t in xl))
    xl = [t / nn for t in xl]
    y1 = F(xl)
    y2 = F(y1)
    log(f"    line check from a point on L: F(x) has (x1-x2, x1+x3) = ({mp.nstr(y1[1] - y1[2], 3)}, "
        f"{mp.nstr(y1[1] + y1[3], 3)}) [off L; on L' : x1 = -x2 = -x3 is "
        f"{mp.nstr(y1[1] + y1[2], 3)}, {mp.nstr(y1[1] + y1[3], 3)}]; F²(x) has (x1-x2, x1+x3) = "
        f"({mp.nstr(y2[1] - y2[2], 3)}, {mp.nstr(y2[1] + y2[3], 3)}) [on L]")
    log(f"    -> δ_n² ≈ 1/(2cn), τ = 2n: d ≈ (cτ)^(-1/2) = √(21/512) τ^(-1/2) = (√42/32) τ^(-1/2) = "
        f"{mp.nstr(mp.sqrt(42) / 32, 12)} τ^(-1/2)")


def g2_generators():
    phi = g2_phi()
    gens = []
    for a, b in itertools.combinations(range(7), 2):
        X = np.zeros((7, 7))
        X[a, b], X[b, a] = 1.0, -1.0
        gens.append(X)
    M = np.array([(np.einsum("ia,ajk->ijk", X, phi) + np.einsum("ja,iak->ijk", X, phi)
                   + np.einsum("ka,ija->ijk", X, phi)).ravel() for X in gens]).T
    _, s, Vt = np.linalg.svd(M)
    null = Vt[np.sum(s > 1e-9):]
    G = [np.einsum("n,nij->ij", v, np.array(gens)) for v in null]
    # 7 次元で -Σ X² = 2·1 になるよう規格化（トレース形式で正規直交化してから定数倍）
    Gm = np.array([g.ravel() for g in G])
    Q, _ = np.linalg.qr(Gm.T)
    G = [Q[:, i].reshape(7, 7) for i in range(Q.shape[1])]
    cas7 = -sum(g @ g for g in G)
    scale = np.sqrt(2.0 / cas7[0, 0])
    G8 = []
    for g in G:
        g8 = np.zeros((8, 8))
        g8[1:, 1:] = g * scale
        G8.append(g8)
    return G8


def casimir_on(Wbasis, G8):
    """列が正規直交な部分空間 W（512×m）上の G2 カシミール（W が G2 不変であることを仮定）。"""
    m = Wbasis.shape[1]
    Cm = np.zeros((m, m))
    for g in G8:
        R = np.zeros((512, m))
        for c in range(m):
            t = Wbasis[:, c].reshape(8, 8, 8)
            R[:, c] = (np.einsum("ia,ajk->ijk", g, t) + np.einsum("ja,iak->ijk", g, t)
                       + np.einsum("ka,ija->ijk", g, t)).ravel()
        Cm += R.T @ R  # -ρ(X)² = ρ(X)ᵀρ(X)（ρ(X) は反対称）
    return np.linalg.eigvalsh((Cm + Cm.T) / 2), None


REPS = {}
for a in range(5):
    for b in range(4):
        REPS[(a, b)] = (a * a + 3 * b * b + 3 * a * b + 5 * a + 9 * b) / 3
DIM = {(0, 0): 1, (1, 0): 7, (0, 1): 14, (2, 0): 27, (1, 1): 64, (3, 0): 77, (0, 2): 77,
       (4, 0): 182, (2, 1): 189}


def name_of(cval):
    hits = [k for k, v in REPS.items() if abs(v - cval) < 1e-6 and k in DIM]
    return "/".join(f"{DIM[k]}{'′' if k == (0, 2) else ''}" for k in hits) or "?"


def part_b():
    O = cd_table(8)
    On = O / 8

    def jac(T):
        P = op_tri(T)
        nP = np.linalg.norm(P)
        u = (P / nP).ravel()
        L = np.zeros((512, 512))
        for m in range(512):
            d = np.zeros(512)
            d[m] = 1.0
            L[:, m] = linearize(op_tri, T, d.reshape(8, 8, 8)).ravel()
        return (L - np.outer(u, u @ L)) / nP, P / nP

    J1, P1 = jac(On)
    J2, _ = jac(P1)
    J = J2 @ J1
    G8 = g2_generators()
    log("\n(b) G2-irrep content of the eigenspaces of D(F²) at O "
        "(Casimir normalized to 2 on 7; 1:0, 7:2, 14:4, 27:14/3, 64:7, 77′(3,0):8, 77(0,2):10, 189:32/3, 182:12)")
    for mu in (25 / 9, 1.0, 1 / 9):
        _, s, Vt = np.linalg.svd(J - mu * np.eye(512))
        W = Vt[s < 1e-8].T
        vals, _ = casimir_on(W, G8)
        groups = []
        for v in np.sort(vals):
            if groups and abs(groups[-1][0] - v) < 1e-6:
                groups[-1][1] += 1
            else:
                groups.append([v, 1])
        desc = []
        for v, mlt in groups:
            nm = name_of(v)
            dims = [DIM[k] for k, val in REPS.items() if abs(val - v) < 1e-6 and k in DIM]
            cnt = f"{mlt // dims[0]}×" if dims and mlt % dims[0] == 0 else ""
            desc.append(f"C={v:.4f}[{nm}] dim {mlt} ({cnt}{nm})")
        log(f"    μ = {mu:.6f} (dim {W.shape[1]}): " + "; ".join(desc))
    # 第 1 速報 [S1] の 1 マス欠陥実験との整合：元の非ゼロ 64 マスの部分空間
    supp = np.abs(O.ravel()) > 0
    log("    support check (the 64 nonzero cells of the octonion table, cf. single-cell defects of Rapid Report 1):")
    for mu in (25 / 9, 1.0, 1 / 9):
        _, s_, Vt_ = np.linalg.svd(J - mu * np.eye(512))
        W = Vt_[s_ < 1e-8].T
        log(f"      μ = {mu:.6f}: weight of the eigenspace on the 64 support cells = {np.sum(W[supp] ** 2) / W.shape[1]:.6f}")
    S = np.eye(512)[:, supp]
    ev_s = np.round(np.linalg.eigvals(S.T @ J @ S).real, 6)
    vals, cnts = np.unique(ev_s, return_counts=True)
    log(f"      support subspace invariant: max |outside part of D(F²)·(support)| = {np.abs((J @ S)[~supp]).max():.1e}; "
        f"multipliers inside: " + ", ".join(f"{v:g} ×{c}" for v, c in zip(vals, cnts)))


def part_c():
    O = cd_table(8)
    TO = op_tri(O)
    phi8 = np.zeros((8, 8, 8))
    phi8[1:, 1:, 1:] = g2_phi()
    unit = O - phi8
    i, j, k = np.indices((8, 8, 8))
    B = basis_v5()
    pert = {
        "sin(1+i+2j+3k)": np.sin(1 + i + 2 * j + 3 * k),
        "cos(1+ij+k)": np.cos(1 + i * j + k),
        "e_(1,2,4) only": (i == 1) * (j == 2) * (k == 4) * 1.0,
    }
    log("\n(c) φ-flow (ε = 0.1) plus a G2-breaking perturbation η·P "
        "(P projected out of V5, unit norm); 4000 steps")
    log("    endpoint check: rank of the three unfoldings (GL(8)×O(8)-invariant); "
        "rank-1 x⊗y⊗z with z·x ≠ 0 is the real-number table e000 up to the symmetry")
    xa, ya, za = np.cos(np.arange(8) + 1.0), np.sin(np.arange(8) + 2.0), np.cos(2 * np.arange(8) + 0.5)
    R1 = np.einsum("i,j,k->ijk", xa, ya, za)
    pred = (ya @ ya) * (za @ xa) ** 2 * R1
    log(f"    check Tri(x⊗y⊗z) = (y·y)(z·x)² x⊗y⊗z on analytic x,y,z: relative error "
        f"{np.linalg.norm(op_tri(R1) - pred) / np.linalg.norm(pred):.1e}")
    for pname, P in pert.items():
        Pq = P - np.einsum("a,aijk->ijk", np.einsum("aijk,ijk->a", B, P), B)
        Pq /= np.linalg.norm(Pq)
        for eta in (1e-14, 1e-10, 1e-6):
            T = phi8 / np.linalg.norm(phi8) + 0.1 * unit / np.linalg.norm(unit) + eta * Pq
            T /= np.linalg.norm(T)
            row = []
            for s in range(1, 4001):
                Pn = op_tri(T)
                T = Pn / np.linalg.norm(Pn)
                if s in (20, 40, 80, 4000):
                    d = min(proj_dist(T, O), proj_dist(T, TO))
                    x = np.einsum("aijk,ijk->a", B, T)
                    out = np.linalg.norm(T - np.einsum("a,aijk->ijk", x, B))
                    row.append(f"τ={s}: d={d:.1e}, out={out:.1e}")
            ranks = [int(np.linalg.matrix_rank(np.moveaxis(T, m, 0).reshape(8, 64), tol=1e-6)) for m in range(3)]
            log(f"  P = {pname:15s} η = {eta:g}: " + "; ".join(row)
                + f" | end: ranks {ranks}, dist(Tri T, T) = {proj_dist(op_tri(T), T):.0e}")
    log("  reference η = 0: stays in V5 and approaches O as (√42/32) τ^(-1/2) (see flow_E_v0)")


def part_d():
    """O の近くにとどまる時間（距離が 1e-2 を超えて離れる最初のステップ）の η 依存。"""
    O = cd_table(8)
    TO = op_tri(O)
    phi8 = np.zeros((8, 8, 8))
    phi8[1:, 1:, 1:] = g2_phi()
    unit = O - phi8
    i, j, k = np.indices((8, 8, 8))
    P = np.sin(1 + i + 2 * j + 3 * k)
    B = basis_v5()
    Pq = P - np.einsum("a,aijk->ijk", np.einsum("aijk,ijk->a", B, P), B)
    Pq /= np.linalg.norm(Pq)
    log("\n(d) dwell time near O: first step τ* after τ=12 with distance > 1e-2 (P = sin(1+i+2j+3k), ε = 0.1)")
    etas = [1e-6, 1e-8, 1e-10, 1e-12, 1e-14]
    taus = []
    for eta in etas:
        T = phi8 / np.linalg.norm(phi8) + 0.1 * unit / np.linalg.norm(unit) + eta * Pq
        T /= np.linalg.norm(T)
        for s in range(1, 400):
            Pn = op_tri(T)
            T = Pn / np.linalg.norm(Pn)
            if s > 12 and min(proj_dist(T, O), proj_dist(T, TO)) > 1e-2:
                break
        taus.append(s)
        log(f"    η = {eta:g}: τ* = {s}")
    slope = np.polyfit(np.log(1 / np.array(etas)), taus, 1)[0]
    log(f"    fit τ* = a·ln(1/η) + b: a = {slope:.4f};  1/ln(5/3) = {1 / np.log(5 / 3):.4f}")


def main():
    part_a()
    part_b()
    part_c()
    part_d()
    with open(OUT, "w") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    main()
