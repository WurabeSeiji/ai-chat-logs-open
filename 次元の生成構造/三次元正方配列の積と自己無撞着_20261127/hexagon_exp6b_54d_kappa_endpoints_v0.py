#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon paper, Experiment 6b: where does the kappa-coupled flow go from near the 54-dim anti-Jacobi
flat crystal U* = SU(5) + 3(5+5bar)?  (inside Lambda^3, no random numbers)

Map (Rapid Report D, convention A): G_kappa(U) = A( Norm((1 - kappa) U + kappa F(U)) ), F = Tri/|Tri|,
A = projection to Lambda^3 (exactly invariant; removes rounding outside Lambda^3).
Initial data (all deterministic):
  copy1(+-1e-3): the entries of U* in the first copy block (su(5) x copy1 x copy1 and permutations)
                 multiplied by 1 +- 1e-3 (copies 2 and 3 stay exactly equal), renormalised.
  gen(delta):    U* + delta * A(W)/|A(W)|, W_n = sin(0.7 n + 0.3) (n = flat index), renormalised;
                 delta = 1e-6, 1e-3, 1e-1.
Recorded per run (K steps):
  dwell:   first step n with min(|U_n - U*|, |U_n + U*|) > 0.1 (None if never)
  end:     lambda = <Tri U, U>, fixed-point residual |G_kappa(U) - U|, rank of the Gram matrix
           G_ab = sum_cd U_acd U_bcd (eigenvalues > 1e-10 max), the fraction of |U|^2 in the su(5) block
           and in each copy block.
  For each distinct endpoint (by lambda to 6 digits, first kappa where it appears): extreme
  Lambda^3 tangent multipliers mu of pure Tri at the endpoint (ARPACK), hence the kappa-stability
  range mu_max < 1 and kappa < 2/(1 - mu_min).
Known reference values (normalised): U*: lambda = 1/162; phi (G2 3-form, rank 7): lambda = 1/14;
su(2) crystal: lambda = -1/6.
"""
import sys
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

import hexagon_exp6_54d_kappa_v0 as m

OUT = "results/hexagon_exp6b_54d_kappa_endpoints_v0.txt"
_lines = []
K = 4000


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


U0 = m.build_54()
H = np.zeros(54, bool)
H[:24] = True
CP = [np.zeros(54, bool) for _ in range(3)]
for c in range(3):
    CP[c][24 + 10 * c:34 + 10 * c] = True


def mask(a, b, c):
    return a[:, None, None] & b[None, :, None] & c[None, None, :]


HHH = mask(H, H, H)
SAME = [mask(H, c, c) | mask(c, H, c) | mask(c, c, H) for c in CP]


def gram_rank(U):
    w = np.linalg.eigvalsh(np.einsum("acd,bcd->ab", U, U))
    return int(np.sum(w > 1e-10 * w.max()))


def Gk(U, k):
    P = m.tri(U)
    W = (1 - k) * U + k * P / np.linalg.norm(P)
    W = m.antisym(W)
    return W / np.linalg.norm(W)


def mu_extremes(U):
    lam = float(np.vdot(m.tri(U), U))
    n = U.size

    def L(v):
        V = m.antisym(v.reshape(U.shape))
        V = V - np.vdot(V, U) * U
        W = m.antisym(m.dtri(U, V)) / lam
        W = W - np.vdot(W, U) * U
        return W.ravel()
    op = LinearOperator((n, n), matvec=L, dtype=float)
    v0 = m.antisym(np.sin(np.arange(n, dtype=float) * 0.7 + 0.3).reshape(U.shape)).ravel()
    a = eigsh(op, k=4, which="LA", v0=v0, tol=1e-9, return_eigenvectors=False)
    b = eigsh(op, k=4, which="SA", v0=v0, tol=1e-9, return_eigenvectors=False)
    return float(np.max(a)), float(np.min(b))


def starts():
    out = []
    for sg in (1, -1):
        U = U0.copy()
        U[SAME[0]] *= 1 + sg * 1e-3
        out.append((f"copy1({'+' if sg > 0 else '-'}1e-3)", U / np.linalg.norm(U)))
    W = m.antisym(np.sin(np.arange(U0.size, dtype=float) * 0.7 + 0.3).reshape(U0.shape))
    W = W - np.vdot(W, U0) * U0
    W /= np.linalg.norm(W)
    for d in (1e-6, 1e-3, 1e-1):
        U = U0 + d * W
        out.append((f"gen({d:g})", U / np.linalg.norm(U)))
    return out


def main():
    t0 = time.time()
    log("Experiment 6b: endpoints of the kappa-coupled flow from near the 54-dim crystal U* (no random numbers)")
    log(f"   U*: lambda = {float(np.vdot(m.tri(U0), U0)):.12f} (1/162 = {1/162:.12f}), Gram rank {gram_rank(U0)}; K = {K} steps")
    seen = {}
    for k in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.74, 0.76, 0.8, 0.9, 1.0):
        log("")
        log(f"kappa = {k}")
        for name, U in starts():
            dwell = None
            for n in range(1, K + 1):
                U = Gk(U, k)
                if dwell is None and min(np.linalg.norm(U - U0), np.linalg.norm(U + U0)) > 0.1:
                    dwell = n
            lam = float(np.vdot(m.tri(U), U))
            res = float(np.linalg.norm(Gk(U, k) - U))
            tot = float(np.sum(U * U))
            wh = float(np.sum(U[HHH] ** 2)) / tot
            wc = [round(float(np.sum(U[s] ** 2)) / tot, 4) for s in SAME]
            log(f"   {name:15s} dwell {str(dwell):>5s}  end lambda {lam:+.9f}  residual {res:.1e}  Gram rank {gram_rank(U):2d}"
                f"  su(5) block {wh:.4f}  copy blocks {wc}")
            key = round(lam, 6)
            if key not in seen and res < 1e-8:
                mx, mn = mu_extremes(U)
                rng = "none (mu_max > 1)" if mx > 1 + 1e-8 else f"0 < kappa < {2 / (1 - mn):.6f}"
                seen[key] = rng
                log(f"      new endpoint lambda {key:+.6f}: pure-Tri Lambda^3 multipliers mu_max {mx:.6f}, mu_min {mn:.6f};"
                    f" kappa-stable range: {rng}")
    log("")
    log(f"elapsed {time.time() - t0:.0f} s")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
