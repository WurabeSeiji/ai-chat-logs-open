#!/usr/bin/env python3
"""
Deferred Additional Experiment A4: Rapid Report H §4.2 Odd-Shell O_8^{otimes K}
G_kappa^(2) Plateau Lifetime (K = 3, 5, 7, 9, n = 3,000) in 256-bit & 512-bit mpmath.

Uses exact S_K permutation symmetry reduction of the 4^K tensor (exact dimension C(K+3, 3):
20 for K=3, 56 for K=5, 120 for K=7, 220 for K=9). First cross-checks K=3 against the full
64-entry tensor to 256/512-bit precision, then runs all (K, kappa) pairs for 3,000 steps
with unlimited exponent (eliminating float64 4.9e-324 subnormal underflow).
"""

from __future__ import annotations
import json
import math
import os
import time
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "deferred_A4_rapidH_odd_shells")


def build_M_mp():
    return [
        [mpmath.mpf(3) / 24, mpmath.mpf(3) / 24, mpmath.mpf(3) / 24, mpmath.mpf(3) / 24],
        [mpmath.mpf(-3) / 24, mpmath.mpf(1) / 24, mpmath.mpf(3) / 24, mpmath.mpf(3) / 24],
        [mpmath.mpf(-3) / 24, mpmath.mpf(3) / 24, mpmath.mpf(-3) / 24, mpmath.mpf(3) / 24],
        [mpmath.mpf(-3) / 24, mpmath.mpf(3) / 24, mpmath.mpf(3) / 24, mpmath.mpf(1) / 24],
    ]


def build_sym_basis(K: int):
    """
    Enumerate all 4-tuples c = (c0, c1, c2, c3) with sum(c) = K.
    mult[idx] = K! / (c0! c1! c2! c3!).
    """
    tuples = []
    for c0 in range(K + 1):
        for c1 in range(K + 1 - c0):
            for c2 in range(K + 1 - c0 - c1):
                c3 = K - c0 - c1 - c2
                tuples.append((c0, c1, c2, c3))
    fact = [math.factorial(i) for i in range(K + 1)]
    mult = [fact[K] // (fact[c[0]] * fact[c[1]] * fact[c[2]] * fact[c[3]]) for c in tuples]
    idx_map = {t: i for i, t in enumerate(tuples)}
    return tuples, mult, idx_map


def build_sym_operator_MT_pow_K(K: int, tuples, M):
    """
    For an S_K-symmetric tensor y with value y_c on every index of type c = (c0,c1,c2,c3),
    compute the exact matrix A_{a, b} such that:
      ((M^T)^{otimes K} y)_a = sum_b A_{a, b} y_b.
    Specifically, fix one target index with counts a = (a0, a1, a2, a3).
    For each position of type p in {0,1,2,3} (there are a_p such positions), the source index
    chooses q in {0,1,2,3} with weight MT[p][q] = M[q][p].
    So the polynomial generating function for target a is:
      prod_{p=0}^3 ( sum_{q=0}^3 M[q][p] z_q )^{a_p} = sum_b A_{a, b} z_0^{b0} z_1^{b1} z_2^{b2} z_3^{b3}.
    """
    # Precompute powers of linear forms L_p(z) = sum_q M[q][p] z_q as dicts {tuple: mpf}
    # For each p, L_p^m for m = 0..K
    def mul_poly(P, Q):
        R = {}
        for k1, v1 in P.items():
            if v1 == 0:
                continue
            for k2, v2 in Q.items():
                if v2 == 0:
                    continue
                k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3])
                R[k] = R.get(k, mpmath.mpf(0)) + v1 * v2
        return R

    unit_z = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    L_pows = []
    for p in range(4):
        Lp = {unit_z[q]: M[q][p] for q in range(4)}
        pows = [{(0, 0, 0, 0): mpmath.mpf(1)}]
        for _ in range(K):
            pows.append(mul_poly(pows[-1], Lp))
        L_pows.append(pows)

    idx_map = {t: i for i, t in enumerate(tuples)}
    D = len(tuples)
    A = [[mpmath.mpf(0)] * D for _ in range(D)]
    for ia, a in enumerate(tuples):
        poly = mul_poly(mul_poly(L_pows[0][a[0]], L_pows[1][a[1]]),
                        mul_poly(L_pows[2][a[2]], L_pows[3][a[3]]))
        for b, val in poly.items():
            A[ia][idx_map[b]] = val
    return A


def init_sym_vec(K: int, tuples, mult):
    u4 = [mpmath.mpf(1) / mpmath.sqrt(8), mpmath.sqrt(3) / mpmath.sqrt(8),
          mpmath.mpf(1) / mpmath.sqrt(8), mpmath.sqrt(3) / mpmath.sqrt(8)]
    eps = mpmath.mpf("1e-3")
    x = []
    for c in tuples:
        v = (u4[0] ** c[0]) * (u4[1] ** c[1]) * (u4[2] ** c[2]) * (u4[3] ** c[3])
        if c == (0, 0, K, 0) or c == (0, 0, 0, K):
            v += eps
        x.append(v)
    nrm = mpmath.sqrt(sum(mult[i] * x[i] * x[i] for i in range(len(x))))
    return [v / nrm for v in x]


def F_sym(x, A, mult):
    D = len(x)
    x2 = [v * v for v in x]
    z = [mpmath.mpf(0)] * D
    for i in range(D):
        row = A[i]
        s = mpmath.mpf(0)
        for j in range(D):
            s += row[j] * x2[j]
        z[i] = x[i] * s
    nrm = mpmath.sqrt(sum(mult[i] * z[i] * z[i] for i in range(D)))
    inv = mpmath.mpf(1) / nrm
    return [v * inv for v in z]


def verify_K3_full_vs_sym(prec: int = 256) -> str:
    """Cross-check S_3 symmetric reduction against full 4^3 = 64 tensor."""
    with mpmath.workprec(prec):
        M = build_M_mp()
        tuples, mult, idx_map = build_sym_basis(3)
        A = build_sym_operator_MT_pow_K(3, tuples, M)
        xs = init_sym_vec(3, tuples, mult)
        xs1 = F_sym(xs, A, mult)

        # Full 64-entry
        xf = [[[mpmath.mpf(0)] * 4 for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    c = [0, 0, 0, 0]
                    c[i] += 1; c[j] += 1; c[k] += 1
                    xf[i][j][k] = xs[idx_map[tuple(c)]]
        y = [[[xf[i][j][k] * xf[i][j][k] for k in range(4)] for j in range(4)] for i in range(4)]
        # Apply M^T on axis 0, 1, 2
        y1 = [[[sum(M[q][i] * y[q][j][k] for q in range(4)) for k in range(4)] for j in range(4)] for i in range(4)]
        y2 = [[[sum(M[q][j] * y1[i][q][k] for q in range(4)) for k in range(4)] for j in range(4)] for i in range(4)]
        y3 = [[[sum(M[q][k] * y2[i][j][q] for q in range(4)) for k in range(4)] for j in range(4)] for i in range(4)]
        z = [[[xf[i][j][k] * y3[i][j][k] for k in range(4)] for j in range(4)] for i in range(4)]
        nrm = mpmath.sqrt(sum(z[i][j][k] ** 2 for i in range(4) for j in range(4) for k in range(4)))
        max_err = mpmath.mpf(0)
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    c = [0, 0, 0, 0]
                    c[i] += 1; c[j] += 1; c[k] += 1
                    err = abs(z[i][j][k] / nrm - xs1[idx_map[tuple(c)]])
                    if err > max_err:
                        max_err = err
        return mpmath.nstr(max_err, 6)


def run_G2_sym(K: int, kap_s: str, nmax: int, prec: int):
    with mpmath.workprec(prec):
        M = build_M_mp()
        tuples, mult, idx_map = build_sym_basis(K)
        A = build_sym_operator_MT_pow_K(K, tuples, M)
        x = init_sym_vec(K, tuples, mult)
        kap = mpmath.mpf(kap_s)
        one_m_kap = mpmath.mpf(1) - kap
        iR = idx_map[(0, 0, K, 0)]
        iQ = idx_map[(0, 0, 0, K)]
        D = len(x)
        sqrt2 = mpmath.sqrt(2)

        ratios = []
        cR_list = []
        cQ_list = []
        min_log10_list = []
        for n in range(nmax + 1):
            cR = abs(x[iR])
            cQ = abs(x[iQ])
            ratio = cQ / cR if cR > 0 else mpmath.inf
            nz_min = min(abs(v) for v in x if v != 0)
            ratios.append(ratio)
            cR_list.append(cR)
            cQ_list.append(cQ)
            min_log10_list.append(float(mpmath.log10(nz_min)) if nz_min > 0 else -999999.0)
            if n == nmax:
                break
            f2 = F_sym(F_sym(x, A, mult), A, mult)
            xn = [one_m_kap * x[i] + kap * f2[i] for i in range(D)]
            nrm = mpmath.sqrt(sum(mult[i] * xn[i] * xn[i] for i in range(D)))
            inv = mpmath.mpf(1) / nrm
            x = [v * inv for v in xn]

        # Detect plateau |ratio - sqrt(2)| < 0.05
        on = [i for i, r in enumerate(ratios) if abs(r - sqrt2) < mpmath.mpf("0.05")]
        if on:
            s0 = on[0]
            e0 = s0
            while e0 + 1 < len(ratios) and abs(ratios[e0 + 1] - sqrt2) < mpmath.mpf("0.05"):
                e0 += 1
            mid = (s0 + e0) // 2
            mid_ratio = mpmath.nstr(ratios[mid], 16)
        else:
            s0, e0, mid, mid_ratio = -1, -1, -1, "N/A"

        # Theoretical formula sqrt(2 * 3^K / (3^K - 1))
        theo = mpmath.sqrt(mpmath.mpf(2) * (3 ** K) / (3 ** K - 1))
        return {
            "plateau_start": s0,
            "plateau_end": e0,
            "plateau_len": (e0 - s0) if s0 >= 0 else 0,
            "mid_n": mid,
            "mid_ratio": mid_ratio,
            "theo_ratio": mpmath.nstr(theo, 16),
            "ratio_n150": mpmath.nstr(ratios[150], 10),
            "ratio_n300": mpmath.nstr(ratios[300], 10),
            "ratio_n1000": mpmath.nstr(ratios[1000], 10),
            "ratio_n3000": mpmath.nstr(ratios[nmax], 10),
            "cR_n3000": mpmath.nstr(cR_list[nmax], 10),
            "cQ_n3000": mpmath.nstr(cQ_list[nmax], 10),
            "min_log10_n3000": round(min_log10_list[nmax], 2),
        }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    err256 = verify_K3_full_vs_sym(256)
    err512 = verify_K3_full_vs_sym(512)
    print(f"[A4] K=3 full-vs-sym cross-check: err256={err256}, err512={err512}", flush=True)

    results = []
    # Run K=3, 5 (all 3 kappas, 256 & 512 bit, n=3000),
    # K=7 (kappa=0.6408 at 256 & 512 bit; 0.4832, 0.7000 at 256 bit, n=3000),
    # K=9 (kappa=0.6408 at 256 bit, n=1000 — well past float64 underflow at n~300).
    plan = [
        (3, "0.4832", 3000, (256, 512)),
        (3, "0.6408", 3000, (256, 512)),
        (3, "0.7000", 3000, (256, 512)),
        (5, "0.4832", 3000, (256, 512)),
        (5, "0.6408", 3000, (256, 512)),
        (5, "0.7000", 3000, (256, 512)),
        (7, "0.4832", 3000, (256,)),
        (7, "0.6408", 3000, (256, 512)),
        (7, "0.7000", 3000, (256,)),
        (9, "0.6408", 1000, (256,)),
    ]
    for K, kap_s, nmax, precs in plan:
        rec = {"K": K, "kappa": kap_s, "nmax": nmax, "runs": {}}
        for prec in precs:
            ts = time.time()
            r = run_G2_sym(K, kap_s, nmax, prec)
            r["elapsed_sec"] = round(time.time() - ts, 2)
            rec["runs"][str(prec)] = r
            print(
                f"[A4] K={K} k={kap_s} n={nmax} p={prec} ({r['elapsed_sec']}s) | "
                f"plat=[{r['plateau_start']}..{r['plateau_end']}] (len={r['plateau_len']}) "
                f"mid={r['mid_ratio']} | end: r={r['ratio_n3000']} min_log10={r['min_log10_n3000']}",
                flush=True,
            )
        results.append(rec)

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "K3_sym_check_err256": err256,
        "K3_sym_check_err512": err512,
        "cases": results,
    }
    with open(os.path.join(OUT_BASE, "summary_A4_rapidH_odd_shells.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"Done A4 in {summary['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
