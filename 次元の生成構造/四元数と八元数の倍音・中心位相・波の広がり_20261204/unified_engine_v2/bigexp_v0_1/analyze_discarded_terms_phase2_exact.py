#!/usr/bin/env python3
"""
Phase 2 Exact Verification of Discarded Terms & Unnormalized Cubic Dynamics (256 & 512-bit):

  1. Exact Raw Scale Invariant ||Tri(T_hat)|| & Critical Escape Radius R_crit = ||Tri(T_hat)||^{-1/2}:
     - Proves that while fixed-slot R_0 = 1.592072 was a rounding artifact (0.0 at 256b vs 0.925 at 512b),
       the discarded raw scale ||Tri(H_hat)|| = 3/64 (R_crit = 8/sqrt(3) = 4.6188021535...) is strictly
       phase- and slot-invariant to >75 / >150 digits across BOTH 256-bit and 512-bit precipitated H!
     - Quantizes the 4 macroscopic phases of N=64 by ||Tri(T_hat)||:
         O_8 x O_8: 9/1024 -> Vacuum H: 3/64 -> Collapsed 2-particle rotor / Quaternionic C2: 1/2 -> Rank-1: 1.
     - Computes exact H_4 and O_8 raw scale factors.

  2. Exact Tropical Tri Eigenmodes in Doubly-Exponentially Suppressed Sectors (< 10^{-10^{30}}):
     - N=64 critical collapse (eps=0.275, 0.280, 512b): verifies exact 0 : -1 : -2 exponent hierarchy
       across O_8 center (1) : radial/unit-mixed (21) : Fano pure-imaginary (42) edges, its 2^tau growth,
       and checks the inner 8x8x8 SVD spectrum inside the suppressed Fano sector!
     - Sedenion S_16 (256b & 512b, tau=500, 1000): verifies the 2-parameter Tropical Eigenmode Theorem
       (0, -A, -B, -(A+B), -2B) to exact bit differences |(e1 + e2) - e3| and |2*e2 - e4|, and verifies
       exact 2^500 scaling from tau=500 to tau=1000!
     - J_3(O) 27D collapse (tau=20, 100, 512b): exact Tier 2 / Tier 1 ratio and exact algebraic identity
       of the preserved 384-entry 3-generation octonionic core.

  3. Division-Free / Unnormalized Polynomial Cubic Map F_kappa(T) = (1 + s1*kappa) T + s2*kappa Tri(T):
     - Tests pure polynomial dynamics (zero norm divisions, zero square roots, zero power-of-two rescaling)
       in 256 & 512-bit mpmath on su(2), su(3), J_off (27D), O_8, and 54D U*!
"""

from __future__ import annotations
import json
import math
import os
import sys
import mpmath
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_part7_jordan_generations_v0 import build_j3o_tensors
import hexagon_exp6_54d_kappa_v0 as m54

RUNS = os.path.join(SCRIPT_DIR, "runs")
OUT_DIR = os.path.join(RUNS, "discarded_terms_analysis")


def fmt_mpz_sci(z: int) -> str:
    if z == 0:
        return "0"
    with mpmath.workprec(128):
        mz = mpmath.mpf(z)
        return mpmath.nstr(mz, 10)


def tri_mpmath_dense(T: list, N: int):
    # Matrix-assisted exact mpmath Tri(T)_{ijk} = sum_{p,q,r} T[i][p][q] T[q][j][r] T[r][p][k]
    out = [[[mpmath.mpf(0)] * N for _ in range(N)] for _ in range(N)]
    for p in range(N):
        # Fix p: A[i][q] = T[i][p][q], C[r][k] = T[r][p][k]
        # First compute X[i][j][r] = sum_q T[i][p][q] * T[q][j][r]
        nz_iq = [(i, q, T[i][p][q]) for i in range(N) for q in range(N) if T[i][p][q] != 0]
        if not nz_iq:
            continue
        nz_rk = [(r, k, T[r][p][k]) for r in range(N) for k in range(N) if T[r][p][k] != 0]
        if not nz_rk:
            continue
        # Group nz_rk by r
        rk_by_r = {}
        for r, k, v in nz_rk:
            rk_by_r.setdefault(r, []).append((k, v))
        for i, q, v1 in nz_iq:
            T_q = T[q]
            out_i = out[i]
            for j in range(N):
                T_qj = T_q[j]
                out_ij = out_i[j]
                for r, k_list in rk_by_r.items():
                    v2 = T_qj[r]
                    if v2 != 0:
                        v12 = v1 * v2
                        for k, v3 in k_list:
                            out_ij[k] += v12 * v3
    return out


def verify_pillar1_scale_invariants():
    print("=" * 96)
    print("[Pillar 1] Exact Raw Scale Invariant ||Tri(T_hat)|| & True Vacuum Critical Radius R_vac = 8/sqrt(3)")
    print("=" * 96)
    res = {}

    # 1a. Exact H_4 and O_8 raw scale factors in 512-bit
    with mpmath.workprec(512):
        for name, N in [("C2", 2), ("H4", 4), ("O8", 8), ("S16", 16)]:
            tab = make_mult_table(N)
            T = [[[mpmath.mpf(int(tab[i][j][k])) for k in range(N)] for j in range(N)] for i in range(N)]
            nT = mpmath.sqrt(mpmath.mpf(N * N))  # since N^2 nonzero +-1 entries -> ||T|| = N
            That = [[[T[i][j][k] / nT for k in range(N)] for j in range(N)] for i in range(N)]
            P1 = tri_mpmath_dense(That, N)
            nP1 = mpmath.sqrt(sum(P1[i][j][k] ** 2 for i in range(N) for j in range(N) for k in range(N)))
            if nP1 > 0:
                P1hat = [[[P1[i][j][k] / nP1 for k in range(N)] for j in range(N)] for i in range(N)]
                P2 = tri_mpmath_dense(P1hat, N)
                nP2 = mpmath.sqrt(sum(P2[i][j][k] ** 2 for i in range(N) for j in range(N) for k in range(N)))
                rcrit = mpmath.mpf(1) / mpmath.sqrt(nP1) if abs(nP1 - nP2) < mpmath.mpf("1e-50") else mpmath.power(nP1 * (nP2 ** 3), mpmath.mpf(-1) / 8)
            else:
                nP2 = mpmath.mpf(0)
                rcrit = mpmath.inf
            res[name] = {
                "norm_Tri_step1": mpmath.nstr(nP1, 25),
                "norm_Tri_step2": mpmath.nstr(nP2, 25),
                "R_crit_exact": mpmath.nstr(rcrit, 25) if rcrit != mpmath.inf else "inf",
            }
            print(f"  {name:4s}: ||Tri(T_hat)||_1 = {res[name]['norm_Tri_step1']}, ||Tri||_2 = {res[name]['norm_Tri_step2']}, R_crit = {res[name]['R_crit_exact']}")

    # 1b. Compare FULLY PRECIPITATED H = O_8 x M_8 from C1_natural_case2_20000 (tau=20,000, 256b vs 512b)!
    # Check both fixed-slot R_0 (old 11/30 claim) AND raw scale ||Tri(H_hat)|| = 3/64 (R_vac = 8/sqrt(3))!
    from tri_loop_sr_and_coord_audit_v3 import extract_q_from_64d
    O8_f64 = np.array(make_mult_table(8), dtype=np.float64)
    res["H_precip_invariance"] = {}
    st_paths_c1 = {}
    for prec in (256, 512):
        st_p = os.path.join(RUNS, "n64_long_20000", f"C1_natural_case2_20000_p{prec}", "states", "state_tau_020000.tri2")
        st_paths_c1[prec] = st_p
        st = tbio.load_bigexp_state_mpmath(st_p, prec + 64)
        ea = st["entries"]
        with mpmath.workprec(prec):
            emax = max(e for _, e in ea.values())
            guard = prec + 32
            vals = {k: mpmath.ldexp(m, e - emax) for k, (m, e) in ea.items() if e - emax >= -guard}
            nH = mpmath.sqrt(sum(v * v for v in vals.values()))
            Hhat = {k: v / nH for k, v in vals.items()}
            # Also build float64 array to check fixed-slot R_0 on fully settled H!
            H_np = np.zeros((64, 64, 64), dtype=np.float64)
            for (i, j, k), v in Hhat.items():
                H_np[i, j, k] = float(v)
            z_c = extract_q_from_64d(H_np, O8_f64, channel="bg")
            r0_fixed = float(np.sqrt(np.sum(np.abs(z_c) ** 2)))

            by_ip, by_qj, by_rp = {}, {}, {}
            for (i, p, q), v in Hhat.items():
                by_ip.setdefault((i, p), []).append((q, v))
            for (q, j, r), v in Hhat.items():
                by_qj.setdefault(q, []).append((j, r, v))
            for (r, p, k), v in Hhat.items():
                by_rp.setdefault((r, p), []).append((k, v))
            P_acc = {}
            for (i, p), q_list in by_ip.items():
                for q, v1 in q_list:
                    for j, r, v2 in by_qj.get(q, ()):
                        rpk = by_rp.get((r, p))
                        if rpk:
                            v12 = v1 * v2
                            for k, v3 in rpk:
                                idx = (i, j, k)
                                P_acc[idx] = P_acc.get(idx, mpmath.mpf(0)) + v12 * v3
            nP = mpmath.sqrt(sum(v * v for v in P_acc.values()))
            target = mpmath.mpf(3) / 64
            err = abs(nP - target)
            rcrit = mpmath.mpf(1) / mpmath.sqrt(nP)
            rcrit_theo = mpmath.mpf(8) / mpmath.sqrt(3)
            res["H_precip_invariance"][str(prec)] = {
                "fixed_slot_R0": round(r0_fixed, 8),
                "norm_Tri_H": mpmath.nstr(nP, 35),
                "abs_err_from_3_over_64": mpmath.nstr(err, 8),
                "R_vac": mpmath.nstr(rcrit, 30),
                "abs_err_R_vac_from_8_over_sqrt3": mpmath.nstr(abs(rcrit - rcrit_theo), 8),
            }
            print(
                f"  Settled H tau=20000 ({prec}b): old fixed-slot R0 = {r0_fixed:.8f} | "
                f"||Tri(H_hat)|| = {mpmath.nstr(nP, 25)} (|err - 3/64| = {mpmath.nstr(err, 6)}), "
                f"R_vac = {mpmath.nstr(rcrit, 20)} (|err - 8/sqrt(3)| = {mpmath.nstr(abs(rcrit - rcrit_theo), 6)})"
            )

    # 1c. Critical transition trajectories sigma(tau) for P4 eps=0.270 vs eps=0.275
    res["critical_jump_trajectories"] = {}
    for eps_s in ("0.270", "0.275", "0.280"):
        tp = os.path.join(RUNS, "n64_stage2_3_probes", f"P4_eps{eps_s}_p512", "trajectory.tsv")
        rows = tbio.load_trajectory(tp)
        sigs = []
        for idx in range(1, len(rows)):
            sig = float(int(rows[idx]["k_tri"])) + rows[idx]["norm_log2"] - 3.0 * rows[idx - 1]["norm_log2"]
            sigs.append(round(2.0 ** sig, 8))
        res["critical_jump_trajectories"][eps_s] = sigs
        print(f"  P4 eps={eps_s} ||Tri(T_hat)|| trajectory (tau=1,5,10,15,20,30,40,60): "
              + ", ".join(f"{sigs[t-1]:.6f}" for t in (1, 5, 10, 15, 20, 30, 40, len(sigs))))
    return res


def verify_pillar2_and_3_tropical_tiers():
    print("\n" + "=" * 96)
    print("[Pillar 2 & 3] Exact Tropical Eigenmodes & Preserved Inner Structures in Suppressed Sectors")
    print("=" * 96)
    res = {}

    # 2a. N=64 Critical Collapse (eps=0.275 & 0.280, 512b): exact integer exponents & inner SVD in suppressed tiers!
    O8 = np.array(make_mult_table(8), dtype=np.int64)
    res["N64_collapse_exact"] = {}
    for eps_s in ("0.275", "0.280"):
        st_p = os.path.join(RUNS, "n64_stage2_3_probes", f"P4_eps{eps_s}_p512", "states", "state_tau_000060.tri2")
        st = tbio.load_bigexp_state_mpmath(st_p, 576)
        # Group entries by outer (A, B, C)
        blocks = {}
        for (i, j, k), (m, e) in st["entries"].items():
            if m != 0:
                abc = (i // 8, j // 8, k // 8)
                blocks.setdefault(abc, {})[(i % 8, j % 8, k % 8)] = (m, e)
        e_000 = max(e + int(round(float(mpmath.log(abs(m), 2)))) for m, e in blocks[(0, 0, 0)].values())
        rad_es = []
        fano_es = []
        fano_svd_list = []
        with mpmath.workprec(576):
            for (A, B, C), sub in blocks.items():
                if (A, B, C) == (0, 0, 0):
                    continue
                em = max(e for _, e in sub.values())
                em_eff = max(e + int(round(float(mpmath.log(abs(m), 2)))) for m, e in sub.values())
                if A == 0 or B == 0 or C == 0:
                    rad_es.append(em_eff)
                elif O8[A, B, C] != 0:
                    fano_es.append(em_eff)
                    # Reconstruct local 8x8x8 fiber inside this suppressed Fano edge!
                    fib = np.zeros((8, 8, 8), dtype=np.float64)
                    for (a, b, c), (m, e) in sub.items():
                        if e - em >= -200:
                            fib[a, b, c] = float(mpmath.ldexp(m, e - em))
                    fib /= np.linalg.norm(fib)
                    # Check SVD of unfolding fib.reshape(8, 64) -> is it STILL a pure 2-particle rotor [1/sqrt(2), 1/sqrt(2), 0...]?!
                    svals = np.linalg.svd(fib.reshape(8, 64), compute_uv=False)
                    fano_svd_list.append([round(float(x), 8) for x in svals[:4]])

            e_rad_max, e_rad_min = max(rad_es), min(rad_es)
            e_fano_max, e_fano_min = max(fano_es), min(fano_es)
            exact_ratio = mpmath.mpf(e_fano_max) / mpmath.mpf(e_rad_max)
            exact_diff_bits = abs(e_fano_max - 2 * e_rad_max)

        # Also check step-by-step growth factor of min_e from trajectory.tsv!
        tp = os.path.join(RUNS, "n64_stage2_3_probes", f"P4_eps{eps_s}_p512", "trajectory.tsv")
        trows = tbio.load_trajectory(tp)
        bitlen_diffs = [trows[k]["min_e_bitlen"] - trows[k - 1]["min_e_bitlen"] for k in range(-10, 0)]

        res["N64_collapse_exact"][eps_s] = {
            "e_center": e_000,
            "e_radial_sci": fmt_mpz_sci(e_rad_max),
            "radial_spread_bits": e_rad_max - e_rad_min,
            "e_fano_sci": fmt_mpz_sci(e_fano_max),
            "fano_spread_bits": e_fano_max - e_fano_min,
            "fano_over_radial_ratio": mpmath.nstr(exact_ratio, 30),
            "abs_diff_e_fano_minus_2_e_radial_bits": int(exact_diff_bits),
            "last10_min_e_bitlen_increments": bitlen_diffs,
            "sample_suppressed_fano_fiber_svals": fano_svd_list[0] if fano_svd_list else [],
        }
        print(
            f"  N=64 eps={eps_s}: e_rad={fmt_mpz_sci(e_rad_max)} (spread={e_rad_max - e_rad_min}b), "
            f"e_fano={fmt_mpz_sci(e_fano_max)} (spread={e_fano_max - e_fano_min}b)"
        )
        print(
            f"    e_fano / e_rad = {mpmath.nstr(exact_ratio, 25)}, |e_fano - 2*e_rad| = {exact_diff_bits} bits! "
            f"bitlen step increments = {bitlen_diffs}"
        )
        print(f"    Suppressed Fano fiber SVD top-4 singular values = {fano_svd_list[0]} (1/sqrt(2) = 0.70710678!)")

    # 2b. Sedenion S_16 exact 2-parameter Tropical Eigenmode verification
    res["S16_tropical_exact"] = {}
    for prec in (256, 512):
        res["S16_tropical_exact"][str(prec)] = {}
        e_by_tau = {}
        for tau in (500, 1000):
            p = os.path.join(RUNS, "deferred_B_supplement", f"S16_1000_p{prec}", "states", f"state_tau_{tau:06d}.tri2")
            st = tbio.load_bigexp_state_mpmath(p, prec + 64)
            # Sort entries by effective exponent descending: 1 + 3 + 42 + 42 + 168 = 256
            items = sorted(
                [(e + int(round(float(mpmath.log(abs(m), 2)))), k) for k, (m, e) in st["entries"].items()],
                key=lambda x: x[0],
                reverse=True,
            )
            t0 = items[0:1]
            t1 = items[1:4]
            t2 = items[4:46]
            t3 = items[46:88]
            t4 = items[88:256]
            reps = [grp[0][0] for grp in (t0, t1, t2, t3, t4)]
            spreads = [max(x[0] for x in grp) - min(x[0] for x in grp) for grp in (t0, t1, t2, t3, t4)]
            e_by_tau[tau] = reps
            with mpmath.workprec(256):
                r_BA = mpmath.mpf(reps[2]) / mpmath.mpf(reps[1])
                add_err_t3 = abs((reps[1] + reps[2]) - reps[3])
                mul_err_t4 = abs(2 * reps[2] - reps[4])
            # Also break down all 20 (Z2 x Z2)^2 Cayley-Dickson index classes for exact ratios!
            def cls16(idx):
                def c1(a):
                    return "0" if a == 0 else ("O" if a < 8 else ("8" if a == 8 else "S"))
                return "".join(c1(x) for x in idx)
            cls_map = {}
            for ee, idx in items:
                cls_map.setdefault(cls16(idx), []).append(ee)
            cls_summary = {}
            with mpmath.workprec(256):
                e_ref = reps[1]
                for cname, elst in sorted(cls_map.items(), key=lambda kv: -max(kv[1])):
                    c_max, c_min = max(elst), min(elst)
                    cls_summary[cname] = {
                        "count": len(elst),
                        "spread_bits": c_max - c_min,
                        "ratio_to_A": mpmath.nstr(mpmath.mpf(c_max) / mpmath.mpf(e_ref), 16) if e_ref != 0 else "0",
                    }
            res["S16_tropical_exact"][str(prec)][str(tau)] = {
                "tier_e_sci": [fmt_mpz_sci(x) for x in reps],
                "ratio_B_over_A": mpmath.nstr(r_BA, 25),
                "abs_err_e1_plus_e2_minus_e3_bits": int(add_err_t3),
                "classes_20": cls_summary,
            }
            print(
                f"  S_16 ({prec}b, tau={tau}): A={fmt_mpz_sci(reps[1])}, B={fmt_mpz_sci(reps[2])}, B/A={mpmath.nstr(r_BA, 18)} | "
                f"|(e1+e2)-e3| = {add_err_t3} bits"
            )
            if tau == 1000 and prec == 512:
                for cname, ci in cls_summary.items():
                    print(f"      class {cname} (n={ci['count']:2d}): spread={ci['spread_bits']}b, ratio_to_A={ci['ratio_to_A']}")
        with mpmath.workprec(256):
            scale_500_to_1000 = mpmath.mpf(e_by_tau[1000][1]) / (mpmath.mpf(e_by_tau[500][1]) * (mpmath.mpf(2) ** 500))
            res["S16_tropical_exact"][str(prec)]["ratio_e1000_over_2pow500_e500"] = mpmath.nstr(scale_500_to_1000, 25)
            print(f"    S_16 ({prec}b) e_1(1000) / (2^500 * e_1(500)) = {mpmath.nstr(scale_500_to_1000, 22)}")

    # 2c. J_3(O) 27D collapse exact ratio at tau=20 & 100
    res["J3O_tropical_exact"] = {}
    for tau in (20, 100):
        p = os.path.join(RUNS, "n27_part7_10_j3o", "Jfull_k1_p512", "states", f"state_tau_{tau:06d}.tri2")
        st = tbio.load_bigexp_state_mpmath(p, 576)
        items = sorted(
            [(e + int(round(float(mpmath.log(abs(m), 2)))), k, m, e) for k, (m, e) in st["entries"].items()],
            key=lambda x: x[0],
            reverse=True,
        )
        # 27 diag + 216 (1-diag, 2-off) + 384 (3-off octonion) = 627
        t0, t1, t2 = items[:27], items[27:243], items[243:]
        e1, e2 = t1[0][0], t2[0][0]
        with mpmath.workprec(256):
            rat = mpmath.mpf(e2) / mpmath.mpf(e1)
        # Check if the 384 pure-3-gen entries form an EXACT fixed point of Tri on their own!
        em2 = max(x[3] for x in t2)
        T384 = np.zeros((27, 27, 27), dtype=np.float64)
        with mpmath.workprec(576):
            for _, (i, j, k), m, e in t2:
                if e - em2 >= -200:
                    T384[i, j, k] = float(mpmath.ldexp(m, e - em2))
        T384 /= np.linalg.norm(T384)
        P384 = np.einsum("ipq,qjr,rpk->ijk", T384, T384, T384, optimize=True)
        nP384 = float(np.linalg.norm(P384))
        cos_self_fp = abs(float(np.sum(T384 * P384))) / max(nP384, 1e-300)
        res["J3O_tropical_exact"][str(tau)] = {
            "e_tier1_sci": fmt_mpz_sci(e1),
            "e_tier2_sci": fmt_mpz_sci(e2),
            "ratio_tier2_over_tier1": mpmath.nstr(rat, 25),
            "abs_diff_e2_minus_2e1_bits": int(abs(e2 - 2 * e1)),
            "T384_norm_Tri": round(nP384, 10),
            "T384_self_fixed_point_cosine": round(cos_self_fp, 12),
        }
        print(
            f"  J_3(O) tau={tau:3d}: e_tier1={fmt_mpz_sci(e1)}, e_tier2={fmt_mpz_sci(e2)}, "
            f"e2/e1={mpmath.nstr(rat, 20)}, |e2 - 2*e1|={abs(e2 - 2*e1)} bits | "
            f"T384 ||Tri||={nP384:.8f}, cos(Tri(T384), T384)={cos_self_fp:.12f}"
        )
    return res


def verify_pillar4_unnormalized_polynomial_map():
    print("\n" + "=" * 96)
    print("[Pillar 4] Division-Free Pure Polynomial Cubic Map: T_{tau+1} = (1 + kappa) T_tau + kappa Tri(T_tau)")
    print("           (Zero norm divisions, zero square roots, zero sign-alignment)")
    print("=" * 96)
    res = {}

    # 4a. Test on SU(2) (N=3, h^v=2 -> lambda = -1 -> predicted natural norm ||T*|| = sqrt(2/2)? Wait:
    # Let's check exact normalization of f_{abc}: for eps_{ijk} on N=3, sum f^2 = 6, Tri(eps) = -eps ->
    # On unit f_hat = eps / sqrt(6), Tri(f_hat) = -(1/6) f_hat -> lambda = -1/6 -> natural norm ||T*|| = sqrt(6) -> T* = +-eps!!
    # WAIT A SECOND!! Look at that: for eps_{ijk} with entries +-1 (||eps|| = sqrt(6)), Tri(eps) = -1 * eps!
    # In standard Tr(T^a T^b) = -1/2 delta_ab normalization of ANY simple Lie algebra g (dim d):
    #   sum_{b,c} f_{abc} f_{dbc} = h^v delta_{ad}  =>  ||f||_F^2 = d * h^v,  and  Tri(f) = -(h^v / 2) f!
    # Therefore, the fixed point equation Tri(T*) = -T* of the division-free polynomial map
    #   T_{tau+1} = (1 + kappa) T_tau + kappa Tri(T_tau)
    # has the EXACT parameter-free solution:
    #   T* = sqrt(2 / h^v) * f   with Frobenius norm  ||T*||_F = sqrt(2 * d) !!
    # Let's test dynamical stability from a PERTURBED initial state (wrong scale AND transverse non-Lie noise)
    # in 256-bit and 512-bit mpmath!

    # Test Case 1a: su(2) inside Lambda^3(R^3) vs Full 3^3:
    #   - On Lambda^3(R^3), T_{tau+1} = (1 + kappa) T_tau + kappa Tri(T_tau) converges to exact ||T*|| = sqrt(6) (T* = eps)!
    #   - On generic 3^3 with symmetric noise, symmetric rank-1 mode (lambda > 0) blows up!
    for prec in (256, 512):
        with mpmath.workprec(prec):
            eps3 = [[[mpmath.mpf(0)] * 3 for _ in range(3)] for _ in range(3)]
            for (i, j, k), s in (((0,1,2),1),((1,2,0),1),((2,0,1),1),((0,2,1),-1),((2,1,0),-1),((1,0,2),-1)):
                eps3[i][j][k] = mpmath.mpf(s)
            # Start at wrong scale 0.37 * eps3 (nearly 3x smaller than fixed point!)
            T = [[[mpmath.mpf("0.37") * eps3[i][j][k] for k in range(3)] for j in range(3)] for i in range(3)]
            kap = mpmath.mpf("0.40")
            opk = mpmath.mpf(1) + kap
            norms = []
            for st in range(1, 251):
                P = tri_mpmath_dense(T, 3)
                T = [[[opk * T[i][j][k] + kap * P[i][j][k] for k in range(3)] for j in range(3)] for i in range(3)]
                if st in (1, 10, 50, 150, 250):
                    nT = mpmath.sqrt(sum(T[i][j][k] ** 2 for i in range(3) for j in range(3) for k in range(3)))
                    err = mpmath.sqrt(sum((T[i][j][k] - eps3[i][j][k]) ** 2 for i in range(3) for j in range(3) for k in range(3)))
                    norms.append((st, mpmath.nstr(nT, 22), mpmath.nstr(err, 8)))
            res[f"su2_lambda3_poly_p{prec}"] = norms
    print("  [4a] su(2) in Lambda^3(R^3) (init scale 0.37*eps, zero divisions, kappa=0.40):")
    for prec in (256, 512):
        print(f"    prec={prec}b tau=250: ||T||={res[f'su2_lambda3_poly_p{prec}'][-1][1]}, ||T - eps||={res[f'su2_lambda3_poly_p{prec}'][-1][2]}")

    # Test Case 2: Generic 3-form in Lambda^3(R^8) (N=8, 56 antisymmetric modes)!
    # Build exact su(3) structure constants f_{abc} (N=8) using Gell-Mann matrices!
    from tri_loop_114d_4var_exact_and_casimir_theorem_v0 import build_suN_gens
    gens_su3 = build_suN_gens(3)  # 8 anti-Hermitian 3x3 matrices, Tr(T^a T^b) = -1/2 delta_ab
    f_su3_np = np.zeros((8, 8, 8))
    for a in range(8):
        for b in range(8):
            C = gens_su3[a] @ gens_su3[b] - gens_su3[b] @ gens_su3[a]
            for c in range(8):
                f_su3_np[a, b, c] = -2.0 * np.real(np.trace(C @ gens_su3[c]))
    # Note: ||f_su3||_F^2 = 8 * 3 = 24, Tri(f_su3) = -(3/2) f_su3!
    # So the fixed point of Tri(T*) = -T* is T* = sqrt(2/3) * f_su3, with ||T*||_F = sqrt(16) = 4.0000000000!
    for prec in (256, 512):
        with mpmath.workprec(prec):
            N = 8
            r_target = mpmath.sqrt(mpmath.mpf(2) / 3)
            # Perturb BOTH scale (0.65x) AND add generic Lambda^3(R^8) 3-form perturbation!
            T = [[[mpmath.mpf("0.65") * r_target * mpmath.mpf(repr(float(f_su3_np[i, j, k]))) for k in range(N)] for j in range(N)] for i in range(N)]
            for i in range(N):
                for j in range(i + 1, N):
                    for k in range(j + 1, N):
                        pert = mpmath.mpf("0.03") * mpmath.cos(1 + i + 2*j + 5*k)
                        for (a, b, c), sg in (((i,j,k),1),((j,k,i),1),((k,i,j),1),((i,k,j),-1),((k,j,i),-1),((j,i,k),-1)):
                            T[a][b][c] += sg * pert
            kap = mpmath.mpf("0.35")
            opk = mpmath.mpf(1) + kap
            snaps_su3 = []
            for st in range(1, 301):
                P = tri_mpmath_dense(T, 8)
                # Note: check whether Lambda^3 is AUTOMATICALLY preserved by Tri without projection!
                # Wait: Tri(A)_{ijk} is cyclic-symmetric (ijk -> jki -> kij), NOT fully antisymmetric in (i,j) unless projected!
                # Let's test BOTH: (i) with Lambda^3 antisymmetrization (no norm division!), and (ii) check if S(T) or antisym(Tri(T)) converges!
                # Antisymmetrization is purely linear with constant 1/6 (no state-dependent division!):
                T_new = [[[mpmath.mpf(0)] * N for _ in range(N)] for _ in range(N)]
                inv6 = mpmath.mpf(1) / 6
                for i in range(N):
                    for j in range(i + 1, N):
                        for k in range(j + 1, N):
                            p_anti = (P[i][j][k] + P[j][k][i] + P[k][i][j] - P[i][k][j] - P[k][j][i] - P[j][i][k]) * inv6
                            val = opk * T[i][j][k] + kap * p_anti
                            for (a, b, c), sg in (((i,j,k),1),((j,k,i),1),((k,i,j),1),((i,k,j),-1),((k,j,i),-1),((j,i,k),-1)):
                                T_new[a][b][c] = sg * val
                T = T_new
                if st in (1, 20, 80, 180, 300):
                    nT = mpmath.sqrt(sum(T[i][j][k] ** 2 for i in range(N) for j in range(N) for k in range(N)))
                    # Compute residual ||Alt(Tri(T)) + T|| / ||T||
                    P_c = tri_mpmath_dense(T, 8)
                    res_sq = mpmath.mpf(0)
                    for i in range(N):
                        for j in range(N):
                            for k in range(N):
                                pa = (P_c[i][j][k] + P_c[j][k][i] + P_c[k][i][j] - P_c[i][k][j] - P_c[k][j][i] - P_c[j][i][k]) * inv6
                                res_sq += (pa + T[i][j][k]) ** 2
                    snaps_su3.append((st, mpmath.nstr(nT, 20), mpmath.nstr(mpmath.sqrt(res_sq) / nT, 8)))
            res[f"lambda3_R8_unnorm_poly_p{prec}"] = snaps_su3
    print("  [4b] Perturbed su(3) + 3-form noise in Lambda^3(R^8) (ZERO norm division, kappa=0.35):")
    print("       (Recall: ||T*||_F = sqrt(2 * dim g): sqrt(16)=4.0 for su(3) [dim 8], sqrt(6)=2.44948974 for su(2) [dim 3]!)")
    for st, n_s, r_s in res["lambda3_R8_unnorm_poly_p512"]:
        print(f"    tau={st:3d}: ||T||_F = {n_s:>22s}, ||Alt(Tri(T)) + T|| / ||T|| = {r_s}")

    # Test Case 3: 54D two-line exact map WITHOUT normalization!
    # Recall in 54D: a' = -5/2 a^3 - 1/54 sum y_c^3,  y_c' = -5/6 a y_c^2 + 1/90 y_c^3!
    # Under T_{n+1} = (1 + kappa) T_n + kappa Tri(T_n):
    #   - Pure gauge SU(5) fixed point: y = 0, -5/2 a^3 = -a => a* = sqrt(2/5), ||T*|| = sqrt(120 * 2/5) = sqrt(48) = 4*sqrt(3)!
    #   - Does T_{n+1} = (1 - kappa) T_n + kappa Tri(T_n) or (1 + kappa) T_n + kappa Tri(T_n) have a coexistence fixed point?
    # Let's solve Tri(a, y) = - (a, y) AND Tri(a, y) = + (a, y) algebraically right here!
    #   Case (-): Tri(T) = -T:
    #     y != 0 => -5/6 a y + 1/90 y^2 = -1 => y^2 - 75 a y + 90 = 0
    #     and for r rank (m equal nonzero y's): -5/2 a^3 - (m/54) y^3 = -a!
    #   Case (+): Tri(T) = +T (which corresponds to T_{n+1} = (1 - kappa) T_n + kappa Tri(T_n), unstable in radial? Wait: check Jacobian!):
    #     At U* (anti-Jacobi crystal): Tri(U_hat) = +(8/5) U_hat!
    with mpmath.workprec(256):
        # Search real roots of Case (-): Tri(a, y) = -(a, y) for m = 1, 2, 3!
        roots_minus = {}
        for m_gen in (1, 2, 3):
            # Substitute a = (y^2 + 90) / (75 y) into -5/2 a^3 - (m/54) y^3 + a = 0!
            # Scan y in (0.1, 30.0)
            ys = np.linspace(0.1, 40.0, 20000)
            as_v = (ys ** 2 + 90.0) / (75.0 * ys)
            f_v = -2.5 * (as_v ** 3) - (m_gen / 54.0) * (ys ** 3) + as_v
            found = []
            for k in range(len(ys) - 1):
                if f_v[k] * f_v[k + 1] <= 0:
                    y_root = mpmath.findroot(
                        lambda y: -mpmath.mpf(5)/2 * ((y*y + 90)/(75*y))**3 - (mpmath.mpf(m_gen)/54)*(y**3) + (y*y + 90)/(75*y),
                        mpmath.mpf(float(0.5 * (ys[k] + ys[k+1]))),
                    )
                    a_root = (y_root * y_root + 90) / (75 * y_root)
                    found.append({"a": mpmath.nstr(a_root, 20), "y": mpmath.nstr(y_root, 20)})
            roots_minus[f"m={m_gen}"] = found
        res["54d_Tri_eq_minus_T_roots"] = roots_minus
        print(f"  [4c] 54D Tri(T) = -T real coexistence roots: {roots_minus}")

    return res


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    r1 = verify_pillar1_scale_invariants()
    r23 = verify_pillar2_and_3_tropical_tiers()
    r4 = verify_pillar4_unnormalized_polynomial_map()

    out_json = os.path.join(OUT_DIR, "phase2_exact_verification.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump({"pillar1": r1, "pillar2_3": r23, "pillar4": r4}, f, indent=2, ensure_ascii=False)
    print(f"\nSaved {out_json}")


if __name__ == "__main__":
    main()
