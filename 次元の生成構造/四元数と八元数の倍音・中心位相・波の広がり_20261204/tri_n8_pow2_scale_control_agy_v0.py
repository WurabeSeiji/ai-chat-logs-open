#!/usr/bin/env python3
"""
N=8 Control Experiment: Replacing per-step norm division (P / ||P||) with
power-of-two scaling (M' = ldexp(P, -k), E' = 3*E + k).

Strictly follows:
  実験仕様_N8対照実験_2のべき乗スケールによる正規化の置き換え_20261204.md (v0.2)

- Reuses tri_prod_fast, proj_dist, make_mult_table(8) without modifying Tri.
- Method A: U_0 = T_0 / ||T_0||, U' = P / ||P||, records n(tau) for tau=1..10000.
- Method B: M_0 = T_0 (unnormalized), E_0 = 0 (Python int),
            P = Tri(M), k = max(frexp(P[P!=0]).exp), M' = ldexp(P, -k), E' = 3*E + k.
            No norm, ln, exp, or tau used inside Method B update.
- Method C: mpmath (mp.prec=53), completely unscaled P = Tri(T) for tau=0..300.
- Verification (Section 6):
    6.1 Exact integer comparison for I0 (tau=0..8)
    6.2 Magnitude comparison S_A vs S_B (mpmath)
    6.3 Direction comparison d_AB(tau) = proj_dist(U_A, M_B)
- Analysis of k(tau) and E(tau) / 3^tau (Section 7).
"""

import json
import math
import os
import sys
import time
import numpy as np
import mpmath

BASE_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204"
REF_DIR  = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"
RES_DIR  = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)

sys.path.insert(0, REF_DIR)
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, proj_dist

OUT_TXT  = os.path.join(RES_DIR, "tri_n8_pow2_scale_control_agy_v0.txt")
OUT_JSON = os.path.join(RES_DIR, "tri_n8_pow2_scale_control_agy_v0.json")
OUT_NPZ  = os.path.join(RES_DIR, "tri_n8_pow2_scale_control_agy_v0_states.npz")

N_STEPS = 10000
N_STEPS_C = 300
SAVE_TAUS = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]
SAVE_TAUS_SET = set(SAVE_TAUS)
SUBNORMAL_THRESH = float(np.ldexp(1.0, -1022))


def make_initial_states():
    T_I0 = np.array(make_mult_table(8), dtype=np.float64)
    assert T_I0.shape == (8, 8, 8)
    assert int(np.count_nonzero(T_I0)) == 64
    assert T_I0[0, 1, 0] == 0.0
    T_I1 = T_I0.copy()
    T_I1[0, 1, 0] += 1e-4
    return {"I0": T_I0, "I1": T_I1}


def tri_exact_int(T):
    """Exact Python-int Tri(T)[i][j][k] = sum_{p,q,r} T[i][p][q] * T[q][j][r] * T[r][p][k]."""
    N = 8
    # Step 1: X[i][p][j][r] = sum_q T[i][p][q] * T[q][j][r]
    X = [[[[0] * N for _ in range(N)] for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for p in range(N):
            row_ip = T[i][p]
            for q in range(N):
                a = row_ip[q]
                if a == 0:
                    continue
                Tq = T[q]
                for j in range(N):
                    row_qj = Tq[j]
                    x_ipj = X[i][p][j]
                    for r in range(N):
                        b = row_qj[r]
                        if b != 0:
                            x_ipj[r] += a * b
    # Step 2: R[i][j][k] = sum_{r,p} X[i][p][j][r] * T[r][p][k]
    R = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            r_ij = R[i][j]
            for p in range(N):
                x_ipj = X[i][p][j]
                for r in range(N):
                    xval = x_ipj[r]
                    if xval == 0:
                        continue
                    t_rp = T[r][p]
                    for k in range(N):
                        c = t_rp[k]
                        if c != 0:
                            r_ij[k] += xval * c
    return R


def tri_mpmath(T):
    """Unscaled Tri(T) for 8x8x8 list of mpmath.mpf under current mpmath precision."""
    N = 8
    zero = mpmath.mpf(0)
    X = [[[[zero] * N for _ in range(N)] for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for p in range(N):
            row_ip = T[i][p]
            for q in range(N):
                a = row_ip[q]
                if a == zero:
                    continue
                Tq = T[q]
                for j in range(N):
                    row_qj = Tq[j]
                    x_ipj = X[i][p][j]
                    for r in range(N):
                        b = row_qj[r]
                        if b != zero:
                            x_ipj[r] += a * b
    R = [[[zero] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            r_ij = R[i][j]
            for p in range(N):
                x_ipj = X[i][p][j]
                for r in range(N):
                    xval = x_ipj[r]
                    if xval == zero:
                        continue
                    t_rp = T[r][p]
                    for k in range(N):
                        c = t_rp[k]
                        if c != zero:
                            r_ij[k] += xval * c
    return R


def float_times_pow2_to_mpf(val: float, E: int):
    """Exact conversion of val * 2^E into mpmath.mpf (exact bit representation)."""
    if val == 0.0:
        return mpmath.mpf(0)
    m, exp = math.frexp(val)
    man = int(round(m * (1 << 53)))
    return mpmath.mpf(mpmath.libmp.from_man_exp(man, (exp - 53) + E, prec=0))


def float_times_pow2_equals_int(val: float, E: int, target_int: int) -> bool:
    """Bit-exact check whether float64(val) * 2^E == target_int."""
    if val == 0.0:
        return target_int == 0
    m, exp = math.frexp(val)
    man = int(round(m * (1 << 53)))
    shift = (exp - 53) + E
    if shift >= 0:
        return (man << shift) == target_int
    else:
        return man == (target_int << (-shift))


def run_ab_pair(label: str, T0: np.ndarray, n_steps: int):
    """Run Method A and Method B in parallel for tau = 0..n_steps."""
    # Method A init
    n0 = float(np.linalg.norm(T0))
    U_A = (T0 / n0).copy()
    # Method B init (unnormalized)
    M_B = T0.copy()
    E_B = 0  # Python built-in int

    # Per-step arrays (indices 0..n_steps; n(tau) and k(tau) defined for tau=1..n_steps)
    n_A = []
    k_B = []
    E_bitlen = [int(E_B.bit_length())]
    M_max_abs = [float(np.max(np.abs(M_B)))]
    nz0 = M_B[M_B != 0.0]
    M_min_nz_abs = [float(np.min(np.abs(nz0))) if nz0.size > 0 else 0.0]
    nz_A = [int(np.count_nonzero(U_A))]
    nz_B = [int(np.count_nonzero(M_B))]
    uf_zero = [0]
    uf_subnormal = [int(np.sum((M_B != 0.0) & (np.abs(M_B) < SUBNORMAL_THRESH)))]
    d_AB = [float(proj_dist(U_A, M_B))]
    # Readout-only norm of M_B for Section 6.2 magnitude verification (NEVER used in Method B update)
    M_norm_readout = [float(np.linalg.norm(M_B))]

    saved_A = {}
    saved_B_M = {}
    saved_B_E_str = {}
    # Also keep M_B and E_B for tau=0..300 for Method C comparison (in memory only)
    hist_B_300 = {}

    if 0 in SAVE_TAUS_SET:
        saved_A[0] = U_A.copy()
        saved_B_M[0] = M_B.copy()
        saved_B_E_str[0] = str(E_B)
    hist_B_300[0] = (M_B.copy(), E_B)

    stopped_A = None
    stopped_B = None

    for tau in range(1, n_steps + 1):
        # --- Method A update ---
        if stopped_A is None:
            P_A = tri_prod_fast(U_A)
            nrm = float(np.linalg.norm(P_A))
            if nrm == 0.0 or not math.isfinite(nrm):
                stopped_A = {"tau": tau, "nrm": nrm}
                n_A.append(nrm)
                nz_A.append(int(np.count_nonzero(P_A)))
            else:
                U_A = P_A / nrm
                n_A.append(nrm)
                nz_A.append(int(np.count_nonzero(U_A)))

        # --- Method B update (NO norm, NO ln, NO exp, NO tau) ---
        if stopped_B is None:
            P_B = tri_prod_fast(M_B)
            nz_mask_before = (P_B != 0.0)
            if not np.any(nz_mask_before) or not np.all(np.isfinite(P_B)):
                stopped_B = {
                    "tau": tau,
                    "all_zero": bool(not np.any(nz_mask_before)),
                    "all_finite": bool(np.all(np.isfinite(P_B))),
                }
                k_B.append(None)
                E_bitlen.append(int(E_B.bit_length()))
                M_max_abs.append(0.0)
                M_min_nz_abs.append(0.0)
                nz_B.append(0)
                uf_zero.append(0)
                uf_subnormal.append(0)
                M_norm_readout.append(0.0)
                d_AB.append(1.0)
                break
            _, exps = np.frexp(P_B[nz_mask_before])
            k = int(np.max(exps))
            M_B = np.ldexp(P_B, -k)
            E_B = 3 * E_B + k

            # Monitoring (readout only)
            nz_mask_after = (M_B != 0.0)
            n_uf_zero = int(np.sum(nz_mask_before & (~nz_mask_after)))
            abs_M = np.abs(M_B)
            n_sub = int(np.sum(nz_mask_after & (abs_M < SUBNORMAL_THRESH)))
            k_B.append(k)
            E_bitlen.append(int(E_B.bit_length()))
            M_max_abs.append(float(np.max(abs_M)))
            M_min_nz_abs.append(float(np.min(abs_M[nz_mask_after])) if np.any(nz_mask_after) else 0.0)
            nz_B.append(int(np.sum(nz_mask_after)))
            uf_zero.append(n_uf_zero)
            uf_subnormal.append(n_sub)
            M_norm_readout.append(float(np.linalg.norm(M_B)))
            d_AB.append(float(proj_dist(U_A, M_B)) if stopped_A is None else 1.0)

            if tau in SAVE_TAUS_SET:
                saved_A[tau] = U_A.copy()
                saved_B_M[tau] = M_B.copy()
                saved_B_E_str[tau] = str(E_B)
            if tau <= N_STEPS_C:
                hist_B_300[tau] = (M_B.copy(), E_B)

    # Verify E reconstruction from k_B
    E_chk = 0
    E_reconstruct_ok = True
    E_reconstruct_mismatches = []
    if 0 in saved_B_E_str and str(E_chk) != saved_B_E_str[0]:
        E_reconstruct_ok = False
        E_reconstruct_mismatches.append(0)
    for idx_t, kv in enumerate(k_B, start=1):
        if kv is None:
            break
        E_chk = 3 * E_chk + kv
        if idx_t in saved_B_E_str and str(E_chk) != saved_B_E_str[idx_t]:
            E_reconstruct_ok = False
            E_reconstruct_mismatches.append(idx_t)

    return {
        "label": label,
        "n0": n0,
        "stopped_A": stopped_A,
        "stopped_B": stopped_B,
        "n_A": n_A,
        "k_B": k_B,
        "E_bitlen": E_bitlen,
        "M_max_abs": M_max_abs,
        "M_min_nz_abs": M_min_nz_abs,
        "nz_A": nz_A,
        "nz_B": nz_B,
        "uf_zero": uf_zero,
        "uf_subnormal": uf_subnormal,
        "d_AB": d_AB,
        "M_norm_readout": M_norm_readout,
        "saved_A": saved_A,
        "saved_B_M": saved_B_M,
        "saved_B_E_str": saved_B_E_str,
        "E_reconstruct_ok": E_reconstruct_ok,
        "E_reconstruct_mismatches": E_reconstruct_mismatches,
        "hist_B_300": hist_B_300,
    }


def verify_exact_int_I0(res_I0):
    """Section 6.1: Exact Python-int Tri for I0, tau = 0..8, compared against Method B M * 2^E."""
    T_int = make_mult_table(8)
    # Ensure exact Python ints
    T_int = [[[int(T_int[i][j][k]) for k in range(8)] for j in range(8)] for i in range(8)]
    rows = []
    last_exact_tau = None
    first_inexact_tau = None
    first_inexact_max_rel = None

    with mpmath.workdps(100):
        for tau in range(0, 9):
            if tau > 0:
                T_int = tri_exact_int(T_int)
            M_B, E_B = res_I0["hist_B_300"][tau]
            all_bit_exact = True
            max_rel_err = mpmath.mpf(0)
            max_exact_abs = 0
            nz_exact = 0
            for i in range(8):
                for j in range(8):
                    for k in range(8):
                        ex = T_int[i][j][k]
                        if ex != 0:
                            nz_exact += 1
                            if abs(ex) > max_exact_abs:
                                max_exact_abs = abs(ex)
                        mv = float(M_B[i, j, k])
                        if not float_times_pow2_equals_int(mv, E_B, ex):
                            all_bit_exact = False
                        if ex != 0 or mv != 0.0:
                            b_mpf = float_times_pow2_to_mpf(mv, E_B)
                            ex_mpf = mpmath.mpf(ex)
                            denom = abs(ex_mpf) if ex != 0 else abs(b_mpf)
                            rel = abs(b_mpf - ex_mpf) / denom
                            if rel > max_rel_err:
                                max_rel_err = rel
            if all_bit_exact:
                if first_inexact_tau is None:
                    last_exact_tau = tau
            else:
                if first_inexact_tau is None:
                    first_inexact_tau = tau
                    first_inexact_max_rel = float(max_rel_err)

            # Also check odd part bit-length of max_exact_abs
            odd_part = max_exact_abs
            tz = 0
            if odd_part > 0:
                while (odd_part & 1) == 0:
                    odd_part >>= 1
                    tz += 1
            rows.append({
                "tau": tau,
                "nz_exact": nz_exact,
                "E_B": E_B,
                "max_exact_abs_str": str(max_exact_abs),
                "max_exact_odd_part_bits": int(odd_part.bit_length()),
                "max_exact_pow2_factor": tz,
                "all_bit_exact": all_bit_exact,
                "max_rel_err": float(max_rel_err),
            })
    return {
        "last_bit_exact_tau": last_exact_tau,
        "first_inexact_tau": first_inexact_tau,
        "first_inexact_max_rel_err": first_inexact_max_rel,
        "rows": rows,
    }


def verify_magnitude_AB(res):
    """Section 6.2: Compare S_A and S_B using mpmath (dps=100) across all tau=0..10000."""
    with mpmath.workdps(100):
        ln2 = mpmath.log(2)
        S_A = mpmath.log(mpmath.mpf(res["n0"]))
        E_B = 0
        S_B = mpmath.log(mpmath.mpf(res["M_norm_readout"][0]))

        max_rel_diff = mpmath.mpf(0)
        max_rel_tau = 0
        max_abs_diff = mpmath.mpf(0)
        max_abs_tau = 0
        checkpoints = []

        def record_cp(tau, sa, sb):
            diff = abs(sa - sb)
            rel = diff / abs(sb) if sb != 0 else diff
            checkpoints.append({
                "tau": tau,
                "S_A_str": mpmath.nstr(sa, 25),
                "S_B_str": mpmath.nstr(sb, 25),
                "abs_diff": float(diff),
                "rel_diff": float(rel),
            })

        record_cp(0, S_A, S_B)
        n_A = res["n_A"]
        k_B = res["k_B"]
        m_norms = res["M_norm_readout"]
        for tau in range(1, len(k_B) + 1):
            if k_B[tau - 1] is None:
                break
            S_A = 3 * S_A + mpmath.log(mpmath.mpf(n_A[tau - 1]))
            E_B = 3 * E_B + k_B[tau - 1]
            S_B = mpmath.mpf(E_B) * ln2 + mpmath.log(mpmath.mpf(m_norms[tau]))
            diff = abs(S_A - S_B)
            rel = diff / abs(S_B) if S_B != 0 else diff
            if rel > max_rel_diff:
                max_rel_diff = rel
                max_rel_tau = tau
            if diff > max_abs_diff:
                max_abs_diff = diff
                max_abs_tau = tau
            if tau in SAVE_TAUS_SET:
                record_cp(tau, S_A, S_B)

        return {
            "max_rel_diff": float(max_rel_diff),
            "max_rel_tau": max_rel_tau,
            "max_abs_diff": float(max_abs_diff),
            "max_abs_tau": max_abs_tau,
            "checkpoints": checkpoints,
        }


def analyze_k_sequence(res):
    """Section 7: Analyze k(tau), periods, jumps, E(tau)/3^tau, and compare jumps with n(tau)."""
    k_B = [k for k in res["k_B"] if k is not None]
    n_A = res["n_A"][:len(k_B)]
    T = len(k_B)

    # Run-length encoding of constant segments
    const_segs = []
    if T > 0:
        start = 1
        cur = k_B[0]
        for i in range(1, T):
            if k_B[i] != cur:
                const_segs.append({"tau_from": start, "tau_to": i, "len": i - start + 1, "k": cur})
                start = i + 1
                cur = k_B[i]
        const_segs.append({"tau_from": start, "tau_to": T, "len": T - start + 1, "k": cur})

    # Detect tail periodicity (check minimal period p in 1..20 on tail tau=2000..10000)
    tail_period = None
    tail_pattern = None
    tail_start_tau = None
    if T >= 100:
        tail = k_B[T // 2:]
        for p in range(1, 25):
            if all(tail[i] == tail[i % p] for i in range(len(tail))):
                tail_period = p
                tail_pattern = tail[:p]
                # Find earliest tau where this exact periodic pattern holds to the end
                # Align phase at T-1
                idx = T - 1
                while idx >= 0 and k_B[idx] == tail[(idx - T // 2) % p]:
                    idx -= 1
                tail_start_tau = idx + 2  # 1-based tau
                break

    # Jumps in k(tau) where k changes outside tail period (first 60 steps + any later anomalies)
    k_jumps_first50 = [{"tau": i + 1, "k": k_B[i]} for i in range(min(50, T))]

    # Compare jumps in n(tau): relative step change |n(tau) - n(tau-1)| / n(tau-1) > 1e-3
    n_jumps = []
    for i in range(1, T):
        if n_A[i - 1] > 0:
            rel = abs(n_A[i] - n_A[i - 1]) / n_A[i - 1]
            if rel > 1e-3:
                n_jumps.append({
                    "tau": i + 1,
                    "n_prev": n_A[i - 1],
                    "n_cur": n_A[i],
                    "rel_change": rel,
                    "k_prev": k_B[i - 1],
                    "k_cur": k_B[i],
                })

    # E(tau) / 3^tau at key taus using mpmath (dps=80)
    e_over_3t = []
    with mpmath.workdps(80):
        E_cur = 0
        target_set = set(SAVE_TAUS)
        for tau in range(1, T + 1):
            E_cur = 3 * E_cur + k_B[tau - 1]
            if tau in target_set:
                ratio = mpmath.mpf(E_cur) / mpmath.power(3, tau)
                e_over_3t.append({
                    "tau": tau,
                    "E_over_3_pow_tau": mpmath.nstr(ratio, 30),
                })

    return {
        "n_steps": T,
        "k_min": min(k_B) if T > 0 else None,
        "k_max": max(k_B) if T > 0 else None,
        "unique_k": sorted(set(k_B)),
        "n_const_segments": len(const_segs),
        "first_25_const_segments": const_segs[:25],
        "last_10_const_segments": const_segs[-10:],
        "tail_period": tail_period,
        "tail_pattern": tail_pattern,
        "tail_periodic_from_tau": tail_start_tau,
        "first_50_k": k_B[:50],
        "n_A_jumps_gt_1e3_count": len(n_jumps),
        "n_A_jumps_first_30": n_jumps[:30],
        "n_A_jumps_last_10": n_jumps[-10:],
        "E_over_3_pow_tau": e_over_3t,
    }


def run_method_C(label: str, T0: np.ndarray, hist_B_300: dict, max_steps: int = N_STEPS_C):
    """Section 9.1: Completely unscaled mpmath (mp.prec=53) Tri(T) for tau=0..max_steps."""
    t0 = time.time()
    rows = []
    first_large_diff = None
    max_rel_overall = 0.0
    max_rel_overall_tau = 0
    nz_mismatch_taus = []

    with mpmath.workprec(53):
        T = [[[mpmath.mpf(float(T0[i, j, k])) for k in range(8)] for j in range(8)] for i in range(8)]

    for tau in range(0, max_steps + 1):
        if tau > 0:
            with mpmath.workprec(53):
                T = tri_mpmath(T)

        M_B, E_B = hist_B_300[tau]
        nz_C = 0
        nz_B = int(np.count_nonzero(M_B))
        log2_max = None
        log2_min_nz = None
        max_rel = 0.0

        with mpmath.workdps(100):
            zero = mpmath.mpf(0)
            max_rel_mp = zero
            for i in range(8):
                for j in range(8):
                    for k in range(8):
                        cv = T[i][j][k]
                        mv = float(M_B[i, j, k])
                        if cv != zero:
                            nz_C += 1
                            # log2(|cv|)
                            l2 = float(mpmath.log(abs(cv), 2))
                            if log2_max is None or l2 > log2_max:
                                log2_max = l2
                            if log2_min_nz is None or l2 < log2_min_nz:
                                log2_min_nz = l2
                        if cv != zero or mv != 0.0:
                            bv = float_times_pow2_to_mpf(mv, E_B)
                            denom = max(abs(cv), abs(bv))
                            rel = abs(cv - bv) / denom
                            if rel > max_rel_mp:
                                max_rel_mp = rel
            max_rel = float(max_rel_mp)

        if nz_C != nz_B:
            nz_mismatch_taus.append({"tau": tau, "nz_C": nz_C, "nz_B": nz_B})
        if max_rel > max_rel_overall:
            max_rel_overall = max_rel
            max_rel_overall_tau = tau
        if first_large_diff is None and max_rel > 1e-12:
            first_large_diff = {"tau": tau, "max_rel_diff": max_rel, "nz_C": nz_C, "nz_B": nz_B}

        rows.append({
            "tau": tau,
            "nz_C": nz_C,
            "nz_B": nz_B,
            "log2_max": log2_max,
            "log2_min_nz": log2_min_nz,
            "max_rel_diff_B_vs_C": max_rel,
        })

    return {
        "label": label,
        "steps_completed": max_steps,
        "elapsed_sec": float(time.time() - t0),
        "nz_mismatch_count": len(nz_mismatch_taus),
        "nz_mismatches_first_20": nz_mismatch_taus[:20],
        "max_rel_diff_overall": max_rel_overall,
        "max_rel_diff_tau": max_rel_overall_tau,
        "first_diff_gt_1e12": first_large_diff,
        "rows": rows,
    }


def main():
    t_start = time.time()
    inits = make_initial_states()

    res_AB = {}
    mag_ver = {}
    k_ana = {}
    for lbl in ["I0", "I1"]:
        print(f"Running A & B for {lbl} (tau=0..{N_STEPS})...", flush=True)
        res_AB[lbl] = run_ab_pair(lbl, inits[lbl], N_STEPS)
        print(f"  Verifying magnitude S_A vs S_B for {lbl}...", flush=True)
        mag_ver[lbl] = verify_magnitude_AB(res_AB[lbl])
        k_ana[lbl] = analyze_k_sequence(res_AB[lbl])

    print("Running Section 6.1 exact integer verification for I0 (tau=0..8)...", flush=True)
    exact_int_I0 = verify_exact_int_I0(res_AB["I0"])

    res_C = {}
    for lbl in ["I0", "I1"]:
        print(f"Running Method C (mpmath prec=53, unscaled) for {lbl} (tau=0..{N_STEPS_C})...", flush=True)
        res_C[lbl] = run_method_C(lbl, inits[lbl], res_AB[lbl]["hist_B_300"], N_STEPS_C)
        print(f"  Method C {lbl} done in {res_C[lbl]['elapsed_sec']:.2f}s (max_rel={res_C[lbl]['max_rel_diff_overall']:.3e})", flush=True)

    # Direction summary (Section 6.3) + transition neighborhood for I1
    dir_ver = {}
    for lbl in ["I0", "I1"]:
        d_list = res_AB[lbl]["d_AB"]
        max_d = max(d_list)
        max_d_tau = int(d_list.index(max_d))
        large_d = [{"tau": t, "d_AB": d_list[t]} for t in range(len(d_list)) if d_list[t] > 1e-10]
        # Neighborhood around max_d_tau (and around largest jump in n_A for I1)
        nb_rows = []
        if lbl == "I1":
            # Include tau=0..30 and window around max_d_tau
            interesting = sorted(set(list(range(0, 35)) + list(range(max(0, max_d_tau - 5), min(len(d_list), max_d_tau + 6)))))
            for t in interesting:
                nb_rows.append({
                    "tau": t,
                    "d_AB": d_list[t],
                    "n_A": res_AB[lbl]["n_A"][t - 1] if t > 0 else None,
                    "k_B": res_AB[lbl]["k_B"][t - 1] if t > 0 else None,
                    "nz_A": res_AB[lbl]["nz_A"][t],
                    "nz_B": res_AB[lbl]["nz_B"][t],
                    "M_max_abs": res_AB[lbl]["M_max_abs"][t],
                    "M_min_nz_abs": res_AB[lbl]["M_min_nz_abs"][t],
                })
        dir_ver[lbl] = {
            "max_d_AB": max_d,
            "max_d_AB_tau": max_d_tau,
            "count_gt_1e10": len(large_d),
            "first_20_gt_1e10": large_d[:20],
            "neighborhood": nb_rows,
        }

    # Save NPZ (Section 5.2)
    npz_dict = {}
    for lbl in ["I0", "I1"]:
        for tau in SAVE_TAUS:
            if tau in res_AB[lbl]["saved_A"]:
                npz_dict[f"{lbl}_A_tau{tau}"] = res_AB[lbl]["saved_A"][tau]
            if tau in res_AB[lbl]["saved_B_M"]:
                npz_dict[f"{lbl}_B_M_tau{tau}"] = res_AB[lbl]["saved_B_M"][tau]
                npz_dict[f"{lbl}_B_E_tau{tau}"] = np.array(res_AB[lbl]["saved_B_E_str"][tau])
    np.savez(OUT_NPZ, **npz_dict)

    # Save JSON (Section 10)
    json_out = {
        "elapsed_sec": float(time.time() - t_start),
        "n_steps": N_STEPS,
        "n_steps_C": N_STEPS_C,
        "save_taus": SAVE_TAUS,
        "section6_1_exact_int_I0": exact_int_I0,
        "section6_2_magnitude_AB": mag_ver,
        "section6_3_direction_AB": dir_ver,
        "section7_k_analysis": k_ana,
        "section9_1_method_C": res_C,
        "runs": {
            lbl: {
                "n0": res_AB[lbl]["n0"],
                "stopped_A": res_AB[lbl]["stopped_A"],
                "stopped_B": res_AB[lbl]["stopped_B"],
                "E_reconstruct_ok": res_AB[lbl]["E_reconstruct_ok"],
                "E_reconstruct_mismatches": res_AB[lbl]["E_reconstruct_mismatches"],
                "saved_B_E_str": {str(k): v for k, v in res_AB[lbl]["saved_B_E_str"].items()},
                "n_A": res_AB[lbl]["n_A"],
                "k_B": res_AB[lbl]["k_B"],
                "E_bitlen": res_AB[lbl]["E_bitlen"],
                "M_max_abs": res_AB[lbl]["M_max_abs"],
                "M_min_nz_abs": res_AB[lbl]["M_min_nz_abs"],
                "nz_A": res_AB[lbl]["nz_A"],
                "nz_B": res_AB[lbl]["nz_B"],
                "uf_zero": res_AB[lbl]["uf_zero"],
                "uf_subnormal": res_AB[lbl]["uf_subnormal"],
                "d_AB": res_AB[lbl]["d_AB"],
            }
            for lbl in ["I0", "I1"]
        },
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(json_out, f, indent=2, ensure_ascii=False)

    # Human-readable TXT report
    lines = []
    lines.append("=" * 80)
    lines.append("N=8 Control Experiment: Power-of-Two Scaling (Method B) vs Norm Division (Method A) vs Unscaled mpmath (Method C)")
    lines.append("=" * 80)
    lines.append(f"Total elapsed: {json_out['elapsed_sec']:.2f} s | N_STEPS={N_STEPS}, N_STEPS_C={N_STEPS_C}")
    lines.append("")

    for lbl in ["I0", "I1"]:
        r = res_AB[lbl]
        lines.append(f"[Run {lbl}] stopped_A={r['stopped_A']}, stopped_B={r['stopped_B']}, "
                     f"E_reconstruct_ok={r['E_reconstruct_ok']}")
        lines.append(f"  E_bitlen(tau=10000) = {r['E_bitlen'][-1]}")
        lines.append(f"  max_uf_zero = {max(r['uf_zero'])}, sum_uf_zero = {sum(r['uf_zero'])}, "
                     f"max_uf_subnormal = {max(r['uf_subnormal'])}, sum_uf_subnormal = {sum(r['uf_subnormal'])}")
        lines.append(f"  nz_A range = [{min(r['nz_A'])}, {max(r['nz_A'])}], nz_B range = [{min(r['nz_B'])}, {max(r['nz_B'])}]")
        lines.append(f"  M_max_abs(tau>=1) range = [{min(r['M_max_abs'][1:]):.6f}, {max(r['M_max_abs'][1:]):.6f}]")
        lines.append(f"  M_min_nz_abs(tau>=1) range = [{min(r['M_min_nz_abs'][1:]):.3e}, {max(r['M_min_nz_abs'][1:]):.3e}]")
    lines.append("")

    lines.append("[Section 6.1] Exact Integer Verification (I0, tau = 0..8)")
    lines.append(f"  last_bit_exact_tau = {exact_int_I0['last_bit_exact_tau']}, "
                 f"first_inexact_tau = {exact_int_I0['first_inexact_tau']}, "
                 f"first_inexact_max_rel_err = {exact_int_I0['first_inexact_max_rel_err']}")
    lines.append("  tau | nz | E_B | odd_bits | 2^tz | bit_exact | max_rel_err | max_exact_abs")
    for row in exact_int_I0["rows"]:
        lines.append(
            f"  {row['tau']:3d} | {row['nz_exact']:2d} | {row['E_B']:4d} | {row['max_exact_odd_part_bits']:8d} | "
            f"{row['max_exact_pow2_factor']:4d} | {str(row['all_bit_exact']):9s} | {row['max_rel_err']:.3e}   | {row['max_exact_abs_str'][:40]}"
        )
    lines.append("")

    lines.append("[Section 6.2] Magnitude Verification (S_A vs S_B, mpmath dps=100)")
    for lbl in ["I0", "I1"]:
        mv = mag_ver[lbl]
        lines.append(f"  [{lbl}] max_rel_diff = {mv['max_rel_diff']:.6e} (at tau={mv['max_rel_tau']}), "
                     f"max_abs_diff = {mv['max_abs_diff']:.6e} (at tau={mv['max_abs_tau']})")
        for cp in mv["checkpoints"]:
            if cp["tau"] in {0, 1, 5, 10, 50, 100, 500, 1000, 5000, 10000}:
                lines.append(f"    tau={cp['tau']:5d}: S_A={cp['S_A_str']} | S_B={cp['S_B_str']} | rel_diff={cp['rel_diff']:.3e}")
    lines.append("")

    lines.append("[Section 6.3] Direction Verification (d_AB = proj_dist(U_A, M_B))")
    for lbl in ["I0", "I1"]:
        dv = dir_ver[lbl]
        lines.append(f"  [{lbl}] max_d_AB = {dv['max_d_AB']:.6e} (at tau={dv['max_d_AB_tau']}), count(>1e-10) = {dv['count_gt_1e10']}")
    if dir_ver["I1"]["neighborhood"]:
        lines.append("  [I1 neighborhood]")
        lines.append("    tau   | d_AB        | n_A          | k_B | nz_A | nz_B | M_max_abs | M_min_nz_abs")
        for r in dir_ver["I1"]["neighborhood"]:
            na_s = f"{r['n_A']:.6e}" if r["n_A"] is not None else "        None"
            kb_s = f"{r['k_B']:3d}" if r["k_B"] is not None else "None"
            lines.append(
                f"    {r['tau']:5d} | {r['d_AB']:.5e} | {na_s} | {kb_s} | {r['nz_A']:4d} | {r['nz_B']:4d} | "
                f"{r['M_max_abs']:.6f}  | {r['M_min_nz_abs']:.3e}"
            )
    lines.append("")

    lines.append("[Section 7] k(tau) Analysis")
    for lbl in ["I0", "I1"]:
        ka = k_ana[lbl]
        lines.append(f"  [{lbl}] unique_k = {ka['unique_k']}, n_const_segments = {ka['n_const_segments']}")
        lines.append(f"    tail_period = {ka['tail_period']}, tail_pattern = {ka['tail_pattern']}, tail_periodic_from_tau = {ka['tail_periodic_from_tau']}")
        lines.append(f"    first_50_k = {ka['first_50_k']}")
        lines.append(f"    n_A_jumps(>1e-3) count = {ka['n_A_jumps_gt_1e3_count']}")
        for j in ka["n_A_jumps_first_30"][:15]:
            lines.append(f"      n_A jump tau={j['tau']:5d}: {j['n_prev']:.6f} -> {j['n_cur']:.6f} (rel={j['rel_change']:.3e}), k: {j['k_prev']} -> {j['k_cur']}")
        lines.append("    E(tau) / 3^tau:")
        for e in ka["E_over_3_pow_tau"]:
            if e["tau"] in {1, 2, 5, 10, 20, 50, 100, 500, 1000, 5000, 10000}:
                lines.append(f"      tau={e['tau']:5d}: {e['E_over_3_pow_tau']}")
    lines.append("")

    lines.append(f"[Section 9.1] Method C (mpmath prec=53, completely unscaled, tau=0..{N_STEPS_C})")
    for lbl in ["I0", "I1"]:
        rc = res_C[lbl]
        lines.append(f"  [{lbl}] steps={rc['steps_completed']}, elapsed={rc['elapsed_sec']:.2f}s, "
                     f"nz_mismatch_count={rc['nz_mismatch_count']}, "
                     f"max_rel_diff_B_vs_C={rc['max_rel_diff_overall']:.6e} (at tau={rc['max_rel_diff_tau']}), "
                     f"first_diff_gt_1e12={rc['first_diff_gt_1e12']}")
        lines.append("    tau | nz_C | nz_B | log2_max       | log2_min_nz    | max_rel_diff_B_vs_C")
        for row in rc["rows"]:
            if row["tau"] in {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 50, 100, 200, 300} or row["tau"] == rc["max_rel_diff_tau"]:
                lmax = f"{row['log2_max']:14.4f}" if row["log2_max"] is not None else "          None"
                lmin = f"{row['log2_min_nz']:14.4f}" if row["log2_min_nz"] is not None else "          None"
                lines.append(f"    {row['tau']:3d} | {row['nz_C']:4d} | {row['nz_B']:4d} | {lmax} | {lmin} | {row['max_rel_diff_B_vs_C']:.6e}")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    print(f"ALL DONE in {json_out['elapsed_sec']:.2f}s")
    print(f"Saved: {OUT_TXT}")
    print(f"Saved: {OUT_JSON}")
    print(f"Saved: {OUT_NPZ}")


if __name__ == "__main__":
    main()
