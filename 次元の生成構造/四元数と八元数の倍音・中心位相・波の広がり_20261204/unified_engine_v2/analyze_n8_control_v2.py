#!/usr/bin/env python3
"""
Strict Verification & Analysis Script for N=8 Control Experiment (Unified Engine v2.0).

Checks:
  1. Exact integer Tri(O8) comparison for I0 (tau = 0..8) against prec=256 and prec=512.
  2. E(tau)/3^tau convergence to (1/2) * log2(6) at high precision (mpmath dps=200).
  3. Two-precision comparison (prec=256 vs prec=512) for both I0 and I1.
  4. Thread-count determinism (threads=8 vs threads=1, byte-for-byte comparison).
  5. Symmetry audit of I1 under all 96 signed-permutation automorphisms fixing e0, e1:
       - max ||g*M - M|| / ||M|| at saved snapshots
       - energy distribution across indices 0..7 (3 pairs: (2,3), (4,5), (6,7))
       - double-exponential decay diagnosis of min_nz_abs_log2
"""

import hashlib
import itertools
import json
import math
import os
import sys
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RUN_BASE = os.path.join(SCRIPT_DIR, "runs", "n8_control_v2_0")
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

import tri_engine_io as teio
from bm_product_algebra_tables_v0 import make_mult_table


def tri_exact_int(T):
    N = len(T)
    X = [[[[0] * N for _ in range(N)] for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for p in range(N):
            for q in range(N):
                a = T[i][p][q]
                if a == 0:
                    continue
                for j in range(N):
                    for r in range(N):
                        b = T[q][j][r]
                        if b != 0:
                            X[i][p][j][r] += a * b
    R = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            for p in range(N):
                for r in range(N):
                    xval = X[i][p][j][r]
                    if xval == 0:
                        continue
                    for k in range(N):
                        c = T[r][p][k]
                        if c != 0:
                            R[i][j][k] += xval * c
    return R


def find_96_automorphisms_O8():
    """Find all signed-permutation automorphisms of O8 fixing e0 and e1."""
    O8 = make_mult_table(8)
    # Build lookup: mult[a][b] = (c, sgn)
    mult = [[None] * 8 for _ in range(8)]
    for a in range(8):
        for b in range(8):
            for c in range(8):
                if O8[a][b][c] != 0:
                    mult[a][b] = (c, O8[a][b][c])
                    break

    # Pairs (2,3), (4,5), (6,7) are the 3 quaternion complements of {0,1}
    # Search all permutations fixing 0, 1 by backtracking on generating elements e2, e4
    auts = []
    for p2 in range(2, 8):
        for s2 in (1, -1):
            # e3 = e1 * e2 => p(3) must match e1 * (s2 e_{p2})
            c3, sg3 = mult[1][p2]
            p3 = c3
            s3 = s2 * sg3
            used = {0, 1, p2, p3}
            rem = [x for x in range(2, 8) if x not in used]
            for p4 in rem:
                for s4 in (1, -1):
                    # e5 = e1*e4, e6 = e2*e4, e7 = e3*e4 (verify with O8 table)
                    # Determine from O8: mult[1][4], mult[2][4], mult[3][4]
                    c_14, sg_14 = mult[1][4]
                    c_24, sg_24 = mult[2][4]
                    c_34, sg_34 = mult[3][4]
                    perm = [0] * 8
                    sgn = [1] * 8
                    perm[0], sgn[0] = 0, 1
                    perm[1], sgn[1] = 1, 1
                    perm[2], sgn[2] = p2, s2
                    perm[3], sgn[3] = p3, s3
                    perm[4], sgn[4] = p4, s4

                    # e_{c_14} = sg_14 * (e1 * e4)
                    t_c, t_s = mult[1][p4]
                    perm[c_14], sgn[c_14] = t_c, sg_14 * s4 * t_s
                    t_c, t_s = mult[p2][p4]
                    perm[c_24], sgn[c_24] = t_c, sg_24 * s2 * s4 * t_s
                    t_c, t_s = mult[p3][p4]
                    perm[c_34], sgn[c_34] = t_c, sg_34 * s3 * s4 * t_s

                    if len(set(perm)) != 8:
                        continue
                    # Verify full automorphism: O8[p(a), p(b), p(c)] * s(a)*s(b)*s(c) == O8[a,b,c]
                    ok = True
                    for a in range(8):
                        for b in range(8):
                            c_orig, sg_orig = mult[a][b]
                            c_img, sg_img = mult[perm[a]][perm[b]]
                            if c_img != perm[c_orig] or sg_img * sgn[a] * sgn[b] != sg_orig * sgn[c_orig]:
                                ok = False
                                break
                        if not ok:
                            break
                    if ok:
                        auts.append((tuple(perm), tuple(sgn)))
    # Deduplicate
    auts = sorted(set(auts))
    return auts


def check_symmetry_snapshot(snap_path, auts, eval_prec=512):
    st = teio.load_tri_state_mpmath(snap_path, eval_prec)
    entries = st["entries"]
    with mpmath.workprec(eval_prec):
        norm_sq = sum(v * v for v in entries.values())
        norm = mpmath.sqrt(norm_sq) if norm_sq > 0 else mpmath.mpf(1)

        max_break = mpmath.mpf(0)
        for perm, sgn in auts:
            diff_sq = mpmath.mpf(0)
            # Collect all touched keys under g and identity
            g_entries = {}
            for (i, j, k), v in entries.items():
                ni, nj, nk = perm[i], perm[j], perm[k]
                ns = sgn[i] * sgn[j] * sgn[k]
                g_entries[(ni, nj, nk)] = v * ns
            all_k = set(entries.keys()) | set(g_entries.keys())
            for key in all_k:
                d = g_entries.get(key, mpmath.mpf(0)) - entries.get(key, mpmath.mpf(0))
                if d != 0:
                    diff_sq += d * d
            rel = mpmath.sqrt(diff_sq) / norm
            if rel > max_break:
                max_break = rel

        # Energy per index i (first axis)
        idx_e = [mpmath.mpf(0)] * 8
        for (i, j, k), v in entries.items():
            idx_e[i] += v * v
        idx_frac = [float(e / norm_sq) if norm_sq > 0 else 0.0 for e in idx_e]
        pair_fracs = {
            "(0,1)": idx_frac[0] + idx_frac[1],
            "(2,3)": idx_frac[2] + idx_frac[3],
            "(4,5)": idx_frac[4] + idx_frac[5],
            "(6,7)": idx_frac[6] + idx_frac[7],
        }
        return {
            "tau": st["tau"],
            "nz": len(entries),
            "max_sym_break": mpmath.nstr(max_break, 10),
            "pair_fracs": {k: round(v, 10) for k, v in pair_fracs.items()},
            "idx_frac": [round(v, 8) for v in idx_frac],
        }


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(65536)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main():
    report = {}
    lines = []
    def log(s=""):
        lines.append(s)
        print(s)

    log("=" * 80)
    log("N=8 Multiprecision Control Experiment Analysis (Unified Engine v2.0)")
    log("=" * 80)

    # 1. Exact integer comparison for I0 (tau = 0..8)
    log("\n[1] Exact Integer Verification (I0, tau = 0..8)")
    T_exact = make_mult_table(8)
    exact_seq = [T_exact]
    for _ in range(8):
        T_exact = tri_exact_int(T_exact)
        exact_seq.append(T_exact)

    int_results = {}
    for label, pbits in [("I0_prec256", 256), ("I0_prec512", 512)]:
        res_rows = []
        with mpmath.workprec(max(pbits + 64, 600)):
            for tau in range(9):
                sp = os.path.join(RUN_BASE, label, "states", f"state_tau_{tau:06d}.tri")
                st = teio.load_tri_state_mpmath(sp, max(pbits + 64, 600))
                E = st["E"]
                max_rel = mpmath.mpf(0)
                exact_ok = True
                for i in range(8):
                    for j in range(8):
                        for k in range(8):
                            ex = exact_seq[tau][i][j][k]
                            mv = st["entries"].get((i, j, k), mpmath.mpf(0))
                            val = mpmath.ldexp(mv, E)
                            if ex == 0:
                                if val != 0:
                                    exact_ok = False
                                    max_rel = mpmath.inf
                            else:
                                diff = abs(val - mpmath.mpf(ex))
                                if diff != 0:
                                    exact_ok = False
                                rel = diff / abs(mpmath.mpf(ex))
                                if rel > max_rel:
                                    max_rel = rel
                res_rows.append({
                    "tau": tau,
                    "E": E,
                    "bit_exact": exact_ok,
                    "max_rel_err": mpmath.nstr(max_rel, 8),
                })
        int_results[label] = res_rows
        log(f"  [{label}]")
        for r in res_rows:
            log(f"    tau={r['tau']}: E={r['E']:5d} | bit_exact={str(r['bit_exact']):5s} | max_rel_err={r['max_rel_err']}")
    report["exact_int_I0"] = int_results

    # 2. E(tau)/3^tau vs (1/2) * log2(6)
    log("\n[2] E(tau)/3^tau vs (1/2)*log2(6) (mpmath dps=200)")
    e_results = {}
    with mpmath.workdps(200):
        target = mpmath.log(6, 2) / 2
        log(f"  target 1/2*log2(6) = {mpmath.nstr(target, 60)}")
        for label in ["I0_prec256", "I0_prec512", "I1_prec256", "I1_prec512"]:
            traj_p = os.path.join(RUN_BASE, label, "trajectory.tsv")
            rows = teio.load_trajectory(traj_p)
            E_list = teio.reconstruct_exact_E(rows, is_pure_tri=True, E0=0)
            last_tau = rows[-1]["tau"]
            E_last = E_list[-1]
            ratio = mpmath.mpf(E_last) / (mpmath.mpf(3) ** last_tau)
            diff = abs(ratio - target)
            digits = float(-mpmath.log10(diff)) if diff > 0 else 999.0
            e_results[label] = {
                "last_tau": last_tau,
                "E_bitlen": E_last.bit_length(),
                "ratio_50": mpmath.nstr(ratio, 50),
                "diff": mpmath.nstr(diff, 10),
                "matching_digits": round(digits, 2),
            }
            log(f"  [{label}] tau={last_tau:4d}: diff={mpmath.nstr(diff, 8):16s} | matching_digits={digits:.2f}")
    report["E_convergence"] = e_results

    # 3. Two-precision comparison (256 vs 512)
    log("\n[3] Two-Precision Verification (256 bit vs 512 bit)")
    cmp_I0 = teio.compare_runs(os.path.join(RUN_BASE, "I0_prec256"), os.path.join(RUN_BASE, "I0_prec512"), 600)
    log(f"  [I0] common_steps={cmp_I0['common_steps']}, first_k_diff={cmp_I0['first_k_diff_tau']}, first_nz_diff={cmp_I0['first_nz_diff_tau']}")
    for s in cmp_I0["snapshots"]:
        if s["tau"] in (0, 5, 10, 50, 100, 200, 500, 1000):
            log(f"    tau={s['tau']:4d}: E_eq={str(s['E_equal']):5s} | nz=({s['nz_a']},{s['nz_b']}) | max_rel_diff={s['max_rel_diff']}")

    # For I1, run_meta.json wasn't written because of mp_exp_t underflow crash; compare trajectories & snapshots directly
    traj_i1_256 = teio.load_trajectory(os.path.join(RUN_BASE, "I1_prec256", "trajectory.tsv"))
    traj_i1_512 = teio.load_trajectory(os.path.join(RUN_BASE, "I1_prec512", "trajectory.tsv"))
    n_c = min(len(traj_i1_256), len(traj_i1_512))
    first_k_diff_i1 = None
    for idx in range(n_c):
        if traj_i1_256[idx]["k_tri"] != traj_i1_512[idx]["k_tri"]:
            first_k_diff_i1 = traj_i1_256[idx]["tau"]
            break
    log(f"  [I1] recorded_steps=(256:{len(traj_i1_256)-1}, 512:{len(traj_i1_512)-1}), first_k_diff_tau={first_k_diff_i1}")

    i1_snap_cmp = []
    with mpmath.workprec(600):
        for tau in [0, 1, 2, 5, 10, 20, 40, 60, 80, 100, 200]:
            pa = os.path.join(RUN_BASE, "I1_prec256", "states", f"state_tau_{tau:06d}.tri")
            pb = os.path.join(RUN_BASE, "I1_prec512", "states", f"state_tau_{tau:06d}.tri")
            if not (os.path.exists(pa) and os.path.exists(pb)):
                continue
            sa = teio.load_tri_state_mpmath(pa, 600)
            sb = teio.load_tri_state_mpmath(pb, 600)
            dE = sa["E"] - sb["E"]
            max_rel = mpmath.mpf(0)
            for key in set(sa["entries"].keys()) | set(sb["entries"].keys()):
                va = mpmath.ldexp(sa["entries"].get(key, mpmath.mpf(0)), dE) if dE != 0 else sa["entries"].get(key, mpmath.mpf(0))
                vb = sb["entries"].get(key, mpmath.mpf(0))
                denom = max(abs(va), abs(vb))
                if denom > 0:
                    r = abs(va - vb) / denom
                    if r > max_rel:
                        max_rel = r
            rec = {"tau": tau, "E_eq": sa["E"] == sb["E"], "nz": (len(sa["entries"]), len(sb["entries"])), "max_rel_diff": mpmath.nstr(max_rel, 10)}
            i1_snap_cmp.append(rec)
            log(f"    tau={tau:4d}: E_eq={str(rec['E_eq']):5s} | nz={rec['nz']} | max_rel_diff={rec['max_rel_diff']}")
    report["two_prec_I0"] = cmp_I0
    report["two_prec_I1"] = {"first_k_diff_tau": first_k_diff_i1, "snapshots": i1_snap_cmp}

    # 4. Thread determinism check
    log("\n[4] Thread Determinism Check (I1_prec256 threads=8 vs threads=1, tau=0..200)")
    det_ok = True
    det_details = []
    for tau in [0, 10, 50, 100, 200]:
        f8 = os.path.join(RUN_BASE, "I1_prec256", "states", f"state_tau_{tau:06d}.tri")
        f1 = os.path.join(RUN_BASE, "I1_prec256_t1", "states", f"state_tau_{tau:06d}.tri")
        h8, h1 = sha256_file(f8), sha256_file(f1)
        same = (h8 == h1)
        det_ok = det_ok and same
        det_details.append({"tau": tau, "byte_identical": same, "sha256": h8[:16]})
        log(f"  tau={tau:3d}: byte_identical={same} (sha256={h8[:16]}...)")
    report["determinism"] = {"all_byte_identical": det_ok, "details": det_details}

    # 5. Symmetry audit (96 automorphisms of O8 fixing e0, e1)
    log("\n[5] 96-Automorphism Symmetry Audit & Pair Distribution for I1")
    auts = find_96_automorphisms_O8()
    log(f"  Verified automorphisms fixing (e0, e1): {len(auts)}")
    sym_report = {}
    for label in ["I1_prec256", "I1_prec512"]:
        log(f"  [{label}]")
        srows = []
        for tau in [0, 1, 2, 10, 20, 40, 60, 80, 100, 200]:
            sp = os.path.join(RUN_BASE, label, "states", f"state_tau_{tau:06d}.tri")
            if not os.path.exists(sp):
                continue
            r = check_symmetry_snapshot(sp, auts, 600)
            srows.append(r)
            pf = r["pair_fracs"]
            log(f"    tau={tau:3d} | nz={r['nz']:3d} | max_break={r['max_sym_break']:16s} | "
                f"(0,1)={pf['(0,1)']:.6f} (2,3)={pf['(2,3)']:.6f} (4,5)={pf['(4,5)']:.6f} (6,7)={pf['(6,7)']:.6f}")
        sym_report[label] = srows
    report["symmetry_I1"] = sym_report

    # 6. Double-exponential decay diagnosis from trajectory.tsv
    log("\n[6] Double-Exponential Decay & Exponent-Limit Diagnosis (I1)")
    decay_diag = {}
    for label, rows in [("I1_prec256", traj_i1_256), ("I1_prec512", traj_i1_512)]:
        # Find first tau where min_nz_abs_log2 < -1000
        onset = None
        for r in rows:
            if r["min_nz_abs_log2"] < -1000.0:
                onset = r["tau"]
                break
        tail = rows[-5:]
        decay_diag[label] = {
            "last_recorded_tau": rows[-1]["tau"],
            "onset_min_lt_m1000_tau": onset,
            "tail_min_nz_abs_log2": [(r["tau"], r["min_nz_abs_log2"]) for r in tail],
        }
        log(f"  [{label}] last_recorded_tau={rows[-1]['tau']}, onset(min_log2<-1000)=tau {onset}")
        for r in tail:
            log(f"    tau={r['tau']:4d}: nz={r['nz']:3d} | min_nz_abs_log2={r['min_nz_abs_log2']:.4f}")
    report["decay_diagnosis"] = decay_diag

    out_txt = os.path.join(RUN_BASE, "analysis_report.txt")
    out_json = os.path.join(RUN_BASE, "analysis_report.json")
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)
    log(f"\nSaved: {out_txt}")
    log(f"Saved: {out_json}")


if __name__ == "__main__":
    main()
