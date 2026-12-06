#!/usr/bin/env python3
"""
Strict Verification & Analysis Script for N=8 Control Experiment
on Unlimited-Exponent Engine (bigexp_v0_1).
"""

import hashlib
import json
import os
import sys
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RUN_BASE = os.path.join(SCRIPT_DIR, "runs", "n8_control_bigexp_v0_1")
PARENT_DIR = os.path.dirname(SCRIPT_DIR)
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, PARENT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from analyze_n8_control_v2 import tri_exact_int, find_96_automorphisms_O8, sha256_file
from bm_product_algebra_tables_v0 import make_mult_table


def check_symmetry_bigexp(snap_path: str, auts, eval_prec: int = 600) -> dict:
    st = tbio.load_bigexp_state_mpmath(snap_path, eval_prec)
    entries = st["entries"]
    with mpmath.workprec(eval_prec):
        if not entries:
            return {"tau": st["tau"], "nz": 0, "max_sym_break": "0.0", "pair_fracs": {}}
        e_max = max(e for (_, e) in entries.values())
        # Relative norm^2 (shift by -e_max; components with e_max - e > eval_prec//2 + 64 contribute 0 to norm)
        sq_guard = eval_prec // 2 + 64

        def rel_val(m, e):
            de = e - e_max
            if de < -sq_guard:
                return mpmath.mpf(0)
            return mpmath.ldexp(m, de)

        rel_map = {k: rel_val(m, e) for k, (m, e) in entries.items()}
        norm_sq = sum(v * v for v in rel_map.values())
        norm = mpmath.sqrt(norm_sq) if norm_sq > 0 else mpmath.mpf(1)

        max_break = mpmath.mpf(0)
        for perm, sgn in auts:
            diff_sq = mpmath.mpf(0)
            g_map = {}
            for (i, j, k), v in rel_map.items():
                if v == 0:
                    continue
                ni, nj, nk = perm[i], perm[j], perm[k]
                ns = sgn[i] * sgn[j] * sgn[k]
                g_map[(ni, nj, nk)] = v * ns
            for key in set(rel_map.keys()) | set(g_map.keys()):
                d = g_map.get(key, mpmath.mpf(0)) - rel_map.get(key, mpmath.mpf(0))
                if d != 0:
                    diff_sq += d * d
            rel = mpmath.sqrt(diff_sq) / norm
            if rel > max_break:
                max_break = rel

        idx_e = [mpmath.mpf(0)] * 8
        for (i, j, k), v in rel_map.items():
            idx_e[i] += v * v
        idx_frac = [float(e / norm_sq) if norm_sq > 0 else 0.0 for e in idx_e]
        pair_fracs = {
            "(0,1)": round(idx_frac[0] + idx_frac[1], 10),
            "(2,3)": round(idx_frac[2] + idx_frac[3], 10),
            "(4,5)": round(idx_frac[4] + idx_frac[5], 10),
            "(6,7)": round(idx_frac[6] + idx_frac[7], 10),
        }

        # Count dominant components (e >= e_max - 20) and min exponent
        dom_cnt = sum(1 for (_, e) in entries.values() if e >= e_max - 20)
        min_e = min(e for (_, e) in entries.values())
        return {
            "tau": st["tau"],
            "nz": len(entries),
            "dom_nz": dom_cnt,
            "min_e_bitlen": min_e.bit_length(),
            "min_e_sign": -1 if min_e < 0 else (1 if min_e > 0 else 0),
            "max_sym_break": mpmath.nstr(max_break, 10),
            "pair_fracs": pair_fracs,
        }


def main():
    report = {}
    lines = []

    def log(s=""):
        lines.append(s)
        print(s)

    log("=" * 84)
    log("N=8 Unlimited-Exponent Control Experiment Analysis (bigexp_v0_1, 1000 steps)")
    log("=" * 84)

    # 1. Exact integer check for I0 (tau = 0..8)
    log("\n[1] Exact Integer Verification (I0, tau = 0..8)")
    T_ex = make_mult_table(8)
    exact_seq = [T_ex]
    for _ in range(8):
        T_ex = tri_exact_int(T_ex)
        exact_seq.append(T_ex)

    int_res = {}
    for label, pbits in [("I0_prec256", 256), ("I0_prec512", 512)]:
        rows = []
        with mpmath.workprec(max(pbits + 64, 600)):
            for tau in range(9):
                sp = os.path.join(RUN_BASE, label, "states", f"state_tau_{tau:06d}.tri2")
                st = tbio.load_bigexp_state_mpmath(sp, max(pbits + 64, 600))
                E = st["E"]
                max_rel = mpmath.mpf(0)
                exact_ok = True
                for i in range(8):
                    for j in range(8):
                        for k in range(8):
                            ex = exact_seq[tau][i][j][k]
                            if (i, j, k) in st["entries"]:
                                m, e = st["entries"][(i, j, k)]
                                val = mpmath.ldexp(m, e + E)
                            else:
                                val = mpmath.mpf(0)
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
                rows.append({"tau": tau, "E": E, "bit_exact": exact_ok, "max_rel_err": mpmath.nstr(max_rel, 8)})
        int_res[label] = rows
        log(f"  [{label}]")
        for r in rows:
            log(f"    tau={r['tau']}: E={r['E']:5d} | bit_exact={str(r['bit_exact']):5s} | max_rel_err={r['max_rel_err']}")
    report["exact_int_I0"] = int_res

    # 2. E(1000)/3^1000 vs (1/2)*log2(6)
    log("\n[2] E(1000)/3^1000 vs (1/2)*log2(6) (mpmath dps=200)")
    e_res = {}
    with mpmath.workdps(200):
        target = mpmath.log(6, 2) / 2
        for label in ["I0_prec256", "I0_prec512", "I1_prec256", "I1_prec512"]:
            ef_path = os.path.join(RUN_BASE, label, "E_final.txt")
            kv = {}
            with open(ef_path, "r", encoding="utf-8") as f:
                for ln in f:
                    if "=" in ln:
                        k, v = ln.strip().split("=", 1)
                        kv[k] = v
            tau_f = int(kv["tau"])
            E_f = int(kv["E_dec"])
            ratio = mpmath.mpf(E_f) / (mpmath.mpf(3) ** tau_f)
            diff = abs(ratio - target)
            digits = float(-mpmath.log10(diff)) if diff > 0 else 999.0
            e_res[label] = {
                "tau": tau_f,
                "E_bitlen": E_f.bit_length(),
                "diff": mpmath.nstr(diff, 10),
                "matching_digits": round(digits, 2),
            }
            log(f"  [{label}] tau={tau_f:4d} | E_bitlen={E_f.bit_length():4d} | diff={mpmath.nstr(diff, 8):16s} | matching_digits={digits:.2f}")
    report["E_convergence"] = e_res

    # 3. Two-precision comparison (256 vs 512)
    log("\n[3] Two-Precision Verification (256 bit vs 512 bit, all 1000 steps)")
    for tag, da, db in [
        ("I0", "I0_prec256", "I0_prec512"),
        ("I1", "I1_prec256", "I1_prec512"),
    ]:
        cmp = tbio.compare_runs(os.path.join(RUN_BASE, da), os.path.join(RUN_BASE, db), 600)
        report[f"two_prec_{tag}"] = cmp
        log(f"  [{tag}] common_steps={cmp['common_steps']}, first_k_diff={cmp['first_k_diff_tau']}, first_nz_diff={cmp['first_nz_diff_tau']}")
        for s in cmp["snapshots"]:
            if s["tau"] in (0, 5, 10, 50, 100, 200, 500, 1000):
                log(f"    tau={s['tau']:4d}: E_eq={str(s['E_equal']):5s} | nz=({s['nz_a']},{s['nz_b']}) | max_rel_diff={s['max_rel_diff']}")

    # 4. Thread determinism check
    log("\n[4] Thread Determinism Check (I1_prec256 threads=8 vs threads=1, tau=0..200)")
    det_ok = True
    det_list = []
    for tau in [0, 10, 50, 100, 200]:
        f8 = os.path.join(RUN_BASE, "I1_prec256", "states", f"state_tau_{tau:06d}.tri2")
        f1 = os.path.join(RUN_BASE, "I1_prec256_t1", "states", f"state_tau_{tau:06d}.tri2")
        h8, h1 = sha256_file(f8), sha256_file(f1)
        same = (h8 == h1)
        det_ok = det_ok and same
        det_list.append({"tau": tau, "byte_identical": same, "sha256": h8[:16]})
        log(f"  tau={tau:3d}: byte_identical={same} (sha256={h8[:16]}...)")
    report["determinism"] = {"all_byte_identical": det_ok, "details": det_list}

    # 5. Symmetry audit & 1000-step evolution of I1
    log("\n[5] 96-Automorphism Symmetry Audit & Full 1000-Step Evolution (I1)")
    auts = find_96_automorphisms_O8()
    sym_rep = {}
    for label in ["I1_prec256", "I1_prec512"]:
        log(f"  [{label}]")
        srows = []
        for tau in [0, 1, 2, 10, 20, 40, 60, 80, 100, 200, 500, 1000]:
            sp = os.path.join(RUN_BASE, label, "states", f"state_tau_{tau:06d}.tri2")
            r = check_symmetry_bigexp(sp, auts, 600)
            srows.append(r)
            pf = r["pair_fracs"]
            log(f"    tau={tau:4d} | nz={r['nz']:3d} (dom={r['dom_nz']:3d}) | min_e_bits={r['min_e_bitlen']:4d} | "
                f"break={r['max_sym_break']:15s} | (2,3)={pf['(2,3)']:.4f} (4,5)={pf['(4,5)']:.4f} (6,7)={pf['(6,7)']:.4f}")
        sym_rep[label] = srows
    report["symmetry_I1"] = sym_rep

    # 6. Tail exponent growth at tau=1000
    log("\n[6] Double-Exponential Decay at tau=1000 (no underflow / no crash)")
    tail_rep = {}
    for label in ["I1_prec256", "I1_prec512"]:
        rows = tbio.load_trajectory(os.path.join(RUN_BASE, label, "trajectory.tsv"))
        nz_set = sorted(set(r["nz"] for r in rows[3:]))
        last = rows[-1]
        tail_rep[label] = {
            "nz_values_tau_ge_3": nz_set,
            "tau_1000": last,
        }
        log(f"  [{label}] nz(tau>=3)={nz_set} | tau=1000: min_e_sign={last['min_e_sign']}, "
            f"min_e_bitlen={last['min_e_bitlen']} bits (|e_min| ~ 10^{last['min_e_log10_abs']:.2f})")
    report["tail_decay"] = tail_rep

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
