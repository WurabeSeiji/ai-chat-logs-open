#!/usr/bin/env python3
"""
Reusable Strict Verification & Analysis Script for N=8 BigExp Milestone Runs
(10,000 / 20,000 / 100,000 steps).

Usage:
  python3 analyze_n8_bigexp_milestone.py <run_base_dir>
"""

import json
import os
import sys
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PARENT_DIR = os.path.dirname(SCRIPT_DIR)
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, PARENT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from analyze_n8_control_v2 import find_96_automorphisms_O8
from analyze_n8_bigexp_v0_1 import check_symmetry_bigexp


def dir_size_bytes(path: str) -> int:
    total = 0
    for root, _, files in os.walk(path):
        for fn in files:
            total += os.path.getsize(os.path.join(root, fn))
    return total


def measure_dominant_8cell_ratio(snap_path: str, eval_prec: int = 600) -> dict:
    """Measure dominant 8-cell support and j-slice norm ratio ||M_j1||/||M_j0||."""
    st = tbio.load_bigexp_state_mpmath(snap_path, eval_prec)
    entries = st["entries"]
    if not entries:
        return {}
    with mpmath.workprec(eval_prec):
        e_max = max(e for (_, e) in entries.values())
        dom = {k: mpmath.ldexp(m, e - e_max) for k, (m, e) in entries.items() if e >= e_max - 20}
        # Norm per j slice
        j_norms = {}
        for (i, j, k), v in dom.items():
            j_norms[j] = j_norms.get(j, mpmath.mpf(0)) + v * v
        j_norms = {j: mpmath.sqrt(s) for j, s in sorted(j_norms.items())}
        ratio_str = None
        if 0 in j_norms and 1 in j_norms and j_norms[0] > 0:
            ratio_str = mpmath.nstr(j_norms[1] / j_norms[0], 20)
        used_idx = sorted(set(x for key in dom.keys() for x in key))
        return {
            "dom_nz": len(dom),
            "used_indices": used_idx,
            "j_slice_norm_ratio_1_over_0": ratio_str,
        }


def main():
    if len(sys.argv) < 2:
        print("Usage: python3 analyze_n8_bigexp_milestone.py <run_base_dir>")
        sys.exit(1)

    run_base = os.path.abspath(sys.argv[1])
    report = {"run_base": run_base}
    lines = []

    def log(s=""):
        lines.append(s)
        print(s)

    log("=" * 84)
    log(f"N=8 BigExp Milestone Analysis: {os.path.basename(run_base)}")
    log("=" * 84)

    # 1. Runtime & Disk Usage & E(tau)/3^tau convergence
    log("\n[1] Runtime, Disk Usage, and E(tau)/3^tau vs (1/2)*log2(6) (mpmath dps=200)")
    perf_res = {}
    with mpmath.workdps(200):
        target = mpmath.log(6, 2) / 2
        for label in ["I0_prec256", "I0_prec512", "I1_prec256", "I1_prec512"]:
            rdir = os.path.join(run_base, label)
            if not os.path.isdir(rdir):
                continue
            with open(os.path.join(rdir, "run_meta.json"), "r", encoding="utf-8") as f:
                meta = json.load(f)
            kv = {}
            with open(os.path.join(rdir, "E_final.txt"), "r", encoding="utf-8") as f:
                for ln in f:
                    if "=" in ln:
                        k, v = ln.strip().split("=", 1)
                        kv[k] = v
            tau_f = int(kv["tau"])
            E_f = int(kv["E_dec"])
            ratio = mpmath.mpf(E_f) / (mpmath.mpf(3) ** tau_f)
            diff = abs(ratio - target)
            digits = float(-mpmath.log10(diff)) if diff > 0 else 999.0
            sz_mb = dir_size_bytes(rdir) / (1024 * 1024)
            perf_res[label] = {
                "final_tau": tau_f,
                "elapsed_sec": meta["elapsed_sec"],
                "disk_mb": round(sz_mb, 3),
                "E_bitlen": E_f.bit_length(),
                "diff": mpmath.nstr(diff, 10),
                "matching_digits": round(digits, 2),
                "status": meta["stopped_reason"],
            }
            log(f"  [{label}] tau={tau_f:6d} | time={meta['elapsed_sec']:7.3f}s | disk={sz_mb:6.2f} MB | "
                f"E_bits={E_f.bit_length():6d} | diff={mpmath.nstr(diff, 8):15s} | digits={digits:.2f}")
    report["performance_and_E"] = perf_res

    # 2. Two-precision comparison
    log("\n[2] Two-Precision Verification (256 bit vs 512 bit)")
    for tag, da, db in [("I0", "I0_prec256", "I0_prec512"), ("I1", "I1_prec256", "I1_prec512")]:
        pa, pb = os.path.join(run_base, da), os.path.join(run_base, db)
        if not (os.path.isdir(pa) and os.path.isdir(pb)):
            continue
        cmp = tbio.compare_runs(pa, pb, 600)
        report[f"two_prec_{tag}"] = cmp
        log(f"  [{tag}] common_steps={cmp['common_steps']}, first_k_diff={cmp['first_k_diff_tau']}, first_nz_diff={cmp['first_nz_diff_tau']}")
        for s in cmp["snapshots"]:
            log(f"    tau={s['tau']:6d}: E_eq={str(s['E_equal']):5s} | nz=({s['nz_a']},{s['nz_b']}) | max_rel_diff={s['max_rel_diff']}")

    # 3. Symmetry & Dominant 8-cell evolution for I1
    log("\n[3] I1 Symmetry Audit, Exponent Growth & Final 8-Cell Ratio")
    auts = find_96_automorphisms_O8()
    sym_rep = {}
    final_8cell = {}
    for label in ["I1_prec256", "I1_prec512"]:
        rdir = os.path.join(run_base, label)
        if not os.path.isdir(rdir):
            continue
        log(f"  [{label}]")
        st_dir = os.path.join(rdir, "states")
        snaps = sorted(fn for fn in os.listdir(st_dir) if fn.endswith(".tri2"))
        srows = []
        for fn in snaps:
            r = check_symmetry_bigexp(os.path.join(st_dir, fn), auts, 600)
            srows.append(r)
            pf = r["pair_fracs"]
            log(f"    tau={r['tau']:6d} | nz={r['nz']:3d} (dom={r['dom_nz']:3d}) | min_e_bits={r['min_e_bitlen']:6d} | "
                f"break={r['max_sym_break']:15s} | (2,3)={pf['(2,3)']:.4f} (4,5)={pf['(4,5)']:.4f} (6,7)={pf['(6,7)']:.4f}")
        sym_rep[label] = srows

        # Trajectory tail & final 8-cell ratio
        trows = tbio.load_trajectory(os.path.join(rdir, "trajectory.tsv"))
        nz_set = sorted(set(r["nz"] for r in trows[3:]))
        last = trows[-1]
        ratio_info = measure_dominant_8cell_ratio(os.path.join(st_dir, snaps[-1]), 600)
        ratio_info["nz_values_tau_ge_3"] = nz_set
        ratio_info["final_min_e_bitlen"] = last["min_e_bitlen"]
        ratio_info["final_min_e_log10_abs"] = last["min_e_log10_abs"]
        final_8cell[label] = ratio_info
        log(f"    -> nz(tau>=3)={nz_set} | final |e_min| ~ 10^{last['min_e_log10_abs']:.2f} ({last['min_e_bitlen']} bits)")
        log(f"    -> final 8-cell: indices={ratio_info['used_indices']} | ||M1||/||M0|| = {ratio_info['j_slice_norm_ratio_1_over_0']}")

    report["symmetry_I1"] = sym_rep
    report["final_8cell_I1"] = final_8cell

    out_txt = os.path.join(run_base, "analysis_report.txt")
    out_json = os.path.join(run_base, "analysis_report.json")
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)
    log(f"\nSaved: {out_txt}")
    log(f"Saved: {out_json}")


if __name__ == "__main__":
    main()
