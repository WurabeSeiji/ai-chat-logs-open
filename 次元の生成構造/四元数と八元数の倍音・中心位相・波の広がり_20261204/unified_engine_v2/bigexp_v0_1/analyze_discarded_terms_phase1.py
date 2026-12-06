#!/usr/bin/env python3
"""
Phase 1 Investigation of Discarded Terms (Eliminated by Per-Step Norm Normalization):
  [Part A] Multi-tier binary exponent spectra {e_{ijk}(tau)} and hidden algebraic structures
           inside exponentially / doubly-exponentially suppressed sectors (< 10^-324):
             A1: Full 27D J_3(O) collapse (tau=20, 100) — hidden J_off 3-generation structure?
             A2: N=64 critical collapse P4_eps0.270 vs 0.275, 0.280 — 4-class O_8 edge exponent tiers!
             A3: Sedenion S_16 (tau=100, 500, 1000, 256 & 512 bit) — Cayley-Dickson subalgebra tiers!
             A4: N=8 O_8 seeded 100,000 steps & C2 explicit seed N=64 20,000 steps.
  [Part B] Cumulative binary exponent E(tau), per-step scale factor sigma(tau) = log2 ||Tri(T_hat)||,
           effective eigenvalue |lambda_eff| = 2^{sigma_inf}, and cubic Green's function
           G(T_hat_0) = sum_{tau>=1} sigma(tau) / 3^tau across phase transitions & crystals.
"""

from __future__ import annotations
import glob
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

RUNS = os.path.join(SCRIPT_DIR, "runs")
OUT_DIR = os.path.join(RUNS, "discarded_terms_analysis")


def find_state_files(run_dir: str) -> list[str]:
    return sorted(glob.glob(os.path.join(run_dir, "states", "state_tau_*.tri2")))


def cluster_exponents(entries: dict, rel_tol: float = 1e-3, abs_tol: int = 64):
    """
    Group entries {(i,j,k): (m, e)} into discrete exponent tiers based on true log2|val| = e + log2|m|.
    Since e can be 10^250, keep e as Python int!
    """
    items = []
    for k, (m, e) in entries.items():
        if m == 0:
            continue
        # true binary exponent ~ e + log2(|m|)
        lm = float(mpmath.log(abs(m), 2))
        e_eff = e + int(round(lm))
        items.append((e_eff, k, m, e))
    items.sort(key=lambda x: x[0], reverse=True)
    if not items:
        return []

    tiers = []
    cur = [items[0]]
    for it in items[1:]:
        e_prev = cur[-1][0]
        e_cur = it[0]
        gap = abs(e_prev - e_cur)
        scale = max(abs(e_prev), abs(e_cur), 1)
        if gap <= abs_tol or (scale > 10000 and gap < scale * rel_tol):
            cur.append(it)
        else:
            tiers.append(cur)
            cur = [it]
    tiers.append(cur)
    return tiers


def fmt_huge_int(z: int) -> str:
    if z == 0:
        return "0"
    sgn = "-" if z < 0 else "+"
    az = abs(z)
    if az < 10**9:
        return f"{z}"
    # Format as m * 10^k
    b2 = az.bit_length() - 1
    top = az >> max(0, b2 - 60)
    log10_v = (b2 - max(0, b2 - 60)) * math.log10(2.0) + math.log10(float(top))
    k10 = int(math.floor(log10_v))
    mant = 10.0 ** (log10_v - k10)
    return f"{sgn}{mant:.6f}e+{k10}"


def analyze_J3O_suppressed():
    print("=" * 92)
    print("[A1] Full 27D J_3(O) Unseeded Collapse (512-bit): Suppressed Off-Diagonal 3-Gen Sector")
    print("=" * 92)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    _, _, J_off, _ = build_j3o_tensors(O8)
    joff_norm = J_off / np.linalg.norm(J_off)

    rdir = os.path.join(RUNS, "n27_part7_10_j3o", "Jfull_k1_p512")
    res = {}
    for st_p in find_state_files(rdir):
        st = tbio.load_bigexp_state_mpmath(st_p, 576)
        tau = st["tau"]
        tiers = cluster_exponents(st["entries"])
        tier_info = []
        e0_rep = tiers[0][0][0] if tiers else 0
        for ti, grp in enumerate(tiers):
            es = [x[0] for x in grp]
            emax_t, emin_t = max(es), min(es)
            sample_k = [x[1] for x in grp[:5]]
            # Check how many are purely diagonal (0..2) vs off-diagonal (any >= 3)
            n_diag = sum(1 for _, (i, j, k), _, _ in grp if i < 3 and j < 3 and k < 3)
            n_off = len(grp) - n_diag
            tier_info.append({
                "tier": ti,
                "count": len(grp),
                "n_diag": n_diag,
                "n_off": n_off,
                "e_max": fmt_huge_int(emax_t),
                "e_min": fmt_huge_int(emin_t),
                "rel_to_tier0": fmt_huge_int(emax_t - e0_rep),
                "sample_keys": sample_k,
            })

        # Reconstruct ONLY the pure off-diagonal 3-gen block (all i,j,k >= 3, or J_off support!)
        # Wait: J_off has entries with one index in 0..2 and two in 3..26, AND entries with all three in 3..26!
        # Specifically, J_off = J_full - J_diag (where J_diag is i=j=k in 0..2).
        off_items = [(e_eff, idx, m, e) for e_eff, idx, m, e in [x for g in tiers for x in g] if not (idx[0] < 3 and idx[1] < 3 and idx[2] < 3)]
        cos_joff = None
        sub_tiers_off = cluster_exponents({idx: (m, e) for _, idx, m, e in off_items})
        off_tier_summary = []
        with mpmath.workprec(576):
            for sti, sgrp in enumerate(sub_tiers_off):
                emax_s = max(x[3] for x in sgrp)
                arr = np.zeros((27, 27, 27), dtype=np.float64)
                for _, (i, j, k), m, e in sgrp:
                    if e - emax_s >= -200:
                        arr[i, j, k] = float(mpmath.ldexp(m, e - emax_s))
                n_arr = float(np.linalg.norm(arr))
                if n_arr > 0:
                    arr /= n_arr
                ov = abs(float(np.sum(arr * joff_norm)))
                # Check which type of J_off entries live here: (diag, off, off) vs (off1, off2, off3)
                n_1diag = sum(1 for _, (i, j, k), _, _ in sgrp if (i < 3) + (j < 3) + (k < 3) == 1)
                n_0diag = sum(1 for _, (i, j, k), _, _ in sgrp if (i < 3) + (j < 3) + (k < 3) == 0)
                off_tier_summary.append({
                    "sub_tier": sti,
                    "count": len(sgrp),
                    "n_1diag_2off": n_1diag,
                    "n_3off_octonion": n_0diag,
                    "e_rep": fmt_huge_int(sgrp[0][0]),
                    "overlap_with_Joff": round(ov, 8),
                })

        # Also compare pure 3-off block (i,j,k >= 3: the 3-generation octonion Freudenthal product!)
        J3off_ref = J_off.copy()
        J3off_ref[:3, :, :] = 0; J3off_ref[:, :3, :] = 0; J3off_ref[:, :, :3] = 0
        J3off_ref /= np.linalg.norm(J3off_ref)
        pure3_items = [(idx, m, e) for _, idx, m, e in off_items if idx[0] >= 3 and idx[1] >= 3 and idx[2] >= 3]
        cos_pure3 = 0.0
        if pure3_items:
            with mpmath.workprec(576):
                em3 = max(e for _, _, e in pure3_items)
                arr3 = np.zeros((27, 27, 27), dtype=np.float64)
                for (i, j, k), m, e in pure3_items:
                    if e - em3 >= -200:
                        arr3[i, j, k] = float(mpmath.ldexp(m, e - em3))
                if np.linalg.norm(arr3) > 0:
                    arr3 /= np.linalg.norm(arr3)
                    cos_pure3 = abs(float(np.sum(arr3 * J3off_ref)))

        res[str(tau)] = {
            "tiers": tier_info,
            "off_sub_tiers": off_tier_summary,
            "pure_3gen_block_cosine_with_initial": round(cos_pure3, 10),
        }
        print(f"  tau={tau}: total_nz={len(st['entries'])}, n_tiers={len(tiers)}, pure_3gen_cosine={cos_pure3:.10f}")
        for t in tier_info:
            print(f"    Tier {t['tier']}: count={t['count']:4d} (diag={t['n_diag']}, off={t['n_off']}) e=[{t['e_min']}, {t['e_max']}]")
        for ot in off_tier_summary:
            print(f"      Off-SubTier {ot['sub_tier']}: count={ot['count']:4d} (1diag={ot['n_1diag_2off']}, 3off={ot['n_3off_octonion']}) e={ot['e_rep']} ov_Joff={ot['overlap_with_Joff']}")
    return res


def analyze_S16_tiers():
    print("\n" + "=" * 92)
    print("[A3] Sedenion S_16 (tau=100, 500, 1000, 256 & 512 bit): Subalgebra Exponent Tiers")
    print("=" * 92)
    res = {}
    for prec in (256, 512):
        rdir = os.path.join(RUNS, "deferred_B_supplement", f"S16_1000_p{prec}")
        res[str(prec)] = {}
        for tau in (100, 500, 1000):
            p = os.path.join(rdir, "states", f"state_tau_{tau:06d}.tri2")
            st = tbio.load_bigexp_state_mpmath(p, prec + 64)
            tiers = cluster_exponents(st["entries"], rel_tol=1e-4, abs_tol=32)
            t_list = []
            # Ratios between negative exponents if multiple tiers exist
            e_reps = [grp[0][0] for grp in tiers]
            e_base = e_reps[1] if len(e_reps) > 1 and e_reps[1] != 0 else 1
            for ti, grp in enumerate(tiers):
                er = grp[0][0]
                # Ratio er / e_base using high-precision integer division
                ratio_to_t1 = float(mpmath.mpf(er) / mpmath.mpf(e_base)) if (ti >= 1 and e_base != 0) else 0.0
                # Classify indices in 0..15: {0}, {1..7}, {8}, {9..15}
                def cls16(idx):
                    def c1(a):
                        if a == 0: return "0"
                        if a < 8: return "O"
                        if a == 8: return "8"
                        return "S"
                    return "".join(c1(x) for x in idx)
                cls_counts = {}
                for _, idx, _, _ in grp:
                    lb = cls16(idx)
                    cls_counts[lb] = cls_counts.get(lb, 0) + 1
                t_list.append({
                    "tier": ti,
                    "count": len(grp),
                    "e_rep": fmt_huge_int(er),
                    "ratio_to_tier1": round(ratio_to_t1, 10),
                    "classes": cls_counts,
                })
            res[str(prec)][str(tau)] = t_list
            print(f"  S_16 p={prec} tau={tau}: {len(t_list)} tiers")
            for t in t_list[:8]:
                print(f"    Tier {t['tier']}: count={t['count']:3d} e={t['e_rep']:>16s} ratio_t1={t['ratio_to_tier1']:.8f} classes={t['classes']}")
    return res


def analyze_N64_collapse_shells():
    print("\n" + "=" * 92)
    print("[A2] N=64 Critical Collapse (P4_eps0.270 vs 0.275, 0.280, 512-bit): 4-Class O_8 Edge Tiers")
    print("=" * 92)
    O8 = np.array(make_mult_table(8), dtype=np.int64)
    res = {}
    for eps_s in ("0.16", "0.270", "0.275", "0.280"):
        rdir = os.path.join(RUNS, "n64_stage2_3_probes", f"P4_eps{eps_s}_p512")
        files = find_state_files(rdir)
        if not files:
            continue
        p_last = files[-1]
        st = tbio.load_bigexp_state_mpmath(p_last, 576)
        tau = st["tau"]
        # Group by outer O_8 edge (A, B, C) = (i//8, j//8, k//8): find max exponent on each (A, B, C)!
        edge_max_e = {}
        for (i, j, k), (m, e) in st["entries"].items():
            if m == 0:
                continue
            abc = (i // 8, j // 8, k // 8)
            ee = e + int(round(float(mpmath.log(abs(m), 2))))
            if abc not in edge_max_e or ee > edge_max_e[abc]:
                edge_max_e[abc] = ee

        # Classify outer edges into the 4 O_8 classes + non-O_8 edges:
        cls_e = {"000_center": [], "m0m_far_self": [], "0mm_mm0_radial": [], "mnp_tangent": [], "non_O8": []}
        for (A, B, C), ee in edge_max_e.items():
            if A == 0 and B == 0 and C == 0:
                cls_e["000_center"].append(ee)
            elif O8[A, B, C] != 0:
                if B == 0 and A == C and A >= 1:
                    cls_e["m0m_far_self"].append(ee)
                elif (A == 0 and B == C and B >= 1) or (C == 0 and A == B and A >= 1):
                    cls_e["0mm_mm0_radial"].append(ee)
                else:
                    cls_e["mnp_tangent"].append(ee)
            else:
                cls_e["non_O8"].append(ee)

        summary_cls = {}
        # Reference non-center max exponent for ratio comparison
        e_rad_rep = max(cls_e["0mm_mm0_radial"]) if cls_e["0mm_mm0_radial"] else 0
        for cname, elist in cls_e.items():
            if not elist:
                summary_cls[cname] = {"count": 0}
            else:
                emax_c, emin_c = max(elist), min(elist)
                rat = float(mpmath.mpf(emax_c) / mpmath.mpf(e_rad_rep)) if (e_rad_rep != 0 and emax_c != 0) else 0.0
                summary_cls[cname] = {
                    "count": len(elist),
                    "e_max": fmt_huge_int(emax_c),
                    "e_min": fmt_huge_int(emin_c),
                    "spread_bits": fmt_huge_int(emax_c - emin_c),
                    "ratio_to_radial": round(rat, 8),
                }
        res[eps_s] = {"tau": tau, "total_nz": len(st["entries"]), "outer_edges_active": len(edge_max_e), "classes": summary_cls}
        print(f"  eps={eps_s} (tau={tau}, nz={len(st['entries'])}, active_outer_edges={len(edge_max_e)}):")
        for cname, info in summary_cls.items():
            if info["count"] > 0:
                print(f"    {cname:16s}: n={info['count']:3d} e_max={info['e_max']:>16s} spread={info['spread_bits']:>12s} ratio_to_radial={info['ratio_to_radial']:.6f}")
    return res


def compute_scale_and_green(traj_path: str):
    """
    From trajectory.tsv of a pure-Tri run, extract:
      - l0 = norm_log2(0)
      - sigma(tau) = k_tri(tau) + norm_log2(tau) - 3 * norm_log2(tau - 1) = log2 ||Tri(T_hat_{tau-1})||
      - G_hat = sum_{tau>=1} sigma(tau) / 3^tau  (scale-invariant cubic Green potential on unit sphere!)
      - G_raw = l0 + G_hat                        (lim_{tau->inf} 3^{-tau} log2 ||T_tau^{raw}||)
      - R_crit = 2^{-G_hat}                       (critical initial norm ||T_0|| where raw norm neither explodes to inf nor collapses to 0!)
    """
    rows = tbio.load_trajectory(traj_path)
    if len(rows) < 2:
        return {}
    l0 = rows[0]["norm_log2"]
    sigmas = []
    with mpmath.workprec(256):
        g_hat = mpmath.mpf(0)
        pow3 = mpmath.mpf(1)
        for idx in range(1, len(rows)):
            r_prev = rows[idx - 1]
            r_cur = rows[idx]
            kt = int(r_cur["k_tri"])
            sig = float(kt) + r_cur["norm_log2"] - 3.0 * r_prev["norm_log2"]
            sigmas.append(sig)
            pow3 *= 3
            g_hat += mpmath.mpf(sig) / pow3
        r_crit = float(mpmath.power(2, -g_hat))
        g_hat_f = float(g_hat)
    tail = sigmas[-min(10, len(sigmas)):]
    sig_inf = float(np.mean(tail))
    lam_eff = 2.0 ** sig_inf
    return {
        "steps": len(sigmas),
        "l0": round(l0, 10),
        "sigma_1": round(sigmas[0], 10),
        "sigma_tail_mean": round(sig_inf, 10),
        "sigma_tail_std": round(float(np.std(tail)), 10),
        "lambda_eff_asymp": round(lam_eff, 10),
        "G_hat_unit_sphere": round(g_hat_f, 12),
        "G_raw": round(l0 + g_hat_f, 12),
        "R_crit_escape_norm": round(r_crit, 10),
        "sigma_series_head20": [round(x, 6) for x in sigmas[:20]],
    }


def analyze_scale_and_green_all():
    print("\n" + "=" * 92)
    print("[Part B] Cubic Green's Function G(T_hat_0), Critical Escape Norm R_crit, & Scale Jumps")
    print("=" * 92)
    targets = [
        ("N=8 O8+1e-3 (100k steps)", os.path.join(RUNS, "n8_control_bigexp_100000", "p512", "trajectory.tsv")),
        ("N=16 S16 pure (1000 steps, 512b)", os.path.join(RUNS, "deferred_B_supplement", "S16_1000_p512", "trajectory.tsv")),
        ("N=27 J_off pure (200 steps, 512b)", os.path.join(RUNS, "n27_part7_10_j3o", "Joff_k1_p512", "trajectory.tsv")),
        ("N=27 J_full collapse (100 steps, 512b)", os.path.join(RUNS, "n27_part7_10_j3o", "Jfull_k1_p512", "trajectory.tsv")),
        ("N=64 O8xO8+1e-4 precip H (200 steps, 512b)", os.path.join(RUNS, "deferred_B_supplement", "H_precip_p512", "trajectory.tsv")),
        ("N=64 C1 natural Case2 (20k steps, 512b)", os.path.join(RUNS, "n64_long_20000", "C1_natural_case2_20000_p512", "trajectory.tsv")),
        ("N=64 C2 explicit seed (20k steps, 512b)", os.path.join(RUNS, "n64_long_20000", "C2_explicit_seed_20000_p512", "trajectory.tsv")),
        ("N=64 P4 eps=0.16 (non-collapse, 512b)", os.path.join(RUNS, "n64_stage2_3_probes", "P4_eps0.16_p512", "trajectory.tsv")),
        ("N=64 P4 eps=0.270 (sub-critical, 512b)", os.path.join(RUNS, "n64_stage2_3_probes", "P4_eps0.270_p512", "trajectory.tsv")),
        ("N=64 P4 eps=0.275 (super-critical, 512b)", os.path.join(RUNS, "n64_stage2_3_probes", "P4_eps0.275_p512", "trajectory.tsv")),
        ("N=64 P4 eps=0.280 (super-critical, 512b)", os.path.join(RUNS, "n64_stage2_3_probes", "P4_eps0.280_p512", "trajectory.tsv")),
    ]
    res = {}
    for label, tp in targets:
        if not os.path.exists(tp):
            # Try finding trajectory.tsv inside subdir if needed
            cand = glob.glob(os.path.join(os.path.dirname(tp), "*", "trajectory.tsv"))
            if cand:
                tp = cand[0]
            else:
                print(f"  [skip missing] {label}: {tp}")
                continue
        info = compute_scale_and_green(tp)
        res[label] = info
        print(
            f"  {label:42s} | st={info['steps']:6d} | sig_inf={info['sigma_tail_mean']:+10.6f} "
            f"(|lam_eff|={info['lambda_eff_asymp']:.8f}) | G_hat={info['G_hat_unit_sphere']:+10.7f} | R_crit={info['R_crit_escape_norm']:.7f}"
        )
    return res


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    r_j3o = analyze_J3O_suppressed()
    r_s16 = analyze_S16_tiers()
    r_n64 = analyze_N64_collapse_shells()
    r_green = analyze_scale_and_green_all()

    out_json = os.path.join(OUT_DIR, "phase1_discarded_terms_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(
            {
                "A1_J3O_suppressed": r_j3o,
                "A3_S16_tiers": r_s16,
                "A2_N64_collapse_shells": r_n64,
                "PartB_Green_and_Scale": r_green,
            },
            f,
            indent=2,
            ensure_ascii=False,
        )
    print(f"\nSaved {out_json}")


if __name__ == "__main__":
    main()
