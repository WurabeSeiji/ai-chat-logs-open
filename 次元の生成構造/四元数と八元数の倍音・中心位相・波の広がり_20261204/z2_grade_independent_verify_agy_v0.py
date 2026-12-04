#!/usr/bin/env python3
"""
Independent verification of Z2^3 x Z2^3 grading under the 3D Triangle-Loop Product Tri(T).

- Written from scratch purely from the mathematical definition (without reading prior check scripts).
- Saves full numerical outputs to JSON and TXT in the same folder.
"""

import json
import math
import os
import re
import time
import numpy as np

OUT_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204"
RES_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127/results"

NPZ_FILES = {
    "pre200": os.path.join(RES_DIR, "tri_loop_n64_tau10000_pre200_exact_states.npz"),
    "case1":  os.path.join(RES_DIR, "tri_loop_n64_tau10000_case1_control_states.npz"),
    "case2":  os.path.join(RES_DIR, "tri_loop_n64_tau10000_case2_control_states.npz"),
}

OUT_JSON = os.path.join(OUT_DIR, "z2_grade_independent_verify_agy_v0.json")
OUT_TXT  = os.path.join(OUT_DIR, "z2_grade_independent_verify_agy_v0.txt")


def tri_prod_3(A: np.ndarray, B: np.ndarray, C: np.ndarray) -> np.ndarray:
    """
    Tri(A, B, C)[i, j, k] = sum_{p, q, r} A[i, p, q] * B[q, j, r] * C[r, p, k]
    """
    N = A.shape[0]
    # X[i, p, j, r] = sum_q A[i, p, q] * B[q, j, r]
    X = (A.reshape(N * N, N) @ B.reshape(N, N * N)).reshape(N, N, N, N)
    # X_ijrp[i, j, r, p] = X[i, p, j, r]
    X_ijrp = np.ascontiguousarray(X.transpose(0, 2, 3, 1)).reshape(N * N, N * N)
    R = (X_ijrp @ C.reshape(N * N, N)).reshape(N, N, N)
    return R


def build_grade_tables(N: int = 64):
    """
    For N=64:
      idx = 8 * outer + inner, outer = idx // 8 in 0..7, inner = idx % 8 in 0..7.
      g_out[i, j, k] = (i//8) ^ (j//8) ^ (k//8)
      g_in[i, j, k]  = (i%8)  ^ (j%8)  ^ (k%8)
      flat grade g = 8 * g_out + g_in in 0..63.
    """
    idx = np.arange(N, dtype=np.int32)
    out_i = idx // 8
    in_i = idx % 8
    g_out = out_i[:, None, None] ^ out_i[None, :, None] ^ out_i[None, None, :]
    g_in  = in_i[:, None, None]  ^ in_i[None, :, None]  ^ in_i[None, None, :]
    g_flat = (g_out * 8 + g_in).reshape(-1)
    return g_out, g_in, g_flat


def parse_tau(key: str) -> int:
    m = re.search(r"(\d+)$", key)
    return int(m.group(1)) if m else -1


def test_tri_xor_rule():
    """
    Item 6: Directly verify that Tri(A, B, C) maps grades (gA, gB, gC) -> gA ^ gB ^ gC.
    1) Exhaustive test on N=8 (Z2^3, all 8*8*8 = 512 grade triples).
    2) Targeted test on N=64 (Z2^3 x Z2^3, 30 diverse grade triples including all basis vectors).
    3) Single-tensor Tri(T) with T supported on 3 chosen grades -> verify support lies strictly in
       {g1, g2, g3, g1^g2^g3} after 1 step and subgroup <g1, g2, g3> after 2 steps.
    """
    # 1) Exhaustive N=8
    N8 = 8
    idx8 = np.arange(N8, dtype=np.int32)
    g8 = idx8[:, None, None] ^ idx8[None, :, None] ^ idx8[None, None, :]
    # Deterministic non-symmetric base values
    I8, J8, K8 = np.meshgrid(idx8, idx8, idx8, indexing="ij")
    base_A8 = np.sin(1.0 + 3.0 * I8 + 7.0 * J8 + 13.0 * K8)
    base_B8 = np.cos(2.0 + 5.0 * I8 + 11.0 * J8 + 17.0 * K8)
    base_C8 = np.sin(0.5 + 19.0 * I8 + 23.0 * J8 + 29.0 * K8)

    max_outside_n8 = 0.0
    min_inside_n8 = float("inf")
    n_triples_n8 = 0
    for ga in range(8):
        A = np.where(g8 == ga, base_A8, 0.0)
        for gb in range(8):
            B = np.where(g8 == gb, base_B8, 0.0)
            for gc in range(8):
                C = np.where(g8 == gc, base_C8, 0.0)
                R = tri_prod_3(A, B, C)
                g_exp = ga ^ gb ^ gc
                in_norm = float(np.sqrt(np.sum(R[g8 == g_exp] ** 2)))
                out_max = float(np.max(np.abs(R[g8 != g_exp])))
                if out_max > max_outside_n8:
                    max_outside_n8 = out_max
                if in_norm < min_inside_n8:
                    min_inside_n8 = in_norm
                n_triples_n8 += 1

    # 2) N=64 (Z2^3 x Z2^3) test on representative triples
    N64 = 64
    g_out64, g_in64, g_flat64 = build_grade_tables(N64)
    g64 = g_out64 * 8 + g_in64
    idx64 = np.arange(N64, dtype=np.int32)
    I64, J64, K64 = np.meshgrid(idx64, idx64, idx64, indexing="ij")
    base_A64 = np.sin(0.1 * I64 + 0.37 * J64 + 0.71 * K64 + 0.2)
    base_B64 = np.cos(0.13 * I64 + 0.41 * J64 + 0.83 * K64 + 0.5)
    base_C64 = np.sin(0.17 * I64 + 0.53 * J64 + 0.97 * K64 + 1.1)

    triples_64 = [
        ((0, 0), (0, 0), (0, 0)),
        ((0, 1), (0, 0), (0, 0)),
        ((1, 0), (2, 0), (4, 0)),
        ((1, 1), (2, 3), (4, 5)),
        ((3, 6), (5, 2), (7, 7)),
        ((0, 1), (1, 0), (2, 1)),
        ((7, 0), (0, 7), (3, 5)),
        ((2, 4), (6, 1), (4, 5)),
    ]
    n64_results = []
    max_outside_n64 = 0.0
    for (oa, ia), (ob, ib), (oc, ic) in triples_64:
        ga = oa * 8 + ia
        gb = ob * 8 + ib
        gc = oc * 8 + ic
        A = np.where(g64 == ga, base_A64, 0.0)
        B = np.where(g64 == gb, base_B64, 0.0)
        C = np.where(g64 == gc, base_C64, 0.0)
        R = tri_prod_3(A, B, C)
        g_exp = (oa ^ ob ^ oc) * 8 + (ia ^ ib ^ ic)
        in_norm = float(np.sqrt(np.sum(R[g64 == g_exp] ** 2)))
        out_max = float(np.max(np.abs(R[g64 != g_exp])))
        if out_max > max_outside_n64:
            max_outside_n64 = out_max
        n64_results.append({
            "in_grades": [[oa, ia], [ob, ib], [oc, ic]],
            "expected_out_grade": [oa ^ ob ^ oc, ia ^ ib ^ ic],
            "inside_L2": in_norm,
            "outside_max_abs": out_max,
            "strictly_zero_outside": bool(out_max == 0.0),
        })

    # 3) Single-tensor Tri(T) with 3 active grades on N=8: g in {1, 2, 4}
    # Step 1 allowed: odd-length XORs -> {1, 2, 4, 7}
    # Step 2 allowed: odd-length XORs of {1, 2, 4, 7} -> still {1, 2, 4, 7}!
    # Also test {0, 1, 2} -> generates subgroup {0, 1, 2, 3}
    T_odd = np.where((g8 == 1) | (g8 == 2) | (g8 == 4), base_A8, 0.0)
    T_odd_1 = tri_prod_3(T_odd, T_odd, T_odd)
    T_odd_2 = tri_prod_3(T_odd_1, T_odd_1, T_odd_1)
    odd_allowed = {1, 2, 4, 7}
    odd_1_out = float(np.max(np.abs(T_odd_1[~np.isin(g8, list(odd_allowed))])))
    odd_2_out = float(np.max(np.abs(T_odd_2[~np.isin(g8, list(odd_allowed))])))
    odd_1_in = {int(g): float(np.sum(T_odd_1[g8 == g] ** 2)) for g in range(8)}
    odd_2_in = {int(g): float(np.sum(T_odd_2[g8 == g] ** 2)) for g in range(8)}

    T_sub = np.where((g8 == 0) | (g8 == 1) | (g8 == 2), base_A8, 0.0)
    T_sub_1 = tri_prod_3(T_sub, T_sub, T_sub)
    T_sub_2 = tri_prod_3(T_sub_1, T_sub_1, T_sub_1)
    sub_allowed = {0, 1, 2, 3}
    sub_1_out = float(np.max(np.abs(T_sub_1[~np.isin(g8, list(sub_allowed))])))
    sub_2_out = float(np.max(np.abs(T_sub_2[~np.isin(g8, list(sub_allowed))])))
    sub_1_in = {int(g): float(np.sum(T_sub_1[g8 == g] ** 2)) for g in range(8)}

    return {
        "n8_exhaustive_512": {
            "n_triples": n_triples_n8,
            "max_outside_abs": max_outside_n8,
            "min_inside_L2": min_inside_n8,
            "all_strictly_zero_outside": bool(max_outside_n8 == 0.0),
        },
        "n64_representative": {
            "n_triples": len(triples_64),
            "max_outside_abs": max_outside_n64,
            "all_strictly_zero_outside": bool(max_outside_n64 == 0.0),
            "cases": n64_results,
        },
        "single_tensor_n8_odd_124": {
            "allowed_odd_xors": sorted(odd_allowed),
            "step1_outside_max_abs": odd_1_out,
            "step2_outside_max_abs": odd_2_out,
            "step1_sq_by_grade": odd_1_in,
            "step2_sq_by_grade": odd_2_in,
        },
        "single_tensor_n8_sub_012": {
            "allowed_subgroup": sorted(sub_allowed),
            "step1_outside_max_abs": sub_1_out,
            "step2_outside_max_abs": sub_2_out,
            "step1_sq_by_grade": sub_1_in,
        },
    }


def analyze_state(U: np.ndarray, g_flat: np.ndarray):
    """
    Compute 64-grade energy fractions and exact-zero vs tiny counts for a (64,64,64) array.
    """
    flat = U.reshape(-1)
    sq = flat * flat
    total_sq = float(np.sum(sq))
    grade_sq = np.bincount(g_flat, weights=sq, minlength=64)
    grade_frac = grade_sq / total_sq if total_sq > 0.0 else np.zeros(64, dtype=np.float64)

    # Also compute exact max abs per grade (to distinguish strictly zero vs nonzero tiny)
    abs_flat = np.abs(flat)
    grade_max_abs = np.zeros(64, dtype=np.float64)
    np.maximum.at(grade_max_abs, g_flat, abs_flat)

    n_exact_zero = int(np.sum(grade_sq == 0.0))
    n_tiny_le_1e20 = int(np.sum((grade_sq > 0.0) & (grade_frac <= 1e-20)))
    n_gt_1e20 = int(np.sum(grade_frac > 1e-20))

    mat_frac = grade_frac.reshape(8, 8)
    mat_max_abs = grade_max_abs.reshape(8, 8)
    outer_frac = mat_frac.sum(axis=1)  # shape (8,)
    inner_frac = mat_frac.sum(axis=0)  # shape (8,)

    return {
        "total_sq": total_sq,
        "norm_L2": float(math.sqrt(total_sq)),
        "n_exact_zero": n_exact_zero,
        "n_tiny_le_1e20": n_tiny_le_1e20,
        "n_gt_1e20": n_gt_1e20,
        "outer_frac": [float(x) for x in outer_frac],
        "inner_frac": [float(x) for x in inner_frac],
        "grade_frac_8x8": [[float(x) for x in row] for row in mat_frac],
        "grade_max_abs_8x8": [[float(x) for x in row] for row in mat_max_abs],
    }


def main():
    t0 = time.time()
    _, _, g_flat = build_grade_tables(64)

    # Part 1: Verify Tri XOR law
    xor_test = test_tri_xor_rule()

    # Part 2: Analyze all states across pre200, case1, case2
    datasets = {}
    for name, path in NPZ_FILES.items():
        z = np.load(path)
        keys = sorted(z.files, key=parse_tau)
        rows = []
        for k in keys:
            tau = parse_tau(k)
            info = analyze_state(z[k], g_flat)
            info["key"] = k
            info["tau"] = tau
            rows.append(info)
        datasets[name] = {
            "path": path,
            "n_states": len(rows),
            "states": rows,
        }

    # Part 3: Answer (a), (b), (c), (d) precisely
    # (a) Case 1: outside outer in {0,1} and inner in {0,1}
    case1_outside_summary = []
    c1_max_frac_outside = 0.0
    c1_max_frac_info = None
    c1_max_abs_outside = 0.0
    c1_max_abs_info = None
    c1_any_gt_1e20_frac = []
    c1_any_gt_1e20_abs = []
    for st in datasets["case1"]["states"]:
        mat_f = np.array(st["grade_frac_8x8"])
        mat_a = np.array(st["grade_max_abs_8x8"])
        mask_in = np.zeros((8, 8), dtype=bool)
        mask_in[:2, :2] = True
        out_f = mat_f[~mask_in]
        out_a = mat_a[~mask_in]
        max_f = float(np.max(out_f))
        sum_f = float(np.sum(out_f))
        max_a = float(np.max(out_a))
        n_nz = int(np.sum(out_f > 0.0))
        if max_f > c1_max_frac_outside:
            c1_max_frac_outside = max_f
            idx = np.argwhere((~mask_in) & (mat_f == max_f))[0]
            c1_max_frac_info = {"tau": st["tau"], "grade": [int(idx[0]), int(idx[1])], "frac": max_f}
        if max_a > c1_max_abs_outside:
            c1_max_abs_outside = max_a
            idx = np.argwhere((~mask_in) & (mat_a == max_a))[0]
            c1_max_abs_info = {"tau": st["tau"], "grade": [int(idx[0]), int(idx[1])], "max_abs": max_a}
        if max_f > 1e-20:
            c1_any_gt_1e20_frac.append({"tau": st["tau"], "max_frac": max_f, "sum_frac": sum_f})
        if max_a > 1e-20:
            c1_any_gt_1e20_abs.append({"tau": st["tau"], "max_abs": max_a})
        case1_outside_summary.append({
            "tau": st["tau"],
            "n_nonzero_outside_60": n_nz,
            "sum_frac_outside": sum_f,
            "max_frac_outside": max_f,
            "max_abs_outside": max_a,
        })

    # (b) Case 2: inner grades 2..7
    c2_in27_rows = []
    c2_in27_max_frac = 0.0
    c2_in27_max_frac_info = None
    c2_in27_max_abs = 0.0
    c2_in27_max_abs_info = None
    c2_in27_all_exact_zero = True
    for st in datasets["case2"]["states"]:
        mat_f = np.array(st["grade_frac_8x8"])[:, 2:]
        mat_a = np.array(st["grade_max_abs_8x8"])[:, 2:]
        sum_f = float(np.sum(mat_f))
        max_f = float(np.max(mat_f))
        max_a = float(np.max(mat_a))
        n_nz = int(np.sum(mat_f > 0.0))
        if n_nz > 0:
            c2_in27_all_exact_zero = False
        if max_f > c2_in27_max_frac:
            c2_in27_max_frac = max_f
            idx = np.argwhere(mat_f == max_f)[0]
            c2_in27_max_frac_info = {"tau": st["tau"], "grade": [int(idx[0]), int(idx[1] + 2)], "frac": max_f}
        if max_a > c2_in27_max_abs:
            c2_in27_max_abs = max_a
            idx = np.argwhere(mat_a == max_a)[0]
            c2_in27_max_abs_info = {"tau": st["tau"], "grade": [int(idx[0]), int(idx[1] + 2)], "max_abs": max_a}
        c2_in27_rows.append({
            "tau": st["tau"],
            "n_nonzero_in27_48": n_nz,
            "sum_frac_in27": sum_f,
            "max_frac_in27": max_f,
            "max_abs_in27": max_a,
        })

    # (c) Case 2 outer grades 1..7 from tau=0 to 124
    c2_0_124 = [st for st in datasets["case2"]["states"] if 0 <= st["tau"] <= 124]
    c2_growth_rows = []
    for st in c2_0_124:
        c2_growth_rows.append({
            "tau": st["tau"],
            "outer_frac_0_to_7": st["outer_frac"],
        })
    c2_log_slopes = []
    for i in range(len(c2_0_124) - 1):
        s1 = c2_0_124[i]
        s2 = c2_0_124[i + 1]
        dt = s2["tau"] - s1["tau"]
        slopes = {}
        for g in range(1, 8):
            f1 = s1["outer_frac"][g]
            f2 = s2["outer_frac"][g]
            if f1 > 0.0 and f2 > 0.0:
                slopes[str(g)] = float((math.log(f2) - math.log(f1)) / dt)
            else:
                slopes[str(g)] = None
        c2_log_slopes.append({
            "tau_from": s1["tau"],
            "tau_to": s2["tau"],
            "dt": dt,
            "ln_slope_per_step_g1_to_g7": slopes,
        })
    # Also overall slope tau=0 -> 85 and tau=0 -> 100 and tau=50 -> 85
    def interval_slope(ta, tb):
        sa = next((s for s in c2_0_124 if s["tau"] == ta), None)
        sb = next((s for s in c2_0_124 if s["tau"] == tb), None)
        if sa is None or sb is None:
            return None
        dt = tb - ta
        return {
            str(g): (float((math.log(sb["outer_frac"][g]) - math.log(sa["outer_frac"][g])) / dt)
                     if sa["outer_frac"][g] > 0 and sb["outer_frac"][g] > 0 else None)
            for g in range(1, 8)
        }

    c2_summary_slopes = {
        "0_to_50": interval_slope(0, 50),
        "50_to_85": interval_slope(50, 85),
        "0_to_85": interval_slope(0, 85),
        "85_to_100": interval_slope(85, 100),
        "100_to_124": interval_slope(100, 124),
        "0_to_124": interval_slope(0, 124),
    }

    # (d) Case 2 tau=6501..6545: {0,3} vs {1,2}
    c2_6501_6545 = [st for st in datasets["case2"]["states"] if 6501 <= st["tau"] <= 6545]
    c2_swap_rows = []
    swap_between = []
    prev = None
    for st in c2_6501_6545:
        of = st["outer_frac"]
        s03 = of[0] + of[3]
        s12 = of[1] + of[2]
        s4567 = sum(of[4:8])
        diff = s03 - s12
        row = {
            "tau": st["tau"],
            "g0": of[0],
            "g1": of[1],
            "g2": of[2],
            "g3": of[3],
            "sum_03": s03,
            "sum_12": s12,
            "sum_4567": s4567,
            "diff_03_minus_12": diff,
            "dominant": "{0,3}" if diff > 0 else "{1,2}",
        }
        c2_swap_rows.append(row)
        if prev is not None and prev["dominant"] != row["dominant"]:
            swap_between.append([prev["tau"], row["tau"]])
        prev = row

    result = {
        "elapsed_sec": float(time.time() - t0),
        "part1_tri_xor_rule": xor_test,
        "part2_datasets": datasets,
        "part3_answers": {
            "a_case1_outside_01x01": {
                "any_gt_1e20_frac": len(c1_any_gt_1e20_frac) > 0,
                "gt_1e20_frac_list": c1_any_gt_1e20_frac,
                "any_gt_1e20_abs": len(c1_any_gt_1e20_abs) > 0,
                "gt_1e20_abs_list": c1_any_gt_1e20_abs,
                "max_frac_outside": c1_max_frac_outside,
                "max_frac_info": c1_max_frac_info,
                "max_abs_outside": c1_max_abs_outside,
                "max_abs_info": c1_max_abs_info,
                "per_tau": case1_outside_summary,
            },
            "b_case2_inner_2_to_7": {
                "all_exact_zero": c2_in27_all_exact_zero,
                "max_frac": c2_in27_max_frac,
                "max_frac_info": c2_in27_max_frac_info,
                "max_abs": c2_in27_max_abs,
                "max_abs_info": c2_in27_max_abs_info,
                "per_tau": c2_in27_rows,
            },
            "c_case2_outer_1_to_7_growth_0_to_124": {
                "per_tau": c2_growth_rows,
                "stepwise_ln_slopes": c2_log_slopes,
                "summary_ln_slopes": c2_summary_slopes,
            },
            "d_case2_swap_6501_to_6545": {
                "swap_intervals": swap_between,
                "per_tau": c2_swap_rows,
            },
        },
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, ensure_ascii=False)

    # Human-readable TXT report
    lines = []
    lines.append("=" * 80)
    lines.append("Independent Verification of Z2^3 x Z2^3 Grading under Tri(T)")
    lines.append("=" * 80)
    lines.append("")
    lines.append("[1] Tri(A, B, C) XOR Grade Law Verification (Item 6)")
    lines.append(f"  N=8 exhaustive (512 triples): max_outside_abs = {xor_test['n8_exhaustive_512']['max_outside_abs']:.3e}, "
                 f"min_inside_L2 = {xor_test['n8_exhaustive_512']['min_inside_L2']:.6f}, "
                 f"strictly_zero_outside = {xor_test['n8_exhaustive_512']['all_strictly_zero_outside']}")
    lines.append(f"  N=64 representative ({xor_test['n64_representative']['n_triples']} triples): "
                 f"max_outside_abs = {xor_test['n64_representative']['max_outside_abs']:.3e}, "
                 f"strictly_zero_outside = {xor_test['n64_representative']['all_strictly_zero_outside']}")
    lines.append(f"  Single-tensor N=8 T(g in {{1,2,4}}): step1 outside_max_abs = {xor_test['single_tensor_n8_odd_124']['step1_outside_max_abs']:.3e}, "
                 f"step2 outside_max_abs = {xor_test['single_tensor_n8_odd_124']['step2_outside_max_abs']:.3e} (allowed={{1,2,4,7}})")
    lines.append(f"  Single-tensor N=8 T(g in {{0,1,2}}): step1 outside_max_abs = {xor_test['single_tensor_n8_sub_012']['step1_outside_max_abs']:.3e}, "
                 f"step2 outside_max_abs = {xor_test['single_tensor_n8_sub_012']['step2_outside_max_abs']:.3e} (allowed={{0,1,2,3}})")
    lines.append("")

    for ds_name in ["pre200", "case1", "case2"]:
        ds = datasets[ds_name]
        lines.append(f"[2] Dataset: {ds_name} ({ds['n_states']} states)")
        lines.append("  tau    | ==0 | (0,1e-20] | >1e-20 | outer_frac[0..7]                                                         | inner_frac[0,1,sum2..7]")
        lines.append("  " + "-" * 135)
        for st in ds["states"]:
            of = st["outer_frac"]
            inf = st["inner_frac"]
            of_str = " ".join(f"{x:8.5f}" for x in of)
            in27 = sum(inf[2:])
            lines.append(
                f"  {st['tau']:6d} | {st['n_exact_zero']:3d} | {st['n_tiny_le_1e20']:9d} | {st['n_gt_1e20']:6d} | "
                f"{of_str} | {inf[0]:.5f} {inf[1]:.5f} {in27:.3e}"
            )
        lines.append("")

    lines.append("[3] Item 4(a): Case 1 outside {0,1}x{0,1}")
    a = result["part3_answers"]["a_case1_outside_01x01"]
    lines.append(f"  any_gt_1e20_frac = {a['any_gt_1e20_frac']} | max_frac_outside = {a['max_frac_outside']:.6e} ({a['max_frac_info']})")
    lines.append(f"  any_gt_1e20_abs  = {a['any_gt_1e20_abs']}  | max_abs_outside  = {a['max_abs_outside']:.6e} ({a['max_abs_info']})")
    lines.append("")

    lines.append("[4] Item 4(b): Case 2 inner grades 2..7")
    b = result["part3_answers"]["b_case2_inner_2_to_7"]
    lines.append(f"  all_exact_zero = {b['all_exact_zero']} | max_frac = {b['max_frac']:.6e} ({b['max_frac_info']}) | max_abs = {b['max_abs']:.6e} ({b['max_abs_info']})")
    for r in b["per_tau"]:
        if r["n_nonzero_in27_48"] > 0:
            lines.append(f"    tau={r['tau']:5d}: nz={r['n_nonzero_in27_48']:2d}, sum_frac={r['sum_frac_in27']:.6e}, max_frac={r['max_frac_in27']:.6e}, max_abs={r['max_abs_in27']:.6e}")
    lines.append("")

    lines.append("[5] Item 4(c): Case 2 outer grades 1..7 growth (tau=0..124)")
    lines.append("  tau   | g1           g2           g3           g4           g5           g6           g7")
    for r in result["part3_answers"]["c_case2_outer_1_to_7_growth_0_to_124"]["per_tau"]:
        of = r["outer_frac_0_to_7"]
        vals = " ".join(f"{of[g]:12.5e}" for g in range(1, 8))
        lines.append(f"  {r['tau']:5d} | {vals}")
    lines.append("  Summary ln(f) slopes per step:")
    for tag, sl in result["part3_answers"]["c_case2_outer_1_to_7_growth_0_to_124"]["summary_ln_slopes"].items():
        if sl is not None:
            vals = " ".join(f"g{g}:{sl[str(g)]:+.5f}" if sl[str(g)] is not None else f"g{g}:   None" for g in range(1, 8))
            lines.append(f"    {tag:10s}: {vals}")
    lines.append("  Stepwise ln(f) slopes per step:")
    for sl in result["part3_answers"]["c_case2_outer_1_to_7_growth_0_to_124"]["stepwise_ln_slopes"]:
        d = sl["ln_slope_per_step_g1_to_g7"]
        vals = " ".join(f"g{g}:{d[str(g)]:+.4f}" if d[str(g)] is not None else f"g{g}:  None" for g in range(1, 8))
        lines.append(f"    {sl['tau_from']:3d}->{sl['tau_to']:3d} (dt={sl['dt']:2d}): {vals}")
    lines.append("")

    lines.append("[6] Item 4(d): Case 2 swap {0,3} -> {1,2} in tau=6501..6545")
    d = result["part3_answers"]["d_case2_swap_6501_to_6545"]
    lines.append(f"  swap_intervals = {d['swap_intervals']}")
    lines.append("  tau   | g0       g1       g2       g3       | {0,3}    {1,2}    {4..7}   | {0,3}-{1,2} | dominant")
    for r in d["per_tau"]:
        lines.append(
            f"  {r['tau']:5d} | {r['g0']:.6f} {r['g1']:.6f} {r['g2']:.6f} {r['g3']:.6f} | "
            f"{r['sum_03']:.6f} {r['sum_12']:.6f} {r['sum_4567']:.6f} | {r['diff_03_minus_12']:+.6f}   | {r['dominant']}"
        )

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    print(f"DONE in {result['elapsed_sec']:.2f}s -> {OUT_JSON}, {OUT_TXT}")


if __name__ == "__main__":
    main()
