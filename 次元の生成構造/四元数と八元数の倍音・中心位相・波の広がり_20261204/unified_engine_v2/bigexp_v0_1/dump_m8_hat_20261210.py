#!/usr/bin/env python3
"""
Dump the inner 8-component pattern M8_hat used to build the Paper-1 background H (2026-12-10).

Read-only: no engine run. Uses the same extraction function as the Paper-1 probes
(run_and_analyze_n64_stage2_3_probes.extract_H_and_M8) on the saved state
runs/n64_control_bigexp_500/I1_prec512/states/state_tau_000400.tri2.

Also lists every nonzero entry of the (A,B,C)=(0,0,0) block (i,j,k < 8) with its
exponent relative to the global maximum exponent, so the dominant/non-dominant split
(threshold emax-20 bits used in Paper 1) can be seen.

Outputs: runs/m8_hat_dump_20261210/m8_hat.tsv, block000_all.tsv, summary.json
"""
import json
import os
import sys

import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127")

import tri_bigexp_io as tbio
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8

SRC = os.path.join(SCRIPT_DIR, "runs/n64_control_bigexp_500/I1_prec512/states/state_tau_000400.tri2")
OUT = os.path.join(SCRIPT_DIR, "runs/m8_hat_dump_20261210")


def main():
    os.makedirs(OUT, exist_ok=True)
    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(SRC)
    with open(os.path.join(OUT, "m8_hat.tsv"), "w") as f:
        f.write("a\tb\tc\tM8_hat\n")
        for (a, b, c), v in sorted(m8_unit.items()):
            f.write(f"{a}\t{b}\t{c}\t{mpmath.nstr(v, 30)}\n")

    st = tbio.load_bigexp_state_mpmath(SRC, 600)
    ent = st["entries"]
    emax = max(e for _, e in ent.values())
    rows = []
    with mpmath.workprec(600):
        for (i, j, k), (m, e) in sorted(ent.items()):
            if i < 8 and j < 8 and k < 8:
                rows.append((i, j, k, e - emax, mpmath.nstr(m, 20)))
    with open(os.path.join(OUT, "block000_all.tsv"), "w") as f:
        f.write("a\tb\tc\texp_minus_emax\tmantissa\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")

    # Check, for every (b, a-pair, c-pair) 2x2 sub-block of the (0,0,0) block, whether it has
    # the form [[x, y], [-y, x]] exactly (compared as (mantissa, exponent) pairs, no rounding).
    exact = {(i, j, k): (m, e) for (i, j, k), (m, e) in ent.items() if i < 8 and j < 8 and k < 8}
    blocks = []
    for b in range(8):
        for pa in range(4):
            for pc in range(4):
                a0, a1, c0, c1 = 2 * pa, 2 * pa + 1, 2 * pc, 2 * pc + 1
                keys = [(a0, b, c0), (a0, b, c1), (a1, b, c0), (a1, b, c1)]
                present = [k in exact for k in keys]
                if not any(present):
                    continue
                with mpmath.workprec(600):
                    v = [mpmath.ldexp(exact[k][0], exact[k][1] - emax) if k in exact else mpmath.mpf(0) for k in keys]
                    x00, x01, x10, x11 = v
                    d_diag = x00 - x11
                    d_off = x01 + x10
                    scale = max(abs(t) for t in v)
                    rel_diag = d_diag / scale if scale != 0 else mpmath.mpf(0)
                    rel_off = d_off / scale if scale != 0 else mpmath.mpf(0)
                blocks.append({
                    "b": b, "a_pair": [a0, a1], "c_pair": [c0, c1],
                    "n_present": sum(present),
                    "exp_minus_emax_max": max(exact[k][1] - emax for k in keys if k in exact),
                    "rel_x00_minus_x11": mpmath.nstr(rel_diag, 5),
                    "rel_x01_plus_x10": mpmath.nstr(rel_off, 5),
                })
    with open(os.path.join(OUT, "block000_2x2_form_check.tsv"), "w") as f:
        f.write("b\ta_pair\tc_pair\tn_present\texp_minus_emax_max\trel_x00_minus_x11\trel_x01_plus_x10\n")
        for r in blocks:
            f.write(f"{r['b']}\t{r['a_pair']}\t{r['c_pair']}\t{r['n_present']}\t{r['exp_minus_emax_max']}\t{r['rel_x00_minus_x11']}\t{r['rel_x01_plus_x10']}\n")

    # Polar reading of each b-slice of M8_hat as x*I + y*J with x = M[2,b,2], y = M[2,b,3]
    # (no further normalization beyond the Frobenius-1 normalization done in extract_H_and_M8).
    polar = {}
    with mpmath.workprec(600):
        for b in sorted(set(k[1] for k in m8_unit)):
            x = m8_unit[(2, b, 2)]
            y = m8_unit[(2, b, 3)]
            polar[b] = {"x": x, "y": y, "r": mpmath.sqrt(x * x + y * y), "arg_deg": mpmath.degrees(mpmath.atan2(y, x))}
        bs = sorted(polar)
        if len(bs) == 2:
            p0, p1 = polar[bs[0]], polar[bs[1]]
            ratio_r = p1["r"] / p0["r"]
            darg = p1["arg_deg"] - p0["arg_deg"]
    with open(os.path.join(OUT, "m8_hat_polar.tsv"), "w") as f:
        f.write("b\tx\ty\tr\targ_deg\n")
        for b, p in polar.items():
            f.write(f"{b}\t{mpmath.nstr(p['x'], 30)}\t{mpmath.nstr(p['y'], 30)}\t{mpmath.nstr(p['r'], 30)}\t{mpmath.nstr(p['arg_deg'], 30)}\n")
        if len(polar) == 2:
            f.write(f"# r(b=1)/r(b=0) = {mpmath.nstr(ratio_r, 30)}\n")
            f.write(f"# arg(b=1) - arg(b=0) [deg] = {mpmath.nstr(darg, 30)}\n")

    summary = {
        "m8_hat_polar": {str(b): {k: mpmath.nstr(v, 20) for k, v in p.items()} for b, p in polar.items()},
        "m8_hat_r_ratio_b1_over_b0": mpmath.nstr(ratio_r, 30) if len(polar) == 2 else None,
        "m8_hat_arg_diff_deg_b1_minus_b0": mpmath.nstr(darg, 30) if len(polar) == 2 else None,
        "n_2x2_blocks_nonzero": len(blocks),
        "n_2x2_blocks_all_4_present": sum(1 for r in blocks if r["n_present"] == 4),
        "src": SRC,
        "n_entries_total": len(ent),
        "n_block000_nonzero": len(rows),
        "n_m8_dominant": len(m8_unit),
        "active_ac": active_ac,
        "probe_b": probe_b,
        "m8_hat": {f"{a},{b},{c}": mpmath.nstr(v, 30) for (a, b, c), v in sorted(m8_unit.items())},
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
