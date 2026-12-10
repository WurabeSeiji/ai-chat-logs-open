#!/usr/bin/env python3
"""
Compare the "remainder side" (lowest 3 bits a = i % 8, b = j % 8, c = k % 8) of the single state T
between N = 8, 64, 512 for the same kind of initial value (O8^{(x)n} + seed (0,1,0) = 1/10000,
512 bit, no per-step normalization) (2026-12-10).

Read-only: no engine run. No normalization and no division of values:
values are reported as mantissa * 2^(e - emax), emax = largest stored exponent in that state
(a pure power-of-2 shift). "Dominant" = stored exponent within DOM_BITS of emax, the same
criterion as Paper 1 (extract_H_and_M8).

Saved runs used (tau = 400 is not saved for N = 8; tau = 200 and 500 are, so those are read too):
  N=8   bigexp_v0_1/runs/n8_control_bigexp_v0_1/I1_prec512          tau 200, 500
  N=64  bigexp_v0_1/runs/n64_control_bigexp_500/I1_prec512          tau 200, 400, 500
  N=512 bigexp_v0_2_sparse/runs/n512_background_20261208/I1_prec512 tau 200, 400, 500

Per state:
  - nz, number of dominant entries
  - set of remainder positions (a,b,c) that hold dominant entries, with how many quotient pieces
    hold a dominant entry at that position
  - number of quotient pieces holding dominant entries, and the distinct remainder-position sets
  - raw values of the first dominant piece (sorted by quotient index)
  - for every other dominant piece with the same position set: proportionality to that first piece
    by cross products |v_k w_l - v_l w_k| (reported relative to max|v| max|w| only to give digits)

Outputs: runs/remainder_part_n8_n64_n512_20261210/{summary.json, summary.tsv, ref_piece_values.tsv,
         position_counts.tsv}
"""
import json
import os
import sys

import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from tri_bigexp_io import hex_mant_to_mpf

V1 = os.path.join(SCRIPT_DIR, "runs")
V2 = os.path.join(SCRIPT_DIR, "..", "bigexp_v0_2_sparse", "runs")
OUT = os.path.join(V1, "remainder_part_n8_n64_n512_20261210")
DOM_BITS = 20
PREC = 600

CASES = [
    (8, os.path.join(V1, "n8_control_bigexp_v0_1/I1_prec512/states"), [200, 500]),
    (64, os.path.join(V1, "n64_control_bigexp_500/I1_prec512/states"), [200, 400, 500]),
    (512, os.path.join(V2, "n512_background_20261208/I1_prec512/states"), [200, 400, 500]),
]


def iter_entries(path):
    """Yield (i, j, k, mant_token, exp2) for a BIGEXP_HEX .tri2 file."""
    with open(path, "r", encoding="utf-8") as f:
        fmt = None
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            if fmt is None:
                if p[0] == "FORMAT":
                    fmt = p[1]
                    if fmt != "BIGEXP_HEX":
                        raise RuntimeError(f"unexpected format {fmt} in {path}")
                continue
            yield int(p[0]), int(p[1]), int(p[2]), p[3], int(p[4])


def analyze(N, path, tau):
    nz = 0
    emax = None
    for _, _, _, tok, e in iter_entries(path):
        if tok == "0":
            continue
        nz += 1
        if emax is None or e > emax:
            emax = e
    pieces = {}
    with mpmath.workprec(PREC):
        for i, j, k, tok, e in iter_entries(path):
            if tok == "0" or e < emax - DOM_BITS:
                continue
            q = (i // 8, j // 8, k // 8)
            r = (i % 8, j % 8, k % 8)
            pieces.setdefault(q, {})[r] = mpmath.ldexp(hex_mant_to_mpf(tok), e - emax)

        pos_count = {}
        for q, pc in pieces.items():
            for r in pc:
                pos_count[r] = pos_count.get(r, 0) + 1
        sets = {}
        for q, pc in pieces.items():
            sets.setdefault(tuple(sorted(pc)), []).append(q)

        qs = sorted(pieces)
        ref_q = qs[0]
        ref = pieces[ref_q]
        ref_pos = sorted(ref)
        w = [ref[r] for r in ref_pos]
        wmax = max(abs(x) for x in w)
        max_dev = mpmath.mpf(0)
        n_same_set = 0
        n_sign_plus = 0
        n_sign_minus = 0
        for q in qs:
            pc = pieces[q]
            if sorted(pc) != ref_pos:
                continue
            n_same_set += 1
            v = [pc[r] for r in ref_pos]
            vmax = max(abs(x) for x in v)
            dev = mpmath.mpf(0)
            for a in range(len(v)):
                for b in range(a + 1, len(v)):
                    dev = max(dev, abs(v[a] * w[b] - v[b] * w[a]))
            max_dev = max(max_dev, dev / (vmax * wmax))
            dot = mpmath.fsum(x * y for x, y in zip(v, w))
            if dot > 0:
                n_sign_plus += 1
            elif dot < 0:
                n_sign_minus += 1

        ref_values = {",".join(map(str, r)): mpmath.nstr(ref[r], 25) for r in ref_pos}
        res = {
            "N": N, "tau": tau, "path": os.path.relpath(path, SCRIPT_DIR),
            "nz": nz, "emax_stored": int(emax),
            "n_dominant_entries": sum(len(pc) for pc in pieces.values()),
            "n_quotient_pieces_with_dominant": len(pieces),
            "n_distinct_remainder_positions": len(pos_count),
            "remainder_position_counts": {",".join(map(str, r)): c for r, c in sorted(pos_count.items())},
            "n_distinct_position_sets": len(sets),
            "position_set_sizes": sorted((len(s), len(qlist)) for s, qlist in sets.items()),
            "ref_quotient_piece": list(ref_q),
            "ref_piece_values": ref_values,
            "n_pieces_same_position_set_as_ref": n_same_set,
            "n_same_set_sign_plus": n_sign_plus,
            "n_same_set_sign_minus": n_sign_minus,
            "max_prop_dev_rel_vs_ref": mpmath.nstr(max_dev, 5),
        }
    return res


def main():
    os.makedirs(OUT, exist_ok=True)
    allres = []
    for N, d, taus in CASES:
        for tau in taus:
            p = os.path.join(d, f"state_tau_{tau:06d}.tri2")
            if not os.path.exists(p):
                print(f"MISSING {p}")
                continue
            r = analyze(N, p, tau)
            allres.append(r)
            print(json.dumps({k: v for k, v in r.items() if k not in ("remainder_position_counts", "ref_piece_values")},
                             ensure_ascii=False), flush=True)
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump({"dom_bits": DOM_BITS, "results": allres}, f, ensure_ascii=False, indent=1)
    cols = ["N", "tau", "nz", "n_dominant_entries", "n_quotient_pieces_with_dominant",
            "n_distinct_remainder_positions", "n_distinct_position_sets", "position_set_sizes",
            "ref_quotient_piece", "n_pieces_same_position_set_as_ref", "n_same_set_sign_plus",
            "n_same_set_sign_minus", "max_prop_dev_rel_vs_ref"]
    with open(os.path.join(OUT, "summary.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in allres:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    with open(os.path.join(OUT, "ref_piece_values.tsv"), "w") as f:
        f.write("N\ttau\tref_quotient_piece\ta,b,c\tvalue_rel_emax\n")
        for r in allres:
            for pos, v in r["ref_piece_values"].items():
                f.write(f"{r['N']}\t{r['tau']}\t{r['ref_quotient_piece']}\t{pos}\t{v}\n")
    with open(os.path.join(OUT, "position_counts.tsv"), "w") as f:
        f.write("N\ttau\ta,b,c\tn_quotient_pieces_dominant_here\n")
        for r in allres:
            for pos, c in r["remainder_position_counts"].items():
                f.write(f"{r['N']}\t{r['tau']}\t{pos}\t{c}\n")


if __name__ == "__main__":
    main()
