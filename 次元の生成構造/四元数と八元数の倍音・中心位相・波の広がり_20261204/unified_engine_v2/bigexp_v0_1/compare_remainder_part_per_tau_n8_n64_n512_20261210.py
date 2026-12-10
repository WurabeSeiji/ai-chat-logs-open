#!/usr/bin/env python3
"""
Per-tau comparison of the "remainder side" (a = i % 8, b = j % 8, c = k % 8) of the single state T
between N = 8, 64, 512, same kind of initial value (O8^{(x)n} + seed (0,1,0) = 1/10000, 512 bit,
no per-step normalization) (2026-12-10).

Read-only: no engine run. No normalization of values. Sizes are compared through the stored binary
exponent e relative to the largest stored exponent emax of the same state (bits), and raw values
are mantissa * 2^(e - emax).

For every saved tau of each run:
  nz, n_dom (entries with e >= emax - 20), n_pieces_dom (quotient pieces holding a dominant entry)
  top_rel_outside_q000 : largest (e - emax) among entries whose quotient piece is not (0,0,0)   [N>8]
  top_rel_q000         : largest (e - emax) inside quotient piece (0,0,0)
  top_rel by a-pair    : largest (e - emax) among entries with a in {0,1},{2,3},{4,5},{6,7}
  top_rel by b-pair, by c-pair : same for b and c
  dominant position set of piece (0,0,0) (if it holds dominant entries), else of the first dominant piece
  2x2 form check in that piece, for every (b, a-pair, c-pair) block holding a dominant entry:
      block = [[x00, x01], [x10, x11]],  rel_diag = (x00 - x11)/max|x|,  rel_off = (x01 + x10)/max|x|
      ([[x, y], [-y, x]] <=> both 0).  The division by max|x| is only to report digits.

Outputs: runs/remainder_part_per_tau_20261210/{per_tau.tsv, blocks.tsv, summary.json}
"""
import json
import os
import sys

import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from tri_bigexp_io import hex_mant_to_mpf
from compare_remainder_part_n8_n64_n512_20261210 import iter_entries, CASES

OUT = os.path.join(SCRIPT_DIR, "runs", "remainder_part_per_tau_20261210")
DOM_BITS = 20
PREC = 600


def analyze(N, path, tau):
    nz = 0
    emax = None
    top_q000 = None
    top_out = None
    top_a = [None] * 4
    top_b = [None] * 4
    top_c = [None] * 4
    for i, j, k, tok, e in iter_entries(path):
        if tok == "0":
            continue
        nz += 1
        if emax is None or e > emax:
            emax = e
        if i < 8 and j < 8 and k < 8:
            if top_q000 is None or e > top_q000:
                top_q000 = e
        else:
            if top_out is None or e > top_out:
                top_out = e
        for arr, idx in ((top_a, (i % 8) // 2), (top_b, (j % 8) // 2), (top_c, (k % 8) // 2)):
            if arr[idx] is None or e > arr[idx]:
                arr[idx] = e

    pieces = {}
    with mpmath.workprec(PREC):
        for i, j, k, tok, e in iter_entries(path):
            if tok == "0" or e < emax - DOM_BITS:
                continue
            pieces.setdefault((i // 8, j // 8, k // 8), {})[(i % 8, j % 8, k % 8)] = mpmath.ldexp(hex_mant_to_mpf(tok), e - emax)
        ref_q = (0, 0, 0) if (0, 0, 0) in pieces else sorted(pieces)[0]
        ref = pieces[ref_q]
        blocks = []
        seen = set()
        for (a, b, c) in sorted(ref):
            key = (b, a // 2, c // 2)
            if key in seen:
                continue
            seen.add(key)
            a0, c0 = 2 * (a // 2), 2 * (c // 2)
            x = [ref.get((a0 + da, b, c0 + dc), mpmath.mpf(0)) for da in (0, 1) for dc in (0, 1)]
            mx = max(abs(t) for t in x)
            blocks.append({
                "N": N, "tau": tau, "piece": list(ref_q), "b": b, "a_pair": [a0, a0 + 1], "c_pair": [c0, c0 + 1],
                "x00": mpmath.nstr(x[0], 18), "x01": mpmath.nstr(x[1], 18),
                "x10": mpmath.nstr(x[2], 18), "x11": mpmath.nstr(x[3], 18),
                "rel_diag": mpmath.nstr((x[0] - x[3]) / mx, 6),
                "rel_off": mpmath.nstr((x[1] + x[2]) / mx, 6),
            })

    def rel(v):
        return None if v is None else int(v - emax)

    res = {
        "N": N, "tau": tau, "nz": nz,
        "n_dom": sum(len(p) for p in pieces.values()),
        "n_pieces_dom": len(pieces),
        "top_rel_q000": rel(top_q000),
        "top_rel_outside_q000": rel(top_out),
        "top_rel_a_pairs": [rel(v) for v in top_a],
        "top_rel_b_pairs": [rel(v) for v in top_b],
        "top_rel_c_pairs": [rel(v) for v in top_c],
        "ref_piece": list(ref_q),
        "ref_piece_n_dom": len(ref),
        "ref_piece_positions": " ".join("".join(map(str, r)) for r in sorted(ref)),
    }
    return res, blocks


def main():
    os.makedirs(OUT, exist_ok=True)
    allres, allblocks = [], []
    for N, d, _ in CASES:
        files = sorted(f for f in os.listdir(d) if f.startswith("state_tau_") and f.endswith(".tri2"))
        for fn in files:
            tau = int(fn[len("state_tau_"):-len(".tri2")])
            r, bl = analyze(N, os.path.join(d, fn), tau)
            allres.append(r)
            allblocks.extend(bl)
            print(json.dumps(r, ensure_ascii=False), flush=True)
    cols = ["N", "tau", "nz", "n_dom", "n_pieces_dom", "top_rel_q000", "top_rel_outside_q000",
            "top_rel_a_pairs", "top_rel_b_pairs", "top_rel_c_pairs", "ref_piece", "ref_piece_n_dom", "ref_piece_positions"]
    with open(os.path.join(OUT, "per_tau.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in allres:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    # Compact view of the same table: exponent differences with |d| >= 10^6 are written as
    # "-2^n" where n is the bit length of |d| (so "-2^45" means the entry is smaller than the
    # largest one by a factor 2^-(about 2^45)).
    def cp(v):
        if v is None:
            return "-"
        if isinstance(v, list):
            return "[" + ", ".join(cp(x) for x in v) + "]"
        if abs(v) < 10 ** 6:
            return str(v)
        return ("-" if v < 0 else "") + f"2^{abs(v).bit_length()}"

    ccols = ["N", "tau", "nz", "n_dom", "n_pieces_dom", "top_rel_q000", "top_rel_outside_q000",
             "top_rel_a_pairs", "top_rel_b_pairs", "top_rel_c_pairs", "ref_piece_n_dom"]
    with open(os.path.join(OUT, "per_tau_compact.tsv"), "w") as f:
        f.write("\t".join(ccols) + "\n")
        for r in allres:
            f.write("\t".join(cp(r[c]) if c.startswith("top_rel") else str(r[c]) for c in ccols) + "\n")
    bcols = ["N", "tau", "piece", "b", "a_pair", "c_pair", "x00", "x01", "x10", "x11", "rel_diag", "rel_off"]
    with open(os.path.join(OUT, "blocks.tsv"), "w") as f:
        f.write("\t".join(bcols) + "\n")
        for b in allblocks:
            f.write("\t".join(str(b[c]) for c in bcols) + "\n")
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump({"dom_bits": DOM_BITS, "per_tau": allres, "blocks": allblocks}, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
