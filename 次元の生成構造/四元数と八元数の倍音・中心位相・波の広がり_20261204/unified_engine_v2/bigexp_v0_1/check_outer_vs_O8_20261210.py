#!/usr/bin/env python3
"""
Read the "quotient side" (upper 3 bits A = i // 8, B = j // 8, C = k // 8) of the single state T
of the saved run runs/n64_control_bigexp_500/I1_prec512 (init O8xO8 + seed (0,1,0)=1/10000,
512 bit, no per-step normalization) and compare it with the octonion table O8 (2026-12-10).

Read-only: no engine run. No normalization: values are mantissa * 2^(e - emax), where emax is
the largest exponent in that state (a pure power-of-2 shift, same as the engine's own shift).

For every saved tau and every quotient triple (A,B,C):
  - nz      : number of nonzero entries of T in that 8x8x8 piece
  - top_rel : largest exponent in the piece minus emax (bits)
  - dom     : number of entries within 20 bits of emax (the Paper-1 'dominant' threshold)
For the pieces that hold dominant entries, at the reference remainder positions of the
(0,0,0) piece's dominant entries:
  - raw value at each reference position (exact, 600-bit mpmath)
  - sign compared with O8(A,B,C)
  - proportionality to the (0,0,0) piece without division:
        prop_dev = max_{k,l} |v_k w_l - v_l w_k|  /  (max|v| * max|w|)
    (the final division is only to report the size in digits; the test itself is the
     cross-product difference.)

Outputs: runs/outer_vs_O8_20261210/{per_tau_summary.tsv, pieces_tau_XXXXXX.tsv, summary.json}
"""
import json
import os
import sys

import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127")

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table

RUN = os.path.join(SCRIPT_DIR, "runs/n64_control_bigexp_500/I1_prec512/states")
OUT = os.path.join(SCRIPT_DIR, "runs/outer_vs_O8_20261210")
O8 = make_mult_table(8)
O8_SUPPORT = {(A, B, C) for A in range(8) for B in range(8) for C in range(8) if O8[A][B][C] != 0}
DOM_BITS = 20


def analyze(path, tau):
    st = tbio.load_bigexp_state_mpmath(path, 600)
    ent = st["entries"]
    emax = max(e for _, e in ent.values())
    pieces = {}
    for (i, j, k), (m, e) in ent.items():
        key = (i // 8, j // 8, k // 8)
        pieces.setdefault(key, {})[(i % 8, j % 8, k % 8)] = (m, e)

    ref = pieces.get((0, 0, 0), {})
    ref_pos = sorted(p for p, (m, e) in ref.items() if e >= emax - DOM_BITS)

    rows = []
    with mpmath.workprec(600):
        w = [mpmath.ldexp(ref[p][0], ref[p][1] - emax) for p in ref_pos]
        wmax = max((abs(x) for x in w), default=mpmath.mpf(0))
        for key in sorted(pieces):
            pc = pieces[key]
            top = max(e for _, e in pc.values())
            dom = sum(1 for _, e in pc.values() if e >= emax - DOM_BITS)
            row = {"A": key[0], "B": key[1], "C": key[2], "in_O8": key in O8_SUPPORT,
                   "O8": O8[key[0]][key[1]][key[2]], "nz": len(pc), "top_rel": top - emax, "dom": dom}
            if dom > 0 and ref_pos:
                v = [mpmath.ldexp(pc[p][0], pc[p][1] - emax) if p in pc else mpmath.mpf(0) for p in ref_pos]
                vmax = max(abs(x) for x in v)
                dev = mpmath.mpf(0)
                for a in range(len(v)):
                    for b in range(a + 1, len(v)):
                        dev = max(dev, abs(v[a] * w[b] - v[b] * w[a]))
                rel = dev / (vmax * wmax) if vmax * wmax != 0 else mpmath.mpf(0)
                # sign of this piece relative to (0,0,0): sign of sum v_k w_k (no division)
                dot = mpmath.fsum(x * y for x, y in zip(v, w))
                row["raw_at_ref"] = [mpmath.nstr(x, 20) for x in v]
                row["sign_vs_ref"] = int(mpmath.sign(dot))
                row["sign_match_O8"] = (int(mpmath.sign(dot)) == O8[key[0]][key[1]][key[2]] * O8[0][0][0])
                row["prop_dev_rel"] = mpmath.nstr(rel, 5)
            rows.append(row)

    with open(os.path.join(OUT, f"pieces_tau_{tau:06d}.tsv"), "w") as f:
        f.write("A\tB\tC\tin_O8\tO8\tnz\ttop_rel\tdom\tsign_vs_ref\tsign_match_O8\tprop_dev_rel\traw_at_ref\n")
        for r in rows:
            f.write(f"{r['A']}\t{r['B']}\t{r['C']}\t{r['in_O8']}\t{r['O8']}\t{r['nz']}\t{r['top_rel']}\t{r['dom']}\t"
                    f"{r.get('sign_vs_ref', '')}\t{r.get('sign_match_O8', '')}\t{r.get('prop_dev_rel', '')}\t"
                    f"{' '.join(r.get('raw_at_ref', []))}\n")

    dom_rows = [r for r in rows if r["dom"] > 0]
    devs = [mpmath.mpf(r["prop_dev_rel"]) for r in dom_rows if "prop_dev_rel" in r]
    return {
        "tau": tau,
        "emax": int(emax),
        "n_entries": len(ent),
        "ref_dominant_positions": [list(p) for p in ref_pos],
        "n_pieces_nonzero": len(rows),
        "n_pieces_nonzero_outside_O8": sum(1 for r in rows if not r["in_O8"]),
        "n_O8_pieces_missing": len(O8_SUPPORT - {(r["A"], r["B"], r["C"]) for r in rows}),
        "n_pieces_with_dominant": len(dom_rows),
        "n_dominant_pieces_outside_O8": sum(1 for r in dom_rows if not r["in_O8"]),
        "n_dominant_sign_match_O8": sum(1 for r in dom_rows if r.get("sign_match_O8")),
        "max_prop_dev_rel": mpmath.nstr(max(devs), 5) if devs else None,
        "dom_per_piece_set": sorted(set(r["dom"] for r in dom_rows)),
        "top_rel_of_dominant_pieces_min": min((r["top_rel"] for r in dom_rows), default=None),
    }


def main():
    os.makedirs(OUT, exist_ok=True)
    files = sorted(f for f in os.listdir(RUN) if f.startswith("state_tau_") and f.endswith(".tri2"))
    summ = []
    for fn in files:
        tau = int(fn[len("state_tau_"):-len(".tri2")])
        s = analyze(os.path.join(RUN, fn), tau)
        summ.append(s)
        print(json.dumps(s, ensure_ascii=False))
    keys = [k for k in summ[0] if k not in ("ref_dominant_positions",)]
    with open(os.path.join(OUT, "per_tau_summary.tsv"), "w") as f:
        f.write("\t".join(keys) + "\tref_dominant_positions\n")
        for s in summ:
            f.write("\t".join(str(s[k]) for k in keys) + "\t" + str(s["ref_dominant_positions"]) + "\n")
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump({"run": RUN, "dom_bits": DOM_BITS, "per_tau": summ}, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
