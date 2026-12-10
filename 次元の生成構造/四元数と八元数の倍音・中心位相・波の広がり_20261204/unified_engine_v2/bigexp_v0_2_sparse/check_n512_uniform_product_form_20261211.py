#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Read-only checks of the saved N = 512 uniform-thin-seed run (2026-12-11). No engine run.

State read: runs/n512_uniform_thin_seed_tau400_20261210/run_p512/states  (init O8 (x) O8 (x) (O8 + eps E(0,1,0)),
eps = 1/640000 in all 4096 pieces, 512 bit, tau 0..400).
Compared with: runs/n64_uniform_thin_seed_20261210/eps_1over640000/states (init O8 (x) (O8 + eps E(0,1,0)), same eps).

Index split of the N = 512 state: i = 8*I + a, I = i // 8 in 0..63 (two quotient digits, I = 8*A + P), a = i % 8.
A "piece" is (I, J, K).

Arithmetic: exact integers only. A stored entry is sign * M * 2^E with M a Python int (the hex mantissa digits)
and E = exp2 + 4*(exp16 - ndigits). No floating point, no normalization, no division of values.
The only reported sizes are bit counts:
    agree_bits = bit_length(reference magnitude) - bit_length(difference)
("exact" when the difference is 0). Subtracting bit lengths is a report of digits, not a division of values.
Entries whose magnitude is more than CUT_BITS = 4096 bits below the largest one of the state are left out of the
integer comparison (at tau = 400 the spread of exponents is ~2^46 bits and cannot be aligned as integers); their
number is reported as n_below_cut. This is a restriction of what is compared, not a change of values.
"Dominant" = stored exponent2 + bit length within DOM_BITS = 20 bits of the largest one in the state
(same threshold as the earlier readouts, here taken on the true magnitude 2^(E + bit_length(M))).

Check 1 (per saved tau, N = 512 alone): is every piece (I,J,K) equal to s * piece (0,0,0)
    with s = O8(A,B,C) * O8(P,Q,R)?
  For every piece and every remainder position (a,b,c) of the union of positions:
    d+ = |v - w|, d- = |v + w|  (v: this piece, w: piece (0,0,0))
  piece sign = the sign for which the largest difference over positions is smaller.
  Reported: number of pieces present, number outside the O8 (x) O8 support, number whose sign equals the table,
  number that are exactly equal (all differences 0), and the smallest agree_bits over pieces
  (reference magnitude = largest |w| of piece (0,0,0)).
  Also the set of distinct sign patterns "sign relative to table" so that a global flip of a class of pieces is seen.

Check 2 (per tau saved in both runs): is the N = 512 sub-array I,J,K in 0..7 (A = B = C = 0, size 64^3)
    proportional to the whole N = 64 state?
  Tri(X (x) Y) = Tri(X) (x) Tri(Y), so by definition the N = 512 state stays O8-like (x) (N = 64 state) up to one
  overall factor; the factor is not a power of 2, so equality is tested as proportionality by cross products,
  without division:  c_k = v_k * w_0 - v_0 * w_k,  (v: N = 512 sub-array, w: N = 64 state, 0 = position of the largest |w|).
  Reported: number of positions in each, number of positions present in only one of them (with their largest
  magnitude relative to the top, in bits), and
    agree_bits = bit_length(max|v| * max|w|) - bit_length(max_k |c_k|)
  over all common positions, and the same restricted to the dominant positions of the N = 64 state.

Outputs: runs/n512_uniform_product_form_check_20261211/{check1_per_tau.tsv, check2_per_tau.tsv, summary.json}
"""
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127")
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

S512 = HERE / "runs" / "n512_uniform_thin_seed_tau400_20261210" / "run_p512" / "states"
S64 = HERE / "runs" / "n64_uniform_thin_seed_20261210" / "eps_1over640000" / "states"
OUT = HERE / "runs" / "n512_uniform_product_form_check_20261211"
DOM_BITS = 20
CUT_BITS = 4096
O8 = make_mult_table(8)


def load(path):
    """{(i,j,k): (M, E)} with value = M * 2^E, M a signed Python int (exact)."""
    ent = {}
    fmt = None
    with open(path, "r", encoding="utf-8") as f:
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
            tok = p[3]
            if tok == "0":
                continue
            neg = tok.startswith("-")
            body = tok[1:] if neg else tok
            mant, e16 = body.split("@")
            digits = mant[2:] if mant.startswith("0.") else mant.replace(".", "")
            m = int(digits, 16)
            if m == 0:
                continue
            ent[(int(p[0]), int(p[1]), int(p[2]))] = (-m if neg else m, int(p[4]) + 4 * (int(e16) - len(digits)))
    return ent


def top(m, e):
    return e + abs(m).bit_length()


def cut(ent):
    """Keep entries within CUT_BITS of the largest magnitude. Returns (kept dict, number left out)."""
    t = max(top(m, e) for m, e in ent.values())
    kept = {p: me for p, me in ent.items() if top(*me) >= t - CUT_BITS}
    return kept, len(ent) - len(kept)


def align(d):
    """dict pos -> (M,E)  ->  (dict pos -> int at common exponent, common exponent)."""
    if not d:
        return {}, 0
    e0 = min(e for _, e in d.values())
    return {p: m << (e - e0) for p, (m, e) in d.items()}, e0


def bits(n):
    return abs(n).bit_length()


def agree(ref_bits, diff):
    return "exact" if diff == 0 else ref_bits - bits(diff)


def check1(ent, tau):
    ent, n_cut = cut(ent)
    pieces = {}
    for (i, j, k), me in ent.items():
        pieces.setdefault((i >> 3, j >> 3, k >> 3), {})[(i & 7, j & 7, k & 7)] = me
    ref = pieces.get((0, 0, 0), {})
    emin = min(e for d in pieces.values() for _, e in d.values())
    w = {p: m << (e - emin) for p, (m, e) in ref.items()}
    wmax_bits = max(bits(x) for x in w.values())
    n_out = n_sign_ok = n_exact = n_same_support = 0
    worst = None
    worst_piece = None
    rel_signs = {}
    for key, d in pieces.items():
        (I, J, K) = key
        tab = O8[I >> 3][J >> 3][K >> 3] * O8[I & 7][J & 7][K & 7]
        if tab == 0:
            n_out += 1
            continue
        v = {p: m << (e - emin) for p, (m, e) in d.items()}
        if set(v) == set(w):
            n_same_support += 1
        dp = dm = 0
        for p in set(v) | set(w):
            a, b = v.get(p, 0), w.get(p, 0)
            dp = max(dp, abs(a - b))
            dm = max(dm, abs(a + b))
        s, diff = (1, dp) if dp <= dm else (-1, dm)
        rel = s * tab
        rel_signs[rel] = rel_signs.get(rel, 0) + 1
        if rel == 1:
            n_sign_ok += 1
        if diff == 0:
            n_exact += 1
        else:
            ab = wmax_bits - bits(diff)
            if worst is None or ab < worst:
                worst, worst_piece = ab, list(key)
    return {"tau": tau, "n_below_cut": n_cut, "n_pieces": len(pieces), "n_pieces_outside_O8xO8": n_out,
            "n_pieces_same_positions_as_000": n_same_support, "n_positions_in_000": len(ref),
            "n_sign_equals_table": n_sign_ok, "sign_relative_to_table_counts": {str(k): v for k, v in sorted(rel_signs.items())},
            "n_pieces_exactly_equal": n_exact, "min_agree_bits": "exact" if worst is None else worst,
            "worst_piece": worst_piece}


def check2(ent512, ent64, tau):
    v_raw = {p: me for p, me in ent512.items() if p[0] < 64 and p[1] < 64 and p[2] < 64}
    v_raw, ncut_v = cut(v_raw)
    ent64, ncut_w = cut(ent64)
    v, _ = align(v_raw)
    w, _ = align(ent64)
    common = set(v) & set(w)
    only_v, only_w = set(v) - set(w), set(w) - set(v)
    vtop, wtop = max(bits(x) for x in v.values()), max(bits(x) for x in w.values())
    p0 = max(w, key=lambda p: bits(w[p]))
    if p0 not in v:
        return {"tau": tau, "error": f"largest N=64 position {p0} missing in N=512 sub-array"}
    v0, w0 = v[p0], w[p0]
    dom = {p for p in w if bits(w[p]) >= wtop - DOM_BITS}
    c_all = c_dom = 0
    for p in common:
        c = abs(v[p] * w0 - v0 * w[p])
        if c > c_all:
            c_all = c
        if p in dom and c > c_dom:
            c_dom = c
    ref_bits = vtop + wtop
    return {"tau": tau, "n_below_cut_512sub": ncut_v, "n_below_cut_64": ncut_w, "n_pos_512sub": len(v), "n_pos_64": len(w), "n_common": len(common),
            "n_only_512sub": len(only_v),
            "only_512sub_top_rel_bits": max((bits(v[p]) for p in only_v), default=None) and max(bits(v[p]) for p in only_v) - vtop,
            "n_only_64": len(only_w),
            "only_64_top_rel_bits": max((bits(w[p]) for p in only_w), default=None) and max(bits(w[p]) for p in only_w) - wtop,
            "n_dom_64": len(dom), "n_dom_64_missing_in_512sub": len(dom - set(v)),
            "ref_position": list(p0), "sign_512_over_64_at_ref": (1 if (v0 > 0) == (w0 > 0) else -1),
            "agree_bits_all_common": agree(ref_bits, c_all), "agree_bits_dominant": agree(ref_bits, c_dom)}


def taus(d):
    return sorted(int(f.name[len("state_tau_"):-len(".tri2")]) for f in d.glob("state_tau_*.tri2"))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t512, t64 = taus(S512), taus(S64)
    r1, r2 = [], []
    for tau in t512:
        ent = load(S512 / f"state_tau_{tau:06d}.tri2")
        a = check1(ent, tau)
        r1.append(a)
        print("check1", json.dumps(a, ensure_ascii=False), flush=True)
        if tau in t64:
            b = check2(ent, load(S64 / f"state_tau_{tau:06d}.tri2"), tau)
            r2.append(b)
            print("check2", json.dumps(b, ensure_ascii=False), flush=True)
    for name, rows in (("check1_per_tau.tsv", r1), ("check2_per_tau.tsv", r2)):
        cols = []
        for r in rows:
            for k in r:
                if k not in cols:
                    cols.append(k)
        with open(OUT / name, "w") as f:
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join(json.dumps(r[c], ensure_ascii=False) if isinstance(r.get(c), (dict, list)) else str(r.get(c, "")) for c in cols) + "\n")
    (OUT / "summary.json").write_text(json.dumps({"states_512": str(S512), "states_64": str(S64), "dom_bits": DOM_BITS,
                                                  "check1": r1, "check2": r2}, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
