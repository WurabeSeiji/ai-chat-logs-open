#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512: add ONE paper-1 state to the uniform-thin-seed background and run (2026-12-11).

Plan: 実験計画_N512_均一な薄い種の背景に論文1と同じ状態を1つ足す実験_20261211.md (same folder).

Background (not rebuilt, not normalized): the saved state
  runs/n512_uniform_thin_seed_tau400_20261210/run_p512/states/state_tau_000400.tri2
(init O8 (x) O8 (x) (O8 + eps E(0,1,0)), eps = 1/640000, 512 bit, tau = 400). Its tau = 400 becomes tau = 0 here.

Index split: i = 64A + 8P + a, j = 64B + 8Q + b, k = 64C + 8R + c. "Piece" = (I,J,K) = (8A+P, 8B+Q, 8C+R).
In every piece the large entries of the background are the 8 cells a,c in {4,5}, b in {0,1}.

Added state (paper 1, eq. (8), real series 1A/1B): inside the upper piece (A,B,C) = (0,0,0), on the lower pieces
(P,Q,R) with P,Q,R < d and O8(P,Q,R) != 0 (d = 1, 2, 4, 8: R1, C2, H4, O8 type; d^2 pieces), the cell
  (a, b + OFF, c)  receives  MULT * (background value at (a, b, c)),   MULT = 8*eps/d  (a rational number),
for the 8 large cells of that piece. This is the relation that holds inside an occupied piece in paper 1
(H = (1/8) O8 (x) M8_hat, P_d has d^2 entries of size 1/d). No norm is computed and nothing is divided by a norm.
OFF = 2 puts the added state on b' in {2,3} (channel X), OFF = 6 on b' in {6,7} (channel Y).

Rounding (declared): MULT is not a power of 2, so MULT * mantissa is rounded to nearest at the same number of
hex digits as the source mantissa (129 hex digits = 516 bits). If the target cell already holds an entry
(a remnant ~2^-1.3e13 below the large cells), the exact sum rounded to the mantissa length equals the added value,
so the line is replaced; the replaced entries are listed in added_cells.tsv.
All other lines of the state file are copied byte for byte. Header: TAU is set to 0, NZ is updated, E_DEC is kept.

Engine: tri_bigexp_sparse_engine (unmodified), 512 bit, 10 threads, no normalization added, no random numbers.

Readout (exact integers; entries more than CUT_BITS = 4096 bits below the largest are left out and counted):
  pieces with a dominant entry (within 20 bits of the largest), entries outside the O8 (x) O8 table,
  background channel (b in {0,1}): agreement in bits of every piece with the reference piece (I,J,K) = (8,0,8)
     (upper (1,0,1), lower (0,0,0); never an added piece), sign chosen as the better of +/-,
  added channel (b in the added pair): sum of squares per piece, how many pieces carry it, how much of it is in the
     pieces where it was put, and its size against the background channel.
  Reported ratios are bit-length differences, plus two float ratios obtained by integer division for reading
  (declared: readout only, never fed back).

Usage:
  python3 run_n512_uniform_bg_add_one_state_paper1_20261211.py 1X            # build init, run, analyze
  python3 run_n512_uniform_bg_add_one_state_paper1_20261211.py 1X --analyze  # analyze saved states only
  python3 run_n512_uniform_bg_add_one_state_paper1_20261211.py 1X --build    # build init only
Outputs: runs/n512_uniform_bg_add_one_state_paper1_20261211/case_<ID>/
  init.tri2 (not committed: large), init_meta.json, added_cells.tsv, run/ (engine output; states/ not committed),
  per_tau.tsv, summary.json, console.txt (when run through the launcher line in the result note)
"""
import hashlib
import json
import pathlib
import subprocess
import sys
import time
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check_n512_uniform_product_form_20261211 import load, top, O8  # noqa: E402

ENGINE = HERE / "tri_bigexp_sparse_engine"
SRC = HERE / "runs" / "n512_uniform_thin_seed_tau400_20261210" / "run_p512" / "states" / "state_tau_000400.tri2"
OUT_ROOT = HERE / "runs" / "n512_uniform_bg_add_one_state_paper1_20261211"
PREC = 512
DOM_BITS = 20
CUT_BITS = 4096
BG_B = (0, 1)
BG_AC = (4, 5)
REF_PIECE = (8, 0, 8)
SAVE_200 = [0, 1, 2, 3, 5, 10, 20, 30, 40, 45, 50, 55, 60, 70, 80, 85, 90, 95] + list(range(100, 201, 10))
SAVE_100 = [s for s in SAVE_200 if s <= 100]

# id: (d of the lower stage, OFF, eps, steps, save)
CASES = {}
for _ch, _off in (("X", 2), ("Y", 6)):
    CASES["1" + _ch] = dict(d=1, off=_off, eps=Fraction(16, 100), steps=200, save=SAVE_200, series="1A R1")
    CASES["2" + _ch] = dict(d=2, off=_off, eps=Fraction(16, 100), steps=200, save=SAVE_200, series="1A C2")
    CASES["3" + _ch] = dict(d=4, off=_off, eps=Fraction(16, 100), steps=200, save=SAVE_200, series="1A H4")
    CASES["4" + _ch] = dict(d=8, off=_off, eps=Fraction(16, 100), steps=200, save=SAVE_200, series="1A O8")


def parse_line(s):
    """'i j k tok exp2' -> (i,j,k), sign, hex digits, exp16, exp2."""
    p = s.split()
    tok = p[3]
    neg = tok.startswith("-")
    body = tok[1:] if neg else tok
    mant, e16 = body.split("@")
    assert mant.startswith("0."), mant[:8]
    return (int(p[0]), int(p[1]), int(p[2])), neg, mant[2:], int(e16), int(p[4])


def scaled_token(neg, digits, e16, mult):
    """Token of mult * (0.digits * 16^e16), rounded to nearest at len(digits) hex digits (ties away from zero)."""
    L = len(digits)
    m = int(digits, 16)
    m2 = (2 * m * mult.numerator + mult.denominator) // (2 * mult.denominator)
    h = format(m2, "x")
    if len(h) > L:           # one more hex digit: keep all digits, raise the base-16 exponent
        e16 += len(h) - L
    else:
        h = h.rjust(L, "0")
    return ("-" if neg else "") + "0." + h + "@" + str(e16), m2


def build_init(cid):
    c = CASES[cid]
    out = OUT_ROOT / f"case_{cid}"
    out.mkdir(parents=True, exist_ok=True)
    d, off = c["d"], c["off"]
    mult = Fraction(8) * c["eps"] / d
    lower = [(P, Q, R) for P in range(d) for Q in range(d) for R in range(d) if O8[P][Q][R] != 0]
    assert len(lower) == d * d
    src_cells = {}
    for (P, Q, R) in lower:
        for a in BG_AC:
            for b in BG_B:
                for cc in BG_AC:
                    src_cells[(8 * P + a, 8 * Q + b, 8 * R + cc)] = (8 * P + a, 8 * Q + b + off, 8 * R + cc)
    targets = set(src_cells.values())
    assert len(targets) == 8 * d * d and not (targets & set(src_cells))

    raw = SRC.read_bytes()
    src_sha = hashlib.sha256(raw).hexdigest()
    lines = raw.decode("utf-8").split("\n")
    head, body, fmt_seen, top_all = [], [], False, None
    src_lines, old_target = {}, {}
    for s in lines:
        if not fmt_seen:
            head.append(s)
            if s.startswith("FORMAT"):
                assert s.split()[1] == "BIGEXP_HEX", s
                fmt_seen = True
            continue
        if not s.strip():
            continue
        p3 = s.split(" ", 3)
        key = (int(p3[0]), int(p3[1]), int(p3[2]))
        if key in src_cells:
            src_lines[key] = s
        if key in targets:
            old_target[key] = s
            continue                      # replaced below
        body.append((key, s))
    assert len(src_lines) == len(src_cells), "a large background cell is missing in the state"

    # the source cells must be dominant cells of the state (within DOM_BITS of the largest entry)
    ent = load(str(SRC))
    top_all = max(top(m, e) for m, e in ent.values())
    for key in src_cells:
        assert top(*ent[key]) >= top_all - DOM_BITS, f"source cell {key} is not a large cell"
    del ent

    rows = []
    for key, tkey in sorted(src_cells.items()):
        _, neg, digits, e16, e2 = parse_line(src_lines[key])
        tok, _ = scaled_token(neg, digits, e16, mult)
        body.append((tkey, f"{tkey[0]} {tkey[1]} {tkey[2]} {tok} {e2}"))
        old = old_target.get(tkey)
        rows.append(dict(i=tkey[0], j=tkey[1], k=tkey[2], src_i=key[0], src_j=key[1], src_k=key[2],
                         mult=str(mult), token=tok, exp2=e2,
                         replaced_exp2=(parse_line(old)[4] if old else "none")))
    body.sort(key=lambda t: t[0])
    new_head = []
    for s in head:
        if s.startswith("TAU "):
            new_head.append("TAU 0")
        elif s.startswith("NZ "):
            new_head.append(f"NZ {len(body)}")
        else:
            new_head.append(s)
    init = out / "init.tri2"
    init.write_text("\n".join(new_head) + "\n" + "\n".join(s for _, s in body) + "\n", encoding="utf-8")
    sha = hashlib.sha256(init.read_bytes()).hexdigest()
    cols = ["i", "j", "k", "src_i", "src_j", "src_k", "mult", "exp2", "replaced_exp2", "token"]
    with open(out / "added_cells.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[x]) for x in cols) + "\n")
    meta = dict(case=cid, series=c["series"], N=512, d_lower=d, upper_piece=[0, 0, 0], lower_pieces=lower,
                added_b_pair=[BG_B[0] + off, BG_B[1] + off], eps=str(c["eps"]), mult_in_piece=str(mult),
                n_added_cells=len(rows), n_replaced_existing=sum(1 for r in rows if r["replaced_exp2"] != "none"),
                nz=len(body), source_state=str(SRC.relative_to(HERE)), source_sha256=src_sha, init_sha256=sha,
                rounding="mult*mantissa rounded to nearest at the source hex length")
    (out / "init_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"[{cid}] init written: nz={len(body)} added={len(rows)} "
          f"replaced={meta['n_replaced_existing']} mult={mult} sha256={sha}", flush=True)
    return init


def run_engine(cid):
    c = CASES[cid]
    out = OUT_ROOT / f"case_{cid}"
    d = out / "run"
    d.mkdir(parents=True, exist_ok=True)
    args = [str(ENGINE), "--init-file", str(out / "init.tri2"), "--prec", str(PREC), "--steps", str(c["steps"]),
            "--threads", "10", "--save-steps", ",".join(map(str, c["save"])), "--out-dir", str(d)]
    (d / "run_args.json").write_text(json.dumps(args, ensure_ascii=False, indent=1), encoding="utf-8")
    t0 = time.time()
    with open(d / "stdout.txt", "w") as so, open(d / "stderr.txt", "w") as se:
        r = subprocess.run(args, stdout=so, stderr=se)
    print(f"[{cid}] engine rc={r.returncode} elapsed={time.time() - t0:.1f}s", flush=True)
    if r.returncode != 0:
        raise SystemExit("engine failed")


def piece_of(pos):
    return (pos[0] // 8, pos[1] // 8, pos[2] // 8)


def table_sign(I, J, K):
    return O8[I // 8][J // 8][K // 8] * O8[I % 8][J % 8][K % 8]


def analyze_state(path, tau, cid):
    c = CASES[cid]
    d, off = c["d"], c["off"]
    add_b = (BG_B[0] + off, BG_B[1] + off)
    put = {(P, Q, R) for P in range(d) for Q in range(d) for R in range(d) if O8[P][Q][R] != 0}
    ent = load(str(path))
    nz = len(ent)
    t = max(top(m, e) for m, e in ent.values())
    kept = {p: me for p, me in ent.items() if top(*me) >= t - CUT_BITS}
    n_cut = nz - len(kept)
    del ent
    e0 = min(e for _, e in kept.values())
    val = {p: m << (e - e0) for p, (m, e) in kept.items()}
    del kept
    dom_pieces, outside, n_dom = set(), 0, 0
    top_out = None
    bg, ad, other_top = {}, {}, None       # piece -> {(a,b,c): int}
    for pos, v in val.items():
        pc = piece_of(pos)
        bl = v.bit_length() if v >= 0 else (-v).bit_length()
        if bl + e0 >= t - DOM_BITS:
            n_dom += 1
            dom_pieces.add(pc)
        if table_sign(*pc) == 0:
            outside += 1
            top_out = bl if top_out is None else max(top_out, bl)
        b = pos[1] % 8
        rem = (pos[0] % 8, b, pos[2] % 8)
        if b in BG_B:
            bg.setdefault(pc, {})[rem] = v
        elif b in add_b:
            ad.setdefault(pc, {})[rem] = v
        else:
            other_top = bl if other_top is None else max(other_top, bl)
    t_int = t - e0                          # bit length of the largest kept entry at the common exponent

    # background channel: agreement of every piece with the reference piece
    ref = bg.get(REF_PIECE, {})
    ref_bits = max((abs(x).bit_length() for x in ref.values()), default=0)
    hist = {"exact": 0, ">=300": 0, "100..299": 0, "20..99": 0, "<20": 0}
    worst, worst_piece, n_minus = None, None, 0
    put_agree = []
    for pc, cells in bg.items():
        keys = set(cells) | set(ref)
        dp = max(abs(cells.get(q, 0) - ref.get(q, 0)) for q in keys)
        dm = max(abs(cells.get(q, 0) + ref.get(q, 0)) for q in keys)
        if dm < dp:
            n_minus += 1
        diff = min(dp, dm)
        if diff == 0:
            hist["exact"] += 1
            a_bits = None
        else:
            a_bits = ref_bits - diff.bit_length()
            hist[">=300" if a_bits >= 300 else "100..299" if a_bits >= 100 else "20..99" if a_bits >= 20 else "<20"] += 1
            if worst is None or a_bits < worst:
                worst, worst_piece = a_bits, pc
        if pc[0] < 8 and pc[1] < 8 and pc[2] < 8 and pc in put:
            put_agree.append("exact" if a_bits is None else a_bits)

    # added channel: weight (sum of squares) per piece
    w_ad = {pc: sum(x * x for x in cells.values()) for pc, cells in ad.items()}
    w_bg_ref = sum(x * x for x in ref.values())
    w_bg_all = sum(sum(x * x for x in cells.values()) for cells in bg.values())
    w_ad_all = sum(w_ad.values())
    w_ad_put = sum(w for pc, w in w_ad.items() if pc in put)
    w_ad_max = max(w_ad.values(), default=0)
    n_ad_20 = sum(1 for w in w_ad.values() if w and w.bit_length() >= w_ad_max.bit_length() - 2 * DOM_BITS)
    n_ad_any = sum(1 for w in w_ad.values() if w)
    top_piece = max(w_ad, key=w_ad.get) if w_ad else None

    def fr(a, b):
        return float(Fraction(a, b)) if b else None

    return dict(
        tau=tau, nz=nz, n_below_cut=n_cut, n_dom=n_dom, n_pieces_dom=len(dom_pieces),
        n_entries_outside_table=outside,
        outside_top_rel_bits=(None if top_out is None else top_out - t_int),
        bg_pieces=len(bg), bg_agree_min_bits=worst, bg_agree_worst_piece=worst_piece, bg_n_sign_minus=n_minus,
        bg_agree_hist=hist, bg_agree_put_pieces=put_agree,
        added_pieces_any=n_ad_any, added_pieces_within_20bits_amp=n_ad_20, added_top_piece=top_piece,
        added_weight_bits_minus_bg_all=(w_ad_all.bit_length() - w_bg_all.bit_length() if w_ad_all else None),
        added_over_bg_all_weight=fr(w_ad_all, w_bg_all),
        added_topweight_over_bg_refpiece_weight=fr(w_ad_max, w_bg_ref),
        added_fraction_in_put_pieces=fr(w_ad_put, w_ad_all),
        other_b_channels_top_rel_bits=(None if other_top is None else other_top - t_int))


def analyze_all(cid):
    c = CASES[cid]
    out = OUT_ROOT / f"case_{cid}"
    rows = []
    for tau in c["save"]:
        p = out / "run" / "states" / f"state_tau_{tau:06d}.tri2"
        if not p.exists():
            print(f"[{cid}] missing tau={tau}", flush=True)
            continue
        r = analyze_state(p, tau, cid)
        rows.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
    cols = list(rows[0].keys()) if rows else []
    with open(out / "per_tau.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(json.dumps(r[x], ensure_ascii=False) if isinstance(r[x], (dict, list, tuple)) else str(r[x])
                              for x in cols) + "\n")
    (out / "summary.json").write_text(json.dumps(
        dict(case=cid, series=c["series"], prec=PREC, steps=c["steps"], save=c["save"], cut_bits=CUT_BITS,
             dom_bits=DOM_BITS, ref_piece=REF_PIECE, per_tau=rows), ensure_ascii=False, indent=1), encoding="utf-8")


def main():
    cid = sys.argv[1]
    if cid not in CASES:
        raise SystemExit(f"unknown case {cid}; known: {sorted(CASES)}")
    if "--analyze" in sys.argv:
        analyze_all(cid)
        return
    build_init(cid)
    if "--build" in sys.argv:
        return
    run_engine(cid)
    analyze_all(cid)


if __name__ == "__main__":
    main()
