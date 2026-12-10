#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Two follow-up readouts of the N = 512 uniform-thin-seed run (2026-12-11). Read-only, no engine run.

Part A: which pieces have the sign opposite to the O8 (x) O8 table.
  State: runs/n512_uniform_thin_seed_tau400_20261210/run_p512/states, piece (I,J,K) = (i//8, j//8, k//8),
  I = 8A + P, J = 8B + Q, K = 8C + R. Table sign = O8(A,B,C) * O8(P,Q,R).
  Sign of a piece relative to piece (0,0,0): sign(v) * sign(w) at the remainder position where |w| of piece
  (0,0,0) is largest (check_n512_uniform_product_form_20261211.py already showed that every piece equals
  +-piece (0,0,0) to >= 397 bits at every saved tau, so one position decides the sign).
  rel = that sign * table sign. Pieces are classified by (B == 0 or not, Q == 0 or not):
      class sizes  B0Q0 = 8*8 = 64,  B0Qn = 8*56 = 448,  BnQ0 = 448,  BnQn = 56*56 = 3136
  and the number with rel = -1 is counted per class. The same count is also made with A and with C in place
  of B (and P, R in place of Q) to see which index carries the rule.
  Hypothesis tested: rel = -1 exactly for the pieces where exactly one of (B != 0), (Q != 0) holds, at odd tau,
  and for no piece at even tau.

Part B: rates at which the agreements fall, from the saved table
  runs/n512_uniform_product_form_check_20261211/{check1_per_tau.tsv, check2_per_tau.tsv}.
  y(tau) = agree bits (check 1: min_agree_bits; check 2: agree_bits_dominant). Slopes in bits per step:
    - end-point slope (y1 - y0) / (tau1 - tau0) for stated ranges
    - least-squares slope over the saved points of the same ranges
  The divisions here are the definition of a rate (bits per step) and act on the reported bit counts,
  not on values of the state. Reference numbers printed next to them: log2(11/9) and log2(3).

Outputs: runs/n512_uniform_sign_classes_and_rates_20261211/{signs_per_tau.tsv, rates.tsv, summary.json}
"""
import json
import math
import pathlib
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check_n512_uniform_product_form_20261211 import O8, S512, cut, load, taus, top  # noqa: E402

CHK = HERE / "runs" / "n512_uniform_product_form_check_20261211"
OUT = HERE / "runs" / "n512_uniform_sign_classes_and_rates_20261211"


def part_a():
    rows = []
    for tau in taus(S512):
        ent, _ = cut(load(S512 / f"state_tau_{tau:06d}.tri2"))
        ref = {(i, j, k): me for (i, j, k), me in ent.items() if i < 8 and j < 8 and k < 8}
        p0 = max(ref, key=lambda p: top(*ref[p]))
        w_pos = ref[p0][0] > 0
        row = {"tau": tau, "ref_position": list(p0), "n_pieces": 0, "n_rel_minus": 0, "n_missing_ref_position": 0}
        cnt = {}
        hyp_ok = True
        for I in range(64):
            for J in range(64):
                for K in range(64):
                    tab = O8[I >> 3][J >> 3][K >> 3] * O8[I & 7][J & 7][K & 7]
                    if tab == 0:
                        continue
                    me = ent.get((8 * I + p0[0], 8 * J + p0[1], 8 * K + p0[2]))
                    if me is None:
                        row["n_missing_ref_position"] += 1
                        continue
                    row["n_pieces"] += 1
                    rel = (1 if (me[0] > 0) == w_pos else -1) * tab
                    minus = rel < 0
                    row["n_rel_minus"] += minus
                    for name, (u, v) in (("B,Q", (J >> 3, J & 7)), ("A,P", (I >> 3, I & 7)), ("C,R", (K >> 3, K & 7))):
                        key = f"{name}:{'0' if u == 0 else 'n'}{'0' if v == 0 else 'n'}"
                        c = cnt.setdefault(key, [0, 0])
                        c[0] += 1
                        c[1] += minus
                    expect = (tau % 2 == 1) and ((J >> 3 != 0) != (J & 7 != 0))
                    if minus != expect:
                        hyp_ok = False
        for key in sorted(cnt):
            row[key] = f"{cnt[key][1]}/{cnt[key][0]}"
        row["hypothesis_holds"] = hyp_ok
        rows.append(row)
        print("A", json.dumps(row, ensure_ascii=False), flush=True)
    return rows


def read_tsv(path, col):
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        it, ic = head.index("tau"), head.index(col)
        pts = []
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[ic] not in ("exact", "", "None"):
                pts.append((int(p[it]), int(p[ic])))
    return pts


def slopes(pts, lo, hi):
    sel = [(t, y) for t, y in pts if lo <= t <= hi]
    n = len(sel)
    (t0, y0), (t1, y1) = sel[0], sel[-1]
    end = Fraction(y1 - y0, t1 - t0)
    st, sy = sum(t for t, _ in sel), sum(y for _, y in sel)
    stt, sty = sum(t * t for t, _ in sel), sum(t * y for t, y in sel)
    ls = Fraction(n * sty - st * sy, n * stt - st * st)
    return {"tau_from": t0, "tau_to": t1, "n_points": n, "y_from": y0, "y_to": y1,
            "endpoint_slope_bits_per_step": f"{float(end):.6f}", "least_squares_slope_bits_per_step": f"{float(ls):.6f}"}


def part_b():
    out = []
    p1 = read_tsv(CHK / "check1_per_tau.tsv", "min_agree_bits")
    p2 = read_tsv(CHK / "check2_per_tau.tsv", "agree_bits_dominant")
    for name, pts, ranges in (
        ("check1_pieces_vs_piece000", p1, [(2, 400), (2, 100), (100, 200), (200, 300), (300, 400)]),
        ("check2_N512sub_vs_N64", p2, [(2, 41), (42, 350), (42, 100), (100, 200), (200, 300), (300, 350)]),
    ):
        for lo, hi in ranges:
            r = {"quantity": name}
            r.update(slopes(pts, lo, hi))
            out.append(r)
            print("B", json.dumps(r), flush=True)
    return out


def write_tsv(path, rows):
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    b = part_b()
    a = part_a()
    write_tsv(OUT / "signs_per_tau.tsv", a)
    write_tsv(OUT / "rates.tsv", b)
    ref = {"log2(11/9)": f"{math.log2(11 / 9):.6f}", "log2(3)": f"{math.log2(3):.6f}"}
    (OUT / "summary.json").write_text(json.dumps({"reference": ref, "rates": b, "signs": a,
                                                  "hypothesis_holds_at_all_saved_tau": all(r["hypothesis_holds"] for r in a)},
                                                 ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps(ref), "hypothesis_all:", all(r["hypothesis_holds"] for r in a))


if __name__ == "__main__":
    main()
