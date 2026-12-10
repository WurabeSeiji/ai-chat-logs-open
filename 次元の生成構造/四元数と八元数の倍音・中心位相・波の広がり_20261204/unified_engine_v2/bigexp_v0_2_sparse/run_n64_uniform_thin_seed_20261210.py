#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64, uniform thin seed: O8 (x) (O8 + eps*E(0,1,0)), eps = 1/640000 and 1/40960000, 512 bit, tau = 500
(2026-12-10).

Initial value: engine builtin O8xO8, plus 64 seeds, one in every quotient piece (A,B,C) where the outer
table O8(A,B,C) = +-1 is nonzero, at (i,j,k) = (8A+0, 8B+1, 8C+0) with value O8(A,B,C)*eps. This is exactly the
product form O8 (x) (O8 + eps*E(0,1,0)) (same construction as the 2026-12-09 uniform seeds). Exact rationals,
no random numbers. Engine unmodified, no normalization added.

Purpose: with a seed that is uniform over the quotient pieces (no piece is special), read
  - the winner on the remainder side (C / C3), to compare with the N = 8 runs of the same eps
    (runs/n8_seed_over64_and_over4096_20261210: 1/640000 -> C3, 1/40960000 -> C)
  - whether all 64 quotient pieces keep dominant entries up to tau = 500.

Readout: analyze() of bigexp_v0_1/compare_remainder_part_per_tau_n8_n64_n512_20261210.py
(dominant = stored exponent within 20 bits of the largest).

Outputs: runs/n64_uniform_thin_seed_20261210/
  <case>/ (engine output; states/ not committed), per_tau.tsv, per_tau_compact.tsv, blocks.tsv, summary.json
"""
import json
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n64_uniform_thin_seed_20261210"
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
sys.path.insert(0, "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127")
from compare_remainder_part_per_tau_n8_n64_n512_20261210 import analyze  # noqa: E402
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

CASES = [("eps_1over640000", 640000), ("eps_1over40960000", 40960000)]
STEPS = 500
PREC = 512
SAVE = [0, 1, 2, 10, 20] + list(range(30, 61)) + [70, 75, 80, 90, 100, 150, 200, 250, 300, 350, 400, 450, 500]


def cp(v):
    if v is None:
        return "-"
    if isinstance(v, list):
        return "[" + ", ".join(cp(x) for x in v) + "]"
    if abs(v) < 10 ** 6:
        return str(v)
    return ("-" if v < 0 else "") + f"2^{abs(v).bit_length()}"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    O8 = make_mult_table(8)
    rows, allblocks, summ = [], [], {"prec": PREC, "steps": STEPS, "save": SAVE, "cases": []}
    for name, den in CASES:
        d = OUT / name
        d.mkdir(exist_ok=True)
        args = [str(ENGINE), "--init", "O8xO8"]
        n_seed = 0
        for A in range(8):
            for B in range(8):
                for C in range(8):
                    s = O8[A][B][C]
                    if s == 0:
                        continue
                    val = f"1/{den}" if s > 0 else f"-1/{den}"
                    args += ["--seed", f"{8 * A},{8 * B + 1},{8 * C},{val}"]
                    n_seed += 1
        args += ["--prec", str(PREC), "--steps", str(STEPS), "--threads", "10",
                 "--save-steps", ",".join(map(str, SAVE)), "--out-dir", str(d)]
        (d / "run_args.json").write_text(json.dumps(args, ensure_ascii=False, indent=1), encoding="utf-8")
        t0 = time.time()
        r = subprocess.run(args, capture_output=True, text=True)
        (d / "stdout.txt").write_text(r.stdout, encoding="utf-8")
        (d / "stderr.txt").write_text(r.stderr, encoding="utf-8")
        el = time.time() - t0
        print(f"{name}: n_seed={n_seed} rc={r.returncode} elapsed={el:.1f}s", flush=True)
        if r.returncode != 0:
            raise SystemExit(f"engine failed for {name}")
        for tau in SAVE:
            res, blocks = analyze(64, str(d / "states" / f"state_tau_{tau:06d}.tri2"), tau)
            pos = res["ref_piece_positions"].split()
            n_c = sum(1 for s in pos if all(ch in "01" for ch in s))
            res["case"] = name
            res["ref_piece_n_dom_C"] = n_c
            res["ref_piece_side"] = "C" if n_c == len(pos) else ("C3" if n_c == 0 else "mixed")
            rows.append(res)
            for b in blocks:
                b["case"] = name
            allblocks.extend(blocks)
        last = rows[-1]
        summ["cases"].append({"case": name, "eps": f"1/{den}", "n_seed": n_seed, "elapsed_sec": el,
                              "side_tau500": last["ref_piece_side"], "n_dom_tau500": last["n_dom"],
                              "n_pieces_dom_tau500": last["n_pieces_dom"],
                              "min_n_pieces_dom": min(x["n_pieces_dom"] for x in rows if x["case"] == name)})
    cols = ["case", "tau", "nz", "n_dom", "n_pieces_dom", "top_rel_q000", "top_rel_outside_q000", "top_rel_a_pairs",
            "ref_piece", "ref_piece_n_dom", "ref_piece_n_dom_C", "ref_piece_side", "ref_piece_positions"]
    with open(OUT / "per_tau.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    ccols = [c for c in cols if c != "ref_piece_positions"]
    with open(OUT / "per_tau_compact.tsv", "w") as f:
        f.write("\t".join(ccols) + "\n")
        for r in rows:
            f.write("\t".join(cp(r[c]) if c.startswith("top_rel") else str(r[c]) for c in ccols) + "\n")
    bcols = ["case", "tau", "piece", "b", "a_pair", "c_pair", "x00", "x01", "x10", "x11", "rel_diag", "rel_off"]
    with open(OUT / "blocks.tsv", "w") as f:
        f.write("\t".join(bcols) + "\n")
        for b in allblocks:
            f.write("\t".join(str(b[c]) for c in bcols) + "\n")
    (OUT / "summary.json").write_text(json.dumps(summ, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps(summ, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
